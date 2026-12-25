"""Convert independent engine precursor fields through one localized ProForma ion."""

from __future__ import annotations

import math
import sqlite3
from collections.abc import Callable
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal, Protocol, cast

import polars as pl

from protein_fasta.analytics.ion_formats import (
    diann_label,
    mumdia_label,
    read_diann,
    read_mumdia,
    read_pioneer,
)
from protein_fasta.analytics.model_chemistry import check_chemistry, validate_models
from protein_fasta.analytics.peptidoforms import PROTON, Form, parse_form
from protein_fasta.analytics.unimod import MASS_VERSION, modification
from protein_fasta.artifact_io import publish_exclusive, sha256_file
from protein_fasta.schema.precursor import PrecursorManifest

type Dialect = Literal["proforma", "apb2", "mumdia", "diann", "pioneer", "spectronaut"]
type Fields = dict[str, object]


@dataclass(frozen=True, slots=True)
class _Projection:
    """The extra columns and the operation producing one destination's fields."""

    columns: dict[str, type[pl.DataType]]
    fields: Callable[[Form, int, float], Fields]


def _named_label(uid: int, _residue: str) -> str:
    return f"[{modification(uid).name}]"


def _spectronaut_label(uid: int, residue: str) -> str:
    if uid not in {4, 35, 21}:
        raise ValueError(f"unsupported Spectronaut modification UNIMOD:{uid}")
    return f"[{modification(uid).name} ({'STY' if uid == 21 else residue})]"


def _display(text: str, charge: int) -> Fields:
    return {"peptidoform": text, "peptidoform_ion": f"{text}/{charge}"}


def _mumdia(form: Form, charge: int, _mz: float) -> Fields:
    if "U" in form.sequence:
        raise ValueError("MuMDIA requires standard amino acids")
    return _display(form.render(mumdia_label), charge)


def _pioneer(form: Form, charge: int, mz: float) -> Fields:
    mods = "".join(
        f"({max(1, min(pos, len(form.sequence)))},{form.residue(pos)},Unimod:{uid})"
        for pos, uid in form.sites
    )
    return {"structural_mods": mods or None, "prec_charge": charge, "mz": mz}


def _diann(form: Form, charge: int, mz: float) -> Fields:
    return {
        "Modified.Sequence": form.render(diann_label, n_separator=""),
        "Stripped.Sequence": form.sequence,
        "Precursor.Charge": charge,
        "Precursor.Mz": mz,
    }


def _spectronaut(form: Form, charge: int, mz: float) -> Fields:
    return {
        "ModifiedPeptide": f"_{form.render(_spectronaut_label)}_",
        "StrippedPeptide": form.sequence,
        "PrecursorCharge": charge,
        "PrecursorMz": mz,
    }


_PROJECTIONS: dict[Dialect, _Projection] = {
    "proforma": _Projection({}, lambda form, charge, mz: {}),
    "apb2": _Projection({}, lambda form, charge, mz: _display(form.render(_named_label), charge)),
    "mumdia": _Projection({}, _mumdia),
    "pioneer": _Projection(
        {"structural_mods": pl.String, "prec_charge": pl.UInt8, "mz": pl.Float64}, _pioneer
    ),
    "diann": _Projection(
        {
            "Modified.Sequence": pl.String,
            "Stripped.Sequence": pl.String,
            "Precursor.Charge": pl.Int64,
            "Precursor.Mz": pl.Float64,
        },
        _diann,
    ),
    "spectronaut": _Projection(
        {
            "ModifiedPeptide": pl.String,
            "StrippedPeptide": pl.String,
            "PrecursorCharge": pl.Int64,
            "PrecursorMz": pl.Float64,
        },
        _spectronaut,
    ),
}
_CANONICAL = {
    "peptidoform": pl.String,
    "sequence": pl.String,
    "peptidoform_ion": pl.String,
    "proforma": pl.String,
    "proforma_ion": pl.String,
    "neutral_mass_da": pl.Float64,
    "precursor_mz": pl.Float64,
}
_RESERVED = {key for projection in _PROJECTIONS.values() for key in projection.columns}


def _check_fields(row: Fields, expected: Fields, *, mz_tolerance: float = 1e-5) -> None:
    for key, value in expected.items():
        if key not in row:
            continue
        actual = row[key]
        if isinstance(value, float):
            valid = (
                isinstance(actual, (int, float))
                and not isinstance(actual, bool)
                and math.isclose(
                    actual,
                    value,
                    rel_tol=0,
                    abs_tol=mz_tolerance if key in {"mz", "precursor_mz", "Precursor.Mz"} else 1e-5,
                )
            )
        else:
            valid = type(actual) is type(value) and actual == value
        if not valid:
            raise ValueError(f"inconsistent {key}")


type SourceFormat = Literal["proforma", "diann", "mumdia", "pioneer"]


def _text(row: Fields, name: str) -> str:
    value = row.get(name)
    if not isinstance(value, str):
        raise ValueError(f"missing or invalid {name}")
    return value


def _canonical(row: Fields) -> Form:
    return parse_form(_text(row, "proforma" if "proforma" in row else "peptidoform"))


def _read_mumdia(row: Fields) -> Form:
    text = _text(row, "peptidoform")
    if text.startswith("DECOY_") and (
        row.get("label", "decoy") != "decoy" or not row.get("is_decoy", True)
    ):
        raise ValueError("inconsistent MuMDIA decoy label")
    text = text.removeprefix("DECOY_")
    row["peptidoform"] = text
    form = read_mumdia(text)
    _check_fields(row, {"peptide": form.sequence})
    return form


def _read_diann(row: Fields) -> Form:
    return read_diann(_text(row, "Modified.Sequence"))


def _read_pioneer(row: Fields) -> Form:
    if row.get("isotopic_mods") not in (None, ""):
        raise ValueError("Pioneer isotopic_mods require a label definition")
    mods = row["structural_mods"]
    if mods is not None and not isinstance(mods, str):
        raise ValueError("invalid Pioneer structural_mods")
    return read_pioneer(_text(row, "sequence"), mods)


class _LazyColumns(Protocol):
    def with_columns(self, *expressions: pl.Expr) -> pl.LazyFrame: ...


def _add(frame: pl.LazyFrame, *expressions: pl.Expr) -> pl.LazyFrame:
    """Narrow Polars' variadic input to the expression-only subset used here."""
    return cast(_LazyColumns, frame).with_columns(*expressions)


def _canonical_columns(frame: pl.LazyFrame) -> pl.LazyFrame:
    names = frame.collect_schema().names()
    key = next((k for k in ("proforma_ion", "peptidoform_ion") if k in names), None)
    if "peptidoform" not in names:
        if "proforma" in names:
            text = pl.col("proforma")
        elif key is not None:
            text = pl.col(key).str.extract(r"^(.+)/[1-9][0-9]*$")
        else:
            raise ValueError("required ProForma peptidoform or charged ion column")
        frame = _add(frame, text.alias("peptidoform"))
    if "charge" not in names and key is not None:
        frame = _add(
            frame, pl.col(key).str.extract(r"/([1-9][0-9]*)$").cast(pl.Int64).alias("charge")
        )
    return frame


def _mumdia_columns(frame: pl.LazyFrame) -> pl.LazyFrame:
    names = frame.collect_schema().names()
    if "candidate_id" in names and "id" not in names:
        frame = _add(frame, pl.col("candidate_id").alias("id"))
    if "peptidoform" not in names:
        return frame
    if "label" not in names and "is_decoy" not in names:
        # Keep the decoy marker after removing its engine-specific text prefix.
        frame = _add(frame, pl.col("peptidoform").str.starts_with("DECOY_").alias("is_decoy"))
    return frame


@dataclass(frozen=True, slots=True)
class _Reader:
    required: tuple[str, ...]
    charge: str
    decode: Callable[[Fields], Form]
    normalize: Callable[[pl.LazyFrame], pl.LazyFrame] = lambda frame: frame
    native: _Projection | None = None
    parsed_column: str = ""
    tolerance: float = 1e-5
    native_table: str | None = None

    def scan(self, source: Path) -> tuple[pl.LazyFrame, int | None]:
        if self.native_table and (source / self.native_table).is_file():
            source = source / self.native_table
        if source.is_file() and source.suffix == ".arrow":
            return pl.scan_ipc(source, glob=False), None
        return _input(source)

    def prepare(self, frame: pl.LazyFrame) -> pl.LazyFrame:
        frame = self.normalize(frame)
        names = frame.collect_schema().names()
        missing = {*self.required, self.charge} - set(names)
        if missing:
            raise ValueError(f"missing precursor fields {sorted(missing)}")
        if "id" not in names:
            frame = frame.with_row_index("id")
        if "charge" not in names:
            frame = _add(frame, pl.col(self.charge).alias("charge"))
        return frame


_READERS: dict[SourceFormat, _Reader] = {
    "proforma": _Reader(("peptidoform",), "charge", _canonical, _canonical_columns),
    "mumdia": _Reader(
        ("peptidoform",),
        "charge",
        _read_mumdia,
        _mumdia_columns,
        tolerance=0.0001,
        native_table="lib_precursors.parquet",
    ),
    "diann": _Reader(
        ("Modified.Sequence",),
        "Precursor.Charge",
        _read_diann,
        native=_PROJECTIONS["diann"],
        parsed_column="Modified.Sequence",
        tolerance=0.001,
    ),
    "pioneer": _Reader(
        ("sequence", "structural_mods"),
        "prec_charge",
        _read_pioneer,
        native=_PROJECTIONS["pioneer"],
        parsed_column="structural_mods",
        native_table="precursors_table.arrow",
        tolerance=0.0001,
    ),
}


class _Conversion:
    """Bind the source checks, carried columns and destination once per file set."""

    def __init__(
        self, source: pl.Schema, target: _Projection, reader: _Reader, models: tuple[str, ...]
    ) -> None:
        self.models = models
        self.reader = reader
        self.target = target
        self.previous = [p for p in _PROJECTIONS.values() if p.columns.keys() & source.keys()]
        self.generated = pl.Schema({**_CANONICAL, **target.columns})
        self.output = pl.Schema(
            {
                **{name: dtype for name, dtype in source.items() if name not in _RESERVED},
                **self.generated,
            }
        )
        self.carried = [name for name in self.output if name not in self.generated]
        needed = (
            {"id", "charge", "isotopic_mods", "label", "is_decoy", "peptide"}
            | _CANONICAL.keys()
            | _RESERVED
        )
        self.inputs = [name for name in source if name in needed]

    def _project(self, row: Fields) -> Fields:
        charge = row["charge"]
        if type(charge) is not int or not 1 <= charge <= 255:
            raise ValueError("expected integer charge in 1..255")
        form = self.reader.decode(row)
        check_chemistry(form, self.models)
        text = form.render()
        displayed = row.get("peptidoform", text)
        if (
            "peptidoform" in row
            and displayed != text
            and displayed != form.render(_named_label)
            and displayed != form.render(mumdia_label)
        ):
            raise ValueError("inconsistent canonical and displayed peptidoform")
        mass = form.mass
        mz = mass / charge + PROTON
        canonical: Fields = {
            "sequence": form.sequence,
            "proforma": text,
            "proforma_ion": f"{text}/{charge}",
            "neutral_mass_da": mass,
            "precursor_mz": mz,
        }
        _check_fields(row, canonical, mz_tolerance=self.reader.tolerance)
        _check_fields(row, {"peptidoform_ion": f"{displayed}/{charge}"})
        for previous in self.previous:
            fields = previous.fields(form, charge, mz)
            if previous is self.reader.native:
                fields.pop(self.reader.parsed_column, None)
            _check_fields(row, fields, mz_tolerance=self.reader.tolerance)
        projected = self.target.fields(form, charge, mz)
        return {**canonical, **_display(text, charge), **projected}

    def convert(self, batch: pl.DataFrame) -> pl.DataFrame:
        """Leave metadata in its native columns, including nanosecond temporal values."""
        rows: list[Fields] = []
        for row in batch[self.inputs].iter_rows(named=True):
            try:
                rows.append(self._project(row))
            except ValueError as exc:
                raise ValueError(f"precursor {row['id']}: {exc}") from exc
        generated = pl.DataFrame(rows, schema=self.generated)
        return batch[self.carried].hstack(generated)[self.output.names()]


def _dataset(root: Path) -> tuple[list[Path], int]:
    manifest = PrecursorManifest.model_validate_json((root / "manifest.json").read_bytes())
    if manifest.mass_table not in {MASS_VERSION, "monoisotopic-unimod-1"}:
        raise ValueError("unsupported mass table in precursor manifest")
    single = root / "precursors.parquet"
    parts = root / "precursors"
    expected = {
        key: digest
        for key, digest in manifest.files_sha256.items()
        if key == single.name or key.startswith("precursors/")
    }
    paths = [single] if single.is_file() else []
    paths.extend(sorted(parts.glob("*.parquet")))
    actual = {p.relative_to(root).as_posix() for p in paths}
    if not paths or actual != expected.keys() or (single.is_file() and parts.exists()):
        raise ValueError("precursor files do not match manifest")
    for path in paths:
        if sha256_file(path) != expected[path.relative_to(root).as_posix()]:
            raise ValueError(f"precursor checksum mismatch for {path.name}")
    count = manifest.counts.get("precursors")
    if count is None:
        raise ValueError("precursor count missing from manifest")
    return paths, count


def _input(source: Path) -> tuple[pl.LazyFrame, int | None]:
    count = None
    if source.is_dir() and (source / "manifest.json").exists():
        paths, count = _dataset(source)
    elif source.is_dir():
        paths = sorted(source.glob("part-*.parquet"))
        if not paths:
            raise ValueError(f"no precursor parts in {source}")
    else:
        paths = [source]
    return pl.scan_parquet(paths, glob=False), count


def _check_ids(connection: sqlite3.Connection, batch: pl.DataFrame) -> None:
    ids = batch.get_column("id")
    if ids.null_count() or not (ids.dtype.is_integer() or ids.dtype == pl.String):
        raise ValueError("precursor IDs must be non-null integers or strings")
    try:
        connection.executemany("INSERT INTO ids VALUES (?)", ((str(value),) for value in ids))
    except sqlite3.IntegrityError as exc:
        raise ValueError("precursor IDs must be unique") from exc


def convert_precursors(
    source: Path,
    out: Path,
    dialect: Dialect,
    *,
    source_format: SourceFormat = "proforma",
    check_models: tuple[str, ...] = (),
) -> None:
    """Convert only precursor fields, keeping canonical ProForma and original identifiers."""
    if out.exists():
        raise FileExistsError(out)
    if out.suffix != ".parquet":
        raise ValueError("expected a .parquet destination")
    validate_models(check_models)
    reader = _READERS[source_format]
    frame, expected = reader.scan(source)
    frame = reader.prepare(frame)
    conversion = _Conversion(frame.collect_schema(), _PROJECTIONS[dialect], reader, check_models)
    count = 0
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as temporary:
        folder = Path(temporary)
        pending = folder / "result.parquet"
        parts: list[Path] = []
        with closing(sqlite3.connect(folder / "ids.sqlite")) as db:
            db.execute("CREATE TABLE ids(key TEXT PRIMARY KEY) WITHOUT ROWID")
            for index, batch in enumerate(frame.collect_batches(chunk_size=32768)):
                _check_ids(db, batch)
                path = folder / f"part-{index:08d}.parquet"
                conversion.convert(batch).write_parquet(path)
                count += batch.height
                parts.append(path)
        if expected is not None and count != expected:
            raise ValueError(f"manifest declares {expected} precursors, read {count}")
        if parts:
            pl.scan_parquet(parts, glob=False).sink_parquet(pending, maintain_order=True)
        else:
            pl.DataFrame(schema=conversion.output).write_parquet(pending)
        publish_exclusive(pending, out)
