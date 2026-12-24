"""Project a ProForma inventory into destination-specific precursor columns."""

from __future__ import annotations

import math
import sqlite3
from collections.abc import Callable
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Literal

import polars as pl

from protein_fasta.analytics.peptidoforms import MASS_VERSION, PROTON, UNIMOD, Form, parse_form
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
    return f"[{UNIMOD[uid].name}]"


def _mumdia_label(uid: int, residue: str) -> str:
    if residue == "c":
        raise ValueError("mumdia cannot encode this C-terminal modification")
    if uid == 2114:
        raise ValueError("UNIMOD:2114 is absent from the MuMDIA catalogue")
    return _named_label(uid, residue)


def _diann_label(uid: int, residue: str) -> str:
    if residue == "c":
        raise ValueError("diann cannot encode this C-terminal modification")
    return f"(UniMod:{uid})"


def _spectronaut_label(uid: int, residue: str) -> str:
    if uid not in {4, 35, 21}:
        raise ValueError(f"unsupported Spectronaut modification UNIMOD:{uid}")
    return f"[{UNIMOD[uid].name} ({'STY' if uid == 21 else residue})]"


def _display(text: str, charge: int) -> Fields:
    return {"peptidoform": text, "peptidoform_ion": f"{text}/{charge}"}


def _pioneer(form: Form, charge: int, mz: float) -> Fields:
    mods = "".join(
        f"({max(1, min(pos, len(form.sequence)))},{form.residue(pos)},Unimod:{uid})"
        for pos, uid in form.sites
    )
    return {"structural_mods": mods or None, "prec_charge": charge, "mz": mz}


def _diann(form: Form, charge: int, mz: float) -> Fields:
    return {
        "Modified.Sequence": form.render(_diann_label, n_separator=""),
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
    "mumdia": _Projection(
        {}, lambda form, charge, mz: _display(form.render(_mumdia_label), charge)
    ),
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


def _check_fields(row: Fields, expected: Fields) -> None:
    for key, value in expected.items():
        if key not in row:
            continue
        actual = row[key]
        if isinstance(value, float):
            valid = (
                isinstance(actual, (int, float))
                and not isinstance(actual, bool)
                and math.isclose(actual, value, rel_tol=0, abs_tol=1e-5)
            )
        else:
            valid = type(actual) is type(value) and actual == value
        if not valid:
            raise ValueError(f"inconsistent {key}")


class _Conversion:
    """Bind the source checks, carried columns and destination once per file set."""

    def __init__(self, source: pl.Schema, target: _Projection) -> None:
        if not {"id", "peptidoform", "charge"} <= set(source):
            raise ValueError("required columns are id, peptidoform and charge")
        self.target = target
        self.previous = [
            p for p in _PROJECTIONS.values() if p is not target and p.columns.keys() & source.keys()
        ]
        self.generated = pl.Schema({**_CANONICAL, **target.columns})
        self.output = pl.Schema(
            {
                **{name: dtype for name, dtype in source.items() if name not in _RESERVED},
                **self.generated,
            }
        )
        self.carried = [name for name in self.output if name not in self.generated]
        needed = {"id", "charge"} | _CANONICAL.keys() | _RESERVED
        self.inputs = [name for name in source if name in needed]

    def _project(self, row: Fields) -> Fields:
        charge = row["charge"]
        text = row.get("proforma", row["peptidoform"])
        if type(charge) is not int or not 1 <= charge <= 255:
            raise ValueError("expected integer charge in 1..255")
        if not isinstance(text, str):
            raise ValueError("missing ProForma sequence")
        form = parse_form(text)
        displayed = row["peptidoform"]
        if displayed != text and displayed != form.render(_named_label):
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
        _check_fields(row, canonical)
        _check_fields(row, {"peptidoform_ion": f"{displayed}/{charge}"})
        for previous in self.previous:
            _check_fields(row, previous.fields(form, charge, mz))
        projected = self.target.fields(form, charge, mz)
        if self.target.columns:
            _check_fields(row, projected)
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
    if manifest.mass_table != MASS_VERSION:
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


def convert_precursors(source: Path, out: Path, dialect: Dialect) -> None:
    """Convert only precursor fields, keeping canonical ProForma and original identifiers."""
    if out.exists():
        raise FileExistsError(out)
    if out.suffix != ".parquet":
        raise ValueError("expected a .parquet destination")
    frame, expected = _input(source)
    conversion = _Conversion(frame.collect_schema(), _PROJECTIONS[dialect])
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
