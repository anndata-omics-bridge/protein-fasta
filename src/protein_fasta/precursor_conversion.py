"""Project a ProForma inventory into destination-specific precursor columns."""

from __future__ import annotations

import math
import sqlite3
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import polars as pl

from protein_fasta.analytics.peptidoforms import PROTON, Dialect, Form, parse_form

type Fields = dict[str, object]
_EXTRA: dict[Dialect, dict[str, type[pl.DataType]]] = {
    "proforma": {},
    "apb2": {},
    "mumdia": {},
    "diann": {
        "Modified.Sequence": pl.String,
        "Stripped.Sequence": pl.String,
        "Precursor.Charge": pl.Int64,
        "Precursor.Mz": pl.Float64,
    },
    "pioneer": {"structural_mods": pl.String, "prec_charge": pl.UInt8, "mz": pl.Float64},
    "spectronaut": {
        "ModifiedPeptide": pl.String,
        "StrippedPeptide": pl.String,
        "PrecursorCharge": pl.Int64,
        "PrecursorMz": pl.Float64,
    },
}


def _check_number(row: Fields, key: str, expected: float) -> None:
    if key in row:
        value = row[key]
        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not math.isclose(float(value), expected, rel_tol=0, abs_tol=1e-5)
        ):
            raise ValueError(f"inconsistent {key}")


def _fields(form: Form, charge: int, mz: float, dialect: Dialect) -> Fields:
    if dialect == "pioneer":
        return {"structural_mods": form.pioneer() or None, "prec_charge": charge, "mz": mz}
    if dialect == "diann":
        return {
            "Modified.Sequence": form.render(dialect),
            "Stripped.Sequence": form.sequence,
            "Precursor.Charge": charge,
            "Precursor.Mz": mz,
        }
    if dialect == "spectronaut":
        return {
            "ModifiedPeptide": form.render(dialect),
            "StrippedPeptide": form.sequence,
            "PrecursorCharge": charge,
            "PrecursorMz": mz,
        }
    if dialect in {"mumdia", "apb2"}:
        text = form.render(dialect)
        return {"peptidoform": text, "peptidoform_ion": f"{text}/{charge}"}
    return {}


def _project(row: Fields, dialect: Dialect) -> Fields:
    charge = row["charge"]
    text = row.get("proforma", row["peptidoform"])
    if type(charge) is not int or not 1 <= charge <= 255:
        raise ValueError("expected integer charge in 1..255")
    if not isinstance(text, str):
        raise ValueError("missing ProForma sequence")
    form = parse_form(text)
    ion = f"{text}/{charge}"
    mass = form.mass
    mz = mass / charge + PROTON
    displayed = row["peptidoform"]
    if displayed != text and displayed != form.render("apb2"):
        raise ValueError("inconsistent canonical and displayed peptidoform")
    if (
        row.get("peptidoform_ion", f"{displayed}/{charge}") != f"{displayed}/{charge}"
        or row.get("proforma_ion", ion) != ion
        or row.get("sequence", form.sequence) != form.sequence
    ):
        raise ValueError("inconsistent sequence, peptidoform_ion or charge")
    _check_number(row, "neutral_mass_da", mass)
    _check_number(row, "precursor_mz", mz)
    return {
        **row,
        "sequence": form.sequence,
        "peptidoform": text,
        "peptidoform_ion": ion,
        "proforma": text,
        "proforma_ion": ion,
        "neutral_mass_da": mass,
        "precursor_mz": mz,
        **_fields(form, charge, mz, dialect),
    }


def _convert_batch(batch: pl.DataFrame, dialect: Dialect, schema: pl.Schema) -> pl.DataFrame:
    rows: list[Fields] = []
    for row in batch.iter_rows(named=True):
        try:
            rows.append(_project(row, dialect))
        except ValueError as exc:
            raise ValueError(f"precursor {row['id']}: {exc}") from exc
    return pl.DataFrame(rows, schema=schema)


def _input(source: Path) -> pl.LazyFrame:
    if source.is_dir() and (source / "manifest.json").exists():
        source = (
            source / "precursors.parquet"
            if (source / "precursors.parquet").is_file()
            else source / "precursors"
        )
    frame = pl.scan_parquet(source / "part-*.parquet" if source.is_dir() else source)
    names = frame.collect_schema().names()
    if not {"id", "peptidoform", "charge"} <= set(names):
        raise ValueError("required columns are id, peptidoform and charge")
    return frame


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
    frame = _input(source)
    schema = pl.Schema(
        {
            **frame.collect_schema(),
            "sequence": pl.String,
            "peptidoform_ion": pl.String,
            "proforma": pl.String,
            "proforma_ion": pl.String,
            "neutral_mass_da": pl.Float64,
            "precursor_mz": pl.Float64,
            **_EXTRA[dialect],
        }
    )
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
                _convert_batch(batch, dialect, schema).write_parquet(path)
                parts.append(path)
        if parts:
            pl.scan_parquet(parts).sink_parquet(pending, maintain_order=True)
        else:
            pl.DataFrame(schema=schema).write_parquet(pending)
        pending.rename(out)
