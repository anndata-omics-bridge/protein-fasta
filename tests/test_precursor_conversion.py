"""Regression tests for integrity and metadata at the Parquet conversion boundary."""

import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier

import polars as pl
import pytest

from protein_fasta.cli import precursors
from protein_fasta.precursor_conversion import Dialect, convert_precursors


def _frame(key: int) -> pl.DataFrame:
    return pl.DataFrame({"id": [key], "peptidoform": ["PEPTIDEK"], "charge": [2]})


def _inventory(folder: Path, part_size: int | None = 1) -> Path:
    fasta = folder / "one.fa"
    fasta.write_text(">A\nPEPTIDEK\n")
    root = folder / "inventory"
    precursors(fasta=[fasta], out=root, part_size=part_size)
    return root


def test_literal_parquet_names_and_part_directories(tmp_path: Path) -> None:
    for name, key in (("ions[1]", 10), ("ions1", 20)):
        folder = tmp_path / name
        folder.mkdir()
        _frame(key).write_parquet(folder / "part-00000000.parquet")
        _frame(key).write_parquet(tmp_path / f"{name}.parquet")
    for suffix in ("", ".parquet"):
        out = tmp_path / f"output{suffix}.parquet"
        convert_precursors(tmp_path / f"ions[1]{suffix}", out, "diann")
        assert pl.read_parquet(out)["id"].to_list() == [10]


@pytest.mark.parametrize(
    "damage", ["missing", "extra", "changed", "mixed", "count", "version", "mass", "missing_count"]
)
def test_damaged_inventory_refused(tmp_path: Path, damage: str) -> None:
    root = _inventory(tmp_path)
    part = root / "precursors" / "part-00000001.parquet"
    manifest = root / "manifest.json"
    if damage == "missing":
        part.unlink()
    elif damage == "extra":
        pl.read_parquet(part).replace_column(0, pl.Series("id", [5])).write_parquet(
            part.with_name("part-00000002.parquet")
        )
    elif damage == "changed":
        pl.read_parquet(part).replace_column(0, pl.Series("id", [31])).write_parquet(part)
    elif damage == "mixed":
        _frame(8).write_parquet(root / "precursors.parquet")
    else:
        data = json.loads(manifest.read_text())
        if damage == "count":
            data["counts"]["precursors"] = 1
        elif damage == "missing_count":
            del data["counts"]["precursors"]
        elif damage == "mass":
            data["mass_table"] = "unknown"
        else:
            data["schema_version"] = "99"
        manifest.write_text(json.dumps(data))
    out = tmp_path / "invalid.parquet"
    with pytest.raises(ValueError, match=r"manifest|schema_version|checksum"):
        convert_precursors(root, out, "proforma")
    assert not out.exists()


def test_even_single_file_inventory_checks_its_digest(tmp_path: Path) -> None:
    root = _inventory(tmp_path, None)
    _frame(22).write_parquet(root / "precursors.parquet")
    with pytest.raises(ValueError, match="checksum"):
        convert_precursors(root, tmp_path / "out.parquet", "diann")


def test_concurrent_publish_has_exactly_one_winner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sources = [tmp_path / f"{i}.parquet" for i in range(2)]
    for i, path in enumerate(sources):
        _frame(i).write_parquet(path)
    out = tmp_path / "shared.parquet"
    check = Path.exists
    both_ready = Barrier(2, timeout=10)

    def simultaneous_check(path: Path) -> bool:
        result = check(path)
        if path == out and not result:
            both_ready.wait()
        return result

    monkeypatch.setattr(Path, "exists", simultaneous_check)
    with ThreadPoolExecutor(2) as pool:
        jobs = [pool.submit(convert_precursors, path, out, "diann") for path in sources]
    errors = [job.exception() for job in jobs]
    assert errors.count(None) == 1
    assert sum(isinstance(e, FileExistsError) for e in errors) == 1
    assert pl.read_parquet(out)["id"].to_list() == [errors.index(None)]


@pytest.mark.parametrize(
    "dialect", ["apb2", "diann", "mumdia", "pioneer", "proforma", "spectronaut"]
)
def test_projection_preserves_unrelated_columns(tmp_path: Path, dialect: Dialect) -> None:
    source, out = tmp_path / "source.parquet", tmp_path / "out.parquet"
    times = [1712345678123456789, 1712345678123456001]
    frame = pl.concat([_frame(35), _frame(34)]).hstack(
        [
            pl.Series("scan_time", times, dtype=pl.Datetime("ns")),
            pl.Series("note", [None, "ok"]),
        ]
    )
    frame.write_parquet(source)
    convert_precursors(source, out, dialect)
    actual = pl.read_parquet(out)[frame.columns]
    assert actual.schema == frame.schema
    assert actual.equals(frame)


@pytest.mark.parametrize(
    "column,value",
    [
        ("Precursor.Charge", 3),
        ("prec_charge", 4),
        ("PrecursorMz", 123.0),
        ("Modified.Sequence", "WRONG"),
        ("structural_mods", "(1,M,Unimod:35)"),
    ],
)
def test_conflicting_projection_rejected(
    tmp_path: Path, column: str, value: int | float | str
) -> None:
    source, out = tmp_path / "source.parquet", tmp_path / "out.parquet"
    _frame(19).hstack([pl.Series(column, [value])]).write_parquet(source)
    with pytest.raises(ValueError, match="precursor 19: inconsistent"):
        convert_precursors(source, out, "pioneer")
    assert not out.exists()


def test_chaining_replaces_only_dialect_fields(tmp_path: Path) -> None:
    source = tmp_path / "source.parquet"
    _frame(1).hstack([pl.Series("note", ["keep"])]).write_parquet(source)
    diann = tmp_path / "diann.parquet"
    pioneer = tmp_path / "pioneer.parquet"
    convert_precursors(source, diann, "diann")
    convert_precursors(diann, pioneer, "pioneer")
    row = pl.read_parquet(pioneer).row(0, named=True)
    assert row["note"] == "keep" and row["prec_charge"] == 2
    assert "Precursor.Charge" not in row and "Modified.Sequence" not in row


def test_empty_fasta_identified_per_source(tmp_path: Path) -> None:
    source, empty, out = tmp_path / "valid.fa", tmp_path / "empty.fa", tmp_path / "out"
    source.write_text(">A\nPEPTIDEK\n")
    empty.touch()
    with pytest.raises(ValueError, match=r"empty\.fa"):
        precursors(fasta=[source, empty], out=out)
    assert not out.exists()


@pytest.mark.parametrize(
    ("dialect", "form"),
    [
        ("mumdia", "K[UNIMOD:2114]"),
        ("mumdia", "K-[UNIMOD:2]"),
        ("spectronaut", "[UNIMOD:1]-PEPTIDEK"),
    ],
)
def test_unsupported_features_keep_precursor_id(
    tmp_path: Path, dialect: Dialect, form: str
) -> None:
    source, out = tmp_path / "input.parquet", tmp_path / "out.parquet"
    pl.DataFrame({"id": ["row7"], "peptidoform": [form], "charge": [3]}).write_parquet(source)
    with pytest.raises(ValueError, match="precursor row7"):
        convert_precursors(source, out, dialect)
    assert not out.exists()


def test_cross_batch_metadata_and_duplicate_ids(tmp_path: Path) -> None:
    source, out = tmp_path / "source.parquet", tmp_path / "out.parquet"
    count = 32769
    frame = pl.DataFrame(
        {
            "id": range(count),
            "peptidoform": ["M[UNIMOD:35]PEPTIDEK"] * count,
            "charge": [2] * count,
            "time": pl.Series(range(count), dtype=pl.Datetime("ns")),
        }
    )
    frame.write_parquet(source)
    convert_precursors(source, out, "spectronaut")
    assert pl.read_parquet(out)[frame.columns].equals(frame)
    pl.concat([frame, frame.head(1)]).write_parquet(source)
    invalid = tmp_path / "invalid.parquet"
    with pytest.raises(ValueError, match="unique"):
        convert_precursors(source, invalid, "diann")
    assert not invalid.exists()
