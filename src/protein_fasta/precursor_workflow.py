"""Stream FASTA occurrences into a disk-backed index and export precursor inventories."""

from __future__ import annotations

import sqlite3
from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from contextlib import closing
from itertools import groupby
from operator import itemgetter
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import NamedTuple

import polars as pl

from protein_fasta.analytics.digestion import AMINO_ACIDS
from protein_fasta.analytics.model_chemistry import check_chemistry, validate_models
from protein_fasta.analytics.peptidoforms import PROTON, Context, Expansion, Form
from protein_fasta.analytics.unimod import MASS_VERSION
from protein_fasta.artifact_io import sha256_file
from protein_fasta.compile import make_diagnostic_rules
from protein_fasta.documents import (
    load_builtin_diagnostic_document,
    load_builtin_entry_classifier_document,
)
from protein_fasta.precursor_compile import Digest, make_digest, make_expansion
from protein_fasta.record import ProteinDiagnostics, iter_protein_diagnostics
from protein_fasta.schema.precursor import FastaSettings, PrecursorManifest, PrecursorRequest

type Row = tuple[object, ...]
type Origins = dict[Context, list[int]]
_SCHEMAS = {
    "proteins": pl.Schema(
        {
            "protein_row": pl.Int64,
            "source": pl.String,
            "record": pl.Int64,
            "header": pl.String,
            "protein_id": pl.String,
            "kind": pl.String,
            "length": pl.Int64,
        }
    ),
    "occurrences": pl.Schema(
        {
            "occurrence_id": pl.Int64,
            "protein_row": pl.Int64,
            "sequence": pl.String,
            "start": pl.Int64,
            "end": pl.Int64,
            "missed_cleavages": pl.Int64,
            "left_flank": pl.String,
            "right_flank": pl.String,
            "protein_n_term": pl.Boolean,
            "protein_c_term": pl.Boolean,
            "met_removed": pl.Boolean,
            "enzymatic_end": pl.Boolean,
        }
    ),
    "peptidoforms": pl.Schema(
        {
            "form_id": pl.Int64,
            "sequence": pl.String,
            "peptidoform": pl.String,
            "neutral_mass_da": pl.Float64,
        }
    ),
    "origins": pl.Schema({"form_id": pl.Int64, "occurrence_id": pl.Int64}),
    "precursors": pl.Schema(
        {
            "id": pl.Int64,
            "form_id": pl.Int64,
            "sequence": pl.String,
            "peptidoform": pl.String,
            "charge": pl.Int64,
            "peptidoform_ion": pl.String,
            "neutral_mass_da": pl.Float64,
            "precursor_mz": pl.Float64,
        }
    ),
}


class _Table:
    """Flush bounded row batches and merge them by streaming when a single file is requested."""

    def __init__(self, folder: Path | None, name: str, part_size: int | None) -> None:
        self.folder = folder
        self.name = name
        self.limit = part_size or 32768
        self.partitioned = part_size is not None
        self.rows: list[Row] = []
        self.parts = 0
        self.count = 0

    def append(self, row: Row) -> None:
        self.count += 1
        if self.folder is not None:
            self.rows.append(row)
            if len(self.rows) >= self.limit:
                self._flush(self.folder)

    def _flush(self, folder: Path) -> None:
        directory = folder / self.name
        directory.mkdir(exist_ok=True)
        frame = pl.DataFrame(self.rows, schema=_SCHEMAS[self.name], orient="row")
        frame.write_parquet(directory / f"part-{self.parts:08d}.parquet")
        self.parts += 1
        self.rows.clear()

    def finish(self) -> None:
        if self.folder is None:
            return
        if self.rows or not self.parts:
            self._flush(self.folder)
        if self.partitioned:
            return
        parts = self.folder / self.name
        target = self.folder / f"{self.name}.parquet"
        if self.parts == 1:
            (parts / "part-00000000.parquet").rename(target)
        else:
            pl.scan_parquet(sorted(parts.glob("part-*.parquet")), glob=False).sink_parquet(
                target, maintain_order=True
            )
            for part in parts.glob("part-*.parquet"):
                part.unlink()
        parts.rmdir()


def _population(protein: ProteinDiagnostics, settings: FastaSettings) -> str | None:
    kind = next(
        (k for k in ("decoy", "entrapment", "contaminant") if k in protein.classifications),
        "target",
    )
    if kind not in settings.kinds or any(t in protein.raw_header for t in settings.exclude_header):
        return None
    if settings.taxa and protein.raw_header.split()[0].rsplit("_", 1)[-1] not in settings.taxa:
        return None
    return kind


class _Record(NamedTuple):
    protein_row: int
    sequence: str


def _records(settings: FastaSettings, table: _Table, counts: Counter[str]) -> Iterator[_Record]:
    rules = make_diagnostic_rules(
        load_builtin_diagnostic_document(), load_builtin_entry_classifier_document()
    )
    for path in sorted(settings.paths):
        before = counts["input_records"]
        for record, data in enumerate(iter_protein_diagnostics(Path(path), rules), 1):
            counts["input_records"] += 1
            kind = _population(data, settings)
            if kind is None:
                counts["excluded_records"] += 1
                continue
            protein = data.protein
            if not protein.id or not protein.sequence:
                raise ValueError(f"empty ID or sequence at {path} record {record}")
            key = table.count
            table.append(
                (key, path, record, data.raw_header, protein.id, kind, len(protein.sequence))
            )
            yield _Record(key, protein.sequence)
        if counts["input_records"] == before:
            raise ValueError(f"no proteins in FASTA input {path}")


def _occurrences(
    record: _Record,
    digest: Digest,
    table: _Table,
    counts: Counter[str],
) -> Iterator[Row]:
    seq = record.sequence
    for hit in digest(seq):
        start, end = hit.start, hit.end
        peptide = seq[start:end]
        if not set(peptide) <= set(AMINO_ACIDS):
            counts["noncanonical_spans"] += 1
            continue
        nterm = start == 0 or hit.met_removed
        cterm = end == len(seq)
        key = table.count
        table.append(
            (
                key,
                record.protein_row,
                peptide,
                start,
                end,
                hit.missed,
                seq[start - 1] if start else None,
                seq[end] if not cterm else None,
                nterm,
                cterm,
                hit.met_removed,
                hit.enzymatic_end,
            )
        )
        yield peptide, key, nterm, cterm, hit.enzymatic_end


def _groups(db: sqlite3.Connection) -> Iterator[tuple[str, Origins]]:
    db.execute("CREATE INDEX ordered_sites ON sites(peptide,occurrence)")
    rows = db.execute(
        "SELECT peptide,occurrence,nterm,cterm,cut FROM sites ORDER BY peptide,occurrence"
    )
    for seq, group in groupby(rows, itemgetter(0)):
        contexts: Origins = defaultdict(list)
        for _, key, nterm, cterm, cut in group:
            contexts[Context(bool(nterm), bool(cterm), bool(cut))].append(key)
        yield seq, contexts


def _forms(
    sequence: str, contexts: Origins, expansion: Expansion
) -> Iterator[tuple[Form, list[Context]]]:
    grouped: dict[Form, list[Context]] = defaultdict(list)
    for context in contexts:
        for form in expansion.forms(sequence, context):
            grouped[form].append(context)
            if len(grouped) > expansion.max_forms:
                raise ValueError(f"max_forms exceeded for {sequence}")
    for form in sorted(grouped, key=lambda f: f.sites):
        yield form, grouped[form]


def _in_range(value: float, low: float | None, high: float | None) -> bool:
    return (low is None or low <= value) and (high is None or value <= high)


def _emit_ions(
    form: Form, form_id: int, request: PrecursorRequest, table: _Table, counts: Counter[str]
) -> tuple[str, float] | None:
    c, p = request.precursors, request.peptides
    mass = form.mass
    counts["candidate_ions"] += len(c.charges)
    if c.max_precursors is not None and counts["candidate_ions"] > c.max_precursors:
        raise ValueError(f"max_precursors exceeded at {form.sequence}")
    if not _in_range(mass, p.min_mass_da, p.max_mass_da):
        counts["mass_exclusions"] += len(c.charges)
        return None
    text = form.render()
    before = table.count
    for ordinal, charge in enumerate(sorted(c.charges)):
        mz = mass / charge + PROTON
        if not _in_range(mz, c.min_mz, c.max_mz):
            counts["mz_exclusions"] += 1
            continue
        if table.count == before and request.check_models:
            check_chemistry(form, request.check_models)
        key = form_id * len(c.charges) + ordinal
        table.append((key, form_id, form.sequence, text, charge, f"{text}/{charge}", mass, mz))
    return (text, mass) if table.count > before else None


def _expand(
    groups: Iterable[tuple[str, Origins]],
    request: PrecursorRequest,
    expansion: Expansion,
    tables: dict[str, _Table],
    counts: Counter[str],
) -> None:
    for seq, contexts in groups:
        counts["unique_peptides"] += 1
        for form, origins in _forms(seq, contexts, expansion):
            key = counts["candidate_forms"]
            counts["candidate_forms"] += 1
            retained = _emit_ions(form, key, request, tables["precursors"], counts)
            if retained is None:
                continue
            tables["peptidoforms"].append((key, seq, *retained))
            for context in origins:
                for occurrence in contexts[context]:
                    tables["origins"].append((key, occurrence))


def _build(request: PrecursorRequest, workspace: Path, destination: Path | None) -> Counter[str]:
    validate_models(request.check_models)
    digest = make_digest(request)
    expansion = make_expansion(request)
    counts: Counter[str] = Counter()
    tables = {name: _Table(destination, name, request.part_size) for name in _SCHEMAS}
    with closing(sqlite3.connect(workspace / "digest.sqlite")) as db:
        db.execute(
            "CREATE TABLE sites(peptide TEXT, occurrence INTEGER, nterm INTEGER, cterm INTEGER, cut INTEGER)"
        )
        for record in _records(request.fasta, tables["proteins"], counts):
            sites = _occurrences(record, digest, tables["occurrences"], counts)
            db.executemany("INSERT INTO sites VALUES (?,?,?,?,?)", sites)
        _expand(_groups(db), request, expansion, tables, counts)
    for name, table in tables.items():
        table.finish()
        counts[name] = table.count
    return counts


def run_precursors(request: PrecursorRequest, out: Path | None) -> dict[str, object]:
    """Write a new dataset atomically, or return counts only if no destination is supplied."""
    if out is not None:
        if out.exists():
            raise FileExistsError(out)
        out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent if out is not None else None) as temporary:
        workspace = Path(temporary)
        dest = workspace / "dataset" if out is not None else None
        if dest is not None:
            dest.mkdir()
            (dest / "precursors.request.json").write_text(
                request.model_dump_json(indent=2) + "\n", encoding="utf-8"
            )
        sources = {path: sha256_file(Path(path)) for path in request.fasta.paths}
        counts = _build(request, workspace, dest)
        files = (
            {}
            if dest is None
            else {
                path.relative_to(dest).as_posix(): sha256_file(path)
                for path in sorted(dest.rglob("*"))
                if path.is_file()
            }
        )
        report = PrecursorManifest(
            schema_version=request.schema_version,
            mass_table=MASS_VERSION,
            request=request,
            sources_sha256=sources,
            counts=dict(counts),
            files_sha256=files,
        )
        if dest is None or out is None:
            return report.model_dump(exclude={"files_sha256"})
        (dest / "manifest.json").write_text(
            report.model_dump_json(indent=2) + "\n", encoding="utf-8"
        )
        dest.rename(out)
        return report.model_dump()
