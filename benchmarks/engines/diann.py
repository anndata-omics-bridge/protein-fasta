"""Compare DIA-NN FASTA generation against protein-fasta without running any models."""

from __future__ import annotations

import hashlib
import json
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any, Protocol, cast

import polars as pl

from protein_fasta.analytics.digestion import AMINO_ACIDS
from protein_fasta.analytics.ion_formats import diann_label, read_diann
from protein_fasta.analytics.peptidoforms import PROTON, Context
from protein_fasta.precursor_compile import cli_mods, make_digest, make_expansion
from protein_fasta.record import iter_proteins
from protein_fasta.schema.precursor import PrecursorRequest

type Key = tuple[str, int]
type Result = dict[str, Any]


def settings(fasta: Path, args: Sequence[str]) -> PrecursorRequest:
    """Map the native panel's explicit settings and recorded 2.7 mass window."""

    def value(key: str) -> str:
        return args[args.index(key) + 1]

    variable = [args[i + 1] for i, key in enumerate(args) if key == "--var-mod"]
    return PrecursorRequest.model_validate(
        {
            "fasta": {"paths": [str(fasta)]},
            "digestion": {
                "cut": value("--cut"),
                "missed_cleavages": int(value("--missed-cleavages")),
                "met_excision": "--met-excision" in args,
                "specificity": "semi" if "--semi" in args else "full",
            },
            "peptides": {
                "min_length": int(value("--min-pep-len")),
                "max_length": int(value("--max-pep-len")),
            },
            "modifications": {
                "fixed": cli_mods(["UniMod:4,57.021464,C"]) if "--unimod4" in args else [],
                "variable": cli_mods(variable),
                "max_variable_mods": int(value("--var-mods")),
            },
            "precursors": {
                "charges": list(
                    range(int(value("--min-pr-charge")), int(value("--max-pr-charge")) + 1)
                ),
                "min_mz": float(value("--min-pr-mz")) if "--min-pr-mz" in args else 300.0,
                "max_mz": float(value("--max-pr-mz")) if "--max-pr-mz" in args else 1800.0,
            },
        }
    )


class _Scan(Protocol):
    def filter(self, expr: pl.Expr) -> _Scan: ...
    def select(self, *columns: str) -> pl.LazyFrame: ...


def reference(path: Path, report: Result) -> dict[Key, float]:
    """Check all native first-fragment records, separately counting U and X."""
    ref: dict[Key, float] = {}
    worst = 0.0
    unknown = selenium = 0
    table = (
        cast(_Scan, pl.scan_parquet(path, glob=False))
        .filter(pl.col("Flags") == 17)
        .select(
            "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge", "Precursor.Mz", "Decoy"
        )
    )
    for batch in table.collect_batches(chunk_size=65536):
        for modified, sequence, z, mz, decoy in batch.iter_rows():
            if decoy:
                raise ValueError("unexpected decoy")
            if "X" in sequence:
                unknown += 1
                continue
            form = read_diann(modified)
            if form.sequence != sequence or form.render(diann_label, n_separator="") != modified:
                raise ValueError(f"round-trip mismatch {modified}")
            worst = max(worst, abs(mz - form.mass / z - PROTON))
            if "U" in sequence:
                selenium += 1
                continue
            if (modified, z) in ref:
                raise ValueError(f"duplicate precursor {(modified, z)}")
            ref[modified, z] = mz
    report.update(
        standard_keys=len(ref), selenocysteine=selenium, ambiguous=unknown, max_reader_error=worst
    )
    return ref


def candidates(fasta: Path, req: PrecursorRequest) -> dict[str, set[Context]]:
    """Include all FASTA records, retaining occurrence-specific eligibility."""
    digest = make_digest(req)
    groups: dict[str, set[Context]] = {}
    contexts: dict[Context, Context] = {}
    for record in iter_proteins(fasta):
        for hit in digest(record.sequence):
            seq = record.sequence[hit.start : hit.end]
            if set(seq).difference(AMINO_ACIDS):
                continue
            context = Context(
                hit.start == 0 or hit.met_removed,
                hit.end == len(record.sequence),
                hit.enzymatic_end,
            )
            groups.setdefault(seq, set()).add(contexts.setdefault(context, context))
    return groups


def compare(fasta: Path, lib: Path, args: Sequence[str]) -> Result:
    """Compare identities in both directions and record independent m/z deviations."""
    req = settings(fasta, args)
    report: Result = {}
    ref = reference(lib, report)
    expansion = make_expansion(req)
    low, high = req.precursors.min_mz, req.precursors.max_mz
    assert low is not None and high is not None
    groups = candidates(fasta, req)
    report["peptides"] = len(groups)
    extra = matched = 0
    examples: list[Key] = []
    worst = 0.0
    while groups:
        seq, contexts = groups.popitem()
        forms = {f for c in contexts for f in expansion.forms(seq, c)}
        for form in forms:
            mass = form.mass
            modified = form.render(diann_label, n_separator="")
            for z in req.precursors.charges:
                mz = mass / z + PROTON
                if low <= mz <= high:
                    expected = ref.pop((modified, z), None)
                    if expected is None:
                        if extra < 5:
                            examples.append((modified, z))
                        extra += 1
                    else:
                        matched += 1
                        worst = max(worst, abs(expected - mz))
    report.update(
        matched=matched,
        producer_only=extra,
        engine_only=len(ref),
        max_mz_error=worst,
        producer_examples=examples,
        engine_examples=sorted(ref)[:5],
    )
    return report


def checked(file: Path, digest: str) -> Path:
    """Validate an input against its native checksum."""
    with file.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"checksum mismatch for {file}")
    return file


def verify(root: Path) -> None:
    """Accept an archived ProteoBench directory or a fresh native run on 38."""
    manifest = root / "libraries/diann/2.7.0/manifest.json"
    if manifest.exists():
        info = json.loads(manifest.read_text())
        result = compare(
            checked(root / "fasta" / info["source_fasta"], info["source_sha256"]),
            checked(manifest.parent / "lib.parquet", info["files"]["lib.parquet"]),
            info["command"].split(),
        )
        print(json.dumps(result, indent=2))
        if (
            result["matched"],
            result["engine_only"],
            result["producer_only"],
            result["selenocysteine"],
            result["ambiguous"],
        ) != (5906932, 3, 0, 256, 24) or max(
            result["max_mz_error"], result["max_reader_error"]
        ) > 1e-4:
            raise ValueError("archived 2.7 results changed")
        return
    results: dict[str, Result] = {}
    for path in sorted(root.glob("*/arguments.txt")):
        folder = path.parent
        digest = (folder / "library.sha256").read_text().split()[0]
        fasta_hash = (root / "input.sha256").read_text().split()[0]
        results[folder.name] = compare(
            checked(folder / "input.fasta", fasta_hash),
            checked(folder / "lib.parquet", digest),
            path.read_text().splitlines(),
        )
    print(json.dumps(results, indent=2))
    if len(results) != 8 or any(
        r["engine_only"]
        or r["producer_only"]
        or not r["matched"]
        or r["max_mz_error"] > 1e-4
        or r["ambiguous"]
        or r["selenocysteine"]
        for r in results.values()
    ):
        raise ValueError("native panel differs or is incomplete")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
