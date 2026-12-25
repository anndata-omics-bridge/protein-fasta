"""Reproduce the upstream Rust span comparison with git objects and rustc offline."""

from __future__ import annotations

import hashlib
import itertools
import json
import subprocess
import sys
import tempfile
from collections.abc import Iterator
from pathlib import Path

from protein_fasta.precursor_compile import make_digest
from protein_fasta.schema.precursor import PrecursorRequest

REVISION = "17143ee2dee9ebdd61f4a7fd86a559dab7066bf7"
CORE = "rust/mumdia/crates/mumdia-core/src/"
STAGES = "rust/mumdia/crates/mumdia/src/stages/"
SEQUENCES = (
    "MKRPADEK",
    "AKPRKAR",
    "MAAKAAKK",
    "DAADA",
    "AEEA",
    "AFPAYAWA",
    "RPRAR",
    "MADKPRA",
    "MPEPTIDEK",
    "MCEPYWHNQTRGFK",
    "MKDPRRKPAAK",
    "AKQ",
)
type Case = tuple[str, str, str, int, bool, int, int]

# Only I/O and the five configuration fields used by the original functions.
_DRIVER = """
struct DigestConfig{ semi_specific:bool,missed_cleavages:u32,n_term_met_excision:bool,min_len:usize,max_len:usize }
fn main(){
    for row in std::io::stdin().lines() {
        let line=row.unwrap();
        let a:Vec<_>=line.split_whitespace().collect();
        let cfg=DigestConfig{
            semi_specific:a[2]=="semi",missed_cleavages:a[3].parse().unwrap(),
            n_term_met_excision:a[4]=="True",min_len:a[5].parse().unwrap(),
            max_len:a[6].parse().unwrap()
        };
        let rule=CleavageRule::parse(a[1]).unwrap();
        let mut spans=digest_spans(a[0].as_bytes(),&cfg,&rule);
        spans.sort_unstable();
        spans.dedup();
        for (start,end) in spans { print!("{}-{} ",start,end); }
        println!();
    }
}
"""


def cases(rules: list[str]) -> Iterator[Case]:
    """Produce the same ordered grid for the two implementations."""
    for seq, rule, mode, missed, met, (low, high) in itertools.product(
        SEQUENCES,
        [*rules, "K*,R*,D*,!*P", "!K*,**", "**"],
        ("full", "semi"),
        range(3),
        (True, False),
        ((1, 100), (2, 5), (5, 8)),
    ):
        if rule == "**" and mode == "semi":
            continue
        yield seq, rule, "non-specific" if rule == "**" else mode, missed, met, low, high


def protein_rows(rules: list[str]) -> Iterator[str]:
    """Report distinct intervals with a stable ordering per case."""
    for seq, rule, mode, missed, met, low, high in cases(rules):
        request = PrecursorRequest.model_validate(
            {
                "fasta": {"paths": ["unused.fa"]},
                "digestion": {
                    "cut": rule,
                    "specificity": mode,
                    "missed_cleavages": missed,
                    "met_excision": met,
                },
                "peptides": {"min_length": low, "max_length": high},
            }
        )
        spans = sorted((s.start, s.end) for s in make_digest(request)(seq))
        yield "".join(f"{i}-{j} " for i, j in spans)


def source(repo: Path, file: str) -> str:
    """Read the exact verified object, ignoring working tree changes."""
    return subprocess.check_output(
        ["git", "-C", str(repo), "show", f"{REVISION}:{file}"], text=True
    )


def rust_rows(repo: Path, rules: list[str]) -> list[str]:
    """Build just the unmodified upstream digest functions, without model dependencies."""
    cleavage = source(repo, CORE + "cleavage.rs")
    const = source(repo, CORE + "constants.rs")
    digest = source(repo, STAGES + "digest.rs")
    program = (
        cleavage[cleavage.index("type Side") : cleavage.index("/// The rule text")]
        + const[
            const.index("pub fn residue_mass") : const.index(
                "/// Convert a neutral monoisotopic mass"
            )
        ]
        + digest[digest.index("fn digest_spans(") : digest.index("/// Peptides (with repeats)")]
        + _DRIVER
    )
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "spans"
        subprocess.run(
            ["rustc", "--edition=2021", "-", "-o", str(exe)], input=program, check=True, text=True
        )
        data = "\n".join(" ".join(map(str, row)) for row in cases(rules)) + "\n"
        return subprocess.check_output([str(exe)], input=data, text=True).splitlines()


def digest_rows(rows: list[str]) -> str:
    """Hash the per-case sorted intervals including each empty result."""
    return hashlib.sha256(("\n".join(rows) + "\n").encode()).hexdigest()


def verify(repo: Path) -> None:
    """Fail on any changed case or catalogue mapping."""
    presets = json.loads(source(repo, CORE + "enzymes.json"))["presets"]
    rules: list[str] = [p["rule"] for p in presets.values() if p["rule"] not in (None, "**")]
    rows = rust_rows(repo, rules)
    for case, expected, actual in zip(cases(rules), rows, protein_rows(rules), strict=True):
        if expected != actual:
            raise ValueError((case, expected, actual))
    print(
        json.dumps(
            {"revision": REVISION, "rules": rules, "cases": len(rows), "sha256": digest_rows(rows)},
            indent=2,
        )
    )


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
