"""Generate fixture rows with the real MuMDIA importer and verify them in Julia."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path

from protein_fasta.analytics.ion_formats import read_pioneer

PIONEER = "cd89324bd14d385fbc7279dab8d732f6ade8c8a8"
MUMDIA = "17143ee2dee9ebdd61f4a7fd86a559dab7066bf7"
PARSER = "src/Routines/BuildSpecLib/chronologer/pair_decoys.jl"
CATALOGUE = "rust/mumdia/crates/mumdia-core/src/modifications.json"


def git(repo: Path, revision: str, path: str) -> str:
    """Read pinned source, independent of local modifications."""
    return subprocess.check_output(
        ["git", "-C", str(repo), "show", f"{revision}:{path}"], text=True
    )


def fixtures(mu: Path) -> list[tuple[str, str, str, str]]:
    """One independent DIA-NN and Pioneer field pair for each advertised placement."""
    cases = [
        ("PEPTIDEK", "PEPTIDEK", "PEPTIDEK", ""),
        (
            "[UNIMOD:1]-M[UNIMOD:35]C[UNIMOD:4]K",
            "(UniMod:1)M(UniMod:35)C(UniMod:4)K",
            "MCK",
            "(1,n,Unimod:1)(1,M,Unimod:35)(2,C,Unimod:4)",
        ),
    ]
    for item in json.loads(git(mu, MUMDIA, CATALOGUE))["modifications"]:
        uid = item["unimod"]
        for aa in item["residues"]:
            cases.append(
                (
                    f"PEP{aa}[UNIMOD:{uid}]TIDEK",
                    f"PEP{aa}(UniMod:{uid})TIDEK",
                    f"PEP{aa}TIDEK",
                    f"(4,{aa},Unimod:{uid})",
                )
            )
    return cases


def verify(mu: Path, pioneer: Path, python: str, julia: str) -> None:
    """Emit verified tab-separated examples for CI, without modifying installed engines."""
    rows = fixtures(mu)
    with tempfile.TemporaryDirectory() as tmp:
        for name in ("_lib_io", "_unimod", "import_diann_lib"):
            (Path(tmp) / f"{name}.py").write_text(git(mu, MUMDIA, f"scripts/{name}.py"))
        script = "from import_diann_lib import to_proforma;import sys;print('\\n'.join(to_proforma(t) for t in sys.stdin.read().splitlines()))"
        names = subprocess.check_output(
            [python, "-B", "-c", script], text=True, input="\n".join(r[1] for r in rows), cwd=tmp
        ).splitlines()
    source = git(pioneer, PIONEER, PARSER)
    code = source[
        source.index("function parse_mods_to_set(") : source.index(
            "function add_precursor_partner_columns!"
        )
    ]
    for expected, _, sequence, mods in rows:
        form = read_pioneer(sequence, mods)
        if form.render() != expected:
            raise ValueError(f"disagreement on {expected}")
        tuples = [
            f"""({max(pos, 1)},'{form.residue(pos)}',"Unimod:{uid}")""" for pos, uid in form.sites
        ]
        code += f"""@assert parse_mods_to_set("{mods}") == Set([{",".join(tuples)}])\n"""
    subprocess.run([julia, "--startup-file=no", "-e", code], check=True)
    for row, name in zip(rows, names, strict=True):
        print(*row, name, sep="\t")


if __name__ == "__main__":
    verify(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4])
