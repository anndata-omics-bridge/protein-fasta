"""Contracts for cleavage, position-aware expansion and library precursor fields."""

import bz2
import gzip
import hashlib
import json
import re
from pathlib import Path

import polars as pl
import pytest
from pydantic import ValidationError

from protein_fasta.analytics.digestion import Digestion, compile_cut, digest_sequence
from protein_fasta.analytics.peptidoforms import parse_form
from protein_fasta.cli import app, precursors
from protein_fasta.precursor_compile import make_digest
from protein_fasta.precursor_conversion import Dialect, convert_precursors
from protein_fasta.schema.precursor import PrecursorRequest, Specificity

CAM = "UniMod:4,57.021464,C"
OX = "UniMod:35,15.994915,M"
ACETYL = "UniMod:1,42.010565,*n"


def _run(args: list[str]) -> None:
    app(args, result_action="return_value")


def _fasta(folder: Path, text: str) -> Path:
    path = folder / "proteins.fa"
    path.write_text(text, encoding="utf-8")
    return path


def _peptides(text: str, rule: str, missed: int = 0, mode: Specificity = "full") -> list[str]:
    request = PrecursorRequest.model_validate(
        {
            "fasta": {"paths": ["input.fa"]},
            "digestion": {"cut": rule, "missed_cleavages": missed, "specificity": mode},
            "peptides": {"min_length": 1},
        }
    )
    return [text[m.start : m.end] for m in make_digest(request)(text)]


def test_zero_width_initial_cut_is_not_a_missed_site() -> None:
    digest = Digestion("custom", re.compile("(?=K)"), 1, 50, 1)
    assert [(p.sequence, p.missed_cleavages) for p in digest_sequence("KAAK", digest)] == [
        ("KAA", 0),
        ("KAAK", 1),
        ("K", 0),
    ]


def test_non_specific_windows_do_not_scan_for_cuts(monkeypatch: pytest.MonkeyPatch) -> None:
    def unexpected(*args: object) -> None:
        pytest.fail(f"unexpected cleavage scan {args}")

    monkeypatch.setattr("protein_fasta.analytics.digestion._boundaries", unexpected)
    assert _peptides("AKQ", "K*", mode="non-specific") == ["A", "AK", "AKQ", "K", "KQ", "Q"]
    with pytest.raises(ValueError, match="invalid cleavage pair"):
        _peptides("AKQ", "INVALID", mode="non-specific")


@pytest.mark.parametrize(
    ("text", "cut", "expected"),
    [
        ("AKPQRMMKTT", "K*,R*,!*P", ["AKPQR", "MMK", "TT"]),
        ("AKPQRMMKTT", "K*,R*", ["AK", "PQR", "MMK", "TT"]),
        ("AAKAAKK", "*K", ["AA", "KAA", "K", "K"]),
        ("DAADA", "*D", ["DAA", "DA"]),
        ("AEEA", "E*", ["AE", "E", "A"]),
        ("AFPAYAWA", "F*,Y*,W*,!*P", ["AFPAY", "AW", "A"]),
        ("RPRAR", "R*,!*P", ["RPR", "AR"]),
        ("ADKPRA", "K*,R*,D*,!*P", ["AD", "KPR", "A"]),
        ("AKA", "!K*,**", ["A", "KA"]),
        ("AKA", "", ["AKA"]),
    ],
)
def test_bond_rules(text: str, cut: str, expected: list[str]) -> None:
    assert _peptides(text, cut) == expected


def test_specificity_and_missed_sites() -> None:
    assert _peptides("AKPQRMMKTT", "K*,R*,!*P", 1) == ["AKPQR", "AKPQRMMK", "MMK", "MMKTT", "TT"]
    assert "AKRKTT" in _peptides("AKRKTT", "K*,R*", 3)
    assert set(_peptides("AKQ", "K*", mode="semi")) == {"A", "AK", "K", "Q"}
    assert len(_peptides("AKQ", "K*", mode="non-specific")) == 6
    assert len(_peptides("AKQ", "**", 1)) == 5
    for bad in ("*", "!K*", "K**", "K*,", "x*"):
        with pytest.raises(ValueError):
            compile_cut(bad)


def test_cli_protein_terminal_provenance_and_replay(tmp_path: Path) -> None:
    path = _fasta(tmp_path, ">a original\nmPEPTIDEK*\n>b\nAKPEPTIDEK\n>DECOY_fake\nPEPTIDEK\n")
    out = tmp_path / "data"
    _run(
        [
            "precursors",
            "--fasta",
            str(path),
            "--cut",
            "K*,R*",
            "--min-pep-len",
            "8",
            "--max-pep-len",
            "8",
            "--met-excision",
            "--var-mod",
            ACETYL,
            "--out",
            str(out),
        ]
    )
    ions = pl.read_parquet(out / "precursors.parquet")
    assert ions["peptidoform_ion"].to_list() == [
        "PEPTIDEK/2",
        "PEPTIDEK/3",
        "[UNIMOD:1]-PEPTIDEK/2",
        "[UNIMOD:1]-PEPTIDEK/3",
    ]
    assert pl.read_parquet(out / "origins.parquet").rows() == [(0, 0), (0, 1), (1, 0)]
    occ = pl.read_parquet(out / "occurrences.parquet")
    assert occ["start"].to_list() == [1, 2]
    assert occ["met_removed"].to_list() == [True, False]
    assert occ["protein_n_term"].to_list() == [True, False]
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["counts"]["excluded_records"] == 1
    for name, digest in manifest["files_sha256"].items():
        assert hashlib.sha256((out / name).read_bytes()).hexdigest() == digest
    replay = tmp_path / "replay"
    precursors(request=out / "precursors.request.json", out=replay, part_size=1)
    convert_precursors(replay, tmp_path / "again.parquet", "proforma")
    assert pl.read_parquet(tmp_path / "again.parquet")[ions.columns].equals(ions)
    with pytest.raises(FileExistsError):
        precursors(fasta=[path], out=out)


def test_fixed_variable_limits_and_dry_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    path = _fasta(tmp_path, ">p\nCMMPEPTK\n")
    out = tmp_path / "results"
    precursors(fasta=[path], fixed_mod=[CAM], var_mod=[OX], var_mods=2, out=out, dry_run=True)
    assert json.loads(capsys.readouterr().out)["counts"]["precursors"] == 8
    assert not out.exists()
    precursors(fasta=[path], fixed_mod=[CAM], var_mod=[OX], var_mods=2, var_combinations=2, out=out)
    forms = pl.read_parquet(out / "peptidoforms.parquet")
    assert set(forms["peptidoform"]) == {
        "C[UNIMOD:4]MMPEPTK",
        "C[UNIMOD:4]M[UNIMOD:35]MPEPTK",
        "C[UNIMOD:4]MM[UNIMOD:35]PEPTK",
    }
    assert len(set(forms["neutral_mass_da"])) == 2


def test_cli_multiple_inputs_and_modifications(tmp_path: Path) -> None:
    a = tmp_path / "a.fa.gz"
    b = tmp_path / "b.fa.bz2"
    a.write_bytes(gzip.compress(b">a\nMPEPTIDEK\n"))
    b.write_bytes(bz2.compress(b">b\nMPEPTIDEK\n"))
    out = tmp_path / "data"
    _run(
        [
            "precursors",
            "--fasta",
            str(b),
            "--fasta",
            str(a),
            "--var-mod",
            OX,
            "--var-mod",
            ACETYL,
            "--var-mods",
            "2",
            "--out",
            str(out),
        ]
    )
    assert pl.read_parquet(out / "origins.parquet").height == 8
    assert pl.read_parquet(out / "peptidoforms.parquet").height == 4
    assert pl.read_parquet(out / "precursors.parquet").height == 8


def test_hye_profile_uses_predictor_mass_and_preserves_ids(tmp_path: Path) -> None:
    source = _fasta(
        tmp_path, ">sp|1|A_HUMAN\nAAAACLDK\n>sp|2|B_FROG\nPPPPPPPPK\n>Cont_c_YEAST\nKPPPPPPPP\n"
    )
    out = tmp_path / "hye"
    precursors(profile="hye", fasta=[source], out=out)
    frame = pl.read_parquet(out / "precursors.parquet")
    assert frame["id"].to_list() == [0]
    assert frame["peptidoform_ion"].to_list() == ["AAAAC[UNIMOD:4]LDK/2"]
    assert frame["precursor_mz"][0] == pytest.approx(410.205095777875, abs=1e-10)
    mass = float(frame["neutral_mass_da"][0])
    mz = float(frame["precursor_mz"][0])
    replay = tmp_path / "inclusive"
    precursors(
        fasta=[source],
        profile="hye",
        min_pr_mz=mz,
        max_pr_mz=mz,
        min_mass_da=mass,
        max_mass_da=mass,
        out=replay,
    )
    assert pl.read_parquet(replay / "precursors.parquet").equals(frame)


def test_json_overrides_and_exclusions(tmp_path: Path) -> None:
    source = _fasta(tmp_path, ">p\nAKPQRMMKTT\n>x\nPAXXPTK\n")
    request = tmp_path / "input.json"
    request.write_text(
        json.dumps(
            {
                "fasta": {"paths": [source.name]},
                "profile": "mumdia",
                "peptides": {"min_length": 1},
                "digestion": {"missed_cleavages": 0},
            }
        )
    )
    out = tmp_path / "out"
    _run(
        [
            "precursors",
            "--config",
            str(request),
            "--cut",
            "K*,R*,!*P",
            "--max-mass-da",
            "1",
            "--out",
            str(out),
        ]
    )
    counts = json.loads((out / "manifest.json").read_text())["counts"]
    assert counts["noncanonical_spans"] == 1 and counts["unique_peptides"] == 3
    assert counts["mass_exclusions"] == 10 and counts["precursors"] == 0
    convert_precursors(out, tmp_path / "empty.parquet", "diann")
    assert pl.read_parquet(tmp_path / "empty.parquet").height == 0
    request.write_text('{"fasta":{"paths":["a.fa"]},"peptides":{"min_length":"2"}}')
    with pytest.raises(ValidationError):
        precursors(request=request, dry_run=True)


def test_failure_never_publishes_partial_files(tmp_path: Path) -> None:
    source = _fasta(tmp_path, ">a\nMMPEPTIDEK\n")
    out = tmp_path / "out"
    with pytest.raises(ValueError, match="max_forms"):
        precursors(fasta=[source], out=out, max_forms=2, var_mod=[OX])
    with pytest.raises(ValueError, match="max_precursors"):
        precursors(fasta=[source], out=out, max_precursors=1)
    with pytest.raises(ValueError, match="wrong mass"):
        precursors(fasta=[source], out=out, fixed_mod=["UniMod:4,56,C"])
    with pytest.raises(ValueError, match="conflicting"):
        precursors(fasta=[source], out=out, fixed_mod=[OX], var_mod=[OX])
    with pytest.raises(ValueError, match="charge"):
        precursors(fasta=[source], out=out, min_pr_charge=4, max_pr_charge=2)
    with pytest.raises(ValueError, match="unknown enzyme"):
        precursors(fasta=[source], out=out, enzyme="bogus")
    with pytest.raises(ValueError, match="cut or enzyme"):
        precursors(fasta=[source], out=out, enzyme="lys_c", cut="K*")
    assert not out.exists()


def test_no_cut_after_variable_modification(tmp_path: Path) -> None:
    source = _fasta(tmp_path, ">a\nPEPTIDEKPEPTIDEK\n")
    out = tmp_path / "out"
    precursors(
        fasta=[source],
        out=out,
        enzyme="lys_c",
        var_mod=["UniMod:1,42.010565,K"],
        no_cut_after_mod=["UniMod:1"],
    )
    assert pl.read_parquet(out / "origins.parquet").rows() == [(0, 0), (0, 1), (1, 1)]


@pytest.mark.parametrize(
    ("dialect", "column", "value"),
    [
        ("apb2", "peptidoform_ion", "[Acetyl]-PEPC[Carbamidomethyl]M[Oxidation]K/2"),
        ("mumdia", "peptidoform", "[Acetyl]-PEPC[Carbamidomethyl]M[Oxidation]K"),
        ("pioneer", "structural_mods", "(1,n,Unimod:1)(4,C,Unimod:4)(5,M,Unimod:35)"),
        ("diann", "Modified.Sequence", "(UniMod:1)PEPC(UniMod:4)M(UniMod:35)K"),
    ],
)
def test_library_fields(tmp_path: Path, dialect: Dialect, column: str, value: str) -> None:
    form = "[UNIMOD:1]-PEPC[UNIMOD:4]M[UNIMOD:35]K"
    source = tmp_path / "canonical.parquet"
    pl.DataFrame({"id": [54], "peptidoform": [form], "charge": [2]}).write_parquet(source)
    out = tmp_path / "destination.parquet"
    _run(["convert-precursors", str(source), "--format", dialect, "--out", str(out)])
    frame = pl.read_parquet(out)
    assert frame[column][0] == value
    assert frame["proforma_ion"][0] == form + "/2"
    assert frame["id"][0] == 54 and frame["charge"][0] == 2
    restored = tmp_path / "restored.parquet"
    convert_precursors(out, restored, "proforma")
    assert pl.read_parquet(restored)["peptidoform_ion"].to_list() == [form + "/2"]
    with pytest.raises(FileExistsError):
        convert_precursors(source, out, dialect)


def test_spectronaut_example_and_invalid_inputs(tmp_path: Path) -> None:
    source = tmp_path / "inventory.parquet"
    out = tmp_path / "sn.parquet"
    form = "C[UNIMOD:4]EEDEEFTC[UNIMOD:4]R"
    pl.DataFrame({"id": ["ref"], "peptidoform": [form], "charge": [2]}).write_parquet(source)
    convert_precursors(source, out, "spectronaut")
    frame = pl.read_parquet(out)
    assert frame["ModifiedPeptide"][0] == "_C[Carbamidomethyl (C)]EEDEEFTC[Carbamidomethyl (C)]R_"
    assert frame["PrecursorCharge"][0] == 2
    bad = tmp_path / "bad.parquet"
    pl.DataFrame({"id": [1, 1], "peptidoform": ["K", "M"], "charge": [1, 2]}).write_parquet(bad)
    with pytest.raises(ValueError, match="unique"):
        convert_precursors(bad, tmp_path / "invalid.parquet", "diann")
    pl.DataFrame(
        {"id": [1], "peptidoform": ["K"], "charge": [1], "peptidoform_ion": ["K/2"]}
    ).write_parquet(bad)
    with pytest.raises(ValueError, match="precursor 1"):
        convert_precursors(bad, tmp_path / "invalid.parquet", "diann")
    assert not (tmp_path / "invalid.parquet").exists()
    for code in ("M[Oxidation]", "M[UNIMOD:4]", "K[UNIMOD:9999999]", "PEP/2"):
        with pytest.raises(ValueError):
            parse_form(code)
    assert parse_form("K-[UNIMOD:2]").render() == "K-[UNIMOD:2]"
    pl.DataFrame({"id": [7], "peptidoform": ["K-[UNIMOD:2]"], "charge": [2]}).write_parquet(bad)
    with pytest.raises(ValueError, match="precursor 7: diann"):
        convert_precursors(bad, tmp_path / "invalid.parquet", "diann")


def test_mass_matches_frozen_python311_summation() -> None:
    # This peptide differs by one ULP with the newer compensated float sum.
    assert parse_form("AAAAAAK").mass == 572.32821040596


def test_protein_c_terminal_mapping_and_unknown_spans(tmp_path: Path) -> None:
    source = _fasta(tmp_path, ">terminal\nPEPTIDEK\n>internal\nPEPTIDEKAA\n>stop\nPEP*TIDEK\n")
    out = tmp_path / "terminal"
    precursors(fasta=[source], out=out, var_mod=["UniMod:2,-0.984016,*c"])
    forms = pl.read_parquet(out / "peptidoforms.parquet")
    assert forms["peptidoform"].to_list() == ["PEPTIDEK", "PEPTIDEK-[UNIMOD:2]"]
    assert pl.read_parquet(out / "origins.parquet").rows() == [(0, 0), (0, 1), (1, 0)]
    assert json.loads((out / "manifest.json").read_text())["counts"]["noncanonical_spans"] == 1


@pytest.mark.parametrize(
    "invalid",
    [
        {"precursors": {"charges": [2, 2]}},
        {"precursors": {"min_mz": 700, "max_mz": 300}},
        {"peptides": {"min_length": 21, "max_length": 20}},
        {"digestion": {"cut": "", "specificity": "semi"}},
        {"digestion": {"missed_cleavages": -1}},
        {"unknown": True},
    ],
)
def test_invalid_requests_fail_before_reading_input(
    tmp_path: Path, invalid: dict[str, object]
) -> None:
    request = tmp_path / "invalid.json"
    request.write_text(json.dumps({"fasta": {"paths": ["missing.fa"]}, **invalid}))
    with pytest.raises(ValidationError):
        precursors(request=request, dry_run=True)
