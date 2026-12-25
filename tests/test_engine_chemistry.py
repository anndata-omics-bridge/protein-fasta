"""Cross-engine fixtures, independent native fields and the pinned offline catalogue."""

import json
from pathlib import Path

import polars as pl
import pytest
from benchmarks.engines.mumdia import REVISION, digest_rows, protein_rows

from protein_fasta.analytics.digestion import ENZYMES
from protein_fasta.analytics.ion_formats import MUMDIA_IDS, read_diann, read_pioneer
from protein_fasta.analytics.model_chemistry import MODELS, check_chemistry
from protein_fasta.analytics.peptidoforms import Context, Form, Rule, parse_form
from protein_fasta.analytics.unimod import MASS_VERSION, accession, modification, unimod_catalogue
from protein_fasta.cli import app, precursors
from protein_fasta.precursor_conversion import SourceFormat, convert_precursors

FIXTURES = Path(__file__).parent / "fixtures" / "engines"
DIALECTS: tuple[SourceFormat, ...] = ("diann", "mumdia", "pioneer", "proforma")


def test_rust_digest_grid() -> None:
    data = json.loads((FIXTURES / "spans.json").read_text())
    assert data["revision"] == REVISION
    assert set(ENZYMES.values()) == set(data["rules"])
    actual = list(protein_rows(data["rules"]))
    assert len(actual) == data["cases"] == 4536
    assert digest_rows(actual) == data["sha256"]


def _independent_rows() -> dict[SourceFormat, pl.DataFrame]:
    entries = [row.split("\t") for row in (FIXTURES / "readers.tsv").read_text().splitlines()]
    assert len(entries) == 74
    pf, dia, seq, pio, mu = zip(*entries, strict=True)
    assert {uid for f in pf for _, uid in parse_form(f).sites} == MUMDIA_IDS
    charges = [2 + i % 3 for i in range(len(entries))]
    return {
        "diann": pl.DataFrame(
            {"Modified.Sequence": dia, "Stripped.Sequence": seq, "Precursor.Charge": charges}
        ),
        "mumdia": pl.DataFrame({"peptidoform": mu, "peptide": seq, "charge": charges}),
        "pioneer": pl.DataFrame(
            {"structural_mods": [m or None for m in pio], "sequence": seq, "prec_charge": charges}
        ),
        "proforma": pl.DataFrame(
            {"proforma_ion": [f"{p}/{z}" for p, z in zip(pf, charges, strict=True)]}
        ),
    }


@pytest.mark.parametrize("source", DIALECTS)
@pytest.mark.parametrize("target", DIALECTS)
def test_independent_fields_not_retained_proforma(
    tmp_path: Path, source: SourceFormat, target: SourceFormat
) -> None:
    fields = _independent_rows()
    path = tmp_path / "source.parquet"
    fields[source].write_parquet(path)
    out = tmp_path / "out.parquet"
    app(
        [
            "convert-precursors",
            str(path),
            "--source-format",
            source,
            "--format",
            target,
            "--out",
            str(out),
        ],
        result_action="return_value",
    )
    result = pl.read_parquet(out)
    assert result["id"].to_list() == list(range(result.height))
    assert result["proforma_ion"].equals(fields["proforma"]["proforma_ion"])
    for col in fields[target].columns:
        if col != "peptide":
            assert result[col].equals(fields[target][col])
    for text, mass, charge, mz in result[
        ["proforma", "neutral_mass_da", "charge", "precursor_mz"]
    ].iter_rows():
        assert mass == parse_form(text).mass
        assert mz == pytest.approx(mass / charge + 1.00727646677, abs=1e-8)


def test_all_unimod_specificities_and_accessions() -> None:
    db = unimod_catalogue()
    assert len(db) == 1560
    assert sum(len(m.specificities) for m in db.values()) == 2826
    assert sum(s.hidden for m in db.values() for s in m.specificities) == 2747
    for uid, entry in db.items():
        assert accession(entry.name) == accession(f"UniMod:{uid}") == uid
        for s in entry.specificities:
            seq = "A" if s.site in "nc" else s.site
            pos = {"n": 0, "c": 2}.get(s.site, 1)
            form = Form(seq, ((pos, uid),))
            assert parse_form(form.render()) == form
            assert form.mass - Form(seq, ()).mass == pytest.approx(entry.delta, abs=1e-8)
            assert read_pioneer(seq, f"(1,{s.site},Unimod:{uid})") == form
            if s.site != "c":
                tag = f"(UniMod:{uid})"
                assert read_diann(tag + seq if pos == 0 else seq + tag) == form


def test_specificities_and_cli_lookup(capsys: pytest.CaptureFixture[str]) -> None:
    app(["unimod", "TMT6plex"], result_action="return_value")
    assert json.loads(capsys.readouterr().out)["uid"] == 737
    assert modification(259).delta == 8.014199
    assert parse_form("M[UNIMOD:4]").sites == ((1, 4),)  # Hidden specificity
    assert list(Rule(28, "Q").positions("QAQQ", Context(False, False, False))) == [1]
    assert list(Rule(7, "F").positions("FF", Context(False, False, False))) == []
    assert list(Rule(7, "F").positions("FF", Context(True, False, False))) == [1]
    assert list(Rule(1, "*n").positions("K", Context(False, True, False))) == []
    assert list(Rule(2, "*c").positions("K", Context(False, True, False))) == [2]
    with pytest.raises(ValueError, match="invalid site"):
        parse_form("AQ[UNIMOD:28]")
    with pytest.raises(ValueError, match="unknown UniMod"):
        accession("OxidationXYZ")


def test_precursor_rules_and_capabilities(tmp_path: Path) -> None:
    fasta = tmp_path / "test.fa"
    fasta.write_text(">P1\nMPEPCKAK\n")
    root = tmp_path / "dataset"
    precursors(
        fasta=[fasta],
        cut="",
        out=root,
        fixed_mod=["TMT6plex,229.162932,nK"],
        check_model=["chronologer"],
    )
    rows = pl.read_parquet(root / "precursors.parquet")
    assert rows["peptidoform"][0] == "[UNIMOD:737]-MPEPCK[UNIMOD:737]AK[UNIMOD:737]"
    manifest = json.loads((root / "manifest.json").read_text())
    assert manifest["mass_table"] == MASS_VERSION
    assert manifest["request"]["check_models"] == ["chronologer"]
    with pytest.raises(ValueError, match="altimeter requires"):
        precursors(fasta=[fasta], cut="", dry_run=True, check_model=["altimeter"])
    with pytest.raises(ValueError, match="precursor 0: ms2pip"):
        convert_precursors(
            root,
            tmp_path / "rejected.parquet",
            "pioneer",
            check_models=("chronologer", "ms2pip-hcd2021"),
        )
    with pytest.raises(ValueError, match="unknown predictor"):
        precursors(fasta=[fasta], dry_run=True, check_model=["unknown"])
    assert len(MODELS) == 22
    check_chemistry(parse_form("PEPC[UNIMOD:4]M[UNIMOD:35]K"), MODELS)
    for profile in MODELS.values():
        for marker, uid in profile.allowed:
            assert marker in modification(uid).sites
    with pytest.raises(ValueError, match="free N-terminal"):
        check_chemistry(parse_form("[UNIMOD:1]-Q[UNIMOD:28]PEPTK"), ["chronologer"])


@pytest.mark.parametrize(
    "mods",
    [
        "(0,n,Unimod:1)",
        "(2,n,Unimod:1)",
        "(1,K,Unimod:1)",
        "(3,M,Unimod:35)garbage",
        "(1,M,Unimod:35)(1,M,Unimod:4)",
        "(1,c,Unimod:2)",
    ],
)
def test_bad_pioneer_sites(mods: str) -> None:
    with pytest.raises(ValueError):
        read_pioneer("MKM", mods)


@pytest.mark.parametrize(
    "text",
    [
        "P(X)EPTK",
        "PEP(UniMod:999999)K",
        "(UniMod:1)-PEPK",
        "PEPK[UNIMOD:1]",
        "M(UniMod:35)(UniMod:4)K",
        "AXK",
    ],
)
def test_bad_diann_sites(text: str) -> None:
    with pytest.raises(ValueError):
        read_diann(text)


def test_real_diann_float_and_selenocysteine(tmp_path: Path) -> None:
    src, out = tmp_path / "raw.parquet", tmp_path / "result.parquet"
    pl.DataFrame(
        {
            "Modified.Sequence": ["AEENITESC(UniMod:4)QUR"],
            "Precursor.Charge": [2],
            "Precursor.Mz": [744.2703247070312],
        },
        schema_overrides={"Precursor.Mz": pl.Float32},
    ).write_parquet(src)
    convert_precursors(src, out, "proforma", source_format="diann")
    assert pl.read_parquet(out)["proforma_ion"][0] == "AEENITESC[UNIMOD:4]QUR/2"
    with pytest.raises(ValueError, match="standard amino acids"):
        convert_precursors(src, tmp_path / "failed.parquet", "mumdia", source_format="diann")


def test_no_silent_overwrite_of_canonical_chemistry(tmp_path: Path) -> None:
    raw = tmp_path / "bad.parquet"
    for extra in (
        {"charge": [3]},
        {"Stripped.Sequence": ["AAA"]},
        {"proforma": ["PEP"]},
        {"Precursor.Mz": [900.0]},
    ):
        pl.DataFrame(
            {"Modified.Sequence": ["M(UniMod:35)K"], "Precursor.Charge": [2], **extra}
        ).write_parquet(raw)
        out = tmp_path / "must-not-exist.parquet"
        with pytest.raises(ValueError, match="precursor 0: inconsistent"):
            convert_precursors(raw, out, "proforma", source_format="diann")
        assert not out.exists()


def test_native_decoy_and_candidate_id(tmp_path: Path) -> None:
    raw, out = tmp_path / "input.parquet", tmp_path / "result.parquet"
    pl.DataFrame(
        {"candidate_id": [32, 33], "peptidoform": ["PEPTK", "DECOY_TPEPK"], "charge": [3, 3]}
    ).write_parquet(raw)
    convert_precursors(raw, out, "proforma", source_format="mumdia")
    assert pl.read_parquet(out)[["id", "proforma", "is_decoy"]].rows() == [
        (32, "PEPTK", False),
        (33, "TPEPK", True),
    ]


def test_archived_engine_fields_against_digestion(tmp_path: Path) -> None:
    from benchmarks.engines.diann import compare

    fasta, library = tmp_path / "input.fasta", tmp_path / "lib.parquet"
    fasta.write_text(">a\nAAAAAACTTMK\n>b\nAAAACDLLGCLGMVIR\n>c\nAAAAYVDHFAAECLVSMSSR\n")
    pl.read_csv(
        FIXTURES / "diann_270.tsv", separator="\t", schema_overrides={"Precursor.Mz": pl.Float32}
    ).write_parquet(library)
    flags = "--cut K*,R* --missed-cleavages 1 --met-excision --min-pep-len 7 --max-pep-len 30 --min-pr-charge 2 --max-pr-charge 4 --unimod4 --var-mods 1 --var-mod UniMod:35,15.994915,M"
    result = compare(fasta, library, flags.split())
    assert result["matched"] == 16
    assert result["producer_only"] == result["engine_only"] == 0
    assert result["max_mz_error"] < 0.0001


def test_native_malformed_inputs(tmp_path: Path) -> None:
    raw, out = tmp_path / "input.parquet", tmp_path / "out.parquet"
    pl.DataFrame(
        {
            "sequence": ["K"],
            "structural_mods": [None],
            "isotopic_mods": ["(1,heavy)"],
            "prec_charge": [2],
        }
    ).write_parquet(raw)
    with pytest.raises(ValueError, match="isotopic_mods"):
        convert_precursors(raw, out, "proforma", source_format="pioneer")
    pl.DataFrame({"peptidoform": ["DECOY_K"], "label": ["target"], "charge": [3]}).write_parquet(
        raw
    )
    with pytest.raises(ValueError, match="decoy label"):
        convert_precursors(raw, out, "proforma", source_format="mumdia")
    pl.DataFrame({"peptidoform": ["K[Label:13C(6)15N(2)]"], "charge": [2]}).write_parquet(raw)
    with pytest.raises(ValueError, match="MuMDIA catalogue"):
        convert_precursors(raw, out, "proforma", source_format="mumdia")
    assert not out.exists()


def test_legacy_inventory_still_readable(tmp_path: Path) -> None:
    fasta, root = tmp_path / "input.fa", tmp_path / "products"
    fasta.write_text(">id\nMPEPTIDEK\n")
    precursors(fasta=[fasta], out=root)
    path = root / "manifest.json"
    manifest = json.loads(path.read_text())
    manifest["mass_table"] = "monoisotopic-unimod-1"
    del manifest["request"]["check_models"]
    path.write_text(json.dumps(manifest))
    out = tmp_path / "legacy.parquet"
    convert_precursors(root, out, "diann")
    assert pl.read_parquet(out)["Precursor.Charge"].to_list() == [2, 3]


def test_native_directory_tables(tmp_path: Path) -> None:
    fields = _independent_rows()
    pioneer = tmp_path / "test[1].poin"
    pioneer.mkdir()
    fields["pioneer"].write_ipc(pioneer / "precursors_table.arrow")
    mumdia = tmp_path / "mumdia"
    mumdia.mkdir()
    fields["mumdia"].write_parquet(mumdia / "lib_precursors.parquet")
    inputs: dict[SourceFormat, Path] = {"pioneer": pioneer, "mumdia": mumdia}
    for dialect, folder in inputs.items():
        out = tmp_path / f"{dialect}.parquet"
        convert_precursors(folder, out, "proforma", source_format=dialect)
        assert pl.read_parquet(out)["proforma_ion"].equals(fields["proforma"]["proforma_ion"])
