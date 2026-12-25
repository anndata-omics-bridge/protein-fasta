"""Optional modification checks for peptide-predictors at revision 3d453d0.

Only the intersection with the pinned UniMod specificities is available.
No models, instrument settings or inference dependencies are loaded here.
"""

from collections.abc import Iterable
from dataclasses import dataclass

from protein_fasta.analytics.digestion import AMINO_ACIDS
from protein_fasta.analytics.peptidoforms import Form

type Placement = tuple[str, int]


def _sites(**entries: str) -> frozenset[Placement]:
    return frozenset((aa, int(key[1:])) for key, residues in entries.items() for aa in residues)


@dataclass(frozen=True, slots=True)
class Chemistry:
    """Permitted residue and terminal groups plus mandatory cysteine blocking."""

    allowed: frozenset[Placement]
    require_cam: bool = False
    free_n: frozenset[int] = frozenset()

    def check(self, model: str, form: Form) -> None:
        """Fail on the first incompatibility with a named model."""
        if set(form.sequence).difference(AMINO_ACIDS):
            raise ValueError(f"{model} requires standard amino acids")
        sites = dict(form.sites)
        for pos, uid in form.sites:
            marker = form.residue(pos)
            if (marker, uid) not in self.allowed:
                raise ValueError(f"{model} does not support UNIMOD:{uid} at {pos} ({marker})")
            if uid in self.free_n and (pos != 1 or 0 in sites):
                raise ValueError(f"{model} requires a free N-terminal residue for UNIMOD:{uid}")
        if self.require_cam and any(
            aa == "C" and sites.get(i) != 4 for i, aa in enumerate(form.sequence, 1)
        ):
            raise ValueError(f"{model} requires C[UNIMOD:4]")


_STANDARD = _sites(u4="C", u35="M")
_BLOCKED = Chemistry(_STANDARD, require_cam=True)
_ALPHA = _STANDARD | _sites(u21="STY", u1="Kn")
_COMPOMICS = Chemistry(_ALPHA | _sites(u7="NQ", u121="K"))
_LAC = Chemistry(_STANDARD | _sites(u2114="K"), require_cam=True)
_CHRONO = Chemistry(
    _ALPHA
    | _sites(
        u121="K", u34="KR", u36="KR", u37="K", u739="Kn", u737="Kn", u385="C", u27="E", u28="Q"
    ),
    free_n=frozenset({385, 27, 28}),
)
_ATOMS = Chemistry(
    _ALPHA
    | _sites(
        u2062="C",
        u312="C",
        u34="CDEHIKLNQR",
        u35="CHKPW",
        u27="E",
        u21="H",
        u121="K",
        u1263="K",
        u1289="K",
        u1293="K",
        u1848="K",
        u1990="K",
        u2016="Kn",
        u214="Kn",
        u36="KR",
        u37="K",
        u4="K",
        u535="K",
        u56="K",
        u58="Kn",
        u59="Kn",
        u730="Kn",
        u737="Kn",
        u7="NQR",
        u28="Q",
        u267="R",
        u43="ST",
        u411="n",
    )
)

MODELS = {
    "altimeter": _BLOCKED,
    "unispec": _BLOCKED,
    "chronologer": _CHRONO,
    "prosit-2020-hcd": _BLOCKED,
    "prosit-2023-timstof": _BLOCKED,
    "ms2pip-hcd2021": Chemistry(_STANDARD),
    "alphapeptdeep": Chemistry(_ALPHA),
    "deeplc": _COMPOMICS,
    "im2deep": _COMPOMICS,
    "prosit-2026-metamorpheus": _ATOMS,
    **{
        f"prosit-{model}{suffix}": profile
        for model, profile in {
            "2024-ptm": _ATOMS,
            "2025-22ptm": _ATOMS,
            "2025-40ptm": _ATOMS,
            "2025-ptm1": _LAC,
            "2025-ptm2": _BLOCKED,
            "2025-lac": _LAC,
        }.items()
        for suffix in ("", "-irt")
    },
}


def validate_models(models: Iterable[str]) -> None:
    """Reject misspelled model IDs even for an empty dataset."""
    unknown = sorted(set(models) - MODELS.keys())
    if unknown:
        raise ValueError(f"unknown predictor IDs {unknown}")


def check_chemistry(form: Form, models: Iterable[str]) -> None:
    """Check all requested predictors without dropping or rewriting a site."""
    for name in models:
        MODELS[name].check(name, form)
