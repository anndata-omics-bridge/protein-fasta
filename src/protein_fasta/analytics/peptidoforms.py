"""Localized linear peptidoforms and positive protonated precursor ions."""

from __future__ import annotations

import re
from collections.abc import Iterator
from dataclasses import dataclass
from itertools import combinations, product
from typing import Literal

from protein_fasta.analytics.digestion import AMINO_ACIDS

type Dialect = Literal["proforma", "apb2", "mumdia", "diann", "pioneer", "spectronaut"]
type Sites = tuple[tuple[int, int], ...]
MASS_VERSION = "monoisotopic-unimod-1"
# Monoisotopic residue masses (Da) and proton mass as in Pyteomics std_aa_mass/nist_mass.
MASS = {
    "A": 71.03711378471,
    "C": 103.00918478471,
    "D": 115.02694302383001,
    "E": 129.04259308796998,
    "F": 147.06841391298997,
    "G": 57.02146372057,
    "H": 137.05891185845002,
    "I": 113.08406397713001,
    "K": 128.09496301399997,
    "L": 113.08406397713001,
    "M": 131.04048491299,
    "N": 114.04292744114001,
    "P": 97.05276384885,
    "Q": 128.05857750527997,
    "R": 156.10111102359997,
    "S": 87.03202840427001,
    "T": 101.04767846841,
    "V": 99.06841391299,
    "W": 186.07931294985997,
    "Y": 163.06332853254997,
}
PROTON = 1.00727646677
WATER = 18.0105646837


@dataclass(frozen=True, slots=True)
class Modification:
    """Pinned UniMod name, monoisotopic delta and supported placement subset."""

    name: str
    delta: float
    sites: str


UNIMOD = {
    1: Modification("Acetyl", 42.010565, "nK"),
    2: Modification("Amidated", -0.984016, "c"),
    4: Modification("Carbamidomethyl", 57.021464, "C"),
    5: Modification("Carbamyl", 43.005814, "nK"),
    6: Modification("Carboxymethyl", 58.005479, "C"),
    7: Modification("Deamidated", 0.984016, "NQ"),
    21: Modification("Phospho", 79.966331, "STY"),
    24: Modification("Propionamide", 71.037114, "C"),
    34: Modification("Methyl", 14.015650, "KR"),
    35: Modification("Oxidation", 15.994915, "M"),
    36: Modification("Dimethyl", 28.031300, "nKR"),
    37: Modification("Trimethyl", 42.046950, "K"),
    39: Modification("Methylthio", 45.987721, "C"),
    121: Modification("GlyGly", 114.042927, "K"),
    2114: Modification("Lactylation", 72.021129, "K"),
}
_TOKEN = re.compile(rf"([{AMINO_ACIDS}])(?:\[UNIMOD:([1-9][0-9]*)\])?")
_TAG = r"\[UNIMOD:([1-9][0-9]*)\]"
_FORM = re.compile(rf"(?:{_TAG}-)?((?:{_TOKEN.pattern})+)(?:-{_TAG})?")


def check_rule(uid: int, sites: str, mass: float | None = None) -> None:
    """Validate the UniMod accession, specificity and optional rounded delta."""
    if uid not in UNIMOD:
        raise ValueError(f"unsupported UNIMOD:{uid}")
    mod = UNIMOD[uid]
    if sites in {"*n", "*c"}:
        sites = sites[1:]
    if not sites or not set(sites) <= set(mod.sites) or len(set(sites)) != len(sites):
        raise ValueError(f"invalid sites {sites!r} for UNIMOD:{uid}")
    if mass is not None and abs(mass - mod.delta) > 1e-5:
        raise ValueError(f"wrong mass for UNIMOD:{uid}, expected {mod.delta} Da")


@dataclass(frozen=True, slots=True)
class Form:
    """Localized sites use 1-based residues, zero for N and length + 1 for C."""

    sequence: str
    sites: Sites

    @property
    def mass(self) -> float:
        """Return neutral monoisotopic mass including water."""
        # Freeze the reference Python 3.11 order across versions of float sum().
        residues = 0.0
        for letter in self.sequence:
            residues += MASS[letter]
        shifts = 0.0
        nterm = 0.0
        for pos, uid in self.sites:
            if pos == 0:
                nterm = UNIMOD[uid].delta
            else:
                shifts += UNIMOD[uid].delta
        return residues + WATER + (shifts + nterm)

    def residue(self, pos: int) -> str:
        """Return a residue letter or terminal marker."""
        if pos == 0:
            return "n"
        return "c" if pos > len(self.sequence) else self.sequence[pos - 1]

    def render(self, dialect: Dialect = "proforma") -> str:
        """Render a localized sequence, guarding unsupported terminal conventions."""
        parts = list(self.sequence)
        prefix = suffix = ""
        for pos, uid in self.sites:
            residue = self.residue(pos)
            label = _label(dialect, uid, residue)
            if residue == "n":
                prefix = label if dialect == "diann" else label + "-"
            elif residue == "c":
                suffix = "-" + label
            else:
                parts[pos - 1] += label
        value = prefix + "".join(parts) + suffix
        return f"_{value}_" if dialect == "spectronaut" else value

    def pioneer(self) -> str:
        """Render Pioneer structural modifications with terminal anchors."""
        return "".join(
            f"({max(1, min(pos, len(self.sequence)))},{self.residue(pos)},Unimod:{uid})"
            for pos, uid in self.sites
        )


def _label(dialect: Dialect, uid: int, residue: str) -> str:
    name = UNIMOD[uid].name
    if dialect in {"diann", "mumdia"} and residue == "c":
        raise ValueError(f"{dialect} cannot encode this C-terminal modification")
    if dialect == "diann":
        return f"(UniMod:{uid})"
    if dialect == "mumdia" and uid == 2114:
        raise ValueError("UNIMOD:2114 is absent from the MuMDIA catalogue")
    if dialect in {"apb2", "mumdia"}:
        return f"[{name}]"
    if dialect == "spectronaut":
        if uid not in {4, 35, 21}:
            raise ValueError(f"unsupported Spectronaut modification UNIMOD:{uid}")
        return f"[{name} ({'STY' if uid == 21 else residue})]"
    return f"[UNIMOD:{uid}]"


def parse_form(value: str) -> Form:
    """Read a single, uncharged ProForma sequence with numeric UniMod tags."""
    match = _FORM.fullmatch(value)
    if match is None:
        raise ValueError(f"expected localized, uncharged ProForma, got {value!r}")
    labels: list[tuple[int, int]] = []
    if match[1]:
        labels.append((0, int(match[1])))
    seq: list[str] = []
    for token in _TOKEN.finditer(match[2]):
        seq.append(token[1])
        if token[2]:
            labels.append((len(seq), int(token[2])))
    if match[5]:
        labels.append((len(seq) + 1, int(match[5])))
    form = Form("".join(seq), tuple(labels))
    for pos, uid in labels:
        check_rule(uid, form.residue(pos))
    return form


@dataclass(frozen=True, slots=True)
class Context:
    """Occurrence properties affecting legal site assignments."""

    n_term: bool
    c_term: bool
    enzymatic_end: bool


@dataclass(frozen=True, slots=True)
class Rule:
    """One residue or terminal placement rule."""

    uid: int
    sites: str

    def positions(self, seq: str, context: Context) -> Iterator[int]:
        """Return eligible positions including mature protein ends."""
        if "n" in self.sites and (self.sites != "*n" or context.n_term):
            yield 0
        for i, residue in enumerate(seq, 1):
            if residue in self.sites:
                yield i
        if "c" in self.sites and (self.sites != "*c" or context.c_term):
            yield len(seq) + 1


@dataclass(frozen=True, slots=True)
class Expansion:
    """Chemical rules shared by all peptides in a request."""

    fixed: tuple[Rule, ...]
    variable: tuple[Rule, ...]
    max_variable: int
    max_forms: int
    combinations_limit: int | None
    no_cut_after: frozenset[int]

    def forms(self, seq: str, context: Context) -> Iterator[Form]:
        """Enumerate every allowed localization once, in occupancy order."""
        fixed = _placements(self.fixed, seq, context)
        variable = _placements(self.variable, seq, context)
        if any(len(v) > 1 for v in fixed.values()) or fixed.keys() & variable.keys():
            raise ValueError(f"conflicting fixed modification sites in {seq}")
        known = [(pos, next(iter(ids))) for pos, ids in fixed.items()]
        if context.enzymatic_end and len(seq) in variable:
            variable[len(seq)] -= self.no_cut_after
            if not variable[len(seq)]:
                del variable[len(seq)]
        total = 0
        for k in range(min(len(variable), self.max_variable) + 1):
            layer = 0
            for positions in combinations(sorted(variable), k):
                for ids in product(*(sorted(variable[p]) for p in positions)):
                    total += 1
                    layer += 1
                    if total > self.max_forms:
                        raise ValueError(f"max_forms exceeded for {seq}")
                    yield Form(seq, tuple(sorted([*known, *zip(positions, ids, strict=True)])))
            if k and self.combinations_limit is not None and layer >= self.combinations_limit:
                break


def _placements(rules: tuple[Rule, ...], seq: str, context: Context) -> dict[int, set[int]]:
    placements: dict[int, set[int]] = {}
    for rule in rules:
        for pos in rule.positions(seq, context):
            placements.setdefault(pos, set()).add(rule.uid)
    return placements
