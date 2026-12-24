"""Backend-free theoretical protein digestion."""

from __future__ import annotations

import re
from bisect import bisect_left, bisect_right
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from re import Pattern

_LETTER_SEGMENT = re.compile(r"[A-Z]+")


@dataclass(frozen=True, slots=True)
class Digestion:
    """Compiled enzyme behavior and peptide-selection limits."""

    enzyme: str
    cleavage: Pattern[str]
    min_length: int
    max_length: int
    missed_cleavages: int


@dataclass(frozen=True, slots=True)
class DigestedPeptide:
    """One theoretical peptide and its number of missed cleavage sites."""

    sequence: str
    missed_cleavages: int

    @property
    def length(self) -> int:
        return len(self.sequence)


def protein_residue_length(sequence: str, /) -> int:
    """Count uppercase ASCII residue segments without changing the sequence."""
    _require_normalized(sequence)
    return sum(len(match.group()) for match in _LETTER_SEGMENT.finditer(sequence))


def digest_sequence(sequence: str, digestion: Digestion) -> tuple[DigestedPeptide, ...]:
    """Return ordered peptide candidates from an already-normalized sequence."""
    _require_normalized(sequence)
    peptides: list[DigestedPeptide] = []
    for segment_match in _LETTER_SEGMENT.finditer(sequence):
        segment = segment_match.group()
        boundaries = _boundaries(segment, digestion.cleavage)
        for start in boundaries[:-1]:
            for end, missed in _specific_ends(start, boundaries, digestion):
                peptides.append(DigestedPeptide(segment[start:end], missed))
    return tuple(peptides)


def digest_segments(sequence: str, digestion: Digestion, /) -> tuple[str, ...]:
    """Return the complete zero-missed-cleavage partition of a protein."""
    _require_normalized(sequence)
    segments: list[str] = []
    for segment_match in _LETTER_SEGMENT.finditer(sequence):
        segment = segment_match.group()
        start = 0
        for cleavage_match in digestion.cleavage.finditer(segment):
            end = cleavage_match.end()
            segments.append(segment[start:end])
            start = end
        if start < len(segment):
            segments.append(segment[start:])
    return tuple(segments)


def peptide_universe(sequences: Iterable[str], digestion: Digestion, /) -> frozenset[str]:
    """Return every selected peptide from normalized protein sequences."""
    return frozenset(
        peptide.sequence
        for sequence in sequences
        for peptide in digest_sequence(sequence, digestion)
    )


def is_selected_peptide(peptide: str, digestion: Digestion, /) -> bool:
    """Return whether a peptide participates in the configured collision universe."""
    return digestion.min_length <= len(peptide) <= digestion.max_length


def _require_normalized(sequence: str) -> None:
    if sequence != sequence.upper() or any(character.isspace() for character in sequence):
        raise ValueError("digest_sequence requires an explicitly normalized protein sequence")


def _boundaries(sequence: str, cleavage: Pattern[str]) -> list[int]:
    return sorted({0, len(sequence), *(m.end() for m in cleavage.finditer(sequence))})


def _specific_ends(start: int, edges: list[int], digestion: Digestion) -> Iterator[tuple[int, int]]:
    first = bisect_right(edges, start)
    for i in range(first, min(len(edges), first + digestion.missed_cleavages + 1)):
        end = edges[i]
        if end - start > digestion.max_length:
            break
        if end - start >= digestion.min_length:
            yield end, i - first


ENZYMES = {
    "trypsin": "K*,R*,!*P",
    "trypsin_p": "K*,R*",
    "lys_c": "K*",
    "lys_n": "*K",
    "arg_c": "R*,!*P",
    "asp_n": "*D",
    "glu_c": "E*",
    "chymotrypsin": "F*,Y*,W*,!*P",
}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


def compile_cut(cut: str) -> Pattern[str]:
    """Match the left residue of every allowed pair, without consuming the right one."""
    if cut == "":
        return re.compile(r"(?!)")
    include: list[str] = []
    exclude: list[str] = []
    for token in cut.split(","):
        pair = token.removeprefix("!")
        if len(pair) != 2 or any(c not in AMINO_ACIDS + "*" for c in pair):
            raise ValueError(f"invalid cleavage pair {token!r}")
        left, right = pair.replace("*", ".")
        (exclude if token.startswith("!") else include).append(f"{left}(?={right})")
    if not include:
        raise ValueError("at least one positive cleavage pair is required")
    veto = "(?!" + "|".join(exclude) + ")" if exclude else ""
    return re.compile(veto + "(?:" + "|".join(include) + ")")


@dataclass(frozen=True, slots=True)
class Occurrence:
    """An interval in a normalized protein, with explicit terminal evidence."""

    start: int
    end: int
    missed: int
    met_removed: bool
    enzymatic_end: bool


def _semi_ends(start: int, edges: list[int], digestion: Digestion) -> Iterator[tuple[int, int]]:
    first = bisect_right(edges, start)
    stop = min(edges[-1], start + digestion.max_length)
    for end in range(start + digestion.min_length, stop + 1):
        missed = bisect_left(edges, end) - first
        if missed > digestion.missed_cleavages:
            break
        yield end, missed


def _enzymatic_sites(
    sequence: str, digestion: Digestion, met_excision: bool
) -> tuple[list[int], set[int], bool]:
    _require_normalized(sequence)
    edges = _boundaries(sequence, digestion.cleavage)
    starts = set(edges)
    mature = met_excision and sequence.startswith("M")
    if mature:
        starts.add(1)
    return edges, starts, mature


def full_occurrences(
    sequence: str, digestion: Digestion, met_excision: bool
) -> Iterator[Occurrence]:
    """Use only enzymatic or protein termini, including an optional mature start."""
    edges, starts, mature = _enzymatic_sites(sequence, digestion, met_excision)
    for start in sorted(starts):
        for end, missed in _specific_ends(start, edges, digestion):
            yield Occurrence(start, end, missed, mature and start == 1, end < len(sequence))


def semi_occurrences(
    sequence: str, digestion: Digestion, met_excision: bool
) -> Iterator[Occurrence]:
    """Require one specific terminus and emit each interval once."""
    edges, starts, mature = _enzymatic_sites(sequence, digestion, met_excision)
    cuts = set(edges[1:-1])
    for start in range(len(sequence)):
        ends = _semi_ends if start in starts else _specific_ends
        for end, missed in ends(start, edges, digestion):
            yield Occurrence(start, end, missed, mature and start == 1, end in cuts)


def nonspecific_occurrences(
    sequence: str, digestion: Digestion, met_excision: bool
) -> Iterator[Occurrence]:
    """Enumerate length-bounded windows without evaluating cleavage sites."""
    _require_normalized(sequence)
    mature = met_excision and sequence.startswith("M")
    for start in range(len(sequence)):
        stop = min(start + digestion.max_length, len(sequence))
        for end in range(start + digestion.min_length, stop + 1):
            yield Occurrence(start, end, 0, mature and start == 1, False)
