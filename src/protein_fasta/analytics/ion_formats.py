"""Lossless text codecs for localized linear peptidoforms."""

import re

from protein_fasta.analytics.peptidoforms import ION_RESIDUES, Form, parse_form
from protein_fasta.analytics.unimod import accession, modification

# CompOmics/MuMDIA 17143ee2, mumdia-core/src/modifications.json.
# The reader uses a closed name table, including two names different from UniMod.
MUMDIA_IDS = frozenset(
    {
        4,
        24,
        6,
        108,
        39,
        35,
        425,
        345,
        351,
        7,
        5,
        354,
        312,
        1271,
        55,
        21,
        40,
        1,
        122,
        58,
        1289,
        1363,
        747,
        64,
        1270,
        34,
        36,
        37,
        121,
        43,
        41,
        47,
        44,
        48,
        376,
        3,
    }
)
_MUMDIA_ALIASES = {351: "Kynurenine", 121: "GlyGly"}
_MUMDIA_LOOKUP = {name: uid for uid, name in _MUMDIA_ALIASES.items()}
_MUMDIA = re.compile(r"\[([^\[\]]+)\]")
_DIANN = re.compile(r"\((UniMod:[1-9][0-9]*)\)", re.IGNORECASE)
_PIONEER = re.compile(r"\(([1-9][0-9]*),([A-Znc]),(Unimod:[1-9][0-9]*)\)", re.IGNORECASE)


def mumdia_label(uid: int, residue: str) -> str:
    """Write a name known by the MuMDIA mass table."""
    if residue == "c":
        raise ValueError("mumdia cannot encode this C-terminal modification")
    if uid not in MUMDIA_IDS:
        raise ValueError(f"UNIMOD:{uid} is absent from the MuMDIA catalogue")
    return f"[{_MUMDIA_ALIASES.get(uid, modification(uid).name)}]"


def _mumdia_tag(match: re.Match[str]) -> str:
    name = match[1]
    uid = _MUMDIA_LOOKUP.get(name) or accession(name)
    if mumdia_label(uid, "") != match[0]:
        raise ValueError(f"unknown MuMDIA modification {name!r}")
    return f"[UNIMOD:{uid}]"


def read_mumdia(text: str) -> Form:
    """Read MuMDIA's named groups, keeping residue one and N-terminus separate."""
    if "U" in _MUMDIA.sub("", text):
        raise ValueError("MuMDIA requires standard amino acids")
    return parse_form(_MUMDIA.sub(_mumdia_tag, text))


def diann_label(uid: int, residue: str) -> str:
    """Render a localized DIA-NN UniMod tag."""
    if residue == "c":
        raise ValueError("diann cannot encode this C-terminal modification")
    return f"(UniMod:{uid})"


def read_diann(text: str) -> Form:
    """Read DIA-NN Modified.Sequence, with an optional leading terminal tag."""
    if any(c in text for c in "[]-"):
        raise ValueError("expected DIA-NN sequence with parenthesized UniMod tags")
    lead = _DIANN.match(text)
    if lead:
        text = text[: lead.end()] + "-" + text[lead.end() :]
    return parse_form(_DIANN.sub(lambda m: f"[UNIMOD:{accession(m[1])}]", text))


def _position(index: int, marker: str, sequence: str) -> int:
    if marker == "n" and index == 1:
        return 0
    if marker == "c" and index == len(sequence):
        return len(sequence) + 1
    if index <= len(sequence) and marker == sequence[index - 1]:
        return index
    raise ValueError(f"inconsistent Pioneer site {index},{marker}")


def read_pioneer(sequence: str, mods: str | None) -> Form:
    """Read 1-based Pioneer structural_mods tuples and verify every marker."""
    if not sequence or not set(sequence) <= set(ION_RESIDUES):
        raise ValueError("expected unmodified Pioneer sequence")
    text = mods or ""
    offset = 0
    positions: dict[int, int] = {}
    while offset < len(text):
        match = _PIONEER.match(text, offset)
        if not match:
            raise ValueError(f"invalid Pioneer structural_mods at offset {offset}")
        pos = _position(int(match[1]), match[2], sequence)
        if pos in positions:
            raise ValueError(f"duplicate Pioneer site {pos}")
        positions[pos] = accession(match[3])
        offset = match.end()
    return parse_form(Form(sequence, tuple(sorted(positions.items()))).render())
