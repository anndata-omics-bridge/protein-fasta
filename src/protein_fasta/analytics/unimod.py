"""Read the pinned, complete UniMod XML from package data, without network access."""

from __future__ import annotations

import hashlib
import re
from collections.abc import Mapping
from dataclasses import dataclass
from functools import cache
from importlib.resources import files
from types import MappingProxyType
from xml.etree import ElementTree

SNAPSHOT = "aa50802955726f15312773575c36324fd13ef82a1b0f9aa0e47015a4005c4e8d"
MASS_VERSION = f"monoisotopic-unimod-sha256-{SNAPSHOT}"


@dataclass(frozen=True, slots=True)
class Specificity:
    """One allowed site and its independent position constraint."""

    site: str
    position: str
    hidden: bool
    classification: str

    def accepts(self, index: int, length: int, protein_n: bool, protein_c: bool) -> bool:
        """Check the residue or terminal slot against its peptide and protein context."""
        if self.position == "Anywhere":
            return True
        if self.position.endswith("N-term"):
            return index in (0, 1) and (protein_n or self.position == "Any N-term")
        return index in (length, length + 1) and (protein_c or self.position == "Any C-term")


@dataclass(frozen=True, slots=True)
class Modification:
    """A UniMod accession, title, monoisotopic delta (Da) and all specificities."""

    uid: int
    name: str
    full_name: str
    delta: float
    specificities: tuple[Specificity, ...]

    @property
    def sites(self) -> str:
        """Distinct site letters with n and c for terminal groups."""
        return "".join(dict.fromkeys(s.site for s in self.specificities))

    def allows(self, site: str, index: int, length: int, protein_n: bool, protein_c: bool) -> bool:
        """Test one localized assignment in an occurrence."""
        return any(
            s.site == site and s.accepts(index, length, protein_n, protein_c)
            for s in self.specificities
        )


def _entry(element: ElementTree.Element) -> Modification:
    delta = element.find("{*}delta")
    if delta is None:
        raise ValueError("missing UniMod mass delta")
    sites = tuple(
        Specificity(
            {"N-term": "n", "C-term": "c"}.get(s.attrib["site"], s.attrib["site"]),
            s.attrib["position"],
            s.attrib["hidden"] == "1",
            s.attrib["classification"],
        )
        for s in element.findall("{*}specificity")
    )
    return Modification(
        int(element.attrib["record_id"]),
        element.attrib["title"],
        element.attrib["full_name"],
        float(delta.attrib["mono_mass"]),
        sites,
    )


@cache
def unimod_catalogue() -> Mapping[int, Modification]:
    """Return all entries keyed by accession, including hidden specificities."""
    data = files(__package__).joinpath("unimod.xml").read_bytes()
    if hashlib.sha256(data).hexdigest() != SNAPSHOT:
        raise ValueError("UniMod snapshot checksum mismatch")
    entries = (_entry(item) for item in ElementTree.fromstring(data).findall(".//{*}mod"))
    return MappingProxyType({entry.uid: entry for entry in entries})


def modification(uid: int) -> Modification:
    """Return a known accession or fail before converting any chemistry."""
    try:
        return unimod_catalogue()[uid]
    except KeyError as exc:
        raise ValueError(f"unsupported UNIMOD:{uid}") from exc


@cache
def _titles() -> dict[str, int]:
    return {entry.name.casefold(): uid for uid, entry in unimod_catalogue().items()}


def accession(value: str) -> int:
    """Resolve a UniMod title or UniMod:number, without guessing by mass."""
    if match := re.fullmatch(r"UniMod:([1-9][0-9]*)", value, re.IGNORECASE):
        return modification(int(match[1])).uid
    try:
        return _titles()[value.casefold()]
    except KeyError as exc:
        raise ValueError(f"unknown UniMod title or accession {value!r}") from exc
