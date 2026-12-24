"""Resolve CLI overrides, profiles and authored precursor request documents."""

import re
from collections.abc import Callable, Iterator
from pathlib import Path

from pydantic import TypeAdapter

from protein_fasta.analytics.digestion import (
    ENZYMES,
    Digestion,
    Occurrence,
    compile_cut,
    full_occurrences,
    nonspecific_occurrences,
    semi_occurrences,
)
from protein_fasta.analytics.peptidoforms import Expansion, Rule, check_rule
from protein_fasta.schema.precursor import PrecursorRequest, Profile, SiteRule, Specificity

type Digest = Callable[[str], Iterator[Occurrence]]
_ITERATORS: dict[Specificity, Callable[[str, Digestion, bool], Iterator[Occurrence]]] = {
    "full": full_occurrences,
    "semi": semi_occurrences,
    "non-specific": nonspecific_occurrences,
}
type Options = dict[str, object]
_OBJECT = TypeAdapter(dict[str, object], config={"strict": True})


def accession(value: str) -> int:
    """Parse an explicit UniMod accession, never an arbitrary mass label."""
    if not (match := re.fullmatch(r"UniMod:([1-9][0-9]*)", value, re.IGNORECASE)):
        raise ValueError(f"expected UniMod:<id>, got {value!r}")
    return int(match[1])


def cli_mods(values: list[str] | None) -> list[SiteRule] | None:
    """Read repeated DIA-NN style name,mass,sites arguments."""
    if values is None:
        return None
    rules: list[SiteRule] = []
    for text in values:
        fields = text.split(",")
        if len(fields) != 3:
            raise ValueError(f"expected UniMod:id,mass,sites, got {text!r}")
        rules.append(
            SiteRule(unimod=accession(fields[0]), sites=fields[2], mass_da=float(fields[1]))
        )
    return rules


def charge_range(low: int | None, high: int | None) -> list[int] | None:
    """Expand an explicit interval in ascending order."""
    if low is None and high is None:
        return None
    if low is None or high is None or not 1 <= low <= high <= 255:
        raise ValueError("supply both charge limits in the range 1 through 255")
    return list(range(low, high + 1))


def _preset(profile: Profile) -> dict[str, Options]:
    if profile == "default":
        return {}
    fixed = [SiteRule(unimod=4, sites="C")]
    if profile == "hye":
        return {
            "fasta": {"taxa": ["HUMAN", "YEAST", "ECOLI"], "exclude_header": ["Cont_"]},
            "peptides": {"max_length": 30},
            "modifications": {"fixed": fixed},
            "precursors": {"min_mz": 390.0, "max_mz": 1010.0},
        }
    return {
        "digestion": {"enzyme": "trypsin_p", "missed_cleavages": 2, "met_excision": True},
        "peptides": {"min_length": 5},
        "modifications": {"fixed": fixed, "variable": [SiteRule(unimod=35, sites="M")]},
    }


def _update(settings: Options, values: Options) -> None:
    if "cut" in values and "enzyme" not in values:
        settings.pop("enzyme", None)
    if "enzyme" in values and "cut" not in values:
        settings.pop("cut", None)
    settings.update(values)


def resolve_request(
    path: Path | None, profile: Profile | None, overrides: dict[str, Options], part_size: int | None
) -> PrecursorRequest:
    """Resolve input paths relative to JSON or the caller's working directory."""
    raw: Options = {} if path is None else _OBJECT.validate_json(path.read_bytes())
    selected = TypeAdapter[Profile](Profile).validate_python(raw.get("profile", "default"))
    raw["profile"] = profile or selected
    settings = _preset(profile or selected)
    for name, values in overrides.items():
        merged = settings.get(name, {})
        _update(merged, _OBJECT.validate_python(raw.get(name, {})))
        _update(merged, {k: v for k, v in values.items() if v is not None})
        raw[name] = merged
    if part_size is not None:
        raw["part_size"] = part_size
    request = PrecursorRequest.model_validate(raw)
    base = Path.cwd() if path is None or overrides["fasta"]["paths"] is not None else path.parent
    settings_fasta = request.fasta.model_copy(
        update={"paths": [str((base / value).resolve()) for value in request.fasta.paths]}
    )
    return PrecursorRequest.model_validate(request.model_dump() | {"fasta": settings_fasta})


def make_digest(request: PrecursorRequest) -> Digest:
    """Validate the cleavage rule and bind the occurrence iterator once per request."""
    params = request.digestion
    name = (
        "custom"
        if params.cut is not None
        else (params.enzyme or "trypsin").lower().replace("/", "_").replace("-", "_")
    )
    if name not in ENZYMES:
        name = next((key for key in ENZYMES if key.replace("_", "") == name), name)
    cut = params.cut if params.cut is not None else ENZYMES.get(name)
    if cut is None:
        raise ValueError(f"unknown enzyme {name}")
    enzyme = Digestion(
        name,
        compile_cut(cut),
        request.peptides.min_length,
        request.peptides.max_length,
        params.missed_cleavages,
    )
    iterate = _ITERATORS[params.specificity]
    met_excision = params.met_excision
    return lambda sequence: iterate(sequence, enzyme, met_excision)


def _rules(records: list[SiteRule]) -> tuple[Rule, ...]:
    for entry in records:
        check_rule(entry.unimod, entry.sites, entry.mass_da)
    return tuple(Rule(record.unimod, record.sites) for record in records)


def make_expansion(request: PrecursorRequest) -> Expansion:
    """Validate chemistry before reading proteins."""
    mods = request.modifications
    if set(mods.no_cut_after_mod) - {rule.unimod for rule in mods.variable}:
        raise ValueError("no-cut-after-mod requires a declared variable modification")
    return Expansion(
        _rules(mods.fixed),
        _rules(mods.variable),
        mods.max_variable_mods,
        mods.max_forms,
        mods.var_combinations,
        frozenset(mods.no_cut_after_mod),
    )
