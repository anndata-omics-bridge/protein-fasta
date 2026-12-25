"""Settings for an offline precursor inventory, independent of prediction models."""

from typing import Annotated, Literal, Self

from pydantic import ConfigDict, Field, model_validator

from protein_fasta.schema.base import DocumentBase

type Profile = Literal["default", "hye", "mumdia"]
type Specificity = Literal["full", "semi", "non-specific"]
type Positive = Annotated[int, Field(gt=0)]
type Limit = Annotated[float, Field(gt=0)]
type Population = Literal["target", "contaminant", "entrapment", "decoy"]


class _Strict(DocumentBase):
    model_config = ConfigDict(strict=True, allow_inf_nan=False)


class FastaSettings(_Strict):
    """Source paths and retained populations."""

    paths: list[Annotated[str, Field(min_length=1)]] = Field(min_length=1)
    kinds: list[Population] = Field(default=["target"], min_length=1)
    taxa: list[str] = Field(default_factory=list)
    exclude_header: list[str] = Field(default_factory=list)


class CleavageSettings(_Strict):
    """A named preset or residue pairs, selected before digesting any record."""

    enzyme: str | None = Field(default=None, min_length=1)
    cut: str | None = None
    specificity: Specificity = "full"
    missed_cleavages: int = Field(default=0, ge=0)
    met_excision: bool = False

    @model_validator(mode="after")
    def validate_rule(self) -> Self:
        """Reject competing rules and ambiguous intact-protein requests."""
        if self.cut is not None and self.enzyme is not None:
            raise ValueError("specify cut or enzyme, not both")
        if self.cut == "" and self.specificity != "full":
            raise ValueError("an empty cut requires full specificity")
        return self


class PeptideLimits(_Strict):
    """Inclusive stripped length and modified neutral mass limits."""

    min_length: Positive = 7
    max_length: Positive = 50
    min_mass_da: Limit | None = None
    max_mass_da: Limit | None = None


class SiteRule(_Strict):
    """One localized UniMod rule with an optional declared mass for verification."""

    unimod: Positive
    sites: str = Field(min_length=1)
    mass_da: float | None = None


class ModificationSettings(_Strict):
    """Variable-site limits are independent of fixed assignments and Met removal."""

    fixed: list[SiteRule] = Field(default_factory=list[SiteRule])
    variable: list[SiteRule] = Field(default_factory=list[SiteRule])
    max_variable_mods: int = Field(default=1, ge=0)
    var_combinations: Positive | None = None
    max_forms: Positive = 10000
    no_cut_after_mod: list[Positive] = Field(default_factory=list[int])


class ChargeSettings(_Strict):
    """Explicit charge states, m/z limits and an optional global expansion budget."""

    charges: list[Annotated[int, Field(ge=1, le=255)]] = Field(default=[2, 3], min_length=1)
    min_mz: Limit | None = None
    max_mz: Limit | None = None
    max_precursors: Positive | None = None


class PrecursorRequest(_Strict):
    """Resolved FASTA-to-precursor settings replayable from JSON."""

    schema_version: Literal["0.1"] = "0.1"
    profile: Profile = "default"
    fasta: FastaSettings
    digestion: CleavageSettings = CleavageSettings()
    peptides: PeptideLimits = PeptideLimits()
    modifications: ModificationSettings = ModificationSettings()
    precursors: ChargeSettings = ChargeSettings()
    part_size: Positive | None = None
    check_models: list[str] = Field(default_factory=list[str])

    @model_validator(mode="after")
    def validate_ranges(self) -> Self:
        """Reject reversed bounds, repeated inputs and duplicate charge states."""
        p, c = self.peptides, self.precursors
        if len(set(c.charges)) != len(c.charges):
            raise ValueError("duplicate charge state")
        if len(set(self.fasta.paths)) != len(self.fasta.paths):
            raise ValueError("duplicate FASTA path")
        for label, low, high in (
            ("length", p.min_length, p.max_length),
            ("neutral mass", p.min_mass_da, p.max_mass_da),
            ("m/z", c.min_mz, c.max_mz),
        ):
            if low is not None and high is not None and low > high:
                raise ValueError(f"minimum {label} exceeds maximum")
        return self


class PrecursorManifest(_Strict):
    """Provenance and exact file inventory for a published precursor dataset."""

    schema_version: Literal["0.1"]
    mass_table: str
    request: PrecursorRequest
    sources_sha256: dict[str, str]
    counts: dict[str, Annotated[int, Field(ge=0)]]
    files_sha256: dict[str, str]
