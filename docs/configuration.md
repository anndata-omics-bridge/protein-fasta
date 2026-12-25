# Rules and frame detection

All maintained regular expressions and configured output columns live in Pydantic-validated JSON
documents. Storage models describe the JSON shape; root composition functions compile them into
schema-free scalar or Polars runtime values.

## Document ownership

| Document | Owns | Packaged location |
| --- | --- | --- |
| Diagnostics | Allowed residues and identifier namespaces | `documents/diagnostics/rules.json` |
| Entry classifiers | Independent labels and removable decorations | `documents/entry_classifiers/rules.json` |
| Header format | Recognition and extracted output columns for one database | `documents/frame_formats/<database>/rules.json` |
| Enzyme | Cleavage expression and stable enzyme identity | `documents/enzymes/<enzyme>/rules.json` |
| Digestion | Enzyme reference, length range, and missed cleavages | Explicit parameter document |
| Source preparation | Ordered target, contaminant, and optional foreign FASTA sources | Explicit parameter document |
| Derived source preparation | Existing source and optional foreign inventories plus role policy | Explicit parameter document |
| Database build profile | Portable naming, metadata, and diagnostic defaults | `documents/build_profiles/fgcz/profile.json` or explicit parameter document |
| Biological build request | Per-run identity, destination, and optional entrapment | Explicit parameter document |
| Effective database build | Fully resolved replay input | Written beside every build |
| Database build result | Artifacts, checksums, summaries, counts, normalization, and generation evidence | Written beside every build |
| Decoy request | Required reverse, shuffle, or DecoyPYrat strategy and output | Explicit parameter document |
| Peptide build/comparison | Digestion, executor, and artifact destinations | Explicit parameter document |
| Candidate review | Comparison threshold, metric, neighbours, and destination | Explicit parameter document |
| UniProt catalog/download | Proteome selection, acquisition mode, destination, and timeout | Explicit parameter document |
| Registry | Backend and indexing/comparison policy | Explicit parameter document |
| Registry diagnostics | Operational FGCZ classifications and decoy prefix | `documents/registry/fgcz.json` |

The packaged diagnostics recognize UniProt, bare UniProt accessions, PDB, RefSeq, GenBank,
Ensembl, and neXtProt identifier shapes. The packaged classifier document contains only broadly
used decoy prefixes (`REV_`, `DECOY_`, `reverse_`) and contaminant prefixes (`CON__`, `CON_`,
`CONTAMINANT_`), plus the contaminant accession marker in `sp|Cont_` / `tr|Cont_`, peeled so the
accession of `sp|Cont_P00722|BGAL_ECOLI` is `P00722`, and ProteoBench's entrapment marker: `is_entrapment` flags `sp|<peptide>_p_target|…` entries. Other application conventions do not belong here:
for example, fasta_gen owns its `aa|` and `zh|C...` rules in its own JSON document.

Use the packaged documents by omitting options, or consume explicit diagnostic and classifier JSON
beside the command that uses them:

```bash
protein-fasta diagnostics database.fasta \
  --rules rules/diagnostics.json \
  --classifiers rules/classifiers.json
```

The diagnostic document's `schema_version` and `file_version` identify its contract and revision;
`allowed_residues` defines valid normalized sequence symbols; and each
`identifier_namespaces` member gives a reported `name` and matching `pattern`. Each classifier
defines its label/output column plus match and removable prefix/suffix expressions.

## One rule file per database

The package activates exactly two database formats:

| Format | Required enrichment | Optional enrichment |
| --- | --- | --- |
| UniProtKB | `database`, `review_status`, `accession`, `entry_name`, `entry_mnemonic`, `organism_mnemonic` | `protein_name`, `organism_name`, `taxonomy_id`, `gene_name`, `protein_existence`, `sequence_version` |
| RefSeq | `database`, `accession`, `protein_name` | `organism_name` |

A UniProtKB header needs no description: a bare `sp|Q495M9|USH1G_HUMAN` is detected, and its `protein_name` is null. The complete UniProt entry name is preserved. `entry_mnemonic` and `organism_mnemonic` are separate
derived columns, while `sp` and `tr` become `reviewed` and `unreviewed` in `review_status`.

Each extracted column declares its name, type, nullability through required/optional placement, and
exactly one source: a literal value or a regular expression with one capture group. A string regex
column may additionally map captured values. Documents cannot replace `id`, `description`, or
`sequence`, and expressions unsupported by Polars are rejected during compilation.

## Detection and decoration handling

Configured classifiers operate on the identifier token. Match expressions add labels without
rewriting it. Removable prefix and suffix expressions both add a label and peel only a temporary
working identifier. The public `id`, `description`, and raw header remain unchanged. A removable
pattern's named group `keep` survives peeling: `^(?P<keep>(?:sp|tr)\|)Cont_` turns
`sp|Cont_P00722|BGAL_ECOLI` into `sp|P00722|BGAL_ECOLI`.

Prefix and suffix rules are applied repeatedly in authored order until a complete pass consumes
nothing. Database detection and extraction then use the fully undecorated working header. This
supports stacked decorations such as `REV_CON__sp|...` while retaining both labels.

The automatic frame reader:

1. reads and normalizes the FASTA once;
2. materializes the internal header column once;
3. applies configured classifiers with native Polars expressions;
4. tests every header against every candidate format; and
5. enriches each row accepted by exactly one format while preserving unmatched rows.

It does not sample or reread the FASTA. Output columns are the stable union of formats that matched
at least one unambiguous row. The strict readers retain the former whole-file contract: one format
must match every row or the result is exactly `id`, `description`, and `sequence`.

## Loading explicit documents

```python
from pathlib import Path

from protein_fasta.documents import (
    load_entry_classifier_document,
    load_header_format_catalog,
)
from protein_fasta.frame import read_configured_protein_frame

catalog = load_header_format_catalog(
    (Path("rules/uniprotkb.json"), Path("rules/refseq.json"))
)
classifiers = load_entry_classifier_document(Path("rules/classifiers.json"))
frame = read_configured_protein_frame(
    Path("database.fasta"),
    catalog,
    classifiers,
)
```

The CLI consumes the same header-format and classifier documents:

```bash
protein-fasta configured database.fasta proteins.parquet \
  --rules rules/uniprotkb.json \
  --rules rules/refseq.json \
  --classifiers rules/classifiers.json
```

Here each `--rules` document owns one format's detection expression and output columns;
`--classifiers` owns independent labels and removable decorations. The complete validated fields
are described above and in the packaged JSON Schemas.

Committed JSON Schemas for diagnostics, classifiers, header formats, enzymes, source preparation,
biological build, decoys, peptides, candidate review, UniProt, registries, and result evidence are
packaged under `protein_fasta/documents/_schema/`. `make schemas` regenerates them deterministically.
Loading names the invalid source and reports malformed JSON or model-validation errors before
runtime compilation.

## Build configuration

`DatabaseBuildProfileDocument` owns reusable naming, metadata, and diagnostic defaults.
`DatabaseBuildRequestDocument` owns per-run date, naming identity, destination, and optional
biological entrapment.
`resolve_database_build()` applies packaged profile, explicit profile, request, and typed CLI
precedence and returns an `EffectiveDatabaseBuildDocument` with resolved paths. Decoy parameters
are deliberately absent: `DecoyRequestDocument` controls a later operation over the biological
inventory.

The packaged FGCZ profile is ordinary JSON at
`documents/build_profiles/fgcz/profile.json`; copy it when a project needs authored defaults.
Pydantic field defaults remain a final schema fallback, not an invisible application settings
file. The effective request and final `DatabaseBuildResultDocument` are written beside the
biological FASTA. They do not contain decoy policy, registry rows, pair metrics, catalog selection,
installation, or GUI state.

The common build uses the packaged profile and authors its run request from CLI arguments. An
explicit reusable profile is consumed by the same command:

```bash
protein-fasta build protein-input.parquet \
  --output build --project 42261 --dbn 1 --description human
protein-fasta build protein-input.parquet \
  --request build/build.request.json --profile project-profile.json
```

The profile owns naming, metadata, and diagnostic defaults; the generated request owns this run's
output, date, and naming values. The effective document records their resolved combination.

The default metadata grammar constructs the first `aa|<dbname>|...` bookkeeping record with
`CRAPCRAPCRAP` and contaminant section markers with `MRECRAPCRAPCRAP`. These are configuration,
not special cases inside hashing or indexing.

`NamingDocument.allowed_dbname_fields` declares which substitutions its database-name templates
may use; the defaults are `project`, `dbn`, `description`, and `taxid`. Templates may omit any of
them, and absent values collapse through the configured separator. Unknown or attribute/index
expressions, missing filename products, unknown selected templates, and unsupported supplied name
fields are rejected when the Pydantic document loads rather than during a build.

## UniProt configuration

A catalog request selects reference proteomes by default. All proteomes and an explicit provider
query are different storage variants, so a query cannot conflict with an `all` switch. The common
first run authors the request from CLI arguments:

```bash
protein-fasta uniprot-catalog --output catalog
```

It writes this request inside `catalog/` before contacting UniProt:

```json
{
  "schema_version": "0.1",
  "selection": {
    "type": "reference"
  },
  "output_dir": ".",
  "timeout_seconds": 120.0
}
```

`schema_version` selects the request contract; `selection.type` chooses reference proteomes;
`output_dir` is relative to the request file; and `timeout_seconds` records the provider timeout.
Replay it with `protein-fasta uniprot-catalog --request catalog/uniprot-catalog.request.json`.

A download selects exactly one taxon or one proteome identifier and exactly one acquisition mode.
The common proteome-ID form starts directly:

```bash
protein-fasta uniprot-download UP000005640 reviewed --output human-reviewed.fasta
```

Taxonomy selection is an advanced authored request. Save this as `human-reviewed.request.json`:

```json
{
  "schema_version": "0.1",
  "selection": {
    "type": "taxid",
    "taxid": 9606
  },
  "acquisition": {
    "type": "swissprot"
  },
  "output_fasta": "human-reviewed.fasta",
  "timeout_seconds": 120.0
}
```

`selection.type` chooses taxonomy resolution and `taxid` supplies the positive NCBI taxonomy ID;
`acquisition.type` selects reviewed Swiss-Prot entries; `output_fasta` is relative to this request;
and `schema_version` and `timeout_seconds` have the meanings described above. Execute it with:

```bash
protein-fasta uniprot-download --request human-reviewed.request.json
```

Reviewed plus unreviewed changes `acquisition` to `{"type": "swissprot_trembl"}`;
canonical-per-gene uses `{"type": "one_seq_per_gene"}`. The corresponding direct aliases are
`canonical` and `opg`.

Use `{"type": "proteome_id", "proteome_id": "UP000005640"}` instead of the taxid member for
an explicit proteome. Runtime compilation creates one of two resolution behaviors and one of three
acquisition behaviors. Invalid cross-mode field combinations are rejected while loading.

Running `protein-fasta uniprot-download PROTEOME-ID MODE` writes the corresponding authored request
before acquisition; `--request PATH` selects explicit replay without guessing whether a positional
value is a proteome identifier or a file.

## Decoy and peptide configuration

Decoy strategies are separate members. Reverse has no ignored seed or digestion fields; shuffle
adds a seed; DecoyPYrat adds its collision-digestion policy. A peptide request similarly selects
one memory, SQLite, or DuckDB execution member with `workers` and `partition_size`. These passive
documents are compiled once at the workflow root, and every peptide executor returns the same
canonical peptide and mapping schemas.

Digestion policy and enzyme rules remain separate. The first selects an enzyme name, length range,
and missed-cleavage limit; the second gives that named enzyme a versioned `cleavage_pattern`:

```bash
protein-fasta digest database.fasta peptides.parquet \
  --config digestion.json \
  --rules enzymes/trypsin.json
```

In the enzyme JSON, `schema_version` selects the contract, `file_version` identifies the authored
revision, `name` must equal the digestion document's `enzyme`, and `cleavage_pattern` is the regular
expression compiled once before digestion.

The common forms author those documents before running:

```bash
protein-fasta decoy biological-inventory.parquet \
  --output search.fasta --method reverse
protein-fasta peptides search-inventory.parquet \
  --output peptide-products --enzyme trypsin
```

Direct decoy selection covers reverse and shuffle. Use the generated request beside each output as
the starting point for DecoyPYrat, custom seeds, collision-digestion policy, or alternate peptide
executor variants, then replay it with `--request PATH`.

## Registry configuration

`RegistryDocument` contains the creation backend, maximum FASTA size, full-detail entry limit,
metadata-only amino-acid sample size, optional minimum build date, overlap threshold, and the
naming/metadata grammars needed to interpret the collection. The FASTA directory and registry
path are operation arguments rather than hidden deployment defaults.

Registry JSON is reusable policy rather than an automatically authored run request. Supply it
beside the command that consumes it:

```bash
protein-fasta index fasta-directory registry.duckdb --config registry-policy.json
protein-fasta index-inventory search-inventory.parquet registry.duckdb \
  --config registry-policy.json
```

The configured backend controls creation. Reading dispatches from `.sqlite3` or `.duckdb`, so an
existing registry remains readable when a default changes. The registry records its schema,
normalization, hash, fingerprint, and diagnostic-rule versions. Any mismatch that changes stored
meaning requires a full reindex.

## Precursor settings

Use `protein-fasta precursors --config request.json --out products`. The producer resolves a profile first, then strict JSON, then explicit CLI values. A group of repeated CLI flags replaces its JSON list. Paths in JSON resolve relative to the document. The saved request uses absolute input paths. Replay with `--request` and a fresh output directory. The wheel includes the JSON Schema as `documents/_schema/precursor_request.schema.json`.

```json
{
  "schema_version": "0.1",
  "fasta": {"paths": ["proteins.fasta"], "kinds": ["target"]},
  "digestion": {"cut": "K*,R*,!*P", "missed_cleavages": 2, "met_excision": true},
  "peptides": {"min_length": 7, "max_length": 30},
  "modifications": {
    "fixed": [{"unimod": 4, "sites": "C"}],
    "variable": [{"unimod": 35, "sites": "M"}, {"unimod": 1, "sites": "*n"}],
    "max_variable_mods": 1
  },
  "precursors": {"charges": [2, 3], "min_mz": 390, "max_mz": 1010}
}
```

- `schema_version` selects the precursor inventory request. `fasta.paths` lists input files and `fasta.kinds` selects protein populations.
- `digestion.cut` defines eligible bonds. `digestion.missed_cleavages` limits internal cuts and `digestion.met_excision` enables an additional protein start.
- `peptides.min_length` and `peptides.max_length` count amino acids before adding modifications.
- Each rule in `modifications.fixed` or `modifications.variable` specifies a numeric `unimod` accession and eligible `sites`. `modifications.max_variable_mods` bounds the number of variable placements.
- `precursors.charges` lists the charge states. `precursors.min_mz` and `precursors.max_mz` delimit the observation window.

### Profiles

| Profile | Cleavage and length | Chemistry and charge |
|---|---|---|
| `default` | Trypsin, zero missed sites, 7–50 residues | No modifications, 2+ and 3+, unrestricted mass and m/z |
| `hye` | Trypsin, zero missed sites, 7–30 residues. Keep HUMAN, YEAST and ECOLI suffixes and exclude headers containing `Cont_` | Fixed C carbamidomethylation, 2+ and 3+, 390–1010 m/z |
| `mumdia` | Trypsin/P, two missed sites, 5–50 residues, initiator Met removal enabled | Fixed C carbamidomethylation, up to one M oxidation, 2+ and 3+ |

All profiles select targets by default. `fasta.kinds` can include existing contaminant, decoy or entrapment records, using the package classifiers. This command generates no new decoys. Duplicate accessions retain distinct record identifiers. Use `fasta.taxa` to filter the suffix of the first FASTA token and `fasta.exclude_header` for literal exclusion strings. A terminal stop is removed during normalization. Spans containing any character outside the 20 standard residues are excluded and counted.

### Enzyme and modification rules

Choose a preset with `--enzyme` or specify the actual bond pairs with `--cut`. The default trypsin rule `K*,R*,!*P` permits cleavage after K or R except before P. `trypsin_p` includes those bonds. Other presets are `lys_c`, `lys_n`, `arg_c`, `asp_n`, `glu_c` and `chymotrypsin`. An empty cut keeps the whole sequence subject to length and Met rules. `--cut '**'` allows cleavage at each bond, subject to the missed-cleavage count. `--specificity non-specific` instead enumerates all allowed lengths and records zero missed sites. `--specificity semi` requires at least one specific terminus. The new command allows missed counts above two. The existing `digest` settings remain unchanged.

Repeat `--fixed-mod` or `--var-mod` with `UniMod:id,mass,sites`. Use uppercase residues, `n` or `c` for peptide termini, and `*n` or `*c` for protein termini. Quote wildcards. `--met-excision` preserves the intact protein and adds a mature N-terminus immediately after its initial methionine. Length is tested independently for both. Terminal rules apply per occurrence before deduplication. Fixed modifications and Met loss do not consume variable sites. Conflicts at a single site are errors.

The wheel contains the complete [UniMod XML snapshot](https://www.unimod.org/downloads.html), including hidden entries. The loader verifies its SHA-256 digest locally. New inventories record that digest in the mass-table identifier. Old `monoisotopic-unimod-1` inventories remain readable. Choose an exact title or numeric accession on the command line and supply a mass delta in Da within 0.00001 of the catalogue value. JSON rules use numeric accessions. For example, `--fixed-mod 'TMT6plex,229.162932,nK'` labels the peptide N-terminus and lysines. A residue with a terminal specificity must also occur at the correct terminus. Protein position restrictions apply during FASTA expansion. A standalone ion without protein provenance can establish only whether the placement is possible.

This release contains 1,560 accessions and 2,826 specificities. The latest entry update in the snapshot is 17 February 2026. The original XML, copyright notice and Design Science License ship with the package. Run `protein-fasta unimod` for JSON including all placements, or pass a title or ID. Catalogue coverage and peptide syntax are separate. The converter handles localized linear ions, one group per residue or terminal slot. Cross-linked pairs, unknown mass shifts, ambiguous localization and mixtures are outside this representation.

Optionally pass `--check-model` for each requested model or set `"check_models": ["deeplc", "alphapeptdeep"]` in the precursor request. The [22 model profiles](https://github.com/wolski/peptide-predictors/tree/3d453d04d6777224ed4aac9699114d1a9741525e) check eligible modification sites, required carbamidomethylation and Chronologer cyclization. They use the intersection of adapter placements and UniMod chemistry. The predictor still checks charge, length, acquisition settings and weight availability. A failure stops publication. Omitting these options leaves chemistry independent of inference.

- `--var-mods` limits variable assignments per form. The default is one. The zero-variable form is included.
- `--var-combinations` stops higher occupancies once one positive occupancy level reaches the threshold. `--no-cut-after-mod UniMod:1` excludes that variable assignment on the last residue at a true enzymatic cut.
- `--max-forms` defaults to 10,000 per stripped sequence. `--max-precursors` optionally bounds all candidate ions before mass or m/z filtering. Exceeding either budget fails the run without publishing a partial dataset.
- `--min-mass-da` and `--max-mass-da` filter modified neutral mass including water. Supply both `--min-pr-charge` and `--max-pr-charge` for an inclusive range, or use explicit JSON charges. `--min-pr-mz` and `--max-pr-mz` filter the protonated precursor. All intervals include their endpoints.

These settings follow familiar [DIA-NN syntax](https://github.com/vdemichev/DiaNN/blob/master/README.md). Individual profiles and limits describe this implementation. Exact DIA-NN equivalence has not been established.
