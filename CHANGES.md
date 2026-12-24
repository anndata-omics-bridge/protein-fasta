# Changes

## Unreleased

- Added offline precursor enumeration, replayable settings, origin-aware ProForma Parquet and library-specific precursor fields through the CLI.

- Precursor conversion now checks dataset integrity, preserves metadata precision, validates prior library columns and refuses concurrent overwrites. Empty FASTA inputs are reported individually.

## Releases

- 2026-11-21: 0.3.2: releases the documentation and build changes since 0.3.1: `uv.lock` no longer committed, ruff and pyright pinned exactly, siblings import `protein_fasta.api`, docs list the 25 subcommands and the `uniprot` extra; no code change.

- 2026-10-05: `uv.lock` is no longer committed: `make sync` and CI resolve the environment from `pyproject.toml`, `make check` drops `uv lock --check`, CI caches by `pyproject.toml`, and the dev group pins `ruff==0.16.10` and `pyright==1.1.414` so lint and type results stay stable.

- 2026-10-05: README shows the Zenodo DOI badge, linking the concept DOI that resolves to the latest archived release, and the PyPI version badge.

- 2026-10-05: 0.3.1: new `CITATION.cff` with the author's ORCID, so the Zenodo archive of each GitHub release carries complete citation metadata and a DOI.

- 2026-10-04: PyPI release setup: `.github/workflows/publish.yml` builds and checks the distributions, then publishes to PyPI through trusted publishing for a published GitHub release tagged `v<version>`; a manual run only builds and checks. README links point at the documentation site so they resolve on PyPI, and `pyproject.toml` adds keywords, classifiers and the documentation URL.

- 2026-10-04: `protein_fasta.api`, the module other anndata_bridge packages import, holds what apb-fasta uses: `ProteinDatabase`, `ProteinFormat`, `refseq`, `uniprotkb`, `peptide_property_frame`, `PeptideProperties`. Record, diagnostic, hashing and digestion functions are imported from their owning modules. Those functions and the frame readers drop the `/` and `*` signature markers; every call that worked before still works.

- 2026-10-03: `ProteinDatabase.write_parquet(paths, target)` and the `database` command store a parsed protein frame; `parse((target,))` reads it back instead of the FASTA files, about 70 times faster on ProteoBench's 2.84 M-entry entrapment FASTA. The file records its format and classifier versions, and `parse` refuses it under another configuration.

- 2026-10-03: The built-in classifiers add `is_entrapment`, flagging ProteoBench's `sp|<peptide>_p_target|…` entrapment entries; classifier document version 4.

- 2026-10-03: The frame reader parses records with Polars instead of a per-line Python loop, with identical output; about twice as fast on large FASTAs.

- 2026-10-02: Added `peptide_property_frame(sequences)` (`protein_fasta.peptide_frame`, `frame` extra): one Polars row per peptide with length, average molecular weight, isoelectric point, Kyte-Doolittle hydrophobicity, instability and Boman indices, charge at pH 7, predicted reversed-phase retention time, missed cleavages, proline count, C-terminal residue, and Cys/Met/Trp, N-terminal Q/E or Cys, NG and DP flags. The backend-free `analytics.peptide_properties.peptide_properties(sequence)` computes one row. Physicochemical values reproduce the R package Peptides defaults; the retention time reproduces Pyteomics `achrom.calculate_RT` with the Goloborodko et al. (2010) C18 coefficients. A sequence with a residue outside the 20 standard amino acids, such as selenocysteine `U`, gets null properties.

- 2026-10-02: The built-in contaminant classifier flags and peels the `Cont_` accession marker of `sp|Cont_…` / `tr|Cont_…` headers, as in ProteoBench's FASTAs: `sp|Cont_P00722|BGAL_ECOLI` has accession `P00722` and `is_contaminant`. A removable prefix or suffix pattern may name a group `keep`, which peeling retains.

- 2026-10-02: UniProtKB detection accepts headers without a description, such as ProteoBench's `sp|Q495M9|USH1G_HUMAN`; `protein_name` moves from required to optional enrichment and is null there. Previously such files matched no format, so every UniProt column was null.

- 2026-09-03: Added the application-level `ProteinDatabase(uniprotkb, refseq)` API. Construction
  selects public FASTA format profiles while keeping built-in document loading and compilation
  internal; `parse(paths)` returns one configured row-wise Polars frame with stable source paths,
  checksums, source ordinals, and record ordinals.

- 2026-08-31: Internalized the generation-only portion of `fdr_benchmark`: seeded whole-protein
  shuffle, DecoyPYrat, shuffled-peptide entrapment, foreign-species entrapment, and their
  collision/digestion helpers. Removed the private Git dependency, optional `generation` extra,
  and split public quality gate. Existing `protein_fasta` request/result models, FASTA I/O, and
  CLI remain the sole public boundary; FDP evaluation and FDP tables were deliberately excluded.
  Added upstream scientific characterization, a reviewed FDRBench reference fixture, and Apache
  2.0 source attribution in the shipped distribution.

- 2026-08-30: Kept the credential-free public type-check aligned with the 0.3 runtime-module
  locations, so public CI excludes only the two private advanced-generation adapters.

- 2026-08-30: Bumped the package to 0.3.0 for the breaking removal of the legacy combined-build
  types and `build/` import paths.

- 2026-08-30: Removed the peptide runtime's dependency on registry storage. Spill executors now
  exercise a peptide-owned partition-workspace capability; the root peptide workflow adapts the
  existing SQLite or DuckDB registry connection to that capability.

- 2026-08-30: Began the final database-runtime cutover. Decoy and entrapment strategy documents now
  compile once at root boundaries into schema-independent runtime behavior; database naming and
  metadata have explicit runtime values; biological build results no longer contain decoy fields;
  and in-memory target, contaminant, and foreign sources use the same canonical protein-input
  preparation as file requests. Removed the superseded `build/` implementation tree.

- 2026-08-30: Made request-driven Cyclopts workflows direct-first. Common CLI arguments now author
  a validated non-overwriting `*.request.json` before computation; `--request` explicitly replays
  it and `--output` redirects replay products. Added explicit diagnostic and enzyme-rule CLI paths,
  request/replay coverage across all workflows, and contextual executable documentation that
  introduces and explains each JSON beside its consuming command.

- 2026-08-28: Added a credential-free public Quality gate that checks every public capability while
  leaving only the private `fdr_benchmark` algorithm adapters to the full generation gate. Moved
  entrapment peptide-pair evidence and stable TSV serialization behind a dependency-free
  `protein_fasta` runtime type so biological builds and downstream consumers no longer leak the
  optional package's data model.

- 2026-08-28: Completed the staged protein and peptide workflow API. Added immutable UniProt
  catalog snapshots and all three acquisition modes; canonical protein-input, biological,
  search, peptide, mapping, comparison, entrapment-pair, candidate, and decoy-report artifacts;
  SQLite/DuckDB inventory indexing; and matching Cyclopts commands. Biological `build` and
  subsequent `decoy` are independent replayable operations. Added a validated in-memory Polars
  build adapter that persists its replay input and delegates to the artifact build path. Moved
  the reusable UniProt, candidate, peptide, decoy-diagnostic, and derived-entrapment workflows
  out of `fasta_gen`. Reworked the documentation around portrait use-case workflows and an
  executable 50-entry UniProtKB/RefSeq/mixed/contaminant walkthrough.

- 2026-08-28: Made empty registry neighbourhoods portable: an empty database-id selection now
  compiles to a false predicate instead of `IN ()`, which SQLite accepted but DuckDB rejected.
  Added cross-backend coverage for the empty selection.

- 2026-08-28: Declared `license-files`, without which uv_build shipped wheels carrying no licence
  text even though the repository had a `LICENSE` file.

- 2026-08-28: Added the build workflow API: packaged or explicit profile JSON resolves with a
  per-run request and typed CLI overrides into a replayable effective request, then
  `run_database_build()` writes the effective JSON before source reading and a typed result JSON
  after completion. The result records relative checksummed artifacts, complete length/amino-acid
  summaries, reconciled counts, normalization, and biological-generation evidence.
  `protein-fasta build` produces only the biological database; `protein-fasta decoy` consumes
  that database's inventory afterward. Every workflow build also writes a final-order
  protein inventory Parquet with raw headers, normalized fields, operational kinds, contaminant
  blocks, sequence hashes, and generation labels. Added portrait workflow and class diagrams
  before the implementation documentation.

- 2026-08-28: Corrected the recursive `build/` ignore rule that excluded the database-build
  implementation and its tests from Git. Moved the tests to the discoverable `tests/database_build/`
  capability folder, added direct shuffled/foreign entrapment assembly coverage, and closed the raw
  SQLite connection used by the old-schema test. Kept ordinary reverse-decoy builds in the base/CLI
  installation while isolating shuffle, DecoyPYrat, and entrapment adapters behind the explicit
  `generation` extra with actionable missing-extra errors.

- 2026-08-28: Added `table --checksums` with per-row normalized `sequence_hash` and versioned
  `id_sequence_fingerprint` columns, and demonstrated the concise export in the executable
  walkthrough.

- 2026-08-28: Exposed the amino-acid counts and percentages already computed by the streaming FASTA
  summary in the `diagnostics` CLI report and executable walkthrough.

- 2026-08-27: Changed automatic and configured frame parsing to enrich each row accepted by exactly
  one format while preserving unmatched rows with null parser fields. Added separately named strict
  Python readers and `--strict` CLI options for the whole-file-or-base-schema contract. Expanded the
  executable walkthrough with mixed UniProtKB/RefSeq and stacked `REV_`/`CON__` examples.

- 2026-08-27: Moved the documentation build to Zensical and added an executable shell walkthrough
  that runs every Cyclopts command against deterministic FASTA fixtures, captures its output, and
  fails the docs build on CLI drift without requiring Quarto or Jupyter.

- 2026-08-27: Moved reusable FASTA database construction and registry ownership from `fasta_gen`:
  configured tryptic digestion, BLAKE2b-128 protein/peptide hashes, non-security MD5 file
  checksums, naming, `aa|` metadata and contaminant markers, decoy/entrapment generation,
  deterministic assembly, registry schema 11, SQLite/DuckDB backends, indexing, materialized pair
  metrics, comparison fingerprints, exports, and clustering. Added Pydantic build/registry JSON
  documents and the single-word Cyclopts commands `digest`, `checksum`, `build`, `index`,
  `registry`, `compare`, `pairs`, and `cluster`. Build commands emit a reproducibility manifest.

- 2026-08-27: Added the single-word Cyclopts commands `basic`, `table`, `configured`, `formats`, and
  `diagnostics` for table export and reporting. CSV, TSV, XLSX, and Parquet protein tables support
  `--no-sequence`. Added
  `ProteinDiagnosticsSummary`, its streaming aggregation function, and an aggregate diagnostic CLI
  report. Expanded the maintained API, configuration, CLI, architecture, and benchmark
  documentation to cover the complete 0.2 design.

- 2026-08-27: Limited the packaged entry-classifier rules to broadly used decoy and contaminant
  decorations. FGCZ-specific `aa|`, `sp|Cont_`, `zh|C...`, and `_p_target` conventions remain
  solely in `fasta_gen`'s application JSON. Added direct UniProtKB/RefSeq non-overlap and mixed-file
  fallback coverage, and made wheel smoke tests bypass stale isolated-environment caches so they
  always exercise the artifact just built.

- 2026-08-26: Replaced the prototype header/entry-kind API with minimal `ProteinRecord` and
  compositional `ProteinDiagnostics` products; made normalization fixed; moved namespace,
  classification, and extraction policy into strict versioned JSON documents; added exact base and
  homogeneous UniProtKB/RefSeq Polars frames, generic writing, streaming summaries, packaged JSON
  Schemas, and directed import contracts.
- 2026-08-25: Created the shared protein-FASTA package with streaming compressed input, header
  interpretation, identifier classification, pattern resolution, and sequence validation.
