# Verifying precursor interoperability

Run from the repository root with the CLI and development extras installed. The [permanent tests](../../tests/test_engine_chemistry.py) use frozen upstream observations, so the default suite needs neither external checkouts nor network access. The commands below regenerate observations independently. Compare with the checked-in fixtures before updating them.

## MuMDIA digestion

[MuMDIA 17143ee2](https://github.com/CompOmics/MuMDIA/tree/17143ee2dee9ebdd61f4a7fd86a559dab7066bf7) supplies the eight enzyme definitions, residue validation and full, semi-specific and non-specific span functions. The harness compiles those functions directly from Git objects using rustc. It supplies input/output and the configuration fields they read. It does not execute the search engine or generate spectra.

```sh
python benchmarks/engines/mumdia.py "$MUMDIA" > /tmp/spans.json
diff -u tests/fixtures/engines/spans.json /tmp/spans.json
```

The digest of 4,536 result lines covers 12 proteins, eight standard presets, two custom rules, non-specific windows, zero through two missed cuts, three length ranges and both initiator methionine policies. Compare **distinct intervals**. Upstream emits duplicates when an initiator Met is removed at an existing cleavage site. Use `--specificity non-specific` for the upstream all-bond mode. In DIA-NN-style `--cut '**'`, the missed-cleavage limit still applies.

## Native modification readers

Use a Python interpreter with MuMDIA's helper dependencies and a Julia executable. The harness runs the pinned MuMDIA `to_proforma` importer and the [Pioneer fork's Julia tuple parser](https://github.com/wolski/Pioneer.jl/blob/cd89324bd14d385fbc7279dab8d732f6ade8c8a8/src/Routines/BuildSpecLib/chronologer/pair_decoys.jl). Neither requires a model. Each TSV line holds numeric ProForma, DIA-NN, stripped sequence, Pioneer tuples and MuMDIA's named form. The 74 cases cover all 36 MuMDIA accessions at every offered residue, an unmodified peptide and a simultaneous N-terminal and first-residue modification.

```sh
python benchmarks/engines/readers.py "$MUMDIA" "$PIONEER" "$MUMDIA_PYTHON" "$JULIA" > /tmp/readers.tsv
diff -u tests/fixtures/engines/readers.tsv /tmp/readers.tsv
pytest -q tests/test_engine_chemistry.py
```

## DIA-NN 2.7.0

The [DIA-NN fixture](../../tests/fixtures/engines/diann_270.tsv) contains the 16 first-fragment records for three selected sequences from an archived 2.7.0 library. It preserves the native m/z, peptide and charge columns. The archive had SHA-256 `4f794016ee09ece082a31fc4d8a4bb837371e6ceab73783ca2b4304c7db83d11`. The source FASTA had SHA-256 `1e5d719e5cdf474a3fff9c3f018256bdd7f5d4e6ea9227b914a874b500777ca2`. These data and a matching manifest are required for an optional full comparison. No network or new prediction is needed.

```sh
python benchmarks/engines/diann.py "$PB_HY"
```

The comparator reads the command and hashes from `libraries/diann/2.7.0/manifest.json`, uses the recorded FASTA under `fasta/` and includes all input populations. The archive uses Trypsin/P, one missed cut, Met excision, length 7–30, charges 2–4, fixed carbamidomethyl C and up to one oxidation on M. The comparison uses a 300–1800 m/z window. It tests round-trip encoding separately from digestion. Selenocysteine can be decoded, while the FASTA path filters non-standard residues. The script counts ambiguous X separately. It checks both set differences and an absolute mass-to-charge tolerance of 0.0001.

For a new experiment use the [38 launcher](diann38.sh). It requires the already installed DIA-NN 2.7.0 image. It creates a new scratch directory, records its image ID and arguments, and runs native digestion, prediction and conversion with Docker networking disabled. The eight cases include custom cuts, missed cleavages, semi-specific and non-specific digestion, phospho and protein-terminal acetylation. Compare the resulting directory with the same Python script. A nonzero status indicates an incomplete run or disagreement and should be investigated. Retain the source files and logs.

```sh
ssh -l wolski 38 'bash -s' < benchmarks/engines/diann38.sh
python benchmarks/engines/diann.py "$PANEL_DIRECTORY"
```

This comparison measures target precursor chemistry. It makes no claim about fragment quality, decoy equivalence or identification sensitivity.
