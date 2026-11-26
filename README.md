# ProtGPS analysis of coding de novo variants in SPARK

The code retains the original calculations. Edits are limited to privacy cleanup and small execution fixes: matching intermediate filenames, correcting launch/import paths after moving files, removing notebook-only `pwd` expressions, and removing unused diagnostics. No model, threshold, sequence-generation, or statistical-test method was changed. `Preprint_figures.py` is the current publication figure script.

## Folder contents

```text
scripts/
  sequence_preparation/   Reference/variant coding sequences and standalone translation
  quality_control/       Sequence and translation checks
  prediction/            ProtGPS inference and participant-group mapping
  analysis/              Current publication figures
exploratory/
  prior_analysis/        Earlier analyses and gene filtering
  model_examples/        Example ProtGPS inference code
  debugging/             Historical notebook diagnostics
  prototypes/            Early prototypes and small examples
slurm/                   Original cluster launchers with corrected script locations
README.md
```

## Before running

Use the original server Python environment and matching upstream ProtGPS installation, ESM files, model checkpoint, and model arguments. Those files and controlled study inputs are not included. Core dependencies include numpy, pandas, matplotlib, scipy, statsmodels, biotite, pysam, tqdm, torch, and the upstream protgps package. Historical analyses also use seaborn and, for Wasserstein experiments, POT (`ot`). Package versions must match the original environment; this export does not contain its environment file.

Replace the neutral example paths in `ReadingVcf.py` with the hg38 FASTA, GENCODE v47 basic GTF, and annotated variant input. The input called a VCF in this script is an annotated VEP-style tab-separated table with fields such as `Uploaded_variation`, `Gene`, `Allele`, and `Consequence`; a raw standard VCF is not interchangeable with it.

In `seq_to_protgps.py`, configure `PROTGPS_PARENT_DIR`, `pickle_path`, and `diagnosis_path`. The last two point to authorized variant-to-participant mappings and participant metadata. Configure the same two mapping inputs in `mapping_subjects.py` only if running it separately.

Run the commands below from this repository's root folder. Intermediate CSVs are read and written in the current working directory. Keep that directory private when working with secured inputs.

## 1. Prepare reference and variant coding sequences

```bash
python scripts/sequence_preparation/ReadingVcf.py
```

`ReadingVcf.py` reads the annotated variants, genome, and transcript annotation; obtains reference and altered coding sequences for the transcript entries; and writes `dna_sequence_variants.csv`. It also retains its original diagnostic CSV output.

## 2. Optional standalone translation and QC

```bash
python scripts/sequence_preparation/AminoAcidify.py
python scripts/quality_control/SanityChecker.py
```

`AminoAcidify.py` reads `dna_sequence_variants.csv`, translates sequences, and writes `amino_acid_variants.csv` with validation flags. It also writes its original diagnostic subset. `SanityChecker.py` reads that translation table and writes rows failing the retained validation checks to `TEST_721.csv`.

These are optional checks. The combined prediction script below performs its own translation and reads the DNA table directly.

## 3. Generate ProtGPS predictions and map participant groups

```bash
python scripts/prediction/seq_to_protgps.py
```

`seq_to_protgps.py` reads `dna_sequence_variants.csv`, translates the sequences, runs ProtGPS for reference and variant proteins, and writes scores for all 12 compartments to `condensates_final.csv`. It then adds `spid` and `asd` fields using the controlled mapping inputs and writes `condensates_final_WITH_SPID.csv`.

`mapping_subjects.py` performs just the mapping step for an existing `condensates_final.csv`:

```bash
python scripts/prediction/mapping_subjects.py
```

Do not run this as an additional required step after the combined script; the combined script already produces the mapped table.

## 4. Generate publication figures

```bash
python scripts/analysis/Preprint_figures.py --input condensates_final_WITH_SPID.csv --output preprint_figures_v4
```

`Preprint_figures.py` reads the original prediction-score table, summarizes consequences and higher-effect entries, compares probands with siblings using the retained signed Welch tests and Benjamini-Hochberg correction, and exports main panels, all 12 compartment plots, and summary tables. The higher-effect threshold is a maximum absolute prediction difference strictly greater than 0.5 by default.

To regenerate panels from the existing manuscript prediction table, pass that exact table instead of generating new predictions:

```bash
python scripts/analysis/Preprint_figures.py --input /path/to/private/condensates_final_WITH_SPID_0721.csv --output preprint_figures_v4
```

## Slurm launchers

Submit these from the repository root after activating the original environment. Cluster resource settings remain the original site-specific settings.

| Launcher | Runs |
| --- | --- |
| `slurm/sbatchexample.sh` | `ReadingVcf.py` |
| `slurm/sbatch_acidify.sh` | `AminoAcidify.py` |
| `slurm/sbatch_sanity.sh` | `SanityChecker.py` |
| `slurm/pipeline.sh` | `seq_to_protgps.py` only; it does not run all stages |

## Exploratory code

These files are reference material.

| File | Purpose and execution notes |
| --- | --- |
| `prior_analysis/Analysis_general.ipynb.py` | Earlier consequence/compartment comparisons and plots. Missing `difference` and `inner_gap` definitions remain; the absolute/non-absolute tables also share a DataFrame. |
| `prior_analysis/Count_Figures_by_variant.ipynb.py` | Earlier group-stratified consequence and compartment summaries. Assumes both groups are present in each selected subset and shares the absolute/non-absolute table object. |
| `prior_analysis/Count_Figures_by_variant copy.ipynb.py` | Duplicate historical export of that analysis. |
| `prior_analysis/HumanBaseGeneFiltering.ipynb.py` | Gene filtering and derived gene lists for further analyses. Requires the expected gene and participant columns. |
| `model_examples/Predict.py` and `Predict.ipynb.py` | Example inference on demonstration protein sequences; require the matching model setup. |
| `debugging/debugger.ipynb.py` | Historical pipeline diagnostics. Functions/model setup appear after their first uses, and some checks use a specific dataset row. |
| `prototypes/seqConvert.py` | Small synthetic sequence-translation example. |
| `prototypes/remote_test.py` | Working-directory check. |

## Validation and data handling

SPARK inputs are controlled through SFARI Base. This folder contains source code and this README only. Internal account paths and notification emails have been removed, and participant-level diagnostic printing/previews have been disabled. Normal participant-linked CSVs and exploratory gene-list outputs are still generated when the code runs; do not include those outputs in a public upload without a separate sharing review.
