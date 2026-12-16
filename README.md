![ASFate — Predict microbial enrichment in activated sludge from genome FASTA files or a KO presence–absence matrix](docs/assets/banner.svg)

**ASFate** is a computational pipeline developed to predict microbial enrichment potential in activated sludge (AS) from genome-encoded functional profiles. It enables large-scale screening of microbial genomic resources before experimental inoculation, facilitating candidate selection for bioaugmentation and synthetic community assembly.

**[Interactive guide](https://sulfurlab.github.io/ASFate/)** · [Download v0.1.0](https://github.com/sulfurlab/ASFate/raw/refs/heads/main/docs/downloads/ASFate-0.1.0.zip) · [Quick start](#quick-start) · [Workflow](#workflow) · [KO matrix](#ko-matrix) · [Genome FASTA](#genome-fasta) · [Results](#results) · [Verification](#verification) · [Model details](MODEL.md)

## Quick start

Download and extract the [source ZIP](https://github.com/sulfurlab/ASFate/archive/refs/heads/main.zip). Open a terminal in the folder containing `pyproject.toml` and use a clean Python 3.10–3.12 environment. The included example needs only NumPy, which the installer brings in automatically. It runs without a reference database.

```bash
python -m pip install .
asfate self-test
asfate predict -i examples/example_sparse_KO.tsv.gz -o demo
```

The self-test compares 767 profiles with stored predictions. The last command writes three rows to `demo/predictions.tsv`. Scores below are rounded to four decimal places.

| Genome_ID | P_Enriched | Predicted_class |
| --- | ---: | --- |
| SRR14234131.26 | 0.0047 | Loss |
| SMAG_9384 | 0.9603 | Enriched |
| SRR30424995.2 | 0.2676 | Uncertain |

**Why is the last genome Uncertain?** The score favors Loss. Its class confidence is 1 − 0.2676 = 0.7324, below the required 0.80. Its nearest Loss reference is close enough (distance 0.3031). Both checks must pass. Look in `demo/prediction_details.tsv` for the reason behind each label.

## Workflow

![FASTA assemblies go through protein prediction and KO annotation. Existing KO matrices enter directly at alignment. A calibrated RBF SVM scores 10,117 binary KOs and screens the resulting calls.](docs/assets/workflow.svg)

| Starting data | Platform | What you need |
| --- | --- | --- |
| [Binary KO matrix](#ko-matrix) | Linux or Windows | The base installation above |
| [Genome assemblies](#genome-fasta) | Linux | FASTA dependencies and a local KOfam reference |

All predictions run locally. The frozen radial basis function support vector machine (RBF SVM) uses **10,117 binary KO features**. It requires no taxonomy, abundance data or treatment plant metadata.

## KO matrix

**1. Prepare your file.** Use a TSV or CSV file, optionally gzipped. Put a unique genome ID in the first column and KO identifiers in the header. The following extract shows the first four of 1,405 supplied KO columns from the [bundled example](examples/example_sparse_KO.tsv.gz).

```tsv
Genome_ID	K00003	K00012	K00013	K00024
SRR14234131.26	0	1	0	1
SMAG_9384	1	1	1	1
SRR30424995.2	0	1	0	1
```

Use `1` for a detected KO and `0` for an assessed KO with no hit. Omit a KO only if you screened every genome for it and found no hits. **Never treat incomplete annotation as absence.** ASFate rejects blank cells, `NA`, nonbinary values and duplicate genome IDs.

**2. Predict.** Replace `genomes_KO01.tsv` with your file. Choose a new or empty output directory.

```bash
asfate predict -i genomes_KO01.tsv -o matrix_results
```

ASFate detects transposed matrices, reorders KOs, merges repeated KOs by logical OR, ignores extra valid KO IDs and fills omitted model KOs with zero. If needed, specify `--orientation rows` or `--orientation columns` for the genome axis. Review the alignment in `matrix_results/run.json`.

**3. Check a full matrix.** Add `--strict-ko` to require all 10,117 model KOs explicitly. The full example below gives the same scores and labels as the quick start. The compact example omits 8,712 all-zero columns.

```bash
asfate predict -i examples/example_KO.tsv.gz -o full_demo --strict-ko
```

## Genome FASTA

### Set up once on Linux

Use Python 3.11 and install the FASTA extra from the source folder. The setup script uses `curl` to download about 3.1 GB of compressed KOfam references. Choose a new reference directory. The ZIP contains the predictor and example KO matrices. Supply your own assemblies.

```bash
python -m pip install '.[fasta]'
bash scripts/prepare_reference.sh ./asfate_reference
```

In each new shell, set the reference path and verify its contents. The command below assumes you are in the ASFate source folder.

```bash
export ASFATE_DB="$PWD/asfate_reference"
asfate check-db --strict-db
```

<details>
<summary>Use previously downloaded KOfam archives</summary>

Place the 2025-08-01 KO list and profiles in `base/` and the 2026-10-01 profiles in `updates/`. The second archive provides K10944 and K28504. Replace the download script with this command, then set `ASFATE_DB` and run the check above.

```bash
asfate prepare-db --ko-list base/ko_list.gz --profiles base/profiles.tar.gz --updates updates/profiles.tar.gz -o asfate_reference
```

For an existing split installation, supply `--db` for the base reference and `--markers` for the two updated profiles. See [MODEL.md](MODEL.md) for the original archive links and annotation protocol.

</details>

### Run one genome

Put all contigs of one nucleotide assembly in a single file. Replace `isolate.fasta` with its path. Raw reads, protein FASTA and unbinned metagenomes are unsuitable.

```bash
asfate predict -i isolate.fasta -o isolate_results -t 8 --strict-db
```

### Run a directory of genomes

Put one genome per file in `genomes/`. Supported suffixes are `.fasta`, `.fa`, `.fna` and `.fas`, optionally followed by `.gz`. The filename stem becomes the genome ID. Use distinct stems. ASFate reads only the top directory.

```bash
asfate predict -i genomes/ -o batch_results -t 16 --strict-db
```

The `-t` option sets the number of HMM search threads. ASFate uses Prodigal when available and otherwise uses Pyrodigal. To reproduce the original caller, put Prodigal on your PATH and add `--gene-caller prodigal`. PyKofamSearch applies the KO thresholds. Review the recorded caller in `run.json` and inspect `genome_qc.tsv` before interpreting a run.

To check the matrix route on the same genomes, reuse the saved profiles. This skips the annotation step.

```bash
asfate predict -i batch_results/KO_matrix.tsv.gz -o replay --strict-ko
```

## Results

Use **`Predicted_class`** for screening. `P_Enriched` is the calibrated score for Enriched. The diagnostic `Hard_class_0p5` assigns Enriched at a score of at least 0.5 and Loss otherwise. ASFate then checks class confidence and the Jaccard distance to the closest training profile in the provisional class.

| Final label | Required class confidence | Maximum Jaccard distance |
| --- | --- | ---: |
| Enriched | P_Enriched ≥ 0.80 | 0.5836 |
| Loss | 1 − P_Enriched ≥ 0.80 | 0.5931 |
| Uncertain | Either check fails | — |

The displayed distances are rounded. The [model specification](MODEL.md) gives exact limits. Check `Low_probability` and `Outside_reference_distance` to identify failed checks. A value of 1 flags a failure.

| Output file | What to inspect |
| --- | --- |
| `predictions.tsv` | Genome ID, Enriched score and final label |
| `prediction_details.tsv` | Confidence, distances, flags, nearest reference and model version |
| `KO_matrix.tsv.gz` | Aligned matrix for reuse |
| `run.json` | Input mode, alignment, provenance and checksums |
| `genome_qc.tsv` | Contig, protein and KO counts plus file checksums, FASTA only |

**Interpretation.** Enriched indicates a genomic tendency toward relative enrichment in activated sludge compared with influent. Loss reflects a tendency toward nondetection in sludge. Uncertain marks a withheld call. These predictions cannot establish a particular plant’s outcome, cell death, metabolic activity or pollutant removal.

## Verification

ASFate 0.1.0 includes model **2026.12.05.1**, the 154-plant checkpoint trained on 3,069 metagenome-assembled genomes (MAGs). The 134-plant fit used for the separate 20-plant validation has its own performance estimates.

A Linux reproducibility check started with 100 assemblies stratified by previous call (34 Enriched, 33 Loss and 33 Uncertain). All 1,011,700 KO entries and all 100 final labels matched the stored results. This checks the implementation. It does not estimate field accuracy or class prevalence.

```bash
python -m unittest discover -s tests -v
```

For the optional FASTA round trip, set `ASFATE_TEST_GENOMES` to your assembly file or directory and `ASFATE_DB` to the prepared reference. The test compares both input routes.

## Troubleshooting

- **Command unavailable** — activate the installation environment or replace `asfate` with `python -m asfate`.
- **Output directory already populated** — choose a new path for `-o`. Keep existing results for comparison.
- **Missing or invalid KOs** — check headers, annotation coverage and file delimiters. Inspect all-zero rows before using their predictions.
- **Reference check failed** — check `ASFATE_DB` and verify the releases in [MODEL.md](MODEL.md). Matrix input skips KOfam setup.
