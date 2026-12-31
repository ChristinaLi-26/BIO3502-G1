# BIO3502-G1

Neuroimmune and postsynaptic gene expression in Alzheimer's and Huntington's disease (GEO GSE33000).

## Layout

| Folder | Content |
|---|---|
| `data/` | original dataset and gene sets |
| `scripts/` | source code, numbered in running order |
| `report/` | report sections |
| `output/` | created by the scripts, not stored in git |

## Data

| File in `data/` | Source |
|---|---|
| `GSE33000_series_matrix.txt.gz` | [download](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33000/matrix/GSE33000_series_matrix.txt.gz). About 112 MB, too large for GitHub |
| `GPL4372_annotation.tsv` | platform annotation table from the GEO GPL4372 record |
| `GSM1423826_sample_record.txt` | one GEO sample record, used for a validity check |
| `gene_sets.gmt` | two MSigDB GO Biological Process sets, Entrez IDs |

## Run

From the repository root:

    python scripts/00_check_sample_record.py
    python scripts/01_prepare_data.py
    Rscript scripts/02_descriptive_statistics.R
    Rscript scripts/03_preprocessing.R

Needs Python 3 (standard library only), R and `ggplot2`. `output/model_ready.csv` is the input for model fitting.

## Contributions

| Member | Work | Scripts |
|---|---|---|
| Yuexuan Li | data processing for Milestones 1, 3 and 4 | `00` to `03` |
| Yixin Ding | | |
| Yichuan Xiong | | |

## Adding your code

1. Put your script in `scripts/` with the next number, for example `04_models.R`.
2. Read inputs from `data/` or `output/`, using paths relative to the repository root.
3. Write results to `output/`.
4. Add your script to the Run list and your row in Contributions.
