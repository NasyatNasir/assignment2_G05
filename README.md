# Expression Analysis Toolkit (SECB3203 Assignment 2)

This README lets a stranger install, run and test the project with the exact commands below.
All data are synthetic teaching data, not experimental data.

## Group

- Group ID: G05
- Members: Muhammad Nasyat bin Muhammad Nasir (A24CS0141), Mohamad Asyik Illahi bin Nasruddin (A24CS0113), Yaaswiny Abbiramavally Thinaharan (A24CS0213), Bai Haoxin (X26EC0003)

## What this project does

The toolkit cleans a dirty gene expression table (repeated samples, missing values, inconsistent condition labels and an impossible negative value) and checks it. The `ExpressionDataset` class guarantees a valid table with unique samples, a `control` or `treated` condition for every sample, numeric gene columns without missing values, and no negative values on the raw, CPM and log2 scales. It never changes the data it holds. The pipeline merges sample metadata, summarises genes per group, normalises a count matrix (filter, CPM, log2, z-score) and ranks genes by group difference. It writes six CSV files to `results/`.

## Set up

```
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```

On Mac or Linux, use `source .venv/bin/activate` instead of the activate line. On Windows PowerShell, if activation is blocked, run `Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass` first.

## Run

```
python src/a2_expression.py data results
```

The command reads `data/` (never changed) and writes these files to `results/`:

- `cleaned_expression.csv`: the cleaned expression table.
- `group_summary.csv`: mean, standard deviation and count of each gene per condition.
- `group_summary_batch.csv`: the same summary per batch, using `sample_metadata.csv`.
- `ranking_expression.csv`: the top genes from the cleaned expression table.
- `ranking_counts.csv`: the top genes from the count matrix after filter, CPM and log2.
- `counts_zscore.csv`: the filtered, normalised counts after z-scoring each gene.

It also prints the cleaning log and the number of genes kept after the CPM filter.

## Test and lint

```
python -m pytest
ruff check src
```

## Our parameters

Our pseudocount, min_cpm, min_samples and top_n are in data/params.json (pseudocount = 1.0, min_cpm = 15000, min_samples = 8, top_n = 3).
They are read by main() and passed to the methods; they are not typed into the methods.

## Design

`ExpressionDataset` copies the table on the way in and returns copies on the way out, so no caller can change its data by accident. Methods such as `cpm`, `log2`, `zscore` and `filter_genes` return a new `ExpressionDataset` and leave the original unchanged. NumPy does the matrix calculations for the normalisation steps, and pandas handles cleaning, merging, grouping and CSV files.

## Results and interpretation

See `docs/interpretation.md`. The top gene of our counts ranking is TOP_GENE_HERE.

## Limitations

- There are only eight samples, so every group has very few samples and the estimates are unstable.
- The data are synthetic, so the results show
