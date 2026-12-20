"""Assignment 2 - expression analysis toolkit (synthetic teaching data only).

Clean a dirty expression table, wrap it in a validated ExpressionDataset, merge metadata,
summarise groups, normalise counts with NumPy and rank genes by log2 fold change and a
Welch t-statistic (NumPy only). Nothing here is a real experiment.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GENE_PREFIX = "gene_"
CONDITIONS = ("control", "treated")
SCALES = ("raw", "cpm", "log2", "zscore")
SIGNED_SCALES = ("log2", "zscore")
CPM_FACTOR = 1_000_000
CLI_ARGUMENTS = 2


def gene_columns(df: pd.DataFrame) -> list[str]:#todo this
    """Names of the gene columns (they start with GENE_PREFIX), in table order."""
    return [column for column in df.columns if str(column).startswith(GENE_PREFIX)]


def clean_expression(raw: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Return (cleaned copy, log). The input is never modified.

    Rules, in this order:
      1. sample ids: strip and upper-case; condition labels: strip and lower-case.
      2. gene columns are converted to numbers (text such as 'NA' becomes missing).
      3. a repeated sample id keeps the row with the fewest missing gene values
         (the first such row on a tie).
      4. rows with a negative gene value or a condition other than control or treated are dropped.
      5. remaining missing gene values are filled with that gene's median.
    Rows stay in file order. The log has the keys rows_in, rows_out, duplicates_removed,
    invalid_removed and missing_filled (all ints).
    """
    df = raw.copy().reset_index(drop=True)
    genes = gene_columns(df)

    # Rule 1: Standardise sample IDs and condition labels
    df["sample"] = df["sample"].astype("str").str.strip().str.upper()
    df["condition"] = df["condition"].astype("str").str.strip().str.lower()

    # Rule 2: Convert gene columns to numeric values
    df[genes] = df[genes].apply(pd.to_numeric, errors="coerce").astype(float)

    # Rule 3: Remove duplicate samples
    missing = df[genes].isna().sum(axis=1)
    best = missing.groupby(df["sample"], dropna=False).idxmin()

    df = df.loc[best.sort_values()].copy()

    duplicates_removed = len(raw) - len(df)

    # Rule 4: Remove invalid rows
    invalid = df[genes].lt(0).any(axis=1) | ~df["condition"].isin(CONDITIONS)

    df = df.loc[~invalid].copy()

    # Rule 5: Fill missing values using column medians
    before = int(df[genes].isna().sum().sum())

    df[genes] = df[genes].fillna(df[genes].median())

    after = int(df[genes].isna().sum().sum())

    # Create cleaning log
    log = {
        "rows_in": len(raw),
        "rows_out": len(df),
        "duplicates_removed": duplicates_removed,
        "invalid_removed": int(invalid.sum()),
        "missing_filled": before - after,
    }

    return df.reset_index(drop=True), log

class ExpressionDataset:
    """A validated samples x genes expression table. Instances are never changed after creation.

    The table has the columns sample, condition and at least one gene column. The constructor
    raises ValueError unless: both required columns exist, there is at least one sample and one
    gene column, sample ids are unique and not missing, every condition is control or treated,
    every gene column is numeric with no missing values, scale is one of SCALES, and gene values
    are not negative unless the scale is log2 or zscore. It raises TypeError if table is not a
    DataFrame. The table passed in is copied, never modified.
    """

    def __init__(
        self, table: pd.DataFrame, *, scale: str = "raw", cleaning_log: dict | None = None
    ):
        if not isinstance(table, pd.DataFrame):
            raise TypeError("table must be a pandas DataFrame")
        if scale not in SCALES:
            raise ValueError(f"scale must be one of {SCALES}, got {scale!r}")
        for column in ("sample", "condition"):
            if column not in table.columns:
                raise ValueError(f"missing required column '{column}'")
        genes = gene_columns(table)
        if not genes:
            raise ValueError("at least one gene column is required")
        if len(table) < 1:
            raise ValueError("at least one sample is required")
        if table["sample"].isna().any() or table["sample"].duplicated().any():
            raise ValueError("sample ids must be present and unique")
        if not table["condition"].isin(CONDITIONS).all():
            raise ValueError(f"every condition must be one of {CONDITIONS}")
        for gene in genes:
            column = table[gene]
            if not pd.api.types.is_numeric_dtype(column) or pd.api.types.is_bool_dtype(column):
                raise ValueError(f"gene column '{gene}' must be numeric")
            if column.isna().any():
                raise ValueError(f"gene column '{gene}' has missing values")
        if scale not in SIGNED_SCALES and (table[genes] < 0).any().any():
            raise ValueError(f"negative values are not allowed for scale '{scale}'")
        self._table = table.copy()
        self._genes = genes
        self._scale = scale
        self._log = dict(cleaning_log) if cleaning_log else {}

    @classmethod
    def from_raw(cls, raw: pd.DataFrame) -> "ExpressionDataset":
        """Clean a raw table with clean_expression and keep the cleaning log."""
        cleaned, log = clean_expression(raw)
        return cls(cleaned, scale="raw", cleaning_log=log)

    @property
    def table(self) -> pd.DataFrame:
        """A copy of the table, so callers cannot change the dataset by accident."""
        return self._table.copy()

    @property
    def samples(self) -> list[str]:
        return [str(sample) for sample in self._table["sample"]]

    @property
    def genes(self) -> list[str]:
        return list(self._genes)

    @property
    def scale(self) -> str:
        return self._scale

    @property
    def cleaning_log(self) -> dict:
        return dict(self._log)

    def __len__(self) -> int:
        return len(self._table)

    def __repr__(self) -> str:
        return (
            f"ExpressionDataset(samples={len(self)}, genes={len(self._genes)}, "
            f"scale='{self._scale}')"
        )

    def matrix(self) -> np.ndarray:
        """Float array with one row per gene and one column per sample (a copy)."""
        return self._table[self._genes].to_numpy(dtype=float).T.copy()

    def _rebuild(self, values: np.ndarray, scale: str) -> "ExpressionDataset":
        table = self.table
        table[self.genes] = values.T
        return ExpressionDataset(table, scale=scale, cleaning_log=self._log)

    def cpm(self) -> "ExpressionDataset":
        """Counts per million, per sample. Needs scale 'raw'; ValueError if a sample total is 0."""
        if self._scale != 'raw':
            raise ValueError("Scale must be raw")
        count = self.matrix()
        total = count.sum(axis = 0)
        if (total == 0).any():
            raise ValueError("Sample total is 0")
        return self._rebuild((count/total * 1000000), 'cpm')
        

    def log2(self, pseudocount: float = 1.0) -> "ExpressionDataset":
        """log2(value + pseudocount). Needs scale 'raw' or 'cpm'; pseudocount must be > 0."""
        if self._scale not in ('raw', 'cpm'):
                    raise ValueError("scale is not log2")
        x = self.matrix()
        if pseudocount <= 0:
            raise ValueError ("Pseudocount value is less then 0")
        return self._rebuild(np.log2(x + pseudocount), 'log2')

    def zscore(self) -> "ExpressionDataset":
        """Standardise each gene across samples (population std, ddof=0).

        A gene with zero variance becomes all 0.0. ValueError if already scale 'zscore'.
        """
        if self._scale == 'zscore':
            raise ValueError("scale is zscore")
        x = self.matrix()
        mean = x.mean(axis = 1, keepdims = True)
        std = x.std(axis=1, keepdims = True)
        out = np.zeros_like(x)
        np.divide(x - mean, std, out = out, where=std > 0)
        return self._rebuild(out, "zscore")

    def filter_genes(self, min_cpm: float, min_samples: int) -> "ExpressionDataset":
        """Keep genes with CPM >= min_cpm in at least min_samples samples (raw counts needed).

        The kept genes keep their original column order and their original (raw) values.

        Raises:
            ValueError: if min_samples is below 1 or above the number of samples, or no gene passes.
        """
        if self._scale != 'raw':
            raise ValueError("scale must be raw")
        
        if min_samples < 1:
            raise ValueError("min_samples is less then 1")
        
        if min_samples > len(self):
            raise ValueError("min_samples is above the number of samples")

        x = self.cpm().matrix()
        compared = x >= min_cpm
        count = compared.sum(axis = 1)
        keep = count >= min_samples

        if not keep.any():
            raise ValueError("no gene passes")

        kept_genes = np.array(self.genes)[keep].tolist()
        smaller = self.table[["sample", "condition"] + kept_genes]
        return ExpressionDataset(smaller, scale="raw", cleaning_log=self.cleaning_log)


        

    def with_metadata(self, metadata: pd.DataFrame) -> pd.DataFrame:
        """Merge sample metadata onto the table (one row per sample on both sides).

        Extra metadata rows are ignored.

        Raises:
            ValueError: if metadata has no 'sample' column, repeats a sample id, or lacks a
                sample of the dataset.
        """
        if "sample" not in metadata.columns:
            raise ValueError("metadata must have a 'sample' column")
        if metadata["sample"].duplicated().any():
            raise ValueError("metadata repeats a sample id")
        missing = set(self.samples) - set(metadata["sample"])
        if missing:
            raise ValueError(f"metadata lacks samples: {sorted(missing)}")
        return self.table.merge(metadata, on="sample", how="left", validate="one_to_one")

    def group_summary(
        self, by: str = "condition", metadata: pd.DataFrame | None = None
    ) -> pd.DataFrame:
        """Mean, sample standard deviation (ddof=1) and count of every gene per group.

        One row per group (sorted), first column `by`, then <gene>_mean, <gene>_std, <gene>_count.
        If `by` is not a column of the table, metadata is merged first.

        Raises:
            ValueError: if `by` cannot be found.
        """
        table = self.table
        if by not in table.columns:
            if metadata is None:
                raise ValueError(f"'{by}' is not a column and no metadata was given")
            table = self.with_metadata(metadata)
            if by not in table.columns:
                raise ValueError(f"'{by}' was not found in the table or the metadata")
        stats = table.groupby(by, sort=True)[self.genes].agg(["mean", "std", "count"])
        stats.columns = [f"{gene}_{stat}" for gene, stat in stats.columns]
        return stats.reset_index()

    def rank_genes(self, top_n: int | None = None) -> pd.DataFrame:
        """Rank genes by |Welch t| (treated versus control), largest first, ties by gene name.

        Columns: rank (from 1), gene, mean_treated, mean_control, log2_fold_change, t_stat.
        t = (mean_t - mean_c) / sqrt(var_t / n_t + var_c / n_c) with var using ddof=1; t is 0.0
        when the denominator is 0. log2_fold_change is mean_t - mean_c when scale is 'log2',
        otherwise log2(mean_t / mean_c).

        Raises:
            ValueError: if scale is 'zscore', a group has fewer than 2 samples, top_n < 1,
                or a group mean is not positive when a ratio is needed.
        """
        raise NotImplementedError("TODO: implement rank_genes")

    def to_csv(self, path) -> Path:
        """Write the table to a CSV file (no index column); parent folders are created."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.table.to_csv(path, index=False)
        return path


def counts_to_dataset(counts: pd.DataFrame) -> ExpressionDataset:#todo this
    """Turn a genes x samples count table (first column 'gene') into a raw ExpressionDataset.

    The first half of the sample columns are 'control', the second half 'treated'.

    Raises:
        ValueError: if the 'gene' column is missing or a gene name does not start with GENE_PREFIX.
    """
    if "gene" not in counts.columns:
        raise ValueError("counts table does not have 'gene' column")
    if not counts["gene"].astype(str).str.startswith("gene_").all():
        raise ValueError("every gene must start with 'gene_'")

    transpose = counts.set_index("gene").transpose()
    transpose.index.name = "sample"
    transpose = transpose.reset_index()

    length = len(transpose)
    half = length//2

    condition = ["control"]*half + ["treated"]*(length - half)
    transpose["condition"] = condition

    genes = gene_columns(transpose)
    transpose = transpose[["sample", "condition"]+ genes]

    transpose.columns.name = None

    return ExpressionDataset(transpose, scale="raw")


def export_ranking(ranking: pd.DataFrame, path, decimals: int = 4) -> Path:
    """Write a ranking table to CSV: numbers rounded to `decimals`, no index, parents created."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    ranking.round(decimals).to_csv(path, index=False)
    return path


def load_params(path) -> dict:
    """Read the group parameters (data/params.json) into a dict."""
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def main(argv: list[str] | None = None) -> int:
    """Command line: python src/a2_expression.py DATA_DIR OUT_DIR."""
    args = sys.argv[1:] if argv is None else argv
    if len(args) != CLI_ARGUMENTS:
        print("usage: python src/a2_expression.py data results")
        return 2
    data, out = Path(args[0]), Path(args[1])
    params = load_params(data / "params.json")

    dataset = ExpressionDataset.from_raw(pd.read_csv(data / "expression_raw.csv"))
    dataset.to_csv(out / "cleaned_expression.csv")
    metadata = pd.read_csv(data / "sample_metadata.csv")
    summary = dataset.group_summary("condition")
    summary.round(4).to_csv(out / "group_summary.csv", index=False)
    by_batch = dataset.group_summary("batch", metadata)
    by_batch.round(4).to_csv(out / "group_summary_batch.csv", index=False)
    export_ranking(dataset.rank_genes(params["top_n"]), out / "ranking_expression.csv")

    counts = counts_to_dataset(pd.read_csv(data / "counts_matrix.csv"))
    kept = counts.filter_genes(params["min_cpm"], params["min_samples"])
    logged = kept.cpm().log2(params["pseudocount"])
    export_ranking(logged.rank_genes(params["top_n"]), out / "ranking_counts.csv")
    logged.zscore().to_csv(out / "counts_zscore.csv")

    print("cleaning log:", dataset.cleaning_log)
    print(f"genes kept after the CPM filter: {len(kept.genes)} of {len(counts.genes)}")
    print(dataset)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

