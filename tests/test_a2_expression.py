"""Own tests for the Expression Analysis Toolkit (Member 2: with_metadata, group_summary)."""
import pandas as pd
import pytest
import math
import numpy as np

from a2_expression import ExpressionDataset
from a2_expression import counts_to_dataset
from a2_expression import clean_expression, gene_columns
from a2_expression import export_ranking


def small_dataset():
    table = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3", "S4"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [1.0, 3.0, 5.0, 9.0],
        }
    )
    return ExpressionDataset(table)


def test_group_summary_by_condition_values():
    summary = small_dataset().group_summary()
    assert list(summary.columns) == ["condition", "gene_A_mean", "gene_A_std", "gene_A_count"]
    assert list(summary["condition"]) == ["control", "treated"]
    assert summary.loc[0, "gene_A_mean"] == 2.0
    assert summary.loc[1, "gene_A_std"] == pytest.approx(2.8284271)
    assert list(summary["gene_A_count"]) == [2, 2]


def test_with_metadata_rejects_bad_metadata_and_ignores_extra_rows():
    ds = small_dataset()
    meta = pd.DataFrame({"sample": ["S1", "S2", "S3", "S4", "S9"], "batch": list("ABABA")})
    assert len(ds.with_metadata(meta)) == 4
    with pytest.raises(ValueError):
        ds.with_metadata(meta.iloc[1:])
    with pytest.raises(ValueError):
        ds.group_summary("batch")

def test_cpm_log2_zscore_and_original_unchanged():
    raw = ExpressionDataset(
        pd.DataFrame(
            {
                "sample": ["S1", "S2", "S3", "S4"],
                "condition": ["control", "control", "treated", "treated"],
                "gene_A": [2.0, 2.0, 4.0, 8.0],
                "gene_B": [2.0, 6.0, 4.0, 12.0],
            }
        ),
        scale="raw",
    )
    before = raw.matrix()

    cpm_ds = raw.cpm()
    assert cpm_ds.scale == "cpm"
    assert np.allclose(cpm_ds.matrix().sum(axis=0), 1_000_000.0)
    assert np.array_equal(raw.matrix(), before)

    log_ds = cpm_ds.log2(pseudocount=1.0)
    assert log_ds.scale == "log2"
    assert np.allclose(log_ds.matrix(), np.log2(cpm_ds.matrix() + 1.0))

    z_ds = log_ds.zscore()
    assert z_ds.scale == "zscore"
    assert np.allclose(z_ds.matrix().mean(axis=1), 0.0)


def test_counts_to_dataset_and_filter_genes_preserves_raw_values():
    counts = pd.DataFrame(
        {
            "gene": ["gene_01", "gene_02"],
            "S01": [10, 0],
            "S02": [10, 0],
            "S03": [10, 1],
            "S04": [10, 0],
        }
    )
    ds = counts_to_dataset(counts)
    assert ds.samples == ["S01", "S02", "S03", "S04"]
    assert ds.table["condition"].tolist() == ["control", "control", "treated", "treated"]

    filtered = ds.filter_genes(min_cpm=500_000, min_samples=3)
    assert filtered.genes == ["gene_01"]
    assert filtered.scale == "raw"
    assert np.allclose(filtered.matrix()[0], [10.0, 10.0, 10.0, 10.0])

    with pytest.raises(ValueError):
        ds.filter_genes(min_cpm=500_000, min_samples=0)

    with pytest.raises(ValueError):
        ds.cpm().cpm()

    with pytest.raises(ValueError):
        ds.log2(pseudocount=0)


def test_gene_columns_preserve_order():
    df = pd.DataFrame(
        columns=["sample", "gene_B", "condition", "gene_A"]
    )

    assert gene_columns(df) == ["gene_B", "gene_A"]


def test_clean_expression_removes_duplicates():
    raw = pd.DataFrame({
        "sample": ["S1", "S1", "S2"],
        "condition": ["control", "control", "treated"],
        "gene_A": [None, 5.0, 8.0],
        "gene_B": [2.0, 3.0, 4.0],
    })

    cleaned, log = clean_expression(raw)

    assert len(cleaned) == 2
    assert cleaned["gene_A"].tolist() == [5.0, 8.0]
    assert log["duplicates_removed"] == 1


def test_clean_expression_removes_invalid_rows():
    raw = pd.DataFrame({
        "sample": ["S1", "S2", "S3"],
        "condition": ["control", "treated", "unknown"],
        "gene_A": [5.0, -2.0, 8.0],
    })

    cleaned, log = clean_expression(raw)

    assert cleaned["sample"].tolist() == ["S1"]
    assert log["invalid_removed"] == 2


def test_clean_expression_fills_missing_values():
    raw = pd.DataFrame({
        "sample": ["S1", "S2", "S3"],
        "condition": ["control", "treated", "control"],
        "gene_A": [2.0, None, 8.0],
    })

    cleaned, log = clean_expression(raw)

    assert cleaned["gene_A"].tolist() == [2.0, 5.0, 8.0]
    assert log["missing_filled"] == 1


def test_clean_expression_preserves_original_input():
    raw = pd.DataFrame({
        "sample": [" s1 ", "s2"],
        "condition": ["Treated", "CONTROL"],
        "gene_A": [1.0, 2.0],
    })

    original = raw.copy()

    clean_expression(raw)

    pd.testing.assert_frame_equal(raw, original)


def test_dataset_csv_export(tmp_path):
    table = pd.DataFrame({
        "sample": ["S1", "S2"],
        "condition": ["control", "treated"],
        "gene_A": [2.5, 4.5],
    })

    dataset = ExpressionDataset(table)

    path = tmp_path / "output" / "expression.csv"

    result = dataset.to_csv(path)

    assert result == path
    assert path.exists()

    saved = pd.read_csv(path)

    pd.testing.assert_frame_equal(saved, table)


def test_ranking_csv_export(tmp_path):
    ranking = pd.DataFrame({
        "rank": [1, 2],
        "gene": ["gene_A", "gene_B"],
        "t_stat": [3.1415926, 2.7182818],
    })

    path = tmp_path / "output" / "ranking.csv"

    result = export_ranking(ranking, path)

    assert result == path
    assert path.exists()

    saved = pd.read_csv(path)

    assert saved["t_stat"].tolist() == [3.1416, 2.7183]
    assert list(saved.columns) == ["rank", "gene", "t_stat"]


def test_ranking_custom_decimals(tmp_path):
    ranking = pd.DataFrame({
        "gene": ["gene_A"],
        "t_stat": [1.23456],
    })

    path = tmp_path / "ranking.csv"

    export_ranking(ranking, path, decimals=2)

    saved = pd.read_csv(path)

    assert saved["t_stat"].iloc[0] == 1.23


def test_rank_genes_hand_checked_tiny_table():
    df = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_A": [2.0, 4.0, 6.0, 8.0],
        }
    )
    out = ExpressionDataset(df, scale="raw").rank_genes()

    assert list(out.columns) == [
        "rank",
        "gene",
        "mean_treated",
        "mean_control",
        "log2_fold_change",
        "t_stat",
    ]
    assert out.loc[0, "rank"] == 1
    assert out.loc[0, "gene"] == "gene_A"
    assert out.loc[0, "mean_treated"] == pytest.approx(7.0)
    assert out.loc[0, "mean_control"] == pytest.approx(3.0)
    assert out.loc[0, "log2_fold_change"] == pytest.approx(math.log2(7.0 / 3.0))
    assert out.loc[0, "t_stat"] == pytest.approx(4.0 / math.sqrt(2.0))


def test_rank_genes_ties_and_invalid_states():
    df = pd.DataFrame(
        {
            "sample": ["C1", "C2", "T1", "T2"],
            "condition": ["control", "control", "treated", "treated"],
            "gene_B": [5.0, 5.0, 5.0, 5.0],
            "gene_A": [5.0, 5.0, 5.0, 5.0],
        }
    )
    ds = ExpressionDataset(df, scale="raw")
    ties = ds.rank_genes()
    assert ties["gene"].tolist() == ["gene_A", "gene_B"]
    assert ties["t_stat"].tolist() == [0.0, 0.0]

    with pytest.raises(ValueError):
        ds.zscore().rank_genes()
    with pytest.raises(ValueError):
        ds.rank_genes(top_n=0)

    df_zero = df.copy()
    df_zero.loc[0, "gene_A"] = 0.0
    df_zero.loc[1, "gene_A"] = 0.0
    with pytest.raises(ValueError):
        ExpressionDataset(df_zero, scale="raw").rank_genes()

def test_to_csv_and_export_ranking_create_dirs_and_no_index(tmp_path):
    ds = small_dataset()
    table_path = ds.to_csv(tmp_path / "nested" / "table.csv")
    assert table_path.exists()
    reloaded = pd.read_csv(table_path)
    assert list(reloaded.columns) == ["sample", "condition", "gene_A"]

    ranking = pd.DataFrame(
        {
            "rank": [1],
            "gene": ["gene_A"],
            "mean_treated": [7.123456],
            "mean_control": [2.0],
            "log2_fold_change": [1.8332],
            "t_stat": [3.456789],
        }
    )
    rank_path = export_ranking(ranking, tmp_path / "out" / "ranking.csv", decimals=2)
    assert rank_path.exists()
    exported = pd.read_csv(rank_path)
    assert exported.loc[0, "mean_treated"] == 7.12
    assert exported.loc[0, "t_stat"] == 3.46
    assert ranking.loc[0, "mean_treated"] == 7.123456
