"""Own tests for the Expression Analysis Toolkit (Member 2: with_metadata, group_summary)."""
import pandas as pd
import pytest
from a2_expression import ExpressionDataset, counts_to_dataset, clean_expression, gene_columns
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


def test_cpm():
    table = pd.DataFrame(
            {
                "sample": ["S1", "S2"],
                "condition": ["control", "control"],
                "gene_A": [30, 5],
                "gene_B": [70, 15],
            }
    )
    ds = ExpressionDataset(table)
    
    assert ds.cpm().matrix().flatten() == pytest.approx([300000, 250000, 700000, 750000])

def test_counts_to_dataset():
    counts = pd.DataFrame(
        {
            "gene": ["gene_01", "gene_02"],
            "S01": [10, 5],
            "S02": [12, 6],
            "S03": [11, 7],
            "S04": [13, 8],
            "S05": [30, 9],
            "S06": [35, 10],
            "S07": [33, 11],
            "S08": [31, 12],
        }
    )
    ds = counts_to_dataset(counts)

    assert ds.table["condition"].tolist() == ["control"] * 4 + ["treated"] * 4
    assert ds.scale == "raw"
    assert ds.samples == ["S01", "S02", "S03", "S04", "S05", "S06", "S07", "S08"]
    assert ds.genes == ["gene_01", "gene_02"]

def test_log2_zero_pseudocount():
    ds = small_dataset()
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
