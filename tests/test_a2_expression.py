"""Own tests for the Expression Analysis Toolkit (Member 2: with_metadata, group_summary)."""
import pandas as pd
import pytest
from a2_expression import ExpressionDataset, counts_to_dataset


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