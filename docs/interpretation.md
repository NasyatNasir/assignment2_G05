# Interpretation - Expression Analysis Toolkit

Run the pipeline on YOUR data first (python src/a2_expression.py data results) and answer from YOUR numbers.
Write in your own words. Short, precise answers (3 to 6 sentences each) are better than long ones.
This file is marked by the lecturer. Group ID: G05

## 1. What the cleaning did

cleaning log: {'rows_in': 41, 'rows_out': 39, 'duplicates_removed': 1, 'invalid_removed': 1, 'missing_filled': 3}
genes kept after the CPM filter: 17 of 20
ExpressionDataset(samples=39, genes=4, scale='raw')

Our cleaning log recorded rows_in = 41, rows_out = 39, duplicates_removed = 1, invalid_removed = 1, and missing_filled = 3. One duplicate sample and one invalid row were removed. Three missing values were filled using each gene’s median. Median filling could affect the results because it combines values from both conditions and may reduce differences between the groups.

## 2. The cleaned expression table

Gene_A had the largest difference in mean expression between the two conditions. Its mean was 5.6850 for treated samples and 8.0789 for control samples, giving a treated minus control difference of −2.3939. This means gene_A had lower average expression in the treated group. The batches were not fully balanced, with control and treated counts of 4 and 3 in B1, 8 and 13 in B2, and 7 and 4 in B3. We would next compare gene_A between conditions within each batch to check whether batch differences could influence the overall result.

## 3. The counts pipeline

[TODO: Give the number of genes before and after your CPM filter (`min_cpm` and `min_samples` from `params.json`), list your top three genes from `results/ranking_counts.csv` with `log2_fold_change` and `t_stat`, and state whether the gene with the largest `|t|` also has the largest fold change.]

Filtering out low-count genes before ranking removes noisy features whose small counts can produce huge, unstable fold changes from tiny random fluctuations. The gene with the largest `|t|` does not have to be the gene with the largest `log2_fold_change`. Fold change measures only the ratio or difference between group means, whereas Welch's $t = (\bar{x}_t - \bar{x}_c) / \sqrt{s_t^2/n_t + s_c^2/n_c}$ scales that difference by within-group sample variance ($s^2$) and sample size ($n$). A gene with a moderate fold change and very tight replicate variance can therefore outrank a gene with a large fold change and noisy replicates.

## 4. A large fold change with few samples

A large $\log_2$ fold change shows a big shift in sample averages between the 4 treated and 4 control samples, but it does not prove a reproducible biological effect. **(a)** A mean of only 4 observations is sensitive to a single outlier or technical spike, so the estimated fold change can swing substantially if one sample changes. **(b)** Welch's $t$-statistic adds information about within-group spread ($s_t^2, s_c^2$) relative to sample size, penalizing genes whose replicates vary widely. **(c)** This toolkit intentionally uses only NumPy and pandas without SciPy, so it computes raw $t$-statistics rather than $p$-values or multiple-testing adjustments (such as Benjamini–Hochberg FDR); testing many genes simultaneously inflates false positives, meaning a large `|t|` alone cannot be interpreted as statistical significance. **(d)** Next, I would inspect individual sample values for the top hits to rule out single-sample outliers, apply multiple-testing correction, and validate candidate genes in a larger cohort or independent dataset.

## 5. Two tables, two answers

Rankings from the cleaned expression table should carry more weight than rankings from the 4-sample-per-group counts table because larger sample sizes stabilize both group means and sample variance estimates ($s^2 / n$). With more replicates per condition, a single noisy sample has much less leverage over `log2_fold_change` or `t_stat`, reducing false-positive extremes. The counts ranking is still useful as an exploratory screen on count-scale data, but any discrepancy between the two rankings should favor the better-powered dataset unless batch confounding is present.

## 6. Limits of this work

First, at the **data** level, the counts table has only 4 samples per group, and missing values in the raw expression table are imputed with a pooled gene median rather than group-aware or model-based imputation. Second, at the **method and code** level, the pipeline ranks genes solely by unadjusted Welch $t$-statistics without $p$-values, false-discovery-rate correction, or covariate adjustment for batch effects (even though `group_summary_batch.csv` checks batch summaries). A reviewer should **not** conclude from these rankings that top-ranked genes are statistically significant biomarkers or that observed differences are free from batch confounding without follow-up validation.