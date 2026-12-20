# Interpretation - Expression Analysis Toolkit

Run the pipeline on YOUR data first (python src/a2_expression.py data results) and answer from YOUR numbers.
Write in your own words. Short, precise answers (3 to 6 sentences each) are better than long ones.
This file is marked by the lecturer. Group ID: G05

## 1. What the cleaning did

cleaning log: {'rows_in': 41, 'rows_out': 39, 'duplicates_removed': 1, 'invalid_removed': 1, 'missing_filled': 3}
genes kept after the CPM filter: 17 of 20
ExpressionDataset(samples=39, genes=4, scale='raw')


The cleaning log recorded `rows_in=41`, `rows_out=39`, `duplicates_removed=1`, `invalid_removed=1`, and `missing_filled=3`. Among these steps, filling missing values with each gene's overall median (`missing_filled=3`) can shift the downstream results the most because it imputes across all kept samples without separating `control` and `treated`. If those missing values happen more often in one condition, pulling them toward a pooled median dampens the true group separation and compresses both `log2_fold_change` and Welch's `t_stat`. Removing invalid rows (`invalid_removed=1`) and deduplicating by fewest missing values (`duplicates_removed=1`) change sample counts, yet median imputation directly alters the numerical values inside the remaining cohort.

## 2. The cleaned expression table

In `results/group_summary.csv`, `gene_A` shows the largest condition shift, moving from a `control` mean of `8.0789` (`n=19`) to a `treated` mean of `5.685` (`n=20`), a difference of `-2.3939` (magnitude `2.3939`). Looking at `results/group_summary_batch.csv`, the batches are uneven in size: `B2` contains `21` samples, whereas `B3` has `11` and `B1` has only `7`. Average expression also drifts across batches—for instance, `gene_B` ranges from `4.1` in `B3` to `5.1857` in `B2`—so the next check should cross-tabulate `batch` against `condition` to rule out confounding before relying on condition rankings.

## 3. The counts pipeline

Under `min_cpm=15000` and `min_samples=8` from `params.json`, the CPM filter retained `17` of `20` genes prior to ranking. Filtering out low-count genes keeps sparse features from creating exaggerated fold changes out of minor sampling noise. In `results/ranking_counts.csv`, the top three entries are `gene_12` (`log2_fold_change=1.8979`, `t_stat=29.5637`), `gene_09` (`log2_fold_change=-0.1161`, `t_stat=-3.9127`), and `gene_01` (`log2_fold_change=-0.0754`, `t_stat=-3.661`). On this dataset, `gene_12` leads both `|t|` and `|log2_fold_change|`, although the two rankings need not always agree because Welch's `t_stat` scales the mean shift by within-group variance and sample size, letting tight replicates outrank a larger mean change.

## 4. A large fold change with few samples

A large \log_2 fold change points to a noticeable gap between the 4 treated and 4 control averages, not proof of a repeatable biological effect. With only 4 observations per group, a sample mean is fragile and can swing sharply if a single replicate is noisy or extreme. Welch's t-statistic adds context by accounting for within-group spread relative to sample size, penalizing genes with erratic replicates. Because this toolkit avoids SciPy and omits p-values as well as multiple-testing corrections such as Benjamini–Hochberg FDR, a high `|t|` cannot be treated as calibrated statistical significance across many genes. As a next step, I would inspect per-sample distributions for top genes, compute adjusted significance in a separate statistical check, and confirm candidates in a larger independent cohort.

## 5. Two tables, two answers

The cleaned expression table deserves more trust than the 4-sample-per-group counts table because larger replicate counts stabilize both group means and variance estimates. With more samples per condition, an isolated outlier has far less leverage over `log2_fold_change` or `t_stat`, making extreme ranks less likely to be artifacts. The counts ranking still works as a quick exploratory screen on count data, yet disagreements between the two lists should generally lean toward the higher-power expression table unless batch confounding undermines it.

## 6. Limits of this work

On the data side, the counts comparison has only 4 samples per group, and missing values in the raw expression table are filled using a pooled gene median rather than a condition-aware or model-based method. On the method and code side, ranking relies on unadjusted Welch t-statistics without p-values, false-discovery-rate control, or multivariable batch adjustment beyond summary tables. A reviewer should not conclude from these outputs that top-ranked genes are proven biomarkers or that their differences are free of batch confounding without independent validation.