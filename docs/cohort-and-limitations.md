# Cohort, data versions, and limitations

## Dataset versions

The supplied CSV files contain 5,450 MEDIUM, 5,487 RELAXED, and 5,110 STRICT observations. The two uploaded MEDIUM CSV files were byte-identical. These counts describe the supplied files; model-specific complete-case filtering can reduce N.

## Cycle scope

The preprocessing script lists NHANES cycles G, H, I, and J (2011–2018). The reference article is described in the project report as covering 2011–2020. Do not describe the supplied derived datasets as 2011–2020 unless additional cycles and source files are verified.

## Analysis scripts

The supplied R scripts implement baseline characteristics, univariate comparisons, logistic regression, and a sensitivity analysis. The Python preprocessing script documents the cleaning and derivation workflow. The sensitivity-analysis script checks for several possible heart-disease variables; if none exists, the analysis is age 40+ only and does not implement the disease-history exclusion.

## Interpretation

Cross-sectional analysis supports statements about association, not causation. ROC/AUC results indicate discrimination within the analyzed sample and do not establish prospective prediction or clinical utility. Verify survey weights/design, imputation, winsorization, variable coding, and missing-data handling before treating the work as an exact reproduction.
