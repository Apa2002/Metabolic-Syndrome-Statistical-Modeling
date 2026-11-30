# RDW-to-Albumin Ratio (RAR) and Metabolic Syndrome

An independent analysis and partial statistical reproduction of Guo et al. (2024), using derived NHANES data. Analysis scripts and dataset preparation were developed by Arezoo Pasand.

> **Reproducibility note:** This repository contains cleaned/derived analysis datasets and analysis scripts supplied for this project. It should be interpreted as a research reproduction/extension, not proof that every number in the original article has been exactly reproduced.

## Research question

Is the red cell distribution width-to-serum albumin ratio (RAR = RDW / serum albumin) associated with prevalent metabolic syndrome (MetS) and its components?

## Data

The `data/` directory contains three distinct cleaned dataset variants, each provided as CSV and SPSS `.sav`:

| Dataset | Rows in supplied CSV | Description |
|---|---:|---|
| `NHANES_Guo2024_GHIJ_MEDIUM` | 5,450 | Medium inclusion/cleaning criteria |
| `NHANES_Guo2024_GHIJ_RELAXED` | 5,487 | Relaxed inclusion/cleaning criteria |
| `NHANES_Guo2024_GHIJ_STRICT` | 5,110 | Strict inclusion/cleaning criteria |

The uploaded `MEDIUM(1)` file was byte-identical to the non-suffixed MEDIUM file and is included only once.

These are processed analysis files, not raw NHANES downloads. They include the NHANES participant sequence field (`SEQN`) and derived variables. Review CDC NHANES data-use terms and cite the relevant NHANES cycles and source files before redistribution.

### Source data required to rerun preprocessing

`Python/preprocess_nhanes.py` expects the relevant NHANES XPT modules for cycles G, H, I, and J (2011–2018) to be placed beside the script. It attempts to load files with prefixes such as `DEMO_G.xpt`, `BMX_G.xpt`, `BPX_G.xpt`, `BIOPRO_G.xpt`, `CBC_G.xpt`, `HDL_G.xpt`, `TRIGLY_G.xpt`, `GLU_G.xpt`, `INS_G.xpt`, `MCQ_G.xpt`, `TCHOL_G.xpt`, `SMQ_G.xpt`, `ALQ_G.xpt`, and `PAQ_G.xpt` (and corresponding cycle suffixes). Obtain official files from [CDC NHANES](https://www.cdc.gov/nchs/nhanes/).

## Repository structure

- `data/`: cleaned MEDIUM, RELAXED, and STRICT datasets in CSV and SPSS formats, plus the separately supplied `Data_unclassified.sav` (not yet mapped to a dataset variant).
- `Python/preprocess_nhanes.py`: NHANES module merging, variable derivation, cleaning, imputation and dataset export pipeline.
- `Python/table2_rar_pearson.py`: Pearson correlation analysis.
- `R/table1_baseline_characteristics.R`: baseline characteristics by RAR quartile.
- `R/table3_univariate_mets.R`: univariate comparison by MetS status.
- `R/table4_logistic_regression.R`: logistic regression for MetS and its components.
- `R/table5_sensitivity_analysis.R`: sensitivity analysis in participants aged 40 years and older; heart-disease exclusion is applied only if a recognized variable is present.
- `R/plot_archived_results.R`: visualization of selected archived estimates; it does not refit models.
- `results/tables/`: aggregate CSV outputs.
- `results/html/`: formatted HTML tables.

## Running the analysis

Run commands from the repository root.

### Python preprocessing

Install dependencies:

```bash
pip install pandas numpy scikit-learn pyreadstat
```

Then run:

```bash
python Python/preprocess_nhanes.py
```

This step requires official NHANES XPT source files described above and will create cleaned data exports. Back up existing files before running because outputs with matching names may be overwritten.

### Python correlation analysis

```bash
pip install pandas scipy
python Python/table2_rar_pearson.py
```

### R analyses

Install R and the packages used by the relevant script. Run from the repository root:

```bash
Rscript R/table1_baseline_characteristics.R
Rscript R/table3_univariate_mets.R
Rscript R/table4_logistic_regression.R
Rscript R/table5_sensitivity_analysis.R
```

The scripts may require `dplyr`, `tidyr`, `survey`, `gt`, `table1`, `stringr`, `htmlTable`, and `haven`.

## Archived results

The `results/` directory stores supplied result exports. These are retained as analysis outputs and are not independently certified. Verify sample sizes, variable definitions, weighting, missing-data handling, and model specifications before interpreting or comparing estimates.

## Important methodological limitations

- The preprocessing script lists NHANES cycles G/H/I/J (2011–2018). The reference article is described in the project report as covering 2011–2020. Do not describe the supplied derived datasets as 2011–2020 unless additional cycles are verified.
- Dataset variants have different inclusion/cleaning criteria and sample sizes. The reason for each difference should be checked against preprocessing rules and logs.
- The Table 5 script excludes participants with a history of heart disease only if a recognized heart-disease variable exists; otherwise it performs an age-40+ analysis without that exclusion and prints a warning.
- The regression scripts use `WTSAF_ADJ` and `svydesign(ids = ~1)`. Confirm that this weighting/design specification is appropriate for the intended NHANES analysis.
- Cross-sectional associations do not establish causality or prospective predictive validity. ROC discrimination does not establish clinical utility without external validation.
- Imputation, winsorization, complete-case filtering, outcome definitions, and derived variables should be reviewed before claiming exact reproduction.

## Reference

Guo et al. (2024). “Red cell distribution width/albumin ratio as a marker for metabolic syndrome: findings from a cross-sectional study.” *BMC Endocrine Disorders*, 24, 227.

Data source: [CDC NHANES](https://www.cdc.gov/nchs/nhanes/).

## Attribution and use

Cite the original article and CDC NHANES source data when reusing this repository. No open-source license is assigned here; ask the repository author before reuse or redistribution beyond applicable source-data permissions.
