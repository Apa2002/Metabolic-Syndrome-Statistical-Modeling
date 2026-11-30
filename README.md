# RDW-to-Albumin Ratio (RAR) and Metabolic Syndrome

### NHANES-Based Statistical Analysis

This repository contains the data-preparation workflow, statistical
analyses, and result visualizations for an independent analysis and
partial statistical reproduction of the following published study.

**Reference article**

Guo, H., Wang, Y., Miao, Y., & Lin, Q. (2024). *Red cell distribution
width/albumin ratio as a marker for metabolic syndrome: findings from a
cross-sectional study*. **BMC Endocrine Disorders, 24**, 227.

DOI: [10.1186/s12902-024-01762-7](https://doi.org/10.1186/s12902-024-01762-7)

## Academic Background and Project Motivation

This project was originally developed as part of the **Advanced Biostatistics course** during my Master's studies in Biomedical Engineering.

For this academic project, I selected the published study by Guo et al. (2024), which investigates the association between the red cell distribution width-to-albumin ratio (RAR) and metabolic syndrome using NHANES data. At the time of implementation, the article did not provide publicly available statistical analysis code or a complete reproducible implementation.

Therefore, I independently developed the statistical implementation based on the methods and analytical procedures described in the original publication. This involved preparing the relevant NHANES datasets, implementing the statistical analyses, and generating the corresponding tables and visualizations.

The purpose of this repository is to document the implementation process, make the analysis workflow transparent, and share the statistical code and processed datasets developed as part of this academic project.

## 1. Research Overview

The project investigates the association between the red cell
distribution width-to-albumin ratio (RAR) and metabolic syndrome (MetS),
as well as the individual components of MetS.

RAR is calculated as:

RAR = RDW (%) / serum albumin (g/dL)

The analytical workflow includes data preprocessing, baseline
characteristics, Pearson correlation, univariate analysis, multivariable
logistic regression, sensitivity analysis, subgroup analysis, and ROC
curve analysis.

## 2. Data Source and Processed Datasets

The source data are from the **National Health and Nutrition Examination
Survey (NHANES)**, provided by the **Centers for Disease Control and
Prevention (CDC)** and the **National Center for Health Statistics
(NCHS)**.

The repository contains three processed dataset versions. Each version
is available in CSV and SPSS (`.sav`) formats.

| Dataset version | Number of records |
|-----------------|------------------:|
| MEDIUM          |             5,450 |
| RELAXED         |             5,487 |
| STRICT          |             5,110 |

The primary analysis scripts use:

`data/NHANES_Guo2024_GHIJ_MEDIUM.csv`

The preprocessing script references NHANES cycles **G, H, I, and J**.
The original NHANES XPT modules required to rerun preprocessing are not
included in the repository and can be obtained from the [official NHANES
website](https://www.cdc.gov/nchs/nhanes/).

## 3. Programming Languages and Analysis Workflow

The project uses **Python** and **R**.

| Analysis                                                                    | Programming language | Main script or output                                                         |
|-----------------------------------------------------------------------------|----------------------|-------------------------------------------------------------------------------|
| NHANES data merging, preprocessing, variable derivation, and dataset export | Python               | `Python/preprocess_nhanes.py`                                                 |
| Baseline characteristics by RAR quartiles                                   | R                    | `R/table1_baseline_characteristics.R`                                         |
| Pearson correlation analysis                                                | Python               | `Python/table2_rar_pearson.py`                                                |
| Univariate analysis by MetS status                                          | R                    | `R/table3_univariate_mets.R`                                                  |
| Multivariable logistic regression                                           | R                    | `R/table4_logistic_regression.R`                                              |
| Sensitivity analysis among participants aged 40 years and older             | R                    | `R/table5_sensitivity_analysis.R`                                             |
| ROC curve analysis                                                          | R                    | Results are provided; the dedicated analysis script is not currently included |
| Subgroup analysis                                                           | R                    | Results are provided; the dedicated analysis script is not currently included |
| Forest plot of archived regression estimates                                | R                    | `R/plot_archived_results.R`                                                   |

### Regression model specifications

The logistic regression analyses evaluate RAR as a continuous variable
and across quartiles.

- **Model 1:** Unadjusted.
- **Model 2:** Adjusted for age, gender, and ethnicity.
- **Model 3:** Further adjusted for education, family income-to-poverty
  ratio, and selected laboratory covariates, as specified in the
  analysis script.

The regression scripts use the `survey` package in R and the `WTSAF_ADJ`
weight variable.

The outcomes include:

- Metabolic syndrome (MetS)
- Elevated blood pressure (BP)
- Elevated waist circumference (WC)
- Elevated fasting plasma glucose (FPG)
- Elevated triglycerides (TG)
- Low HDL cholesterol (HDL-C)

The low HDL-C outcome is defined using sex-specific thresholds: HDL-C
below 40 mg/dL in males and below 50 mg/dL in females.

## 4. Statistical Results

### 4.1. Pearson Correlation Analysis

**Programming language: Python**

Pearson correlation analysis was performed to examine the relationships
between RAR and demographic, anthropometric, biochemical, hematological,
and metabolic variables.

| Variable                              | Pearson's r | P-value |
|---------------------------------------|------------:|--------:|
| Age, years                            |       0.199 | \<0.001 |
| Gender                                |       0.253 | \<0.001 |
| Waist circumference (WC), cm          |       0.312 | \<0.001 |
| BMI                                   |       0.350 | \<0.001 |
| Waist-to-height ratio (WHtR)          |       0.379 | \<0.001 |
| Systolic blood pressure (SBP), mm Hg  |       0.148 | \<0.001 |
| Diastolic blood pressure (DBP), mm Hg |       0.028 |   0.038 |
| Fasting plasma glucose (FPG), mg/dL   |       0.088 | \<0.001 |
| HOMA-IR                               |       0.196 | \<0.001 |
| Total cholesterol (TC), mg/dL         |      -0.061 | \<0.001 |
| Triglycerides (TG), mg/dL             |      -0.050 | \<0.001 |
| LDL-C, mg/dL                          |      -0.046 | \<0.001 |
| HDL-C, mg/dL                          |      -0.013 |   0.319 |
| WBC, ×10⁹/L                           |       0.095 | \<0.001 |
| RBC, ×10¹²/L                          |      -0.165 | \<0.001 |
| Platelets (PLT), ×10⁹/L               |       0.163 | \<0.001 |
| ALT, U/L                              |      -0.177 | \<0.001 |
| AST, U/L                              |      -0.175 | \<0.001 |
| GGT, U/L                              |       0.016 |   0.246 |
| Uric acid, mg/dL                      |      -0.070 | \<0.001 |
| Metabolic syndrome (MetS)             |       0.152 | \<0.001 |

RAR showed its strongest positive correlations with WHtR (r = 0.379),
BMI (r = 0.350), and waist circumference (r = 0.312). A weaker but
statistically significant positive correlation was observed with MetS (r
= 0.152, P \< 0.001). The correlations with HDL-C and GGT were not
statistically significant.

[View the correlation results
(CSV)](results/tables/RAR_correlation_table.csv)

### 4.2. ROC Curve Analysis

**Programming language: R**

ROC curve analysis was used to evaluate the discriminatory performance
of RAR for MetS in the overall sample and separately in males and
females.

| Group          |   AUC | 95% CI      |
|----------------|------:|-------------|
| Overall sample | 0.596 | 0.580–0.612 |
| Male           | 0.581 | 0.558–0.605 |
| Female         | 0.602 | 0.581–0.624 |

The AUC values were close to 0.5 in all three groups. The highest AUC
was observed among females (0.602), followed by the overall sample
(0.596) and males (0.581).

![ROC curves for the overall sample, males, and
females](results/figures/01_roc_curves_rar_mets.png)

[View the ROC summary (CSV)](results/tables/ROC_summary.csv)

### 4.3. Subgroup Analysis

**Programming language: R**

Subgroup analysis examined the association between continuous RAR and
MetS across age groups, gender, ethnicity, and education categories.

The association was statistically significant among participants younger
than 60 years (OR = 2.178, 95% CI: 1.601–2.962), but not among
participants aged 60 years or older (OR = 1.161, 95% CI: 0.727–1.855).

Significant associations were observed in both males and females and
across all five ethnicity categories. Among education categories,
statistically significant associations were observed in categories 2 and
4.

![Subgroup analysis forest plot for continuous RAR and
MetS](results/figures/02_subgroup_forest_plot_rar_mets.png)

[View the subgroup results (CSV)](results/tables/Subgroup_OR_long.csv)

### 4.4. Multivariable Logistic Regression

**Programming language: R**

The main analysis evaluated the association between RAR and MetS and its
individual components using three logistic regression models.

The following results are from the fully adjusted model (Model 3).

| Outcome      | OR (95% CI)         | P-value | P for trend |
|--------------|---------------------|--------:|------------:|
| MetS         | 1.848 (1.430–2.388) | \<0.001 |     \<0.001 |
| Elevated BP  | 1.323 (1.021–1.713) |   0.034 |       0.108 |
| Elevated WC  | 3.311 (2.501–4.383) | \<0.001 |     \<0.001 |
| Elevated FPG | 1.152 (0.901–1.471) |   0.259 |       0.072 |
| Elevated TG  | 1.218 (0.876–1.694) |   0.240 |       0.730 |
| Low HDL-C    | 1.425 (1.109–1.832) |   0.006 |       0.035 |

In Model 3, continuous RAR was significantly associated with MetS,
elevated BP, elevated WC, and low HDL-C. The strongest association was
observed with elevated WC. Associations with elevated FPG and elevated
TG were not statistically significant. The quartile trend tests were
significant for MetS, elevated WC, and low HDL-C, but not for elevated
BP, FPG, or TG.

**Main regression results**

![Main regression results: MetS and elevated blood
pressure](results/figures/03_table4_main_mets_bp.png)

![Main regression results: elevated waist circumference, fasting
glucose, and
triglycerides](results/figures/04_table4_main_wc_fpg_tg.png)

![Main regression results: low HDL
cholesterol](results/figures/05_table4_main_low_hdl_c.png)

### 4.5. Sensitivity Analysis

**Programming language: R**

A sensitivity analysis was performed among participants aged 40 years
and older. The results below present the fully adjusted model (Model 3).

| Outcome      | OR (95% CI)         | P-value | P for trend |
|--------------|---------------------|--------:|------------:|
| MetS         | 1.423 (1.049–1.932) |   0.024 |       0.097 |
| Elevated BP  | 1.206 (0.892–1.632) |   0.224 |       0.406 |
| Elevated WC  | 1.922 (1.340–2.756) | \<0.001 |       0.012 |
| Elevated FPG | 1.078 (0.776–1.498) |   0.653 |       0.436 |
| Elevated TG  | 0.989 (0.658–1.487) |   0.958 |       0.691 |
| Low HDL-C    | 1.030 (0.734–1.447) |   0.863 |       0.774 |

In this age-restricted analysis, the association between continuous RAR
and MetS remained statistically significant. A significant association
was also observed with elevated WC. The associations with elevated BP,
FPG, TG, and low HDL-C were not statistically significant in Model 3.
Among the quartile trend tests, elevated WC was the only outcome with a
statistically significant trend in Model 3.

**Sensitivity analysis results**

![Sensitivity analysis: MetS and elevated blood
pressure](results/figures/06_table5_sensitivity_mets_bp.png)

![Sensitivity analysis: elevated waist circumference, fasting glucose,
and triglycerides](results/figures/07_table5_sensitivity_wc_fpg_tg.png)

![Sensitivity analysis: low HDL
cholesterol](results/figures/08_table5_sensitivity_low_hdl_c.png)

## 5. Repository Structure

``` text
nhanes-rar-metabolic-syndrome/
│
├── README.md
│
├── Python/
│   ├── preprocess_nhanes.py
│   └── table2_rar_pearson.py
│
├── R/
│   ├── README.md
│   ├── plot_archived_results.R
│   ├── table1_baseline_characteristics.R
│   ├── table3_univariate_mets.R
│   ├── table4_logistic_regression.R
│   └── table5_sensitivity_analysis.R
│
├── data/
│   ├── README.md
│   ├── NHANES_Guo2024_GHIJ_MEDIUM.csv
│   ├── NHANES_Guo2024_GHIJ_MEDIUM.sav
│   ├── NHANES_Guo2024_GHIJ_RELAXED.csv
│   ├── NHANES_Guo2024_GHIJ_RELAXED.sav
│   ├── NHANES_Guo2024_GHIJ_STRICT.csv
│   └── NHANES_Guo2024_GHIJ_STRICT.sav
│
├── docs/
│   └── cohort-and-limitations.md
│
└── results/
    ├── figures/
    ├── html/
    └── tables/
```

## 6. Running the Analysis

Run commands from the repository root directory.

### Python preprocessing

Install the required Python packages:

``` bash
pip install pandas numpy scikit-learn pyreadstat
```

Run the preprocessing script:

``` bash
python Python/preprocess_nhanes.py
```

The preprocessing script requires the corresponding NHANES XPT source
modules to be available beside the script.

### Pearson correlation analysis

Install SciPy:

``` bash
pip install pandas scipy
```

Run:

``` bash
python Python/table2_rar_pearson.py
```

### R analyses

Install R and the packages required by each script. The main analysis
scripts can be run with:

``` bash
Rscript R/table1_baseline_characteristics.R
Rscript R/table3_univariate_mets.R
Rscript R/table4_logistic_regression.R
Rscript R/table5_sensitivity_analysis.R
```

The R scripts use packages including `haven`, `dplyr`, `tidyr`,
`survey`, `gt`, and `table1`.

## 7. NHANES Data Use and Attribution

The source data are public-use NHANES data provided by CDC/NCHS. Their
use is subject to the official **NCHS Data User Agreement**.

Users of NCHS public-use data must:

- Use the data for statistical analysis or reporting only.
- Make no attempt to identify any participant or establishment.
- Not link the data with individually identifiable data from NCHS or
  other sources.
- Not undertake efforts to assess disclosure-protection methods or
  re-identify participants.

CDC/NCHS states that data and materials produced by federal agencies are
generally in the public domain and may be reproduced without permission.
Materials originating from existing publications or third parties may
have separate citation or permission requirements.

**Official data-use and citation resources:**

- [NCHS Data User
  Agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html)
- [NHANES Suggested Citation
  Styles](https://wwwn.cdc.gov/Nchs/Nhanes/Nhanescitation.Aspx)
- [CDC NHANES Data Portal](https://www.cdc.gov/nchs/nhanes/)

**Suggested NHANES data citation**

Centers for Disease Control and Prevention (CDC). National Center for
Health Statistics (NCHS). National Health and Nutrition Examination
Survey Data. Hyattsville, MD: U.S. Department of Health and Human
Services, CDC. Cite the relevant survey cycles and source files used in
the analysis.

The repository does not currently specify a separate open-source license
for the project code.

## 8. Contact

For questions or difficulties implementing the analysis workflow, please
contact:

**Email:** \[pasand.arezoo@gmail.com\]
