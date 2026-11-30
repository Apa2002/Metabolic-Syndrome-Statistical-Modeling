# ============================================================
# WHOLE RUNNABLE CODE — Table 4 (3 models × 6 outcomes)
# FIXES INCLUDED:
#  1) Continuous exposure uses RAW RAR (per 1-unit) like the paper
#  2) Low HDL-C outcome is rebuilt (sex-specific) from HDL_MGDL + RIAGENDR
#  3) RAR quartiles are rebuilt from RAW RAR (not using pre-made RAR_QUARTILES)
#  4) Quartiles are computed WITHIN the analysis sample of EACH (outcome × model),
#     to match how papers usually do it (and to get quartile ORs closer to paper).
#  5) Robust against contrasts errors (drops covariates with <2 levels in sample)
# Output:
#  - table4_long, table4_wide2
#  - Table4_like.html
# ============================================================

library(dplyr)
library(tidyr)
library(survey)
library(gt)

options(survey.lonely.psu = "adjust")

# ------------------------------------------------------------
# 0) Data (already in R)
# ------------------------------------------------------------
df <- read.csv("data/NHANES_Guo2024_GHIJ_MEDIUM.csv", check.names = FALSE)
stopifnot(is.data.frame(df))

# ------------------------------------------------------------
# 1) Base dataset: types + core variables
# ------------------------------------------------------------
df2 <- df %>%
  mutate(
    # outcomes already 0/1 in your dataset
    METS  = as.integer(METS),
    E_BP  = as.integer(E_BP),
    E_WC  = as.integer(E_WC),
    E_FPG = as.integer(E_FPG),
    E_TG  = as.integer(E_TG),

    # exposure
    RAR = as.numeric(RAR),

    # factors
    RIAGENDR = factor(RIAGENDR),
    RIDRETH1 = factor(RIDRETH1),
    DMDEDUC2 = factor(DMDEDUC2)
  ) %>%
  filter(!is.na(WTSAF_ADJ))

# ---- Rebuild Low HDL-C outcome (sex-specific)
# NHANES RIAGENDR: 1=Male, 2=Female
# Low HDL: Male <40, Female <50 (mg/dL)
df2 <- df2 %>%
  mutate(
    LowHDL_paper = case_when(
      RIAGENDR == 1 ~ as.integer(HDL_MGDL < 40),
      RIAGENDR == 2 ~ as.integer(HDL_MGDL < 50),
      TRUE ~ NA_integer_
    )
  )

# ------------------------------------------------------------
# 2) Covariates (only those available in your dataset)
# ------------------------------------------------------------
cov_m1 <- character(0)
cov_m2 <- c("RIDAGEYR", "RIAGENDR", "RIDRETH1")
cov_m3 <- c(
  "RIDAGEYR","RIAGENDR","RIDRETH1","DMDEDUC2",
  "INDFMPIR","WBC","RBC","PLT","ALT","GGT","TC","LDL","URIC_ACID"
)

keep_existing <- function(vars, data) unlist(vars[vars %in% names(data)], use.names = FALSE)
cov_m2 <- keep_existing(cov_m2, df2)
cov_m3 <- keep_existing(cov_m3, df2)

# ------------------------------------------------------------
# 3) Utilities to avoid contrasts errors and to match samples
# ------------------------------------------------------------
drop_bad_covars <- function(data, covars) {
  covars <- covars[covars %in% names(data)]
  if (length(covars) == 0) return(character(0))

  ok <- vapply(covars, function(v) {
    x <- data[[v]]
    x_no <- x[!is.na(x)]
    if (length(x_no) == 0) return(FALSE)
    if (is.factor(x)) return(nlevels(droplevels(x)) >= 2)
    if (is.character(x)) return(length(unique(x_no)) >= 2)
    length(unique(x_no)) >= 2
  }, logical(1))

  covars[ok]
}

# Build analysis sample for a given outcome + covars (used for BOTH continuous & quartiles)
get_analysis_sample <- function(outcome, covars, data, weight_var="WTSAF_ADJ") {

  needed <- unique(c(outcome, "RAR", weight_var, covars))

  d <- data %>%
    select(any_of(needed)) %>%
    filter(!is.na(.data[[weight_var]])) %>%
    drop_na(any_of(c(outcome, "RAR", weight_var))) %>%
    droplevels()

  # drop covars with <2 levels, then drop NA on remaining covars
  cov2 <- drop_bad_covars(d, covars)
  if (length(cov2) > 0) d <- d %>% drop_na(all_of(cov2)) %>% droplevels()

  cov3 <- drop_bad_covars(d, cov2) # re-check after dropping NAs
  needed2 <- unique(c(outcome, "RAR", weight_var, cov3))

  d <- d %>%
    select(all_of(needed2)) %>%
    drop_na(all_of(needed2)) %>%
    droplevels()

  list(data=d, covars=cov3)
}

# Create quartiles INSIDE analysis sample
add_quartiles_in_sample <- function(d) {
  d %>%
    mutate(
      RAR_Q_num = ntile(RAR, 4),
      RAR_QUARTILES = factor(RAR_Q_num, levels = 1:4, labels = c("Q1","Q2","Q3","Q4"))
    )
}

# Fit survey logit on a provided sample
fit_svy_logit_on_sample <- function(outcome, x, covars, d, weight_var="WTSAF_ADJ") {
  if (nrow(d) == 0) stop(paste("No observations left for", outcome))
  des <- svydesign(ids = ~1, weights = as.formula(paste0("~", weight_var)), data = d)
  fml <- as.formula(paste0(outcome, " ~ ", paste(c(x, covars), collapse = " + ")))
  m <- svyglm(fml, design = des, family = quasibinomial())
  attr(m, "n_used") <- nrow(d)
  m
}

or_ci <- function(model, term) {
  b  <- coef(model)[term]
  se <- sqrt(vcov(model)[term, term])
  p  <- summary(model)$coefficients[term, "Pr(>|t|)"]
  tibble(OR = exp(b), LCL = exp(b - 1.96*se), UCL = exp(b + 1.96*se), p_value = p)
}

or_ci_quartiles <- function(model) {
  terms <- grep("^RAR_QUARTILES", names(coef(model)), value = TRUE)
  bind_rows(lapply(terms, function(tt) {
    out <- or_ci(model, tt)
    out$level <- gsub("^RAR_QUARTILES", "", tt)
    out
  })) %>%
    select(level, OR, LCL, UCL, p_value) %>%
    arrange(level)
}

p_for_trend <- function(outcome, covars, data) {
  samp <- get_analysis_sample(outcome, covars, data)
  d <- add_quartiles_in_sample(samp$data)
  cov_used <- samp$covars

  des <- svydesign(ids = ~1, weights = ~WTSAF_ADJ, data = d)
  fml <- as.formula(paste0(outcome, " ~ RAR_Q_num", if (length(cov_used)>0) paste0(" + ", paste(cov_used, collapse=" + ")) else ""))
  m <- svyglm(fml, design = des, family = quasibinomial())
  summary(m)$coefficients["RAR_Q_num", "Pr(>|t|)"]
}

# ------------------------------------------------------------
# 4) Run Table 4
# ------------------------------------------------------------
outcomes <- c("METS","E_BP","E_WC","E_FPG","E_TG","LowHDL_paper")

run_table4_one_outcome <- function(outcome, data) {

  run_one_model <- function(model_name, covars) {

    samp <- get_analysis_sample(outcome, covars, data)
    d0 <- samp$data
    cov_used <- samp$covars

    # Continuous (RAR raw)
    m_cont <- fit_svy_logit_on_sample(outcome, "RAR", cov_used, d0)
    cont_row <- or_ci(m_cont, "RAR") %>%
      mutate(model=model_name, row="Continuous", n=attr(m_cont,"n_used"))

    # Quartiles in same sample
    d1 <- add_quartiles_in_sample(d0)
    m_q <- fit_svy_logit_on_sample(outcome, "RAR_QUARTILES", cov_used, d1)

    q_ref <- tibble(level="Q1", OR=NA_real_, LCL=NA_real_, UCL=NA_real_, p_value=NA_real_)
    q_rows <- bind_rows(q_ref, or_ci_quartiles(m_q)) %>%
      mutate(model=model_name, row=level, n=attr(m_q,"n_used")) %>%
      select(model, row, OR, LCL, UCL, p_value, n)

    # Trend
    p_tr <- p_for_trend(outcome, cov_used, data)
    tr_row <- tibble(
      model=model_name, row="P_for_trend",
      OR=NA_real_, LCL=NA_real_, UCL=NA_real_,
      p_value=p_tr, n=NA_integer_
    )

    bind_rows(
      cont_row %>% select(model, row, OR, LCL, UCL, p_value, n),
      q_rows,
      tr_row
    )
  }

  out <- bind_rows(
    run_one_model("Model1", cov_m1),
    run_one_model("Model2", cov_m2),
    run_one_model("Model3", cov_m3)
  ) %>%
    mutate(outcome = outcome) %>%
    select(outcome, model, row, OR, LCL, UCL, p_value, n)

  out
}

table4_long <- bind_rows(lapply(outcomes, run_table4_one_outcome, data = df2)) %>%
  mutate(
    OR_CI = case_when(
      row == "P_for_trend" ~ "",
      is.na(OR) ~ "Ref.",
      TRUE ~ sprintf("%.3f (%.3f, %.3f)", OR, LCL, UCL)
    ),
    p_txt = case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "<0.001",
      TRUE ~ sprintf("%.3f", p_value)
    )
  )

table4_wide <- table4_long %>%
  select(outcome, row, model, OR_CI, p_txt) %>%
  pivot_wider(
    names_from  = model,
    values_from = c(OR_CI, p_txt),
    names_glue  = "{model}_{.value}"
  )

# ------------------------------------------------------------
# 5) Format like the paper + HTML output
# ------------------------------------------------------------
outcome_labels <- c(
  "METS"  = "MetS",
  "E_BP"  = "Elevated BP",
  "E_WC"  = "Elevated WC",
  "E_FPG" = "Elevated FPG",
  "E_TG"  = "Elevated TG",
  "LowHDL_paper" = "Low HDL-C"
)

paper_outcome_order <- c("METS","E_BP","E_WC","E_FPG","E_TG","LowHDL_paper")
row_order <- c("Continuous","Q1","Q2","Q3","Q4","P_for_trend")

table4_wide2 <- table4_wide %>%
  mutate(
    outcome = factor(outcome, levels = paper_outcome_order),
    row = factor(row, levels = row_order)
  ) %>%
  arrange(outcome, row) %>%
  mutate(
    outcome = recode(as.character(outcome), !!!outcome_labels),
    row = as.character(row)
  ) %>%
  select(
    outcome, row,
    Model1_OR_CI, Model1_p_txt,
    Model2_OR_CI, Model2_p_txt,
    Model3_OR_CI, Model3_p_txt
  )

print(table4_wide2, n = Inf, width = Inf)

t_html <- table4_wide2 %>%
  gt(groupname_col = "outcome") %>%
  cols_label(
    row = "",
    Model1_OR_CI = "OR (95% CI)", Model1_p_txt = "P",
    Model2_OR_CI = "OR (95% CI)", Model2_p_txt = "P",
    Model3_OR_CI = "OR (95% CI)", Model3_p_txt = "P"
  ) %>%
  tab_spanner(label = "Model 1", columns = c(Model1_OR_CI, Model1_p_txt)) %>%
  tab_spanner(label = "Model 2", columns = c(Model2_OR_CI, Model2_p_txt)) %>%
  tab_spanner(label = "Model 3", columns = c(Model3_OR_CI, Model3_p_txt)) %>%
  tab_options(table.font.size = "12px", row_group.font.weight = "bold")

t_html
dir.create("results/html", recursive = TRUE, showWarnings = FALSE)
gtsave(t_html, "results/html/Table4_like.html")
cat("Saved: Table4_like.html\n")
