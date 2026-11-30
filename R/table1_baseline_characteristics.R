############################################################
# Project   : NHANES Guo 2024 Analysis
# Purpose   : Generate baseline characteristics (Table 1)
# Data      : NHANES_Guo2024_GHIJ_MEDIUM.sav
# Grouping  : RAR quartiles
# Author    : Arezoo Pasand
# Created   : 2026-02-10
#
# Notes:
# - This script is designed to run from top to bottom in a
#   clean R session (script-safe).
# - Working directory must be set to the folder containing
#   the SPSS (.sav) data file.
# - All required packages are installed and loaded within
#   the script.
# - Statistical tests:
#     * Normality: Kolmogorov–Smirnov test
#     * Continuous variables: ANOVA or Kruskal–Wallis
#     * Categorical variables: Chi-square test
##########################################################
## =========================================================
rm(list = ls())
cat("\014")   # clear console

## =========================================================
## Working directory (set ONCE for script)
## =========================================================
# Run this script from the repository root directory.

stopifnot(
  file.exists("data/NHANES_Guo2024_GHIJ_MEDIUM.csv")
)

## =========================================================
## Packages
## =========================================================
needed_pkgs <- c("haven", "dplyr", "table1")

to_install <- needed_pkgs[!needed_pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) {
  install.packages(to_install, dependencies = TRUE)
}

library(haven)
library(dplyr)
library(table1)

## =========================================================
## Read SPSS file + convert labelled to factor
## =========================================================
NHANES <- read.csv("data/NHANES_Guo2024_GHIJ_MEDIUM.csv", check.names = FALSE)

## =========================================================
## Fix floating-point tiny values (PIR ≈ 0)
## =========================================================
NHANES <- NHANES %>%
  mutate(
    INDFMPIR = ifelse(abs(INDFMPIR) < 1e-6, 0, INDFMPIR)
  )

## =========================================================
## Create RAR quartiles with ranges (paper style)
## =========================================================
q <- quantile(
  NHANES$RAR,
  probs = c(0, 0.25, 0.50, 0.75, 1),
  na.rm = TRUE
)

rar_labels <- c(
  sprintf("Q1(%.4f–%.4f)", q[1], q[2]),
  sprintf("Q2(%.4f–%.4f)", q[2], q[3]),
  sprintf("Q3(%.4f–%.4f)", q[3], q[4]),
  sprintf("Q4(%.4f–%.4f)", q[4], q[5])
)

NHANES <- NHANES %>%
  mutate(
    RAR_Q = cut(
      RAR,
      breaks = q,
      include.lowest = TRUE,
      labels = rar_labels
    )
  )

## =========================================================
## Derived variables (as in the article)
## =========================================================
NHANES <- NHANES %>%
  mutate(
    Elevated_TG = factor(
      ifelse(TG_MGDL >= 150, "Yes", "No"),
      levels = c("No", "Yes")
    ),
    Low_HDL = factor(
      case_when(
        RIAGENDR == "Male"   & HDL_MGDL < 40 ~ "Yes",
        RIAGENDR == "Female" & HDL_MGDL < 50 ~ "Yes",
        TRUE ~ "No"
      ),
      levels = c("No", "Yes")
    )
  )

## =========================================================
## P-value function (KS → ANOVA / Kruskal)
## =========================================================
pvalue_ks <- function(x, ...) {

  y <- unlist(x)
  g <- factor(rep(seq_along(x), times = sapply(x, length)))

  if (is.numeric(y)) {

    ks_p <- sapply(x, function(v) {
      v <- v[is.finite(v)]
      if (length(v) < 5 || sd(v) == 0) return(NA_real_)
      z <- (v - mean(v)) / sd(v)
      suppressWarnings(ks.test(z, "pnorm")$p.value)
    })

    p <- if (all(ks_p > 0.05, na.rm = TRUE)) {
      summary(aov(y ~ g))[[1]][["Pr(>F)"]][1]
    } else {
      kruskal.test(y ~ g)$p.value
    }

  } else {

    p <- chisq.test(table(y, g))$p.value

  }

  c("", format.pval(p, digits = 3, eps = 0.001))
}

## =========================================================
## Table 1 (publication-ready)
## =========================================================
tab1 <- table1(
  ~ RIDAGEYR +
    factor(RIAGENDR) +
    factor(RIDRETH1) +
    factor(DMDEDUC2) +
    INDFMPIR +
    BMXBMI +
    WHTR +
    RDW_PCT +
    ALB_GDL +
    RAR +
    FPG_MGDL +
    TG_MGDL +
    HDL_MGDL +
    TC +
    LDL +
    SBP_MEAN +
    DBP_MEAN +
    INS_UUML +
    HOMA_IR +
    factor(METS) +
    factor(Elevated_TG) +
    factor(Low_HDL)
  | RAR_Q,
  data = NHANES,
  overall = TRUE,
  extra.col = list(`P-value` = pvalue_ks)
)

print(tab1)
