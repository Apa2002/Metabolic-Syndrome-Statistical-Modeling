## ============================================================
## Table 3 (HTML, paper-like format)
## - Total / Non-MetS / MetS columns
## - Univariate analysis: Statistic + P
## - Continuous: Median (Q1, Q3) + Wilcoxon (Z)
## - Categorical: n (%) + Chi-square (X2)
## - Export to HTML (opens in browser)
## ============================================================

## -----------------------------
## 0) Packages (install if missing)
## -----------------------------
needed_pkgs <- c("haven", "dplyr", "stringr", "htmlTable")
to_install <- needed_pkgs[!needed_pkgs %in% rownames(installed.packages())]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)

library(haven)
library(dplyr)
library(stringr)
library(htmlTable)

## -----------------------------
## 1) Read SPSS (.sav)
## -----------------------------
dat <- read.csv("data/NHANES_Guo2024_GHIJ_MEDIUM.csv", check.names = FALSE)

## Convert labelled variables to factors so labels show nicely
dat <- dat %>% mutate(across(where(haven::is.labelled), ~ as_factor(.)))

## -----------------------------
## 2) Build MetS (Non-MetS vs MetS) from METS
## -----------------------------
if (!("METS" %in% names(dat))) stop("METS was not found in your dataset.")

dat <- dat %>%
  mutate(
    MetS_bin = case_when(
      METS %in% c("1", 1) ~ 1,
      METS %in% c("0", 0) ~ 0,
      TRUE ~ suppressWarnings(as.numeric(as.character(METS)))
    ),
    MetS = factor(MetS_bin, levels = c(0, 1), labels = c("Non-MetS", "MetS"))
  )

## -----------------------------
## 3) Variables for Table 3
##    (Use only those existing in your dataset)
## -----------------------------
vars_cont <- c(
  "RIDAGEYR", "INDFMPIR",
  "WBC", "RBC", "PLT",
  "ALT", "AST", "GGT",
  "TC", "LDL",
  "URIC_ACID",
  "RAR"
)

vars_cat <- c(
  "RIAGENDR", "RIDRETH1", "DMDEDUC2"
)

vars_cont <- vars_cont[vars_cont %in% names(dat)]
vars_cat  <- vars_cat[vars_cat %in% names(dat)]

## -----------------------------
## 4) Pretty labels (like paper)
## -----------------------------
var_label <- function(v) {
  dplyr::case_when(
    v == "RIDAGEYR"  ~ "Age",
    v == "RIAGENDR"  ~ "Gender %",
    v == "RIDRETH1"  ~ "Ethnicity %",
    v == "DMDEDUC2"  ~ "Education %",
    v == "INDFMPIR"  ~ "PIR",
    v == "WBC"       ~ "WBC, ×10^9/L",
    v == "RBC"       ~ "RBC, ×10^12/L",
    v == "PLT"       ~ "PLT, ×10^9/L",
    v == "ALT"       ~ "ALT, U/L",
    v == "AST"       ~ "AST, U/L",
    v == "GGT"       ~ "GGT, U/L",
    v == "TC"        ~ "TC, mg/dL",
    v == "LDL"       ~ "LDL-C, mg/dL",
    v == "URIC_ACID" ~ "Uric acid, mg/dL",
    v == "RAR"       ~ "RAR",
    TRUE ~ v
  )
}

fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("&lt;0.001")
  sprintf("%.3f", p)
}

fmt_median_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return("")
  q <- stats::quantile(x, probs = c(0.5, 0.25, 0.75), na.rm = TRUE, names = FALSE)
  sprintf("%.2f(%.2f,%.2f)", q[1], q[2], q[3])  # match compact paper style
}

fmt_n_pct <- function(k, n) {
  if (is.na(n) || n == 0) return("")
  sprintf("%d(%.2f%%)", k, 100 * k / n)
}

## -----------------------------
## 5) Build rows
## -----------------------------
rows <- list()

## N row (top)
N_total <- nrow(dat)
N_non   <- sum(dat$MetS == "Non-MetS", na.rm = TRUE)
N_mets  <- sum(dat$MetS == "MetS", na.rm = TRUE)

rows[["N"]] <- data.frame(
  Variable = "N",
  Total = as.character(N_total),
  NonMetS = as.character(N_non),
  MetS = as.character(N_mets),
  Statistic = "",
  P = "",
  stringsAsFactors = FALSE
)

## Continuous rows
for (v in vars_cont) {
  x_total <- dat[[v]]
  x_non   <- dat[[v]][dat$MetS == "Non-MetS"]
  x_mets  <- dat[[v]][dat$MetS == "MetS"]

  total_txt <- fmt_median_iqr(x_total)
  non_txt   <- fmt_median_iqr(x_non)
  mets_txt  <- fmt_median_iqr(x_mets)

  wt <- tryCatch(stats::wilcox.test(x_non, x_mets, exact = FALSE), error = function(e) NULL)

  stat_txt <- ""
  p_txt <- ""
  if (!is.null(wt)) {
    p_txt <- fmt_p(wt$p.value)

    ## Z from p-value + direction (paper-like)
    dir <- sign(stats::median(x_non, na.rm = TRUE) - stats::median(x_mets, na.rm = TRUE))
    z <- tryCatch(stats::qnorm(wt$p.value / 2) * dir, error = function(e) NA_real_)
    if (!is.na(z)) stat_txt <- sprintf("Z = %.3f", z)
  }

  rows[[v]] <- data.frame(
    Variable = var_label(v),
    Total = total_txt,
    NonMetS = non_txt,
    MetS = mets_txt,
    Statistic = stat_txt,
    P = p_txt,
    stringsAsFactors = FALSE
  )
}

## Categorical rows (header + levels)
for (v in vars_cat) {
  f <- dat[[v]]
  if (!is.factor(f)) f <- factor(f)

  tab <- table(f, dat$MetS, useNA = "no")
  ct <- tryCatch(stats::chisq.test(tab), error = function(e) NULL)

  stat_txt <- ""
  p_txt <- ""
  if (!is.null(ct)) {
    stat_txt <- sprintf("X2 = %.3f", unname(ct$statistic))
    p_txt <- fmt_p(ct$p.value)
  }

  ## Header row for this categorical variable
  rows[[paste0(v, "_header")]] <- data.frame(
    Variable = var_label(v),
    Total = "",
    NonMetS = "",
    MetS = "",
    Statistic = stat_txt,
    P = p_txt,
    stringsAsFactors = FALSE
  )

  ## Level rows
  levs <- levels(f)
  totalN <- sum(!is.na(f))
  nonN   <- sum(dat$MetS == "Non-MetS" & !is.na(f))
  metsN  <- sum(dat$MetS == "MetS" & !is.na(f))

  for (L in levs) {
    k_total <- sum(f == L, na.rm = TRUE)
    k_non   <- sum(f == L & dat$MetS == "Non-MetS", na.rm = TRUE)
    k_mets  <- sum(f == L & dat$MetS == "MetS", na.rm = TRUE)

    rows[[paste0(v, "_", L)]] <- data.frame(
      Variable = paste0("&nbsp;&nbsp;&nbsp;&nbsp;", L),  # indentation like paper
      Total = fmt_n_pct(k_total, totalN),
      NonMetS = fmt_n_pct(k_non, nonN),
      MetS = fmt_n_pct(k_mets, metsN),
      Statistic = "",
      P = "",
      stringsAsFactors = FALSE
    )
  }
}

tab3 <- bind_rows(rows)

## -----------------------------
## 6) Make HTML table (paper-like styling)
## -----------------------------
colnames(tab3) <- c("Variable", "Total", "Non-MetS", "MetS", "Statistic", "P")

## Multi-header like the paper:
## - First header row: Variable | Total | Non-MetS | MetS | Univariate analysis (spans 2)
## - Second header row: (blank) | (blank) | (blank) | (blank) | Statistic | P

header1 <- c("Variable", "Total", "Non-MetS", "MetS", "Univariate analysis", "Univariate analysis")
header2 <- c("", "", "", "", "Statistic", "P")

## htmlTable supports grouped headers via cgroup + n.cgroup
## We'll implement a clean look with CSS + bold top/bottom rules.

html_out <- htmlTable(
  tab3,
  header = header2,
  cgroup = header1,
  n.cgroup = c(1, 1, 1, 1, 2, 0),  # trick: we'll handle spanning by manual CSS below
  rnames = FALSE,
  css.cell = "padding:4px 10px; font-size:12px; white-space:nowrap;",
  css.table = "border-collapse:collapse; width:100%;",
  align = "lrrrrr"
)

## Because htmlTable's cgroup spanning can be finicky, we wrap with our own HTML header.
## We'll write a fully controlled HTML file.

title <- "Table 3  Univariate analysis of determinants of MetS in study subjects"

dir.create("results/html", recursive = TRUE, showWarnings = FALSE)
html_file <- "results/html/Table3_Univariate_MetS.html"

html_page <- paste0(
  "<html><head><meta charset='UTF-8'>",
  "<style>
    body { font-family: Arial, sans-serif; margin: 24px; }
    .title { font-size: 14px; font-weight: bold; margin-bottom: 8px; }
    table { border-collapse: collapse; width: 100%; }
    thead tr:first-child th { border-top: 2px solid #000; }
    thead th { border-bottom: 1px solid #000; padding: 6px 10px; font-size: 12px; }
    tbody td { padding: 4px 10px; font-size: 12px; }
    tbody tr:last-child td { border-bottom: 2px solid #000; }
    .subhdr { text-align: center; font-weight: bold; }
    .right { text-align: right; }
    .left { text-align: left; }
  </style></head><body>",
  "<div class='title'>", title, "</div>",
  "<table>",
  "<thead>",
  "<tr>
     <th class='left'>Variable</th>
     <th class='right'>Total</th>
     <th class='right'>Non-MetS</th>
     <th class='right'>MetS</th>
     <th class='subhdr' colspan='2'>Univariate analysis</th>
   </tr>",
  "<tr>
     <th></th><th></th><th></th><th></th>
     <th class='right'>Statistic</th>
     <th class='right'>P</th>
   </tr>",
  "</thead>",
  "<tbody>",
  paste0(
    apply(tab3, 1, function(r) {
      paste0(
        "<tr>",
        "<td class='left'>", r[["Variable"]], "</td>",
        "<td class='right'>", r[["Total"]], "</td>",
        "<td class='right'>", r[["Non-MetS"]], "</td>",
        "<td class='right'>", r[["MetS"]], "</td>",
        "<td class='right'>", r[["Statistic"]], "</td>",
        "<td class='right'>", r[["P"]], "</td>",
        "</tr>"
      )
    }),
    collapse = "\n"
  ),
  "</tbody></table>",
  "<div style='margin-top:10px; font-size:11px; font-style:italic;'>
     PIR family income to poverty ratio; WBC white blood cell; RBC red blood cell; PLT platelet;
     ALT alanine aminotransferase; AST aspartate aminotransferase; GGT gamma-glutamyl transferase;
     TC total cholesterol; LDL-C low-density lipoprotein cholesterol; RAR red cell distribution width to albumin ratio.
   </div>",
  "</body></html>"
)

writeLines(html_page, con = html_file)

message("Saved HTML: ", normalizePath(html_file, winslash = "/"))
browseURL(html_file)
