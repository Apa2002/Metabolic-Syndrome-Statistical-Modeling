# -*- coding: utf-8 -*-
"""
Guo et al. 2024 (BMC Endocrine Disorders 24:227) - Paper-like preprocessing
NHANES cycles: G/H/I/J (2011-2018)

Changes made vs your script:
1) Fixes SPSS SAV writing for older pyreadstat (no variable_labels arg).
2) Writes per-file codebook CSV (variable labels + value labels) alongside SAV.
3) Fixes a silent issue: BMI/INS/HOMA outliers or negatives can appear after MI;
   - clamps INS_UUML and HOMA_IR to >=0 after imputation (optional but recommended).
4) Adds optional "paper-like" RAR cutpoints mode:
   - use qcut (default)
   - or use fixed cutpoints if you enter them (commented).
"""

import os
import warnings
import numpy as np
import pandas as pd

from sklearn.experimental import enable_iterative_imputer  # noqa: F401
from sklearn.impute import IterativeImputer

import pyreadstat

# =========================
# 0) PATH
# =========================
try:
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
except NameError:
    pass


# =========================
# 1) IO HELPERS
# =========================
def load_and_combine(file_prefix: str, cycles):
    combined = []
    missing_cycles = []
    for c in cycles:
        candidates = [
            f"{file_prefix}_{c}.xpt", f"{file_prefix}_{c}.XPT",
            f"{file_prefix}_{c} (1).xpt", f"{file_prefix}_{c} (1).XPT",
        ]
        found = False
        for fn in candidates:
            if os.path.exists(fn):
                try:
                    tmp = pd.read_sas(fn, format="xport")
                    tmp.columns = tmp.columns.str.upper()
                    combined.append(tmp)
                    print(f"Loaded: {fn}")
                    found = True
                    break
                except Exception as e:
                    print(f"Error reading {fn}: {e}")
        if not found:
            missing_cycles.append(c)
            print(f"Warning: {file_prefix}_{c} not found.")
    if not combined:
        return pd.DataFrame(), missing_cycles
    out = pd.concat(combined, ignore_index=True)
    out.columns = out.columns.str.upper()
    return out, missing_cycles


def safe_merge(left, right, how="left"):
    if right is None or right.empty:
        return left
    return left.merge(right, on="SEQN", how=how)


def log_step(df, title, before=None):
    if before is None:
        print(f"[{title}] N = {len(df):,}")
    else:
        print(f"[{title}] N = {len(df):,}  (removed {before - len(df):,})")


def recode_7_9_to_nan(s: pd.Series) -> pd.Series:
    return s.replace({
        7: np.nan, 9: np.nan,
        77: np.nan, 99: np.nan,
        777: np.nan, 999: np.nan,
        7777: np.nan, 9999: np.nan
    })


def winsorize_iqr(series: pd.Series) -> pd.Series:
    x = pd.to_numeric(series, errors="coerce").dropna()
    if x.empty:
        return pd.to_numeric(series, errors="coerce")
    q1 = x.quantile(0.25)
    q3 = x.quantile(0.75)
    iqr = q3 - q1
    if pd.isna(iqr) or iqr == 0:
        return pd.to_numeric(series, errors="coerce")
    lo = q1 - 1.5 * iqr
    hi = q3 + 1.5 * iqr
    return pd.to_numeric(series, errors="coerce").clip(lower=lo, upper=hi)


def zscore(s: pd.Series) -> pd.Series:
    s = pd.to_numeric(s, errors="coerce")
    mu = s.mean()
    sd = s.std(ddof=0)
    if pd.isna(sd) or sd == 0:
        return s * 0
    return (s - mu) / sd


def coalesce_suffix_aware(df: pd.DataFrame, base_names):
    """
    Coalesce base names with suffixes produced by merges: base, base_X, base_Y, etc.
    combine_first in that order.
    """
    out = pd.Series(np.nan, index=df.index)
    used_cols = []
    for base in base_names:
        candidates = [base, f"{base}_X", f"{base}_Y", f"{base}_x", f"{base}_y"]
        for c in candidates:
            if c in df.columns:
                before_na = out.isna().sum()
                out = out.combine_first(df[c])
                after_na = out.isna().sum()
                if after_na < before_na:
                    used_cols.append(c)
    return out, used_cols


def count_nonmissing_among(df, cols):
    cols = [c for c in cols if c in df.columns]
    if not cols:
        return pd.Series(0, index=df.index)
    return df[cols].notna().sum(axis=1)


def write_codebook_csv(path_csv, variable_labels, value_labels):
    """
    Writes a simple codebook so you still have labels even if pyreadstat can't embed them.
    """
    rows = []
    for var, lab in variable_labels.items():
        rows.append({"variable": var, "variable_label": lab, "value": "", "value_label": ""})
        if var in value_labels:
            for v, vl in value_labels[var].items():
                rows.append({"variable": var, "variable_label": lab, "value": v, "value_label": vl})
    pd.DataFrame(rows).to_csv(path_csv, index=False)


# =========================
# 2) LOAD MODULES
# =========================
print("\n--- Phase 1: Data Loading ---")
cycles = ["G", "H", "I", "J"]

demo,   miss_demo   = load_and_combine("DEMO", cycles)
bmx,    miss_bmx    = load_and_combine("BMX", cycles)
bpx,    miss_bpx    = load_and_combine("BPX", cycles)
biopro, miss_biopro = load_and_combine("BIOPRO", cycles)
cbc,    miss_cbc    = load_and_combine("CBC", cycles)
hdl,    miss_hdl    = load_and_combine("HDL", cycles)
trigly, miss_trigly = load_and_combine("TRIGLY", cycles)
glu,    miss_glu    = load_and_combine("GLU", cycles)
ins,    miss_ins    = load_and_combine("INS", cycles)
mcq,    miss_mcq    = load_and_combine("MCQ", cycles)

tchol,  miss_tchol  = load_and_combine("TCHOL", cycles)

smq,    miss_smq    = load_and_combine("SMQ", cycles)
alq,    miss_alq    = load_and_combine("ALQ", cycles)
paq,    miss_paq    = load_and_combine("PAQ", cycles)

print("\nNOTE about insulin files:")
print(f"- INS is missing for cycles: {miss_ins}")
print("- This may be OK because some cycles keep fasting insulin inside GLU (مثل GLU_G که LBXIN دارد).")
print("- This script coalesces insulin from INS and GLU automatically.\n")


# =========================
# 3) MERGE ONCE
# =========================
print("\n--- Phase 2: Merging Data ---")

df0 = demo.copy()

# core merges (inner like your pipeline)
df0 = safe_merge(df0, bmx, how="inner")
df0 = safe_merge(df0, bpx, how="inner")
df0 = safe_merge(df0, biopro, how="inner")
df0 = safe_merge(df0, cbc, how="inner")
df0 = safe_merge(df0, hdl, how="inner")
df0 = safe_merge(df0, mcq, how="inner")

# fasting labs
df0 = safe_merge(df0, glu, how="left")
df0 = safe_merge(df0, trigly, how="left")
df0 = safe_merge(df0, ins, how="left")

# covariates
df0 = safe_merge(df0, tchol, how="left")
df0 = safe_merge(df0, smq, how="left")
df0 = safe_merge(df0, alq, how="left")
df0 = safe_merge(df0, paq, how="left")

df0.columns = df0.columns.str.upper()
df0 = df0.copy()
log_step(df0, "After merge")

# recode survey special codes
for col in df0.columns:
    if col.startswith(("MCQ", "SMQ", "ALQ", "PAQ", "BPQ", "DIQ")):
        try:
            df0[col] = recode_7_9_to_nan(df0[col])
        except Exception:
            pass


# =========================
# 4) DERIVED (ONCE) + DIAGNOSTICS
# =========================
derived = {}

# RDW / Albumin
derived["RDW_PCT"], rdw_used = coalesce_suffix_aware(df0, ["LBXRDW"])
derived["ALB_GDL"], alb_used = coalesce_suffix_aware(df0, ["LBXSAL"])

# CBC routine
derived["WBC"], _ = coalesce_suffix_aware(df0, ["LBXWBCSI", "LBXWBC"])
derived["RBC"], _ = coalesce_suffix_aware(df0, ["LBXRBCSI", "LBXRBC"])
derived["PLT"], _ = coalesce_suffix_aware(df0, ["LBXPLTSI", "LBXPLT"])

# TG / HDL / Glucose
derived["TG_MGDL"], _ = coalesce_suffix_aware(df0, ["LBXTR"])
derived["HDL_MGDL"], _ = coalesce_suffix_aware(df0, ["LBDHDD"])
derived["FPG_MGDL"], _ = coalesce_suffix_aware(df0, ["LBXGLU"])
derived["FPG_MMOL"], _ = coalesce_suffix_aware(df0, ["LBDGLUSI"])

# fill mmol from mg/dL if needed
mask = derived["FPG_MMOL"].isna() & derived["FPG_MGDL"].notna()
derived["FPG_MMOL"] = derived["FPG_MMOL"].copy()
derived["FPG_MMOL"].loc[mask] = derived["FPG_MGDL"].loc[mask] / 18.0

# Insulin from GLU+INS (uU/mL and SI)
ins_uU, ins_uU_used = coalesce_suffix_aware(df0, ["LBXIN"])
ins_SI, ins_SI_used = coalesce_suffix_aware(df0, ["LBDINSI"])
ins_final = ins_uU.copy()
mask = ins_final.isna() & ins_SI.notna()
ins_final.loc[mask] = ins_SI.loc[mask] / 6.0
derived["INS_UUML"] = ins_final

# BP columns (strictness later)
sbp_cols = [c for c in ["BPXSY1", "BPXSY2", "BPXSY3"] if c in df0.columns]
dbp_cols = [c for c in ["BPXDI1", "BPXDI2", "BPXDI3"] if c in df0.columns]

# WHtR
if "BMXHT" in df0.columns and "BMXWAIST" in df0.columns:
    derived["WHTR"] = pd.to_numeric(df0["BMXWAIST"], errors="coerce") / pd.to_numeric(df0["BMXHT"], errors="coerce")
else:
    derived["WHTR"] = np.nan

# Model 3 covariates
derived["TC"], _ = coalesce_suffix_aware(df0, ["LBXTC"])
derived["LDL"], _ = coalesce_suffix_aware(df0, ["LBDLDL", "LBDLDLSI"])

# ALT/AST
derived["ALT"], alt_used = coalesce_suffix_aware(df0, ["LBXSATSI"])
derived["AST"], ast_used = coalesce_suffix_aware(df0, ["LBXSASSI"])

derived["GGT"], _ = coalesce_suffix_aware(df0, ["LBXSGT", "LBXSGTSI", "LBXGGT"])
derived["URIC_ACID"], _ = coalesce_suffix_aware(df0, ["LBXSUA", "LBXSUASI", "LBXUA"])

df0 = pd.concat([df0, pd.DataFrame(derived)], axis=1).copy()

# indices
df0["RAR"] = pd.to_numeric(df0["RDW_PCT"], errors="coerce") / pd.to_numeric(df0["ALB_GDL"], errors="coerce")
df0["HOMA_IR"] = (pd.to_numeric(df0["INS_UUML"], errors="coerce") * pd.to_numeric(df0["FPG_MMOL"], errors="coerce")) / 22.5

print("\n--- Diagnostics (to verify paper matching) ---")
print("RDW used columns:", rdw_used)
print("Albumin used columns:", alb_used)
print("Insulin uU cols used:", ins_uU_used)
print("Insulin SI cols used:", ins_SI_used)
print("ALT used columns:", alt_used, " | AST used columns:", ast_used)


# =========================
# 5) PIPELINE FUNCTION FOR MULTI VERSIONS
# =========================
def build_version(
    df_in: pd.DataFrame,
    version_name: str,
    bp_rule: str = "relaxed",
    require_complete_bp_for_mets: bool = True,
    enforce_biochem_step: bool = True,
    winsorize: bool = True,
    apply_missing_rule: bool = True,
    clamp_nonnegative_after_impute: bool = True,
    rar_bins_fixed=None,  # e.g. [2.33, 2.8696, 3.0952, 3.5015, np.inf]
):
    """
    bp_rule:
      - "relaxed": mean of available readings (>=1)
      - "medium": require >=2 readings for SBP and DBP
      - "strict": require all 3 readings for SBP and DBP

    rar_bins_fixed:
      If provided, uses fixed RAR cutpoints (paper-like).
      Example (you should verify exact paper cutpoints):
        [2.33, 2.8696, 3.0952, 3.5015, np.inf]
      Labels will be Q1..Q4.
    """
    df = df_in.copy()

    # ----- BP mean with strictness -----
    if sbp_cols and dbp_cols:
        sbp_count = count_nonmissing_among(df, sbp_cols)
        dbp_count = count_nonmissing_among(df, dbp_cols)

        df["SBP_MEAN"] = df[sbp_cols].mean(axis=1)
        df["DBP_MEAN"] = df[dbp_cols].mean(axis=1)

        if bp_rule == "medium":
            df.loc[sbp_count < 2, "SBP_MEAN"] = np.nan
            df.loc[dbp_count < 2, "DBP_MEAN"] = np.nan
        elif bp_rule == "strict":
            df.loc[sbp_count < 3, "SBP_MEAN"] = np.nan
            df.loc[dbp_count < 3, "DBP_MEAN"] = np.nan
        elif bp_rule != "relaxed":
            raise ValueError("bp_rule must be one of: relaxed/medium/strict")
    else:
        df["SBP_MEAN"] = np.nan
        df["DBP_MEAN"] = np.nan

    # recompute HOMA
    df["HOMA_IR"] = (pd.to_numeric(df["INS_UUML"], errors="coerce") * pd.to_numeric(df["FPG_MMOL"], errors="coerce")) / 22.5

    print(f"\n=== Building version: {version_name} | BP rule: {bp_rule} ===")
    log_step(df, "Start exclusions")

    # ---- exclusions
    before = len(df)
    df = df[df["RIDAGEYR"].notna()].copy()
    log_step(df, "Drop missing age", before)

    before = len(df)
    df = df[df["RIDAGEYR"] >= 18].copy()
    log_step(df, "Keep age>=18", before)

    if "RIDEXPRG" in df.columns:
        before = len(df)
        df = df[df["RIDEXPRG"] != 1].copy()
        log_step(df, "Exclude pregnant (RIDEXPRG==1)", before)

    cvd_cols = [c for c in ["MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"] if c in df.columns]
    if cvd_cols:
        before = len(df)
        any_cvd = np.zeros(len(df), dtype=bool)
        for c in cvd_cols:
            any_cvd |= (df[c] == 1)
        df = df[~any_cvd].copy()
        log_step(df, f"Exclude any CVD ({cvd_cols}=1)", before)

    if "MCQ160K" in df.columns:
        before = len(df)
        df = df[~((df["RIDAGEYR"] < 40) & (df["MCQ160K"] != 2))].copy()
        log_step(df, "Exclude <40 typical chest pain/unknown (MCQ160K!=2)", before)

    # fasting subsample
    weight_col = next((c for c in ["WTSAF2YR", "WTSAF2YR_GLU", "WTSAF2YR_TRI"] if c in df.columns), None)
    if weight_col:
        eps = 1e-6
        before = len(df)
        df[weight_col] = pd.to_numeric(df[weight_col], errors="coerce")
        df = df[df[weight_col].notna() & (df[weight_col] >= eps)].copy()
        log_step(df, f"Keep fasting subsample (>= {eps} in {weight_col})", before)
        df["WTSAF_ADJ"] = df[weight_col] / len(cycles)
    else:
        warnings.warn("No fasting weight found; fasting restriction skipped.")
        df["WTSAF_ADJ"] = np.nan

    # ----- MetS components (ATP III) -----
    df["METS_TG"] = np.where(df["TG_MGDL"].notna(), (pd.to_numeric(df["TG_MGDL"], errors="coerce") >= 150).astype(int), np.nan)

    df["METS_HDL"] = np.where(
        df["HDL_MGDL"].notna() & df["RIAGENDR"].notna(),
        np.where((df["RIAGENDR"] == 1) & (pd.to_numeric(df["HDL_MGDL"], errors="coerce") < 40), 1,
                 np.where((df["RIAGENDR"] == 2) & (pd.to_numeric(df["HDL_MGDL"], errors="coerce") < 50), 1, 0)),
        np.nan
    )

    df["METS_FPG"] = np.where(df["FPG_MGDL"].notna(), (pd.to_numeric(df["FPG_MGDL"], errors="coerce") >= 100).astype(int), np.nan)

    wc = pd.to_numeric(df["BMXWAIST"], errors="coerce") if "BMXWAIST" in df.columns else pd.Series(np.nan, index=df.index)
    df["METS_WC"] = np.where(
        wc.notna() & df["RIAGENDR"].notna(),
        np.where((df["RIAGENDR"] == 1) & (wc > 102), 1,
                 np.where((df["RIAGENDR"] == 2) & (wc > 88), 1, 0)),
        np.nan
    )

    df["METS_BP"] = np.where(
        df["SBP_MEAN"].notna() & df["DBP_MEAN"].notna(),
        ((pd.to_numeric(df["SBP_MEAN"], errors="coerce") >= 130) | (pd.to_numeric(df["DBP_MEAN"], errors="coerce") >= 85)).astype(int),
        np.nan
    )

    mets_components = ["METS_TG", "METS_HDL", "METS_FPG", "METS_WC", "METS_BP"]

    if require_complete_bp_for_mets:
        before = len(df)
        df = df.dropna(subset=mets_components).copy()
        log_step(df, "Drop NA in MetS components (includes BP)", before)
    else:
        before = len(df)
        df = df.dropna(subset=["METS_TG", "METS_HDL", "METS_FPG", "METS_WC"]).copy()
        log_step(df, "Drop NA in MetS components (excluding BP)", before)

    df["METS"] = (df[mets_components].sum(axis=1) >= 3).astype(int)

    # Require RDW & albumin
    before = len(df)
    df = df.dropna(subset=["RDW_PCT", "ALB_GDL"]).copy()
    log_step(df, "Require RDW & Albumin", before)

    # ----- blood routine + biochemical completeness -----
    if enforce_biochem_step:
        candidate_force = ["WBC", "RBC", "PLT", "TC", "LDL", "GGT", "URIC_ACID", "ALT", "AST"]
        force_vars = [v for v in candidate_force if (v in df.columns and df[v].notna().any())]
        before = len(df)
        df = df.dropna(subset=force_vars).copy()
        log_step(df, f"Drop NA in routine+biochem ({force_vars})", before)

    # ----- outliers -----
    cont_cols = [
        "RDW_PCT", "ALB_GDL", "RAR",
        "TG_MGDL", "HDL_MGDL", "FPG_MGDL", "FPG_MMOL",
        "INS_UUML", "HOMA_IR",
        "BMXBMI", "BMXWAIST", "WHTR",
        "SBP_MEAN", "DBP_MEAN",
        "WBC", "RBC", "PLT", "ALT", "AST", "GGT", "TC", "LDL", "URIC_ACID"
    ]
    if winsorize:
        for c in cont_cols:
            if c in df.columns and df[c].notna().any():
                df[c] = winsorize_iqr(df[c])

    # ----- missing rule (>20% drop var; MI for remaining) -----
    if apply_missing_rule:
        analysis_candidates = [c for c in cont_cols if c in df.columns] + ["RIDAGEYR", "RIAGENDR"]
        miss_rate = df[analysis_candidates].isna().mean()
        drop_vars = miss_rate[miss_rate > 0.20].index.tolist()
        if drop_vars:
            warnings.warn(f"[{version_name}] Dropping variables >20% missing: {drop_vars}")
            analysis_candidates = [c for c in analysis_candidates if c not in drop_vars]

        impute_cols = [c for c in analysis_candidates if c not in ["RIAGENDR"]]
        if impute_cols and df[impute_cols].isna().any().any():
            imp = IterativeImputer(
                random_state=42,
                max_iter=20,
                sample_posterior=True,
                initial_strategy="median"
            )
            df[impute_cols] = imp.fit_transform(df[impute_cols])

        # ---- IMPORTANT: MI can create negative insulin/HOMA; clamp them back to valid range
        if clamp_nonnegative_after_impute:
            for col in ["INS_UUML", "HOMA_IR"]:
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors="coerce").clip(lower=0)

    # ----- z-scores & quartiles -----
    df["RDW_Z"] = zscore(df["RDW_PCT"])
    df["ALB_Z"] = zscore(df["ALB_GDL"])
    df["RAR_Z"] = zscore(df["RAR"])
    df["HOMA_IR_Z"] = zscore(df["HOMA_IR"])

    # Quartiles: qcut (default) OR fixed cutpoints (paper-like)
    if rar_bins_fixed is not None:
        # expects 5 bin edges
        df["RAR_QUARTILES"] = pd.cut(df["RAR"], bins=rar_bins_fixed, labels=["Q1", "Q2", "Q3", "Q4"], include_lowest=True, right=True)
    else:
        try:
            df["RAR_QUARTILES"] = pd.qcut(df["RAR"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
        except ValueError:
            df["RAR_QUARTILES"] = pd.qcut(df["RAR"], 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")

    print("-" * 60)
    print(f"{version_name} DONE | N={len(df):,} | MetS prev={float(df['METS'].mean()):.4f}")
    print("-" * 60)
    return df


# =========================
# 6) BUILD MULTIPLE VERSIONS
# =========================
versions = [
    dict(name="NHANES_Guo2024_GHIJ_RELAXED", bp_rule="relaxed"),
    dict(name="NHANES_Guo2024_GHIJ_MEDIUM",  bp_rule="medium"),
    dict(name="NHANES_Guo2024_GHIJ_STRICT",  bp_rule="strict"),
]

# If you want to force paper cutpoints, uncomment and verify exact values:
# PAPER_RAR_BINS = [2.33, 2.8696, 3.0952, 3.5015, np.inf]
PAPER_RAR_BINS = None

outputs = []
for v in versions:
    out_df = build_version(
        df0,
        version_name=v["name"],
        bp_rule=v["bp_rule"],
        require_complete_bp_for_mets=True,
        enforce_biochem_step=True,
        winsorize=True,
        apply_missing_rule=True,
        clamp_nonnegative_after_impute=True,
        rar_bins_fixed=PAPER_RAR_BINS
    )
    outputs.append((v["name"], out_df))


# =========================
# 7) SAVE (CSV + SAV + CODEBOOK)
# =========================
save_cols = [
    "SEQN", "SDDSRVYR",
    "RIDAGEYR", "RIAGENDR",
    "RIDRETH1", "RIDRETH3",
    "DMDEDUC2", "INDFMPIR",
    "BMXBMI", "BMXWAIST", "BMXHT", "WHTR",
    "RDW_PCT", "ALB_GDL", "RAR", "RDW_Z", "ALB_Z", "RAR_Z",
    "FPG_MGDL", "TG_MGDL", "HDL_MGDL",
    "SBP_MEAN", "DBP_MEAN",
    "INS_UUML", "FPG_MMOL", "HOMA_IR", "HOMA_IR_Z",
    "WBC", "RBC", "PLT",
    "ALT", "AST", "GGT", "TC", "LDL", "URIC_ACID",
    "METS", "RAR_QUARTILES",
    "WTSAF_ADJ"
]

variable_labels = {
    "SEQN": "Participant ID",
    "SDDSRVYR": "NHANES survey cycle",
    "RIDAGEYR": "Age (years)",
    "RIAGENDR": "Sex (1=Male, 2=Female)",
    "RIDRETH1": "Race/Hispanic origin (RIDRETH1)",
    "RIDRETH3": "Race/Hispanic origin (RIDRETH3)",
    "DMDEDUC2": "Education level (adults 20+)",
    "INDFMPIR": "Poverty income ratio",
    "BMXBMI": "Body mass index (kg/m^2)",
    "BMXWAIST": "Waist circumference (cm)",
    "BMXHT": "Standing height (cm)",
    "WHTR": "Waist-to-height ratio",
    "RDW_PCT": "Red cell distribution width (%)",
    "ALB_GDL": "Serum albumin (g/dL)",
    "RAR": "RDW-to-albumin ratio",
    "FPG_MGDL": "Fasting plasma glucose (mg/dL)",
    "FPG_MMOL": "Fasting plasma glucose (mmol/L)",
    "INS_UUML": "Fasting insulin (µU/mL)",
    "HOMA_IR": "HOMA-IR",
    "TC": "Total cholesterol (mg/dL)",
    "LDL": "LDL cholesterol (mg/dL)",
    "HDL_MGDL": "HDL cholesterol (mg/dL)",
    "TG_MGDL": "Triglycerides (mg/dL)",
    "SBP_MEAN": "Mean systolic BP (mmHg)",
    "DBP_MEAN": "Mean diastolic BP (mmHg)",
    "WBC": "White blood cells (10^9/L)",
    "RBC": "Red blood cells (10^12/L)",
    "PLT": "Platelets (10^9/L)",
    "ALT": "ALT (U/L)",
    "AST": "AST (U/L)",
    "GGT": "GGT (U/L)",
    "URIC_ACID": "Uric acid (mg/dL)",
    "METS": "Metabolic syndrome (ATP III)",
    "RAR_QUARTILES": "RAR quartiles",
    "WTSAF_ADJ": "Adjusted fasting subsample weight (WTSAF2YR/4)"
}

value_labels = {
    "RIAGENDR": {1: "Male", 2: "Female"},
    "METS": {0: "No", 1: "Yes"},
    "RAR_QUARTILES": {"Q1": "Lowest", "Q2": "Mid-low", "Q3": "Mid-high", "Q4": "Highest"}
}

for name, dfx in outputs:
    cols = [c for c in save_cols if c in dfx.columns]

    # CSV
    out_csv = f"{name}.csv"
    dfx[cols].to_csv(out_csv, index=False)
    print(f"Saved CSV: {out_csv}  | N={len(dfx):,}")

    # SAV (SPSS) — compatible call (no variable_labels arg)
    out_sav = f"{name}.sav"
    pyreadstat.write_sav(
        dfx[cols],
        out_sav,
        file_label=f"{name} – Guo et al. 2024 preprocessing"
    )
    print(f"Saved SAV: {out_sav}  | N={len(dfx):,}")

    # Codebook CSV (so you still have labels)
    out_codebook = f"{name}_CODEBOOK.csv"
    write_codebook_csv(out_codebook, variable_labels, value_labels)
    print(f"Saved CODEBOOK: {out_codebook}")
