import pandas as pd
from scipy.stats import pearsonr

# Load data
df = pd.read_csv("data/NHANES_Guo2024_GHIJ_MEDIUM.csv")

# Variable mapping (Table-style labels)
vars_map = {
    "Age, years": "RIDAGEYR",
    "Gender": "RIAGENDR",
    "WC, cm": "BMXWAIST",
    "BMI": "BMXBMI",
    "WHtR": "WHTR",
    "SBP, mm Hg": "SBP_MEAN",
    "DBP, mm Hg": "DBP_MEAN",
    "FPG, mg/dL": "FPG_MGDL",
    "HOMA-IR": "HOMA_IR",
    "TC, mg/dL": "TC",
    "TG, mg/dL": "TG_MGDL",
    "LDL-C, mg/dL": "LDL",
    "HDL-C, mg/dL": "HDL_MGDL",
    "WBC, ×10⁹/L": "WBC",
    "RBC, ×10¹²/L": "RBC",
    "PLT, ×10⁹/L": "PLT",
    "ALT, U/L": "ALT",
    "AST, U/L": "AST",
    "GGT, U/L": "GGT",
    "Uric acid, mg/dL": "URIC_ACID",
    "MetS": "METS"
}

results = []

for label, col in vars_map.items():
    x = df["RAR"]
    y = df[col]

    mask = x.notna() & y.notna()
    r, p = pearsonr(x[mask], y[mask])

    # significance stars (exactly like the paper)
    if p < 0.01:
        star = "**"
    elif p < 0.05:
        star = "*"
    else:
        star = ""

    results.append({
        "Variable": label,
        "r": f"{r:.3f}{star}",
        "p": "<0.001" if p < 0.001 else f"{p:.3f}"
    })

# Final table
table = pd.DataFrame(results)
print(table)

# Save for manuscript
table.to_csv("results/tables/Table2_RAR_Association.csv", index=False)
