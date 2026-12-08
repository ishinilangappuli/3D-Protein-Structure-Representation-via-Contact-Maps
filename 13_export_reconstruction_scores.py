"""
Export a per-protein reconstruction score table.

The composite score is a relative ranking within the successfully reconstructed
proteins in this run:
  50% Pearson-correlation percentile (higher is better)
  50% inverse aligned-RMSD percentile (lower RMSD is better)

This score is NOT an absolute physical quality measure and does not create
"good/bad" labels. Raw metrics are retained in the output CSV.
"""

from pathlib import Path
import numpy as np
import pandas as pd

PROJECT_DIR = Path(__file__).resolve().parent
RESULTS_DIR = PROJECT_DIR / "results_ecoli_8A"
SUMMARY_FILE = RESULTS_DIR / "ecoli_shrec3d_8A_summary.csv"
OUTPUT_FILE = RESULTS_DIR / "reconstruction_scores.csv"

df = pd.read_csv(SUMMARY_FILE)

if "Status" not in df.columns or "Protein" not in df.columns:
    raise ValueError("Summary file must contain Protein and Status columns.")

successful = df["Status"].astype(str).str.upper().eq("OK")

required = ["Pearson_correlation", "Aligned_RMSD_A"]
missing = [column for column in required if column not in df.columns]
if missing:
    raise ValueError(f"Missing score metric columns: {missing}")

for column in required:
    df[column] = pd.to_numeric(df[column], errors="coerce")

valid = successful & df[required].notna().all(axis=1)

df["Pearson_percentile"] = np.nan
df["RMSD_quality_percentile"] = np.nan
df["Reconstruction_score_0_100"] = np.nan

# Percentile ranks are computed only among valid successful reconstructions.
df.loc[valid, "Pearson_percentile"] = (
    df.loc[valid, "Pearson_correlation"].rank(pct=True, method="average")
)
df.loc[valid, "RMSD_quality_percentile"] = (
    (-df.loc[valid, "Aligned_RMSD_A"]).rank(pct=True, method="average")
)
df.loc[valid, "Reconstruction_score_0_100"] = 100.0 * (
    0.5 * df.loc[valid, "Pearson_percentile"]
    + 0.5 * df.loc[valid, "RMSD_quality_percentile"]
)

# Keep all processed proteins, including disconnected/failed entries.
df["_successful"] = valid.astype(int)
df = df.sort_values(
    ["_successful", "Reconstruction_score_0_100"],
    ascending=[False, False],
    na_position="last"
).drop(columns="_successful")

preferred = [
    "Protein", "Status", "Number_of_residues", "Number_of_contacts",
    "Contact_density", "Pearson_correlation", "Spearman_correlation",
    "Aligned_RMSD_A", "Distance_RMSE_A", "Mean_absolute_error_A",
    "Pearson_percentile", "RMSD_quality_percentile",
    "Reconstruction_score_0_100", "Error"
]
columns = [c for c in preferred if c in df.columns]
columns += [c for c in df.columns if c not in columns]
df[columns].to_csv(OUTPUT_FILE, index=False)

print(f"Rows in final list: {len(df)}")
print(f"Successful reconstructions scored: {int(valid.sum())}")
print(f"Unsuccessful or unscored: {int((~valid).sum())}")
print(f"Saved: {OUTPUT_FILE}")
