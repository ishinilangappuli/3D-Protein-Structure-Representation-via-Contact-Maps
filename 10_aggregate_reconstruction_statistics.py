
import pandas as pd

from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent

EXPERIMENT_DIR = PROJECT_DIR / "experiment_1000"

OUTPUT_DIR = EXPERIMENT_DIR / "results_ecoli_8A"

SUMMARY_FILE = (
    OUTPUT_DIR
    / "ecoli_shrec3d_8A_summary.csv"
)

df = pd.read_csv(SUMMARY_FILE)

successful = df[df["Status"] == "OK"].copy()

metrics = [
    "Pearson_correlation",
    "Spearman_correlation",
    "Scale_factor",
    "Coordinate_scale_factor",
    "Mean_absolute_error_A",
    "Maximum_absolute_error_A",
    "Distance_RMSE_A",
    "Aligned_RMSD_A"
]

summary = successful[metrics].agg(
    ["mean", "median", "std", "min", "max"]
).T

print("NUMBER OF PROTEINS")
print("Total selected:", len(df))
print("Successful:", len(successful))
print("Disconnected:", (df["Status"] == "DISCONNECTED").sum())

print("\nAGGREGATE RECONSTRUCTION STATISTICS")
print(summary.round(4))

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

summary.to_csv(
    OUTPUT_DIR / "aggregate_reconstruction_statistics.csv"
)


print("\nAggregate statistics saved.")
