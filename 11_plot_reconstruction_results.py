
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent

EXPERIMENT_DIR = PROJECT_DIR / "experiment_1000"

RESULTS_DIR = EXPERIMENT_DIR / "results_ecoli_8A"

SUMMARY_FILE = RESULTS_DIR / "ecoli_shrec3d_8A_summary.csv"

PLOT_DIR = RESULTS_DIR / "plots"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(SUMMARY_FILE)

successful = df[df["Status"] == "OK"].copy()

print("TOTAL STRUCTURES:", len(df))
print("SUCCESSFUL RECONSTRUCTIONS:", len(successful))
print("DISCONNECTED STRUCTURES:",
      (df["Status"] == "DISCONNECTED").sum())


# PEARSON CORRELATION HISTOGRAM

plt.figure(figsize=(8, 5))

plt.hist(
    successful["Pearson_correlation"],
    bins=12,
    edgecolor="black"
)

plt.axvline(
    successful["Pearson_correlation"].mean(),
    linestyle="--",
    label=f'Mean = {successful["Pearson_correlation"].mean():.3f}'
)

plt.xlabel("Pearson correlation")
plt.ylabel("Number of proteins")
plt.title("Distribution of Pearson Correlation")
plt.legend()
plt.tight_layout()

plt.savefig(PLOT_DIR / "01_pearson_distribution.png", dpi=300)
plt.show()


# ALIGNED RMSD HISTOGRAM

plt.figure(figsize=(8, 5))

plt.hist(
    successful["Aligned_RMSD_A"],
    bins=12,
    edgecolor="black"
)

plt.axvline(
    successful["Aligned_RMSD_A"].mean(),
    linestyle="--",
    label=f'Mean = {successful["Aligned_RMSD_A"].mean():.2f} Å'
)

plt.axvline(
    successful["Aligned_RMSD_A"].median(),
    linestyle=":",
    label=f'Median = {successful["Aligned_RMSD_A"].median():.2f} Å'
)

plt.xlabel("Aligned RMSD (Å)")
plt.ylabel("Number of proteins")
plt.title("Distribution of Aligned RMSD")
plt.legend()
plt.tight_layout()

plt.savefig(PLOT_DIR / "02_aligned_RMSD_distribution.png", dpi=300)
plt.show()


# PEARSON CORRELATION VS ALIGNED RMSD
plt.figure(figsize=(8, 5))

plt.scatter(
    successful["Pearson_correlation"],
    successful["Aligned_RMSD_A"]
)

plt.xlabel("Pearson correlation")
plt.ylabel("Aligned RMSD (Å)")
plt.title("Correlation vs Reconstruction Error")
plt.tight_layout()

plt.savefig(PLOT_DIR / "03_correlation_vs_RMSD.png", dpi=300)
plt.show()



# Ranked RMSD Across Successful Proteins
rmsd_data = successful.sort_values(
    "Aligned_RMSD_A",
    ascending=True
).reset_index(drop=True)

rmsd_values = rmsd_data["Aligned_RMSD_A"]

plt.figure(figsize=(10, 6))

plt.plot(
    range(1, len(rmsd_values) + 1),
    rmsd_values,
    linewidth=1.8
)

plt.axhline(
    rmsd_values.mean(),
    linestyle="--",
    label=f"Mean = {rmsd_values.mean():.2f} Å"
)

plt.axhline(
    rmsd_values.median(),
    linestyle=":",
    label=f"Median = {rmsd_values.median():.2f} Å"
)

plt.xlabel("Proteins ranked by aligned RMSD (lowest to highest)")
plt.ylabel("Aligned RMSD (Å)")
plt.title("Aligned RMSD Across Successful Reconstructions")

plt.legend()
plt.grid(True, alpha=0.25)
plt.tight_layout()

plt.savefig(
    PLOT_DIR / "04_RMSD_per_protein.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

print("\nALL FOUR PLOTS SAVED SUCCESSFULLY.")
print("Output folder:", PLOT_DIR)
