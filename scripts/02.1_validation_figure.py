import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = Path(r"Project 2")

INPUT = (
    ROOT
    / "Results"
    / "Project2_validated_biomarker_summary.csv"
)

FIGURES = ROOT / "Figures"
FIGURES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(INPUT)

df = df.sort_values(
    "fold_change_tumor_vs_normal",
    ascending=True
)

plt.figure(figsize=(10, 9))

plt.barh(
    df["gene_symbol"],
    df["fold_change_tumor_vs_normal"]
)

plt.axvline(
    1,
    linestyle="--"
)

plt.xlabel(
    "Tumor / normal expression fold change"
)

plt.ylabel(
    "Project 1 biomarker"
)

plt.title(
    "Independent Validation of Project 1 Biomarkers in GSE184616"
)

plt.tight_layout()

output = (
    FIGURES
    / "Figure_1_Independent_validation_fold_change.png"
)

plt.savefig(
    output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("=" * 60)
print("FIGURE 1 CREATED")
print("=" * 60)
print(output)
print("Biomarkers plotted:", len(df))