import pandas as pd
from pathlib import Path

ROOT = Path(r"Project 2")

INPUT = (
    ROOT
    / "Results"
    / "GSE184616_independent_validation_results.csv"
)

OUTPUT = (
    ROOT
    / "Results"
    / "Project2_validated_biomarker_summary.csv"
)

df = pd.read_csv(INPUT)

def classify(row):

    if row["validated"] and row["FDR"] < 0.001:
        return "STRONG"

    if row["validated"] and row["FDR"] < 0.05:
        return "MODERATE"

    if row["direction_consistent"]:
        return "DIRECTION_ONLY"

    return "NOT_REPLICATED"


df["validation_strength"] = df.apply(
    classify,
    axis=1
)

df["absolute_log2_difference"] = (
    df["mean_log2_tumor_minus_normal"].abs()
)

df["absolute_effect_rank"] = (
    df["absolute_log2_difference"]
    .rank(
        ascending=False,
        method="min"
    )
    .astype(int)
)

df = df.sort_values(
    [
        "validated",
        "FDR",
        "absolute_log2_difference"
    ],
    ascending=[
        False,
        True,
        False
    ]
)

df["validation_rank"] = range(
    1,
    len(df) + 1
)

df.to_csv(
    OUTPUT,
    index=False
)

print("=" * 60)
print("PROJECT 2 VALIDATION SUMMARY")
print("=" * 60)

print("Total biomarkers:", len(df))
print(
    "Validated:",
    int(df["validated"].sum())
)

print(
    "Strong:",
    int(
        (df["validation_strength"] == "STRONG").sum()
    )
)

print(
    "Moderate:",
    int(
        (df["validation_strength"] == "MODERATE").sum()
    )
)

print(
    "Direction only:",
    int(
        (df["validation_strength"] == "DIRECTION_ONLY").sum()
    )
)

print(
    "Not replicated:",
    int(
        (df["validation_strength"] == "NOT_REPLICATED").sum()
    )
)

print()
print("Top validated biomarkers:")

print(
    df[
        [
            "validation_rank",
            "gene_symbol",
            "project1_direction",
            "validation_direction",
            "fold_change_tumor_vs_normal",
            "FDR",
            "validation_strength"
        ]
    ].head(10).to_string(index=False)
)

print()
print("Saved:")
print(OUTPUT)