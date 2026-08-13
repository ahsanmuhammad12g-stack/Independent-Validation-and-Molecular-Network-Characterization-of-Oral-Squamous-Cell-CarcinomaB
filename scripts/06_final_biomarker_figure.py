from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 2 — SCRIPT 06
# Final biomarker panel visualization
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT
    / "Results"
    / "Final_Biomarker_Panel"
    / "project2_final_biomarker_panel.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "Final_Biomarker_Panel"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FIGURE = (
    OUTDIR
    / "project2_final_biomarker_panel.png"
)


print("============================================================")
print("PROJECT 2 — SCRIPT 06")
print("Final biomarker panel visualization")
print("============================================================")


# ------------------------------------------------------------
# 1. Check input
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Missing input file: {INPUT}"
    )

print("\nInput file:")
print(INPUT)


# ------------------------------------------------------------
# 2. Load final panel
# ------------------------------------------------------------

df = pd.read_csv(INPUT)

print("\nTotal biomarkers:", len(df))
print("Columns:", list(df.columns))


# ------------------------------------------------------------
# 3. Check gene column
# ------------------------------------------------------------

if "gene_symbol" not in df.columns:
    raise ValueError(
        "'gene_symbol' column missing from final panel."
    )


# ------------------------------------------------------------
# 4. Recover validation strength if necessary
# ------------------------------------------------------------

if "validation_strength" not in df.columns:

    print(
        "\nWARNING: validation_strength not found."
    )

    print(
        "Deriving validation strength from available validation fields..."
    )

    if "validated" in df.columns:
        validated = (
            df["validated"]
            .astype(str)
            .str.lower()
            .isin(["true", "1", "yes"])
        )
    else:
        validated = pd.Series(
            False,
            index=df.index
        )

    if "FDR" in df.columns:
        fdr = pd.to_numeric(
            df["FDR"],
            errors="coerce"
        )
    else:
        fdr = pd.Series(
            float("nan"),
            index=df.index
        )

    if "direction_consistent" in df.columns:
        direction = (
            df["direction_consistent"]
            .astype(str)
            .str.lower()
            .isin(["true", "1", "yes"])
        )
    else:
        direction = pd.Series(
            False,
            index=df.index
        )

    def derive_strength(row):

        is_validated = row["_validated"]
        fdr_value = row["_fdr"]
        is_direction = row["_direction"]

        if (
            is_validated
            and is_direction
            and pd.notna(fdr_value)
            and fdr_value < 0.05
        ):
            return "STRONG"

        if (
            is_validated
            or (
                is_direction
                and pd.notna(fdr_value)
                and fdr_value < 0.05
            )
        ):
            return "MODERATE"

        if is_direction:
            return "DIRECTION_ONLY"

        return "NOT_REPLICATED"

    df["_validated"] = validated
    df["_fdr"] = fdr
    df["_direction"] = direction

    df["validation_strength"] = df.apply(
        derive_strength,
        axis=1
    )

    df.drop(
        columns=[
            "_validated",
            "_fdr",
            "_direction"
        ],
        inplace=True
    )

    print(
        "Validation strength successfully derived."
    )


# ------------------------------------------------------------
# 5. Ensure ranking column
# ------------------------------------------------------------

if "project2_final_rank" in df.columns:

    df["plot_rank"] = pd.to_numeric(
        df["project2_final_rank"],
        errors="coerce"
    )

elif "validation_rank" in df.columns:

    df["plot_rank"] = pd.to_numeric(
        df["validation_rank"],
        errors="coerce"
    )

else:

    df["plot_rank"] = range(
        1,
        len(df) + 1
    )


# ------------------------------------------------------------
# 6. Ensure effect-size column
# ------------------------------------------------------------

if "fold_change_tumor_vs_normal" in df.columns:

    df["plot_effect"] = pd.to_numeric(
        df["fold_change_tumor_vs_normal"],
        errors="coerce"
    )

elif "absolute_log2_difference" in df.columns:

    df["plot_effect"] = pd.to_numeric(
        df["absolute_log2_difference"],
        errors="coerce"
    )

else:

    raise ValueError(
        "No usable effect-size column found."
    )


# ------------------------------------------------------------
# 7. Sort by final rank
# ------------------------------------------------------------

df = df.sort_values(
    "plot_rank",
    ascending=True
).reset_index(drop=True)


# ------------------------------------------------------------
# 8. Plot top 20 biomarkers
# ------------------------------------------------------------

plot_df = df.head(20).copy()

plot_df = plot_df.sort_values(
    "plot_effect",
    ascending=True
)


plt.figure(
    figsize=(10, 8)
)

bars = plt.barh(
    plot_df["gene_symbol"],
    plot_df["plot_effect"]
)

plt.xlabel(
    "Tumor / Normal fold change"
)

plt.ylabel(
    "Gene"
)

plt.title(
    "Project 2 — Final Validated Biomarker Panel"
)

plt.grid(
    axis="x",
    alpha=0.25
)

# Add values to bars
for bar, value in zip(
    bars,
    plot_df["plot_effect"]
):

    if pd.notna(value):

        plt.text(
            bar.get_width(),
            bar.get_y()
            + bar.get_height() / 2,
            f" {value:.1f}",
            va="center",
            fontsize=8
        )


plt.tight_layout()


# ------------------------------------------------------------
# 9. Save figure
# ------------------------------------------------------------

plt.savefig(
    OUTPUT_FIGURE,
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ------------------------------------------------------------
# 10. Report validation summary
# ------------------------------------------------------------

print("\nValidation strength summary:")

print(
    df["validation_strength"]
    .value_counts()
    .to_string()
)


# ------------------------------------------------------------
# 11. Final output
# ------------------------------------------------------------

print("\nFigure saved:")
print(OUTPUT_FIGURE)

print("\n============================================================")
print("PROJECT 2 — SCRIPT 06 COMPLETE")
print("============================================================")