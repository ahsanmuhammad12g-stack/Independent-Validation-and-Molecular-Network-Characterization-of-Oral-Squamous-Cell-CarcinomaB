from pathlib import Path
import pandas as pd


# ============================================================
# PROJECT 2 — SCRIPT 05
# Final validated + network-prioritized biomarker panel
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

VALIDATION = (
    PROJECT
    / "Results"
    / "GSE184616_independent_validation_results.csv"
)

PPI = (
    PROJECT
    / "Results"
    / "PPI_Network"
    / "PPI_hub_genes.csv"
)

ENRICHMENT = (
    PROJECT
    / "Results"
    / "Functional_Enrichment"
    / "functional_enrichment_results.csv"
)

OUTDIR = PROJECT / "Results" / "Final_Biomarker_Panel"
OUTDIR.mkdir(parents=True, exist_ok=True)


print("============================================================")
print("PROJECT 2 — SCRIPT 05")
print("Final biomarker panel")
print("============================================================")


# ------------------------------------------------------------
# 1. Check input files
# ------------------------------------------------------------

for file in [VALIDATION, PPI, ENRICHMENT]:
    if not file.exists():
        raise FileNotFoundError(f"Missing input file: {file}")

print("\nInput files found.")


# ------------------------------------------------------------
# 2. Load validation results
# ------------------------------------------------------------

validation = pd.read_csv(VALIDATION)

print("Validation biomarkers:", len(validation))


# ------------------------------------------------------------
# 3. Load PPI hub results
# ------------------------------------------------------------

ppi = pd.read_csv(PPI)

print("PPI hub genes:", len(ppi))


# ------------------------------------------------------------
# 4. Load enrichment results
# ------------------------------------------------------------

enrich = pd.read_csv(ENRICHMENT)

print("Enrichment terms:", len(enrich))


# ------------------------------------------------------------
# 5. Identify gene columns
# ------------------------------------------------------------

if "gene_symbol" not in validation.columns:
    raise ValueError(
        f"'gene_symbol' missing from validation file. "
        f"Columns: {list(validation.columns)}"
    )

if "gene_symbol" not in ppi.columns:
    raise ValueError(
        f"'gene_symbol' missing from PPI file. "
        f"Columns: {list(ppi.columns)}"
    )


# ------------------------------------------------------------
# 6. Merge validation + PPI
# ------------------------------------------------------------

ppi_keep = [
    "gene_symbol",
    "degree",
    "weighted_degree",
    "betweenness_centrality",
    "closeness_centrality",
    "network_rank"
]

ppi_keep = [
    c for c in ppi_keep
    if c in ppi.columns
]

merged = validation.merge(
    ppi[ppi_keep],
    on="gene_symbol",
    how="left"
)


# ------------------------------------------------------------
# 7. Calculate enrichment evidence
# ------------------------------------------------------------

# Count significant enrichment terms associated with
# each hub gene when intersection genes are available.

if "intersection" in enrich.columns:

    gene_counts = {}

    for _, row in enrich.iterrows():

        intersection = str(row["intersection"])

        for gene in intersection.replace(",", ";").split(";"):

            gene = gene.strip().upper()

            if gene:
                gene_counts[gene] = gene_counts.get(gene, 0) + 1

    merged["enrichment_term_count"] = (
        merged["gene_symbol"]
        .str.upper()
        .map(gene_counts)
        .fillna(0)
        .astype(int)
    )

else:

    # g:Profiler output may not contain a gene-level
    # intersection column. Keep a transparent term-level
    # enrichment indicator instead.

    merged["enrichment_term_count"] = len(enrich)


# ------------------------------------------------------------
# 8. Network evidence score
# ------------------------------------------------------------

if "network_rank" in merged.columns:

    max_rank = merged["network_rank"].max()

    if max_rank > 0:
        merged["network_score"] = (
            1
            - (merged["network_rank"] - 1) / max_rank
        )
    else:
        merged["network_score"] = 0

else:

    merged["network_score"] = 0


# ------------------------------------------------------------
# 9. Validation evidence score
# ------------------------------------------------------------

strength_score = {
    "STRONG": 1.0,
    "MODERATE": 0.7,
    "DIRECTION_ONLY": 0.4,
    "NOT_REPLICATED": 0.0
}

if "validation_strength" in merged.columns:

    merged["validation_score"] = (
        merged["validation_strength"]
        .astype(str)
        .str.upper()
        .map(strength_score)
        .fillna(0)
    )

else:

    merged["validation_score"] = 0


# ------------------------------------------------------------
# 10. Integrated Project 2 score
# ------------------------------------------------------------

merged["project2_integrated_score"] = (
    0.60 * merged["validation_score"]
    + 0.40 * merged["network_score"]
)


# ------------------------------------------------------------
# 11. Rank biomarkers
# ------------------------------------------------------------

merged = merged.sort_values(
    [
        "project2_integrated_score",
        "network_rank"
    ],
    ascending=[
        False,
        True
    ]
).reset_index(drop=True)

merged["project2_final_rank"] = (
    merged.index + 1
)


# ------------------------------------------------------------
# 12. Assign final Project 2 priority
# ------------------------------------------------------------

def assign_priority(row):

    validation_strength = str(
        row.get("validation_strength", "")
    ).upper()

    network_rank = row.get(
        "network_rank",
        float("inf")
    )

    score = row["project2_integrated_score"]

    if (
        validation_strength == "STRONG"
        and network_rank <= 5
        and score >= 0.75
    ):
        return "HIGH_PRIORITY"

    if (
        validation_strength in ["STRONG", "MODERATE"]
        and score >= 0.50
    ):
        return "INTERMEDIATE_PRIORITY"

    return "LOWER_PRIORITY"


merged["project2_priority"] = merged.apply(
    assign_priority,
    axis=1
)


# ------------------------------------------------------------
# 13. Save complete panel
# ------------------------------------------------------------

output_csv = (
    OUTDIR
    / "project2_final_biomarker_panel.csv"
)

merged.to_csv(
    output_csv,
    index=False
)

print("\nFinal panel saved:")
print(output_csv)


# ------------------------------------------------------------
# 14. Save concise shortlist
# ------------------------------------------------------------

shortlist_columns = [
    "project2_final_rank",
    "gene_symbol",
    "project1_direction",
    "validation_direction",
    "fold_change_tumor_vs_normal",
    "FDR",
    "validation_strength",
    "degree",
    "weighted_degree",
    "betweenness_centrality",
    "network_rank",
    "project2_integrated_score",
    "project2_priority"
]

shortlist_columns = [
    c for c in shortlist_columns
    if c in merged.columns
]

shortlist = merged[shortlist_columns].copy()

shortlist_output = (
    OUTDIR
    / "project2_final_shortlist.csv"
)

shortlist.to_csv(
    shortlist_output,
    index=False
)


# ------------------------------------------------------------
# 15. Create summary
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "project2_final_summary.txt"
)

with open(summary_output, "w", encoding="utf-8") as f:

    f.write("PROJECT 2 — FINAL BIOMARKER PANEL\n")
    f.write("=" * 60 + "\n\n")

    f.write(
        f"Total validated biomarkers: {len(merged)}\n"
    )

    if "validation_strength" in merged.columns:

        f.write(
            f"Strong validation: "
            f"{(merged['validation_strength'].astype(str).str.upper() == 'STRONG').sum()}\n"
        )

        f.write(
            f"Moderate validation: "
            f"{(merged['validation_strength'].astype(str).str.upper() == 'MODERATE').sum()}\n"
        )

    f.write("\nProject 2 priority counts:\n")

    for priority, count in (
        merged["project2_priority"]
        .value_counts()
        .items()
    ):
        f.write(
            f"{priority}: {count}\n"
        )

    f.write("\nTop biomarkers:\n")

    for _, row in merged.head(10).iterrows():

        f.write(
            f"{row['project2_final_rank']}. "
            f"{row['gene_symbol']} — "
            f"{row['project2_priority']}\n"
        )


# ------------------------------------------------------------
# 16. Final terminal output
# ------------------------------------------------------------

print("\nTop Project 2 biomarkers:")

display_columns = [
    "project2_final_rank",
    "gene_symbol",
    "validation_strength",
    "network_rank",
    "project2_integrated_score",
    "project2_priority"
]

display_columns = [
    c for c in display_columns
    if c in merged.columns
]

print(
    merged[display_columns]
    .head(10)
    .to_string(index=False)
)

print("\nSaved:")
print(output_csv)
print(shortlist_output)
print(summary_output)

print("\n============================================================")
print("PROJECT 2 — SCRIPT 05 COMPLETE")
print("============================================================")