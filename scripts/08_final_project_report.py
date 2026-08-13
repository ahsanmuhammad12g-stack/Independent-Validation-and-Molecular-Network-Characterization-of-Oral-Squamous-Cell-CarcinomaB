from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 2 — SCRIPT 08
# FINAL INTEGRATED PROJECT REPORT
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

RESULTS = PROJECT / "Results"

VALIDATION = (
    RESULTS
    / "GSE184616_independent_validation_results.csv"
)

PPI = (
    RESULTS
    / "PPI_Network"
    / "PPI_hub_genes.csv"
)

ENRICHMENT = (
    RESULTS
    / "Functional_Enrichment"
    / "functional_enrichment_results.csv"
)

FINAL_PANEL = (
    RESULTS
    / "Final_Biomarker_Panel"
    / "project2_final_biomarker_panel.csv"
)

MODULE_SUMMARY = (
    RESULTS
    / "PPI_Network"
    / "PPI_network_module_summary.csv"
)

MODULE_ASSIGNMENTS = (
    RESULTS
    / "PPI_Network"
    / "PPI_network_module_assignments.csv"
)

OUTDIR = RESULTS / "Final_Report"
OUTDIR.mkdir(parents=True, exist_ok=True)


print("=" * 70)
print("PROJECT 2 — SCRIPT 08")
print("FINAL INTEGRATED PROJECT REPORT")
print("=" * 70)


# ------------------------------------------------------------
# 1. Check required inputs
# ------------------------------------------------------------

inputs = {
    "Independent validation": VALIDATION,
    "PPI hub genes": PPI,
    "Functional enrichment": ENRICHMENT,
    "Final biomarker panel": FINAL_PANEL,
    "PPI module summary": MODULE_SUMMARY,
    "PPI module assignments": MODULE_ASSIGNMENTS,
}

for name, file in inputs.items():

    if not file.exists():

        raise FileNotFoundError(
            f"Missing {name} input file:\n{file}"
        )

print("\nAll required input files found.")


# ------------------------------------------------------------
# 2. Load data
# ------------------------------------------------------------

validation = pd.read_csv(VALIDATION)
ppi = pd.read_csv(PPI)
enrichment = pd.read_csv(ENRICHMENT)
panel = pd.read_csv(FINAL_PANEL)

modules = pd.read_csv(MODULE_SUMMARY)
assignments = pd.read_csv(MODULE_ASSIGNMENTS)


print("\nLoaded:")
print(f"Validation biomarkers: {len(validation)}")
print(f"PPI hub genes: {len(ppi)}")
print(f"Enrichment terms: {len(enrichment)}")
print(f"Final panel genes: {len(panel)}")
print(f"PPI modules: {len(modules)}")
print(f"Module assignments: {len(assignments)}")


# ------------------------------------------------------------
# 3. Validation statistics
# ------------------------------------------------------------

total_validation = len(validation)


def parse_bool(value):

    if isinstance(value, bool):
        return value

    return str(value).strip().lower() in {
        "true",
        "1",
        "yes"
    }


if "validated" in validation.columns:

    validated = int(
        validation["validated"]
        .apply(parse_bool)
        .sum()
    )

else:

    validated = 0


if "validation_strength" in validation.columns:

    strength = (
        validation["validation_strength"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    strong = int(
        (strength == "STRONG").sum()
    )

    moderate = int(
        (strength == "MODERATE").sum()
    )

    direction_only = int(
        (strength == "DIRECTION_ONLY").sum()
    )

    not_replicated = int(
        (strength == "NOT_REPLICATED").sum()
    )

else:

    strong = 0
    moderate = 0
    direction_only = 0
    not_replicated = 0


# ------------------------------------------------------------
# 4. PPI network statistics
# ------------------------------------------------------------

ppi_genes = len(ppi)

if "network_rank" in ppi.columns:

    top_hubs = (
        ppi
        .sort_values("network_rank")
        .head(10)
        ["gene_symbol"]
        .astype(str)
        .tolist()
    )

else:

    top_hubs = (
        ppi["gene_symbol"]
        .head(10)
        .astype(str)
        .tolist()
    )


# ------------------------------------------------------------
# 5. Functional enrichment statistics
# ------------------------------------------------------------

enrichment_terms = len(enrichment)

if "p_value" in enrichment.columns:

    enrichment_sorted = (
        enrichment
        .sort_values("p_value", ascending=True)
    )

else:

    enrichment_sorted = enrichment


if "term_name" in enrichment_sorted.columns:

    top_terms = (
        enrichment_sorted
        .head(10)
        ["term_name"]
        .astype(str)
        .tolist()
    )

else:

    top_terms = []


# ------------------------------------------------------------
# 6. PPI module statistics
# ------------------------------------------------------------

module_count = len(modules)

if "module_size" in modules.columns:

    largest_module_size = int(
        modules["module_size"].max()
    )

else:

    largest_module_size = 0


# Identify module columns safely

module_column = None

for candidate in [
    "module",
    "module_id",
    "module_number"
]:

    if candidate in modules.columns:

        module_column = candidate
        break


if module_column is not None:

    module_size_column = (
        "module_size"
        if "module_size" in modules.columns
        else None
    )

    if module_size_column:

        top_modules = (
            modules
            .sort_values(
                module_size_column,
                ascending=False
            )
            .head(10)
        )

    else:

        top_modules = modules.head(10)

else:

    top_modules = modules.head(10)


# ------------------------------------------------------------
# 7. Final panel statistics
# ------------------------------------------------------------

final_genes = len(panel)


if "project2_priority" in panel.columns:

    priority_counts = (
        panel["project2_priority"]
        .astype(str)
        .value_counts()
        .to_dict()
    )

else:

    priority_counts = {}


# ------------------------------------------------------------
# 8. Check validation_strength in final panel
# ------------------------------------------------------------

panel_has_validation_strength = (
    "validation_strength" in panel.columns
)


if panel_has_validation_strength:

    panel_strength = (
        panel["validation_strength"]
        .astype(str)
        .str.upper()
        .value_counts()
        .to_dict()
    )

else:

    panel_strength = {}


# ------------------------------------------------------------
# 9. Identify top final biomarkers
# ------------------------------------------------------------

if "project2_final_rank" in panel.columns:

    top_panel = (
        panel
        .sort_values("project2_final_rank")
        .head(10)
    )

elif "project2_integrated_score" in panel.columns:

    top_panel = (
        panel
        .sort_values(
            "project2_integrated_score",
            ascending=False
        )
        .head(10)
    )

else:

    top_panel = panel.head(10)


# ------------------------------------------------------------
# 10. Save final statistics CSV
# ------------------------------------------------------------

statistics_rows = [

    ["Validation biomarkers", total_validation],

    ["Validated biomarkers", validated],

    ["Strong validation", strong],

    ["Moderate validation", moderate],

    ["Direction only", direction_only],

    ["Not replicated", not_replicated],

    ["PPI hub genes", ppi_genes],

    ["Functional enrichment terms", enrichment_terms],

    ["PPI modules", module_count],

    ["Largest PPI module", largest_module_size],

    ["Final biomarker panel", final_genes],

]

statistics = pd.DataFrame(
    statistics_rows,
    columns=["metric", "value"]
)


statistics_output = (
    OUTDIR
    / "project2_final_statistics.csv"
)

statistics.to_csv(
    statistics_output,
    index=False
)

print("\nFinal statistics saved:")
print(statistics_output)


# ------------------------------------------------------------
# 11. Create final overview figure
# ------------------------------------------------------------

fig, axes = plt.subplots(
    3,
    1,
    figsize=(13, 15)
)


# ============================================================
# PANEL A — TOP FINAL BIOMARKERS
# ============================================================

plot_panel = top_panel.copy()


if "project2_integrated_score" in plot_panel.columns:

    plot_panel = (
        plot_panel
        .sort_values(
            "project2_integrated_score",
            ascending=True
        )
    )

    axes[0].barh(
        plot_panel["gene_symbol"],
        plot_panel["project2_integrated_score"]
    )

    axes[0].set_xlabel(
        "Integrated Project 2 score"
    )

else:

    plot_panel = plot_panel.iloc[::-1]

    axes[0].barh(
        plot_panel["gene_symbol"],
        range(len(plot_panel))
    )

    axes[0].set_xlabel(
        "Final rank"
    )


axes[0].set_title(
    "Top Project 2 biomarkers"
)

axes[0].grid(
    axis="x",
    alpha=0.25
)


# ============================================================
# PANEL B — VALIDATION STRENGTH
# ============================================================

strength_labels = [
    "Strong",
    "Moderate",
    "Direction only",
    "Not replicated"
]

strength_values = [
    strong,
    moderate,
    direction_only,
    not_replicated
]


axes[1].bar(
    strength_labels,
    strength_values
)

axes[1].set_ylabel(
    "Number of biomarkers"
)

axes[1].set_title(
    "Independent validation strength"
)

axes[1].grid(
    axis="y",
    alpha=0.25
)


# ============================================================
# PANEL C — PPI MODULE SIZE
# ============================================================

if (
    module_column is not None
    and "module_size" in modules.columns
):

    module_plot = (
        modules
        .sort_values(
            "module_size",
            ascending=True
        )
        .head(10)
    )

    axes[2].barh(
        module_plot[module_column].astype(str),
        module_plot["module_size"]
    )

    axes[2].set_xlabel(
        "Number of genes"
    )

    axes[2].set_title(
        "PPI network module sizes"
    )

else:

    axes[2].text(
        0.5,
        0.5,
        "PPI module size data unavailable",
        ha="center",
        va="center"
    )

    axes[2].set_axis_off()


fig.suptitle(
    "Project 2 — Final Integrated Biomarker Analysis",
    fontsize=16,
    fontweight="bold"
)

plt.tight_layout()


figure_output = (
    OUTDIR
    / "project2_final_overview.png"
)

plt.savefig(
    figure_output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()


print("\nFinal overview figure saved:")
print(figure_output)


# ------------------------------------------------------------
# 12. Generate final integrated report
# ------------------------------------------------------------

report_output = (
    OUTDIR
    / "project2_final_report.txt"
)


with open(
    report_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 2 — FINAL INTEGRATED BIOMARKER REPORT\n"
    )

    f.write("=" * 75 + "\n\n")


    # --------------------------------------------------------
    # PROJECT OVERVIEW
    # --------------------------------------------------------

    f.write("PROJECT OVERVIEW\n")
    f.write("-" * 75 + "\n")

    f.write(
        "Project 2 evaluated reproducibility of Project 1 "
        "OSCC biomarker candidates using an independent "
        "validation dataset and subsequently characterized "
        "the validated candidates using protein-protein "
        "interaction network analysis, hub-gene analysis, "
        "network module detection, functional enrichment, "
        "and integrated biomarker prioritization.\n\n"
    )

    f.write(
        "The independent validation dataset was analyzed "
        "separately from the Project 1 discovery dataset. "
        "GSE30784 was not treated as external validation.\n\n"
    )


    # --------------------------------------------------------
    # VALIDATION
    # --------------------------------------------------------

    f.write("INDEPENDENT VALIDATION RESULTS\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Total validation biomarkers: "
        f"{total_validation}\n"
    )

    f.write(
        f"Validated biomarkers: "
        f"{validated}\n"
    )

    f.write(
        f"Strong validation: "
        f"{strong}\n"
    )

    f.write(
        f"Moderate validation: "
        f"{moderate}\n"
    )

    f.write(
        f"Direction only: "
        f"{direction_only}\n"
    )

    f.write(
        f"Not replicated: "
        f"{not_replicated}\n\n"
    )


    # --------------------------------------------------------
    # PPI
    # --------------------------------------------------------

    f.write("PPI NETWORK CHARACTERIZATION\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"PPI hub/network genes analyzed: "
        f"{ppi_genes}\n\n"
    )

    f.write("Top network hub genes:\n")

    for i, gene in enumerate(top_hubs, 1):

        f.write(
            f"{i}. {gene}\n"
        )

    f.write("\n")


    # --------------------------------------------------------
    # MODULES
    # --------------------------------------------------------

    f.write("PPI NETWORK MODULES\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Modules detected: "
        f"{module_count}\n"
    )

    f.write(
        f"Largest module size: "
        f"{largest_module_size}\n\n"
    )

    f.write("Module summary:\n")

    if len(top_modules) > 0:

        for _, row in top_modules.iterrows():

            module_id = (
                row[module_column]
                if module_column is not None
                else "Unknown"
            )

            size = (
                row["module_size"]
                if "module_size" in row
                else "NA"
            )

            f.write(
                f"Module {module_id}: "
                f"{size} genes"
            )

            if "hub_genes" in row:

                f.write(
                    f" | hubs: {row['hub_genes']}"
                )

            f.write("\n")

    else:

        f.write(
            "No module summary available.\n"
        )

    f.write("\n")


    # --------------------------------------------------------
    # ENRICHMENT
    # --------------------------------------------------------

    f.write("FUNCTIONAL ENRICHMENT\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Enrichment terms returned: "
        f"{enrichment_terms}\n\n"
    )

    f.write("Top enrichment terms:\n")

    for i, term in enumerate(top_terms, 1):

        f.write(
            f"{i}. {term}\n"
        )

    f.write("\n")


    # --------------------------------------------------------
    # FINAL PANEL
    # --------------------------------------------------------

    f.write("FINAL BIOMARKER PANEL\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"Final panel size: "
        f"{final_genes}\n\n"
    )

    f.write("Priority distribution:\n")

    for priority, count in priority_counts.items():

        f.write(
            f"{priority}: {count}\n"
        )

    f.write("\n")


    # --------------------------------------------------------
    # VALIDATION STRENGTH CHECK
    # --------------------------------------------------------

    f.write("FINAL PANEL VALIDATION STRENGTH CHECK\n")
    f.write("-" * 75 + "\n")

    if panel_has_validation_strength:

        f.write(
            "validation_strength column: PRESENT\n\n"
        )

        for category, count in panel_strength.items():

            f.write(
                f"{category}: {count}\n"
            )

    else:

        f.write(
            "WARNING: validation_strength column is "
            "NOT PRESENT in the final panel.\n"
        )

        f.write(
            "Script 05 should be rerun before treating "
            "the integrated priority scores as final.\n"
        )

    f.write("\n")


    # --------------------------------------------------------
    # TOP BIOMARKERS
    # --------------------------------------------------------

    f.write("TOP FINAL BIOMARKERS\n")
    f.write("-" * 75 + "\n")

    for _, row in top_panel.iterrows():

        gene = row["gene_symbol"]

        f.write(
            f"{gene}"
        )

        if "project2_integrated_score" in row:

            try:

                score = float(
                    row["project2_integrated_score"]
                )

                f.write(
                    f" — integrated_score={score:.3f}"
                )

            except:

                pass

        if "validation_strength" in row:

            f.write(
                f" — validation={row['validation_strength']}"
            )

        if "project2_priority" in row:

            f.write(
                f" — {row['project2_priority']}"
            )

        f.write("\n")

    f.write("\n")


    # --------------------------------------------------------
    # SCIENTIFIC INTERPRETATION
    # --------------------------------------------------------

    f.write("SCIENTIFIC INTERPRETATION\n")
    f.write("-" * 75 + "\n")

    f.write(
        "Project 2 provides independent reproducibility "
        "evidence for Project 1 biomarker candidates and "
        "adds molecular-network context to the validated "
        "candidate set. Biomarkers supported by independent "
        "validation and network connectivity are prioritized "
        "for downstream investigation.\n\n"
    )

    f.write(
        "The PPI analysis identifies highly connected "
        "proteins and network modules that may represent "
        "coordinated molecular processes in OSCC. Functional "
        "enrichment provides biological context for these "
        "network relationships.\n\n"
    )

    f.write(
        "These results represent computational validation "
        "and network-based prioritization. They do not by "
        "themselves establish clinical validity, diagnostic "
        "utility, prognostic utility, or therapeutic "
        "efficacy.\n\n"
    )


    # --------------------------------------------------------
    # OUTPUT FILES
    # --------------------------------------------------------

    f.write("FINAL OUTPUT FILES\n")
    f.write("-" * 75 + "\n")

    f.write(
        f"{statistics_output}\n"
    )

    f.write(
        f"{figure_output}\n"
    )

    f.write(
        f"{report_output}\n"
    )

    f.write(
        f"{MODULE_SUMMARY}\n"
    )

    f.write(
        f"{MODULE_ASSIGNMENTS}\n"
    )


print("\nFinal integrated report saved:")
print(report_output)


print("\n" + "=" * 70)
print("PROJECT 2 — SCRIPT 08 COMPLETE")
print("=" * 70)