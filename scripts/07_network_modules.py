from pathlib import Path
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 2 — SCRIPT 07
# PPI network module detection
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

EDGES = (
    PROJECT
    / "Results"
    / "PPI_Network"
    / "PPI_network_edges.csv"
)

PANEL = (
    PROJECT
    / "Results"
    / "Final_Biomarker_Panel"
    / "project2_final_biomarker_panel.csv"
)

OUTDIR = (
    PROJECT
    / "Results"
    / "PPI_Network"
)

OUTDIR.mkdir(parents=True, exist_ok=True)


print("============================================================")
print("PROJECT 2 — SCRIPT 07")
print("PPI network module detection")
print("============================================================")


# ------------------------------------------------------------
# 1. Check inputs
# ------------------------------------------------------------

for file in [EDGES, PANEL]:
    if not file.exists():
        raise FileNotFoundError(f"Missing input file: {file}")

print("\nInput files found.")


# ------------------------------------------------------------
# 2. Load PPI network
# ------------------------------------------------------------

edges = pd.read_csv(EDGES)

print("Edge table columns:")
print(list(edges.columns))


# ------------------------------------------------------------
# 3. Identify edge columns
# ------------------------------------------------------------

possible_source = [
    "source",
    "protein1",
    "gene1",
    "gene_symbol_a",
    "node1"
]

possible_target = [
    "target",
    "protein2",
    "gene2",
    "gene_symbol_b",
    "node2"
]

source_col = next(
    (c for c in possible_source if c in edges.columns),
    None
)

target_col = next(
    (c for c in possible_target if c in edges.columns),
    None
)


if source_col is None or target_col is None:
    raise ValueError(
        "Could not identify source/target columns in PPI edge file.\n"
        f"Columns found: {list(edges.columns)}"
    )


print(f"Source column: {source_col}")
print(f"Target column: {target_col}")


# ------------------------------------------------------------
# 4. Build graph
# ------------------------------------------------------------

G = nx.Graph()

for _, row in edges.iterrows():

    source = str(row[source_col]).strip().upper()
    target = str(row[target_col]).strip().upper()

    if (
        source
        and target
        and source != "NAN"
        and target != "NAN"
    ):
        G.add_edge(source, target)


# ------------------------------------------------------------
# 5. Add all final biomarker genes
# ------------------------------------------------------------

panel = pd.read_csv(PANEL)

if "gene_symbol" not in panel.columns:
    raise ValueError(
        "'gene_symbol' missing from final biomarker panel.\n"
        f"Columns: {list(panel.columns)}"
    )

panel_genes = (
    panel["gene_symbol"]
    .dropna()
    .astype(str)
    .str.upper()
    .str.strip()
    .unique()
)

for gene in panel_genes:
    G.add_node(gene)


print(f"\nNetwork nodes: {G.number_of_nodes()}")
print(f"Network edges: {G.number_of_edges()}")


# ------------------------------------------------------------
# 6. Detect connected components
# ------------------------------------------------------------

components = list(
    nx.connected_components(G)
)

components = sorted(
    components,
    key=len,
    reverse=True
)

print(f"Connected components: {len(components)}")


# ------------------------------------------------------------
# 7. Community/module detection
# ------------------------------------------------------------

if G.number_of_edges() > 0:

    communities = list(
        nx.community.greedy_modularity_communities(G)
    )

else:

    communities = [
        {gene}
        for gene in G.nodes()
    ]


communities = sorted(
    communities,
    key=lambda x: (
        -len(x),
        sorted(x)[0] if x else ""
    )
)


print(f"Modules detected: {len(communities)}")


# ------------------------------------------------------------
# 8. Create module assignments
# ------------------------------------------------------------

module_records = []

for module_number, community in enumerate(
    communities,
    start=1
):

    subgraph = G.subgraph(community)

    for gene in sorted(community):

        degree = G.degree(gene)

        weighted_degree = degree

        module_degree = subgraph.degree(gene)

        module_records.append(
            {
                "module": module_number,
                "gene_symbol": gene,
                "module_size": len(community),
                "network_degree": degree,
                "module_degree": module_degree,
                "module_edges": subgraph.number_of_edges()
            }
        )


modules_df = pd.DataFrame(module_records)


# ------------------------------------------------------------
# 9. Add validation and final-panel information
# ------------------------------------------------------------

panel_keep = [
    "gene_symbol",
    "validation_strength",
    "fold_change_tumor_vs_normal",
    "FDR",
    "project2_integrated_score",
    "project2_priority",
    "project2_final_rank"
]

panel_keep = [
    c for c in panel_keep
    if c in panel.columns
]

panel_small = panel[panel_keep].copy()

panel_small["gene_symbol"] = (
    panel_small["gene_symbol"]
    .astype(str)
    .str.upper()
    .str.strip()
)

modules_df = modules_df.merge(
    panel_small,
    on="gene_symbol",
    how="left"
)


# ------------------------------------------------------------
# 10. Identify module hubs
# ------------------------------------------------------------

modules_df["module_hub"] = False

for module_number in modules_df["module"].unique():

    mask = (
        modules_df["module"]
        == module_number
    )

    max_degree = modules_df.loc[
        mask,
        "module_degree"
    ].max()

    modules_df.loc[
        mask
        & (
            modules_df["module_degree"]
            == max_degree
        ),
        "module_hub"
    ] = True


# ------------------------------------------------------------
# 11. Module summary
# ------------------------------------------------------------

summary_records = []

for module_number in sorted(
    modules_df["module"].unique()
):

    sub = modules_df[
        modules_df["module"] == module_number
    ].copy()

    genes = sorted(
        sub["gene_symbol"]
        .dropna()
        .astype(str)
        .tolist()
    )

    hub_genes = sorted(
        sub.loc[
            sub["module_hub"],
            "gene_symbol"
        ]
        .dropna()
        .astype(str)
        .tolist()
    )

    summary_records.append(
        {
            "module": module_number,
            "module_size": len(sub),
            "module_edges": int(
                sub["module_edges"].iloc[0]
            ),
            "hub_genes": ";".join(hub_genes),
            "genes": ";".join(genes)
        }
    )


module_summary = pd.DataFrame(
    summary_records
)


# ------------------------------------------------------------
# 12. Save module assignments
# ------------------------------------------------------------

assignments_output = (
    OUTDIR
    / "PPI_network_module_assignments.csv"
)

modules_df = modules_df.sort_values(
    [
        "module",
        "module_hub",
        "module_degree",
        "gene_symbol"
    ],
    ascending=[
        True,
        False,
        False,
        True
    ]
)

modules_df.to_csv(
    assignments_output,
    index=False
)


# ------------------------------------------------------------
# 13. Save module summary
# ------------------------------------------------------------

summary_output = (
    OUTDIR
    / "PPI_network_module_summary.csv"
)

module_summary.to_csv(
    summary_output,
    index=False
)


# ------------------------------------------------------------
# 14. Create module figure
# ------------------------------------------------------------

figure_output = (
    OUTDIR
    / "PPI_network_modules.png"
)

plt.figure(
    figsize=(14, 10)
)

# Use spring layout for a readable network figure.
pos = nx.spring_layout(
    G,
    seed=42,
    k=1.2
)

# Draw network edges.
nx.draw_networkx_edges(
    G,
    pos,
    alpha=0.35,
    width=1.2
)


# Draw each module separately.
for module_number, community in enumerate(
    communities,
    start=1
):

    nx.draw_networkx_nodes(
        G,
        pos,
        nodelist=list(community),
        node_size=850,
        alpha=0.9,
        linewidths=1.2
    )


# Highlight module hubs with larger outlines.
hub_genes = modules_df.loc[
    modules_df["module_hub"],
    "gene_symbol"
].tolist()

nx.draw_networkx_nodes(
    G,
    pos,
    nodelist=hub_genes,
    node_size=1250,
    node_color="none",
    edgecolors="black",
    linewidths=2.2
)


# Gene labels.
nx.draw_networkx_labels(
    G,
    pos,
    font_size=8,
    font_weight="bold"
)


plt.title(
    "Project 2 — PPI Network Modules",
    fontsize=16,
    fontweight="bold"
)

plt.axis("off")

plt.tight_layout()

plt.savefig(
    figure_output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()


# ------------------------------------------------------------
# 15. Save text summary
# ------------------------------------------------------------

text_output = (
    OUTDIR
    / "PPI_network_module_summary.txt"
)

with open(
    text_output,
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "PROJECT 2 — PPI NETWORK MODULE ANALYSIS\n"
    )

    f.write("=" * 60 + "\n\n")

    f.write(
        f"Network nodes: {G.number_of_nodes()}\n"
    )

    f.write(
        f"Network edges: {G.number_of_edges()}\n"
    )

    f.write(
        f"Connected components: {len(components)}\n"
    )

    f.write(
        f"Modules detected: {len(communities)}\n\n"
    )

    f.write("MODULES\n")
    f.write("-" * 60 + "\n")

    for _, row in module_summary.iterrows():

        f.write(
            f"Module {row['module']} "
            f"({row['module_size']} genes, "
            f"{row['module_edges']} edges)\n"
        )

        f.write(
            f"Hub genes: {row['hub_genes']}\n"
        )

        f.write(
            f"Genes: {row['genes']}\n\n"
        )


# ------------------------------------------------------------
# 16. Terminal output
# ------------------------------------------------------------

print("\nModule summary:")

print(
    module_summary.to_string(
        index=False
    )
)

print("\nModule assignments saved:")
print(assignments_output)

print("\nModule summary saved:")
print(summary_output)

print("\nFigure saved:")
print(figure_output)

print("\nText summary saved:")
print(text_output)

print("\n============================================================")
print("PROJECT 2 — SCRIPT 07 COMPLETE")
print("============================================================")