# PROJECT 2 — SCRIPT 03
# PPI Network Construction and Network Topology Analysis

from pathlib import Path
import pandas as pd
import requests
import networkx as nx
import matplotlib.pyplot as plt

# ---------------------------------------------------------
# 1. PROJECT PATHS
# ---------------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "Results"
PPI_DIR = RESULTS / "PPI_Network"

PPI_DIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------
# 2. FIND VALIDATED BIOMARKER FILE
# ---------------------------------------------------------

csv_files = list(RESULTS.rglob("*.csv"))

candidates = []

for f in csv_files:
    try:
        temp = pd.read_csv(f, nrows=5)

        if "gene_symbol" in temp.columns:
            candidates.append(f)

    except Exception:
        continue

if not candidates:
    raise FileNotFoundError(
        "No CSV containing 'gene_symbol' was found in Project 2 Results."
    )

# Prefer validation-related files
validation_files = [
    f for f in candidates
    if "validation" in f.name.lower()
    or "validated" in f.name.lower()
]

if validation_files:
    input_file = max(validation_files, key=lambda x: x.stat().st_mtime)
else:
    input_file = max(candidates, key=lambda x: x.stat().st_mtime)

print("\nUsing validated biomarker file:")
print(input_file)

df = pd.read_csv(input_file)

genes = (
    df["gene_symbol"]
    .dropna()
    .astype(str)
    .str.upper()
    .str.strip()
    .drop_duplicates()
    .tolist()
)

print("\nValidated genes:", len(genes))
print(genes)

# ---------------------------------------------------------
# 3. QUERY STRING DATABASE
# ---------------------------------------------------------

print("\nQuerying STRING for human protein-protein interactions...")

identifiers = "%0d".join(genes)

url = "https://string-db.org/api/tsv/network"

params = {
    "identifiers": identifiers,
    "species": 9606,
    "required_score": 400,
    "network_type": "functional",
    "caller_identity": "OSCC_Project2"
}

response = requests.get(url, params=params, timeout=60)

if response.status_code != 200:
    raise RuntimeError(
        f"STRING request failed. HTTP status: {response.status_code}"
    )

lines = response.text.strip().splitlines()

if len(lines) <= 1:
    raise RuntimeError(
        "STRING returned no interaction network for the validated genes."
    )

# ---------------------------------------------------------
# 4. READ STRING NETWORK
# ---------------------------------------------------------

from io import StringIO

ppi = pd.read_csv(
    StringIO(response.text),
    sep="\t"
)

print("\nSTRING interactions retrieved:", len(ppi))

# Save raw STRING network
raw_file = PPI_DIR / "STRING_raw_network.tsv"
ppi.to_csv(raw_file, sep="\t", index=False)

# ---------------------------------------------------------
# 5. BUILD NETWORK
# ---------------------------------------------------------

G = nx.Graph()

for gene in genes:
    G.add_node(gene)

for _, row in ppi.iterrows():

    protein_a = str(row["preferredName_A"]).upper()
    protein_b = str(row["preferredName_B"]).upper()

    score = float(row["score"])

    G.add_edge(
        protein_a,
        protein_b,
        score=score
    )

print("\nNetwork nodes:", G.number_of_nodes())
print("Network edges:", G.number_of_edges())

# ---------------------------------------------------------
# 6. NETWORK TOPOLOGY
# ---------------------------------------------------------

degree = dict(G.degree())

weighted_degree = dict(
    G.degree(weight="score")
)

betweenness = nx.betweenness_centrality(G)

closeness = nx.closeness_centrality(G)

topology = pd.DataFrame({
    "gene_symbol": list(G.nodes()),
    "degree": [degree[g] for g in G.nodes()],
    "weighted_degree": [
        weighted_degree[g] for g in G.nodes()
    ],
    "betweenness_centrality": [
        betweenness[g] for g in G.nodes()
    ],
    "closeness_centrality": [
        closeness[g] for g in G.nodes()
    ]
})

topology = topology.sort_values(
    ["degree", "betweenness_centrality"],
    ascending=False
)

topology["network_rank"] = range(1, len(topology) + 1)

# ---------------------------------------------------------
# 7. SAVE TOPOLOGY TABLE
# ---------------------------------------------------------

topology_file = PPI_DIR / "PPI_network_topology.csv"

topology.to_csv(
    topology_file,
    index=False
)

# ---------------------------------------------------------
# 8. SAVE EDGE TABLE
# ---------------------------------------------------------

edges = nx.to_pandas_edgelist(G)

edges_file = PPI_DIR / "PPI_network_edges.csv"

edges.to_csv(
    edges_file,
    index=False
)

# ---------------------------------------------------------
# 9. IDENTIFY HUB GENES
# ---------------------------------------------------------

hub_count = min(10, len(topology))

hubs = topology.head(hub_count).copy()

hub_file = PPI_DIR / "PPI_hub_genes.csv"

hubs.to_csv(
    hub_file,
    index=False
)

print("\nTop hub genes:")
print(
    hubs[
        [
            "network_rank",
            "gene_symbol",
            "degree",
            "betweenness_centrality"
        ]
    ].to_string(index=False)
)

# ---------------------------------------------------------
# 10. CREATE NETWORK FIGURE
# ---------------------------------------------------------

plt.figure(figsize=(14, 11))

if G.number_of_nodes() > 0:

    pos = nx.spring_layout(
        G,
        seed=42,
        k=1.2
    )

    node_sizes = [
        300 + degree.get(node, 0) * 180
        for node in G.nodes()
    ]

    nx.draw_networkx_edges(
        G,
        pos,
        alpha=0.35,
        width=1
    )

    nx.draw_networkx_nodes(
        G,
        pos,
        node_size=node_sizes,
        alpha=0.85
    )

    nx.draw_networkx_labels(
        G,
        pos,
        font_size=8
    )

plt.title(
    "Project 2 — Validated OSCC Biomarker PPI Network"
)

plt.axis("off")

figure_file = PPI_DIR / "PPI_network.png"

plt.tight_layout()
plt.savefig(
    figure_file,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

# ---------------------------------------------------------
# 11. FINAL SUMMARY
# ---------------------------------------------------------

summary = pd.DataFrame({
    "metric": [
        "Validated biomarkers",
        "Network nodes",
        "Network edges",
        "Hub genes reported"
    ],
    "value": [
        len(genes),
        G.number_of_nodes(),
        G.number_of_edges(),
        hub_count
    ]
})

summary_file = PPI_DIR / "PPI_network_summary.csv"

summary.to_csv(
    summary_file,
    index=False
)

print("\n==========================================")
print("PROJECT 2 — SCRIPT 03 COMPLETE")
print("==========================================")

print("\nOutput directory:")
print(PPI_DIR)

print("\nCreated:")
print(raw_file)
print(topology_file)
print(edges_file)
print(hub_file)
print(figure_file)
print(summary_file)