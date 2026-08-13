from pathlib import Path
import pandas as pd
import requests
import matplotlib.pyplot as plt


# ============================================================
# PROJECT 2 — SCRIPT 04
# Functional enrichment analysis using g:Profiler
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = PROJECT / "Results" / "PPI_Network" / "PPI_hub_genes.csv"
OUTDIR = PROJECT / "Results" / "Functional_Enrichment"
OUTDIR.mkdir(parents=True, exist_ok=True)

API_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"


# ------------------------------------------------------------
# 1. Load hub genes
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT}")

df = pd.read_csv(INPUT)

print("Input file:", INPUT)
print("Columns:", list(df.columns))


# Detect gene-symbol column
possible_columns = [
    "gene_symbol",
    "Gene",
    "gene",
    "symbol",
    "Gene_symbol"
]

gene_column = None

for col in possible_columns:
    if col in df.columns:
        gene_column = col
        break

if gene_column is None:
    raise ValueError(
        "Could not find gene-symbol column. "
        f"Available columns: {list(df.columns)}"
    )


genes = (
    df[gene_column]
    .dropna()
    .astype(str)
    .str.strip()
    .str.upper()
    .drop_duplicates()
    .tolist()
)

print("\nGenes submitted to g:Profiler:", len(genes))
print(genes)


if len(genes) == 0:
    raise ValueError("No genes found in the input file.")


# ------------------------------------------------------------
# 2. Query g:Profiler
# ------------------------------------------------------------

payload = {
    "organism": "hsapiens",
    "query": genes,
    "sources": [
        "GO:BP",
        "GO:MF",
        "GO:CC",
        "REAC",
        "KEGG",
        "WP"
    ],
    "user_threshold": 0.05,
    "significance_threshold_method": "g_SCS",
    "no_evidences": True
}

print("\nQuerying g:Profiler...")

response = requests.post(
    API_URL,
    json=payload,
    headers={
        "User-Agent": "Project2-functional-enrichment"
    },
    timeout=120
)

if not response.ok:
    print("\nERROR RESPONSE FROM g:Profiler:")
    print(response.text)
    response.raise_for_status()

result_json = response.json()

results = result_json.get("result", [])

print("Enrichment terms returned:", len(results))


# ------------------------------------------------------------
# 3. Save raw API response
# ------------------------------------------------------------

raw_output = OUTDIR / "gprofiler_raw_response.json"

import json

with open(raw_output, "w", encoding="utf-8") as f:
    json.dump(result_json, f, indent=2)

print("Raw response saved:", raw_output)


# ------------------------------------------------------------
# 4. Convert enrichment results to table
# ------------------------------------------------------------

if len(results) == 0:
    print("\nNo enrichment terms returned.")
    print("This does NOT mean the analysis failed.")
    print("The submitted genes may simply have no significant terms.")

    empty = pd.DataFrame(
        columns=[
            "source",
            "term_id",
            "term_name",
            "p_value",
            "intersection_size",
            "term_size"
        ]
    )

    empty.to_csv(
        OUTDIR / "functional_enrichment_results.csv",
        index=False
    )

else:

    rows = []

    for r in results:
        rows.append({
            "source": r.get("source"),
            "term_id": r.get("native"),
            "term_name": r.get("name"),
            "p_value": r.get("p_value"),
            "intersection_size": r.get("intersection_size"),
            "term_size": r.get("term_size")
        })

    enrich = pd.DataFrame(rows)

    enrich = enrich.sort_values(
        "p_value",
        ascending=True
    )

    output_csv = OUTDIR / "functional_enrichment_results.csv"

    enrich.to_csv(
        output_csv,
        index=False
    )

    print("\nTop enrichment terms:")
    print(enrich.head(10).to_string(index=False))

    print("\nSaved:", output_csv)


    # --------------------------------------------------------
    # 5. Create figure immediately
    # --------------------------------------------------------

    plot_df = enrich.head(15).copy()

    if len(plot_df) > 0:

        plot_df = plot_df.sort_values(
            "p_value",
            ascending=True
        )

        plot_df["minus_log10_p"] = -__import__("numpy").log10(
            plot_df["p_value"].clip(lower=1e-300)
        )

        labels = plot_df["term_name"].astype(str).str.slice(0, 70)

        plt.figure(figsize=(10, 7))

        plt.barh(
            labels[::-1],
            plot_df["minus_log10_p"][::-1]
        )

        plt.xlabel("-log10(p-value)")
        plt.ylabel("Enrichment term")
        plt.title("Project 2 — Functional Enrichment of PPI Hub Genes")

        plt.tight_layout()

        figure_path = OUTDIR / "functional_enrichment.png"

        plt.savefig(
            figure_path,
            dpi=300,
            bbox_inches="tight"
        )

        plt.close()

        print("Figure saved:", figure_path)


# ------------------------------------------------------------
# 6. Final summary
# ------------------------------------------------------------

summary = OUTDIR / "functional_enrichment_summary.txt"

with open(summary, "w", encoding="utf-8") as f:
    f.write("PROJECT 2 — FUNCTIONAL ENRICHMENT\n")
    f.write("=" * 50 + "\n\n")
    f.write(f"Input genes: {len(genes)}\n")
    f.write(f"Enrichment terms returned: {len(results)}\n")
    f.write("Organism: Homo sapiens\n")
    f.write("Method: g:Profiler g:SCS\n")
    f.write("Significance threshold: 0.05\n")

print("\n============================================================")
print("PROJECT 2 — SCRIPT 04 COMPLETE")
print("============================================================")
print("Output directory:")
print(OUTDIR)