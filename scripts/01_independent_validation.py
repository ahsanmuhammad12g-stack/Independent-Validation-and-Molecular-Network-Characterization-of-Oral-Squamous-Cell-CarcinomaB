import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

ROOT = Path(r"Project 2")
RAW = ROOT / "Data" / "Raw datsa" / "GSE184616_unnormalisedGeneCounts.txt.gz"
PROCESSED = ROOT / "Data" / "Processed"
RESULTS = ROOT / "Results"

PROCESSED.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(parents=True, exist_ok=True)

genes = [
    "MMP1","SERPINE1","MMP12","INHBA","GREM1","WDR66",
    "PLAU","LAMC2","TMPRSS11B","COL4A1","KRT78","LOXL2",
    "MAL","CRNN","PTHLH","COL4A2","PLAUR","ENDOU",
    "MFAP2","SH3BGRL2","PDPN","TNFAIP6","PPP1R3C",
    "COL11A1","ISG15","MAMDC2"
]

project1_direction = {
    "MMP1":"UP",
    "SERPINE1":"UP",
    "MMP12":"UP",
    "INHBA":"UP",
    "GREM1":"UP",
    "WDR66":"UP",
    "PLAU":"UP",
    "LAMC2":"UP",
    "TMPRSS11B":"DOWN",
    "COL4A1":"UP",
    "KRT78":"DOWN",
    "LOXL2":"UP",
    "MAL":"DOWN",
    "CRNN":"DOWN",
    "PTHLH":"UP",
    "COL4A2":"UP",
    "PLAUR":"UP",
    "ENDOU":"DOWN",
    "MFAP2":"UP",
    "SH3BGRL2":"DOWN",
    "PDPN":"UP",
    "TNFAIP6":"UP",
    "PPP1R3C":"DOWN",
    "COL11A1":"UP",
    "ISG15":"UP",
    "MAMDC2":"DOWN"
}

print("Reading GSE184616...")

df = pd.read_csv(
    RAW,
    sep="\t",
    compression="gzip"
)

df = df.drop_duplicates("Gene").set_index("Gene")

samples = [
    c for c in df.columns
    if c.startswith("OSCC_")
]

library_size = df[samples].sum(axis=0)

cpm = (
    df[samples]
    .div(library_size, axis=1)
    * 1000000
)

log_cpm = np.log2(cpm + 1)

candidate = log_cpm.loc[genes]

candidate.to_csv(
    PROCESSED / "GSE184616_Project1_candidates_log2CPM.csv"
)

pairs = sorted(
    set(
        c[:-2]
        for c in samples
        if c.endswith("-N")
        and c[:-2] + "-P" in samples
    ),
    key=lambda x: int(x.split("_")[1])
)

print("Paired samples:", len(pairs))
print("Candidate genes:", len(candidate))

results = []

for gene in genes:

    normal = np.array([
        candidate.loc[gene, f"{p}-N"]
        for p in pairs
    ])

    tumor = np.array([
        candidate.loc[gene, f"{p}-P"]
        for p in pairs
    ])

    difference = tumor - normal

    statistic, pvalue = wilcoxon(
        difference,
        alternative="two-sided"
    )

    mean_difference = difference.mean()

    if mean_difference > 0:
        direction = "UP"
    elif mean_difference < 0:
        direction = "DOWN"
    else:
        direction = "NO_CHANGE"

    results.append({
        "gene_symbol": gene,
        "project1_direction": project1_direction[gene],
        "validation_direction": direction,
        "mean_log2_tumor_minus_normal": mean_difference,
        "fold_change_tumor_vs_normal": 2 ** mean_difference,
        "normal_mean_log2CPM": normal.mean(),
        "tumor_mean_log2CPM": tumor.mean(),
        "wilcoxon_statistic": statistic,
        "wilcoxon_p": pvalue,
        "median_log2_difference": np.median(difference),
        "pairs_tumor_higher": int(np.sum(difference > 0)),
        "pairs_tumor_lower": int(np.sum(difference < 0))
    })

result = pd.DataFrame(results)

result["FDR"] = multipletests(
    result["wilcoxon_p"],
    method="fdr_bh"
)[1]

result["FDR_significant"] = result["FDR"] < 0.05

result["direction_consistent"] = (
    result["project1_direction"]
    == result["validation_direction"]
)

result["validated"] = (
    result["FDR_significant"]
    & result["direction_consistent"]
)

result = result.sort_values(
    ["validated", "FDR"],
    ascending=[False, True]
)

output = (
    RESULTS
    / "GSE184616_independent_validation_results.csv"
)

result.to_csv(
    output,
    index=False
)

print()
print("========================================")
print("PROJECT 2 VALIDATION COMPLETE")
print("========================================")
print("Pairs:", len(pairs))
print("Genes:", len(result))
print(
    "FDR significant:",
    int(result["FDR_significant"].sum())
)
print(
    "Direction consistent:",
    int(result["direction_consistent"].sum())
)
print(
    "Validated:",
    int(result["validated"].sum())
)
print("Results:", output)