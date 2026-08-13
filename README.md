# Project 2 — Independent Validation and Molecular Network Characterization of OSCC Biomarkers

## Proposed Research Title

**Independent Validation and Protein–Protein Interaction Network Characterization of Progressive Biomarker Candidates in Oral Squamous Cell Carcinoma**

---

## Project Overview

Project 2 evaluates whether biomarker candidates identified in Project 1 are reproducible in an independent oral squamous cell carcinoma (OSCC) dataset.

The project combines:

- Independent biomarker validation
- Directional consistency analysis
- Statistical significance assessment
- Effect-size assessment
- Validation-strength classification
- Protein–protein interaction (PPI) network analysis
- Network topology analysis
- Hub-gene identification
- PPI module detection
- Functional/pathway enrichment
- Integrated biomarker prioritization

Project 2 does **not** repeat the Project 1 discovery analysis.

GSE30784 is treated as the original discovery dataset and is not incorrectly treated as an external validation cohort.

---

## Project Workflow

```text
Project 1 candidate biomarkers
            |
            v
Independent OSCC dataset
            |
            v
Independent validation
            |
            v
Direction + significance + effect size
            |
            v
Validation-strength classification
            |
            v
Validated biomarker shortlist
            |
            v
PPI network construction
            |
            v
Network topology analysis
            |
            v
Hub-gene identification
            |
            v
PPI module detection
            |
            v
Functional/pathway enrichment
            |
            v
Integrated biomarker prioritization
            |
            v
Final Project 2 biomarker panel
```

---

## Main Research Questions

1. Are the Project 1 biomarkers reproducible in an independent OSCC dataset?
2. Which biomarkers remain consistently altered?
3. Which candidates are most robust to dataset-specific variation?
4. Which validated biomarkers interact at the protein level?
5. Which genes emerge as network hubs?
6. Which validated genes should be prioritized for further investigation?

---

## Repository Structure

```text
Project 2/
|
├── scripts/
│   ├── 01_independent_validation.py
│   ├── 02_validation_summary.py
│   ├── 02_1_validation_figure.py
│   ├── 03_ppi_network.py
│   ├── 04_functional_enrichment.py
│   ├── 05_final_biomarker_panel.py
│   ├── 06_final_biomarker_figure.py
│   ├── 07_network_modules.py
│   └── 08_final_integrated_report.py
│
├── results/
│   ├── validation/
│   ├── ppi_network/
│   ├── functional_enrichment/
│   ├── final_biomarker_panel/
│   └── final_report/
│
├── docs/
│
├── README.md
├── requirements.txt
└── .gitignore
```

---

## Validation

Biomarkers were evaluated using:

- Expression direction
- Statistical significance
- False discovery rate (FDR)
- Effect size
- Directional consistency
- Pairwise tumor-versus-normal comparison

Validation strength categories include:

- `STRONG`
- `MODERATE`
- `DIRECTION_ONLY`
- `NOT_REPLICATED`

These categories describe computational replication evidence and do not represent clinical validation.

---

## PPI Network Analysis

Validated candidate genes were evaluated using a protein–protein interaction network.

Network analysis included:

- Network construction
- Degree
- Weighted degree
- Betweenness centrality
- Closeness centrality
- Network ranking
- Hub-gene identification
- Connected components
- Module detection

---

## Functional Enrichment

Functional enrichment was performed on the validated/network-prioritized biomarker set to investigate biological processes and pathways associated with the candidate genes.

---

## Final Biomarker Prioritization

The final Project 2 ranking integrates:

**Validation evidence + network evidence**

The resulting panel is intended to provide a refined candidate set for downstream investigation in Project 3.

The final ranking should not be interpreted as proof of clinical utility or therapeutic efficacy.

---

## Important Scientific Scope

Project 2 provides:

- Independent computational validation
- Network-level characterization
- Functional interpretation
- Biomarker prioritization

Project 2 does **not** establish:

- Clinical validation
- Diagnostic performance in patients
- Prognostic utility
- Therapeutic efficacy
- Experimental protein interaction
- Causal biological mechanisms

These questions require additional experimental and/or clinical investigation.

---

## Project Outputs

The repository contains:

- Validation results
- PPI network data
- PPI topology results
- PPI module assignments
- Functional enrichment results
- Final biomarker panel
- Final biomarker shortlist
- Figures
- Integrated project report

---

## Relationship to Project 1

Project 2 begins from the candidate biomarkers identified in Project 1.

Project 1 = **discovery**

Project 2 = **independent validation + network characterization**

Project 3 will use the refined Project 2 candidates for downstream investigation.

---

## Reproducibility

Analysis scripts are provided in the `scripts/` directory.

Results generated by the scripts are provided in the `results/` directory.

Raw expression datasets and large intermediate files are intentionally excluded from this repository to keep the repository lightweight and reproducible through documented analysis steps.

---

## Status

**Project 2 analysis completed.**

Final output:

**Validated + Network-Prioritized OSCC Biomarker Panel**
