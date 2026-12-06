#!/usr/bin/env python3
"""
process_geo_transcriptomics.py
------------------------------
Builds the GSE209591 whole-transcriptome summary table from the DESeq2 results
written by run_deseq2_analysis.py (run that first).

GSE209591, "Profiling system-wide variations between Acute Rheumatic Fever and
Rheumatic Heart Disease". Sample groups exactly as in the GEO series matrix:
    RHD     (n=5): A5, C39, C41, C42, C44
    ARF     (n=5): A8, A9, A11, A12, A13
    CHD     (n=5): N7, N8, N9, N12, N13   congenital heart disease, NOT healthy
    Healthy (n=2): P1, P2

Earlier versions of this script treated the CHD patients as "Normal healthy
controls", put RHD sample A5 in the ARF group, called P1/P2 "post-treatment",
and used Welch t-tests on log-CPM. All statistics now come from the DESeq2 model.

Column names are kept for downstream scripts; "Normal" now means the 2 healthy
controls (P1, P2).

Outputs:
- geo_gse209591_normalized_cpm_matrix.csv.gz  (log2(CPM+1), all 17 samples)
- geo_rhd_whole_transcriptome_degs.csv
- geo_transcriptomic_summary.json
"""

import os
import json
import numpy as np
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
TX_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DESEQ2 = os.path.join(TX_DIR, "deseq2_deg_results")
COUNTS_GZ = os.path.join(TX_DIR, "raw_geo_datasets", "GSE209591_Raw_counts_matrix.txt.gz")
CATALOG_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_screening_protein_catalog.csv")
OUT_CPM_GZ = os.path.join(TX_DIR, "geo_gse209591_normalized_cpm_matrix.csv.gz")
OUT_DEG_CSV = os.path.join(TX_DIR, "geo_rhd_whole_transcriptome_degs.csv")
OUT_SUMMARY_JSON = os.path.join(TX_DIR, "geo_transcriptomic_summary.json")

GROUPS = {
    "Healthy": ["P1", "P2"],
    "CHD": ["N7", "N8", "N9", "N12", "N13"],
    "ARF": ["A8", "A9", "A11", "A12", "A13"],
    "RHD": ["A5", "C39", "C41", "C42", "C44"],
}

REG_TEXT = {
    "UP": "Upregulated in RHD", "DOWN": "Downregulated in RHD",
    "SIG_LOW_LFC": "Significant, |log2FC| < 1", "NOMINAL": "Nominal only (P < 0.05, padj >= 0.05)",
    "NOT_SIG": "Non-Significant",
}


def load_contrast(prefix):
    df = pd.read_csv(os.path.join(DESEQ2, f"{prefix}_all_genes.csv")).set_index("Gene_Symbol")
    return df[["Log2_Fold_Change", "P_Value", "FDR_Adj_PValue", "Regulation"]]


def main():
    print("=" * 75)
    print("GSE209591 WHOLE-TRANSCRIPTOME SUMMARY (from DESeq2 results)")
    print("=" * 75)

    raw = pd.read_csv(COUNTS_GZ, sep="\t", index_col=0)
    log_cpm = np.log2(raw.div(raw.sum(axis=0), axis=1) * 1e6 + 1.0)
    log_cpm.to_csv(OUT_CPM_GZ, compression="gzip")
    print(f"[*] Saved log2(CPM+1) matrix for {raw.shape[1]} samples -> {OUT_CPM_GZ}")

    vs_healthy = load_contrast("GSE209591_DESeq2")
    vs_arf = load_contrast("GSE209591_RHD_vs_ARF")
    vs_chd = load_contrast("GSE209591_RHD_vs_CHD")

    mimicry_targets = set()
    if os.path.exists(CATALOG_CSV):
        cat = pd.read_csv(CATALOG_CSV)
        mimicry_targets = set(cat.loc[cat["Organism"] == "Homo sapiens", "Gene_Symbol"].dropna().str.upper())

    out = pd.DataFrame(index=vs_healthy.index)
    for grp, cols in GROUPS.items():
        name = "Normal" if grp == "Healthy" else grp
        out[f"Mean_{name}_Log2CPM"] = log_cpm.loc[out.index, cols].mean(axis=1).round(3)
    out["Log2FC_RHD_vs_Normal"] = vs_healthy["Log2_Fold_Change"].round(3)
    out["P_Value_RHD_vs_Normal"] = vs_healthy["P_Value"]
    out["Adj_P_Value_RHD_vs_Normal"] = vs_healthy["FDR_Adj_PValue"]
    out["Regulation_State_in_RHD"] = vs_healthy["Regulation"].map(REG_TEXT)
    out["Log2FC_RHD_vs_ARF"] = vs_arf["Log2_Fold_Change"].round(3)
    out["P_Value_RHD_vs_ARF"] = vs_arf["P_Value"]
    out["Adj_P_Value_RHD_vs_ARF"] = vs_arf["FDR_Adj_PValue"]
    out["Regulation_RHD_vs_ARF"] = vs_arf["Regulation"]
    out["Log2FC_RHD_vs_CHD"] = vs_chd["Log2_Fold_Change"].round(3)
    out["P_Value_RHD_vs_CHD"] = vs_chd["P_Value"]
    out["Adj_P_Value_RHD_vs_CHD"] = vs_chd["FDR_Adj_PValue"]
    out["Regulation_RHD_vs_CHD"] = vs_chd["Regulation"]
    out["Is_Mimicry_Target"] = ["Yes" if str(g).upper() in mimicry_targets else "No" for g in out.index]
    out = out.reset_index().sort_values("P_Value_RHD_vs_Normal")
    out.to_csv(OUT_DEG_CSV, index=False)
    print(f"[+] Saved {len(out):,} genes -> {OUT_DEG_CSV}")

    def counts(df):
        n = df["Regulation"].value_counts()
        return {"UP": int(n.get("UP", 0)), "DOWN": int(n.get("DOWN", 0)),
                "Significant_LFC_below_1": int(n.get("SIG_LOW_LFC", 0)), "Nominal_only": int(n.get("NOMINAL", 0))}

    summary = {
        "GEO_Accession": "GSE209591",
        "Tissue": "Whole blood",
        "Method": "PyDESeq2, one model ~ condition on all 17 samples; Wald test; BH FDR",
        "DEG_Threshold": "padj < 0.05 and |log2FC| >= 1",
        "Sample_Groups": {g: c for g, c in GROUPS.items()},
        "Note": "N7-N13 are congenital heart disease (CHD) patients, not healthy controls. "
                "RHD vs Healthy rests on only 2 healthy samples (P1, P2).",
        "Total_Genes_Tested": int(len(out)),
        "RHD_vs_Healthy": counts(vs_healthy),
        "RHD_vs_ARF": counts(vs_arf),
        "RHD_vs_CHD": counts(vs_chd),
        "Mimicry_Targets_Evaluated": int((out["Is_Mimicry_Target"] == "Yes").sum()),
    }
    with open(OUT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"[+] Saved summary -> {OUT_SUMMARY_JSON}")
    print(json.dumps({k: summary[k] for k in ["RHD_vs_Healthy", "RHD_vs_ARF", "RHD_vs_CHD"]}, indent=2))


if __name__ == "__main__":
    main()
