#!/usr/bin/env python3
"""
run_deseq2_analysis.py
----------------------
DESeq2 (PyDESeq2) differential expression for the two human host datasets.

1. GSE74235 - PBMCs from 3 HEALTHY donors stimulated for 24 h with HEAT-KILLED
   rheumatogenic group A Streptococcus (MOI 10) vs. untreated 24 h PBMCs.
   Paired design: ~ patient + condition.
   (No RHD patients are in this dataset: it models the acute immune trigger only.)

2. GSE209591 - whole blood RNA-seq. Sample groups exactly as given in the GEO
   series matrix (!Series_overall_design):
       RHD     : A5, C39, C41, C42, C44                 (n = 5)
       ARF     : A8, A9, A11, A12, A13                  (n = 5)
       CHD     : N7, N8, N9, N12, N13  (congenital heart disease, NOT healthy)
       Healthy : P1, P2                                 (n = 2)
   One DESeq2 model is fitted on all 17 samples (~ condition, 4 levels), so the
   dispersion is estimated from every sample, and three contrasts are reported:
       RHD vs Healthy  -> GSE209591_DESeq2_*            (primary; only 2 controls)
       RHD vs ARF      -> GSE209591_RHD_vs_ARF_*        (the study's own design, 5 vs 5)
       RHD vs CHD      -> GSE209591_RHD_vs_CHD_*        (disease control)

Common settings
- Gene pre-filter: total count >= 10 across the samples in the model (as in the
  original pipeline). Low-count noise is then removed by DESeq2 independent
  filtering, which sets padj = NA for such genes; DEG calls require padj.
- Wald test, Benjamini-Hochberg FDR (padj), DESeq2 independent filtering.
- Regulation column:
    UP / DOWN    padj < 0.05 and |log2FC| >= 1           (the DEGs)
    SIG_LOW_LFC  padj < 0.05 but |log2FC| < 1            (significant, small change)
    NOMINAL      P < 0.05 but padj >= 0.05 or padj = NA  (exploratory only, not DEGs)
    NOT_SIG      everything else
- GSE209591 counts are non-integer (expected counts); they are rounded, as in
  the tximport/DESeq2 workflow.
"""

import os
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import mygene

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")
OUT_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
os.makedirs(OUT_DIR, exist_ok=True)

PADJ_CUT = 0.05
LFC_CUT = 1.0
MIN_COUNT = 10

CANDIDATE_GENES = [
    "MYH7", "MYH6", "MYH1", "VIM", "COL1A1", "COL1A2", "COL3A1", "COL4A1",
    "LAMA1", "LAMA2", "ACTC1", "TPM1", "ELN", "TUBB",
    "VCAM1", "ICAM1", "IL6", "IL1B", "TNF", "IFNG", "IL4", "IL17A",
    "HLA-DRA", "HLA-DRB1", "HLA-DQB1", "TGFB1", "C1QA", "C3", "CD14", "TLR2", "TLR4",
    "ITGB3", "ITGB5", "MMP14", "FURIN"
]

GSE209591_GROUPS = {
    "Healthy": ["P1", "P2"],
    "CHD": ["N7", "N8", "N9", "N12", "N13"],
    "ARF": ["A8", "A9", "A11", "A12", "A13"],
    "RHD": ["A5", "C39", "C41", "C42", "C44"],
}


def filter_expressed(counts):
    """Keep genes with total count >= MIN_COUNT (counts: samples x genes)."""
    return counts.loc[:, counts.sum(axis=0) >= MIN_COUNT]


def call_regulation(df):
    lfc, padj, p = df["Log2_Fold_Change"], df["FDR_Adj_PValue"], df["P_Value"]
    sig = padj < PADJ_CUT
    reg = np.where(sig & (lfc >= LFC_CUT), "UP",
          np.where(sig & (lfc <= -LFC_CUT), "DOWN",
          np.where(sig, "SIG_LOW_LFC",
          np.where(p < 0.05, "NOMINAL", "NOT_SIG"))))
    return reg


def tidy_results(stat):
    res = stat.results_df.copy()
    res = res.rename(columns={"log2FoldChange": "Log2_Fold_Change", "pvalue": "P_Value", "padj": "FDR_Adj_PValue"})
    res["Regulation"] = call_regulation(res)
    return res


def print_candidates(res, label):
    print(f"\n[*] Candidate genes ({label}):")
    cands = res[res["Gene_Symbol"].isin(CANDIDATE_GENES)].sort_values("P_Value")
    for _, row in cands.head(15).iterrows():
        print(f"    - {row['Gene_Symbol']:<10}: Log2FC = {row['Log2_Fold_Change']:>6.2f}, "
              f"P = {row['P_Value']:.2e}, padj = {row['FDR_Adj_PValue']:.2e} [{row['Regulation']}]")


def export(res, prefix, sort_col="FDR_Adj_PValue"):
    res = res.sort_values([sort_col, "P_Value"]).reset_index(drop=True)
    all_out = os.path.join(OUT_DIR, f"{prefix}_all_genes.csv")
    sig_out = os.path.join(OUT_DIR, f"{prefix}_significant_degs.csv")
    res.to_csv(all_out, index=False)
    sig = res[res["Regulation"].isin(["UP", "DOWN"])].reset_index(drop=True)
    sig.to_csv(sig_out, index=False)
    n = res["Regulation"].value_counts()
    print(f"[+] {prefix}: {n.get('UP', 0):,} UP, {n.get('DOWN', 0):,} DOWN (padj < {PADJ_CUT}, |LFC| >= {LFC_CUT}); "
          f"{n.get('SIG_LOW_LFC', 0):,} significant with |LFC| < 1; {n.get('NOMINAL', 0):,} nominal-only -> {sig_out}")
    return res


def run_deseq2_gse74235():
    print("=" * 80)
    print("DESeq2 1: GSE74235 - healthy-donor PBMCs, heat-killed GAS 24h vs untreated 24h")
    print("=" * 80)

    df = pd.read_csv(os.path.join(RAW_DIR, "GSE74235_GAS_HCQ_GenewiseCounts.txt.gz"), sep="\t")
    # GEO !Sample_description: B01-B03 = Untreated 24h, C01-C03 = GAS 24h (patients 1-3)
    untreated_cols = ["B01", "B02", "B03"]
    gas_cols = ["C01", "C02", "C03"]

    counts = df[["EntrezGeneID"] + untreated_cols + gas_cols].set_index("EntrezGeneID").T
    counts = filter_expressed(counts)

    metadata = pd.DataFrame({
        "patient": ["Pt1", "Pt2", "Pt3", "Pt1", "Pt2", "Pt3"],
        "condition": ["Untreated"] * 3 + ["GAS"] * 3,
    }, index=counts.index)

    print(f"[*] {counts.shape[0]} samples x {counts.shape[1]:,} expressed genes; design ~ patient + condition")
    dds = DeseqDataSet(counts=counts, metadata=metadata, design="~ patient + condition", n_cpus=4, quiet=True)
    dds.deseq2()
    stat = DeseqStats(dds, contrast=["condition", "GAS", "Untreated"], n_cpus=4, quiet=True)
    stat.summary()
    res = tidy_results(stat)

    print("[*] Mapping Entrez IDs to gene symbols (MyGene.info)...")
    qres = mygene.MyGeneInfo().querymany([str(x) for x in res.index], scopes="entrezgene",
                                         fields="symbol,name", species="human", as_dataframe=True, verbose=False)
    sym_map, name_map = {}, {}
    for eid, row in qres.iterrows():
        s = row.get("symbol", np.nan)
        if pd.notna(s) and isinstance(s, str):
            sym_map[str(eid)] = s
            name_map[str(eid)] = row.get("name", "")
    res["Gene_Symbol"] = [sym_map.get(str(x), f"LOC{x}") for x in res.index]
    res["Gene_Name"] = [name_map.get(str(x), "") for x in res.index]
    res = res.reset_index().rename(columns={"index": "EntrezGeneID"})

    res = export(res, "GSE74235_DESeq2")
    print_candidates(res, "GSE74235")
    return res


def run_deseq2_gse209591():
    print("\n" + "=" * 80)
    print("DESeq2 2: GSE209591 - whole blood, RHD vs Healthy / ARF / CHD (one 4-group model)")
    print("=" * 80)

    df = pd.read_csv(os.path.join(RAW_DIR, "GSE209591_Raw_counts_matrix.txt.gz"), sep="\t", index_col=0)
    samples, labels = [], []
    for grp, cols in GSE209591_GROUPS.items():
        samples += cols
        labels += [grp] * len(cols)

    counts = np.round(df[samples].T).astype(int)
    counts = filter_expressed(counts)
    metadata = pd.DataFrame({"condition": labels}, index=counts.index)
    print("[*] Groups: " + ", ".join(f"{g} n={len(c)}" for g, c in GSE209591_GROUPS.items()))
    print(f"[*] {counts.shape[0]} samples x {counts.shape[1]:,} expressed genes; design ~ condition")

    dds = DeseqDataSet(counts=counts, metadata=metadata, design="~ condition", n_cpus=4, quiet=True)
    dds.deseq2()

    out = {}
    for ref, prefix in [("Healthy", "GSE209591_DESeq2"), ("ARF", "GSE209591_RHD_vs_ARF"), ("CHD", "GSE209591_RHD_vs_CHD")]:
        stat = DeseqStats(dds, contrast=["condition", "RHD", ref], n_cpus=4, quiet=True)
        stat.summary()
        res = tidy_results(stat).reset_index().rename(columns={"index": "Gene_Symbol"})
        res["Contrast"] = f"RHD_vs_{ref}"
        res = export(res, prefix)
        print_candidates(res, f"RHD vs {ref}")
        out[ref] = res
    return out


if __name__ == "__main__":
    run_deseq2_gse74235()
    run_deseq2_gse209591()
    print("\n" + "=" * 80)
    print(f"ALL DESeq2 ANALYSES COMPLETED. Results in: {OUT_DIR}")
    print("=" * 80)
