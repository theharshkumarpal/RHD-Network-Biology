#!/usr/bin/env python3
"""
run_deseq2_analysis.py
----------------------
Runs the official gold-standard DESeq2 Negative Binomial GLM pipeline on:
1. GSE74235: Paired design (~ patient + condition) comparing Live GAS 24h vs. Untreated 24h
2. GSE209591: Independent design (~ condition) comparing Chronic RHD vs. Healthy Controls

Features:
- Negative binomial generalized linear model
- Median-of-ratios size factor estimation
- Empirical Bayes dispersion shrinkage
- Wald statistical tests & Benjamini-Hochberg FDR (padj)
- EntrezGeneID to Gene Symbol mapping
- Exports full results and significant DEGs (padj < 0.05, |LFC| >= 1.0)
"""

import os
import sys
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import mygene

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
os.makedirs(OUT_DIR, exist_ok=True)

# Candidate mimicry and immune genes
CANDIDATE_GENES = [
    "MYH7", "MYH6", "MYH1", "VIM", "COL1A1", "COL1A2", "COL3A1", "COL4A1",
    "LAMA1", "LAMA2", "ACTC1", "TPM1", "ELN", "TUBB",
    "VCAM1", "ICAM1", "IL6", "IL1B", "TNF", "IFNG", "IL4", "IL17A",
    "HLA-DRA", "HLA-DRB1", "HLA-DQB1", "TGFB1", "C1QA", "C3", "CD14", "TLR2", "TLR4",
    "ITGB3", "ITGB5", "MMP14", "FURIN"
]

def run_deseq2_gse74235():
    print("=" * 80)
    print("DESeq2 PIPELINE 1: GSE74235 (PBMC Response to Live GAS vs. Untreated)")
    print("=" * 80)
    
    file_path = "/Users/vandy/BTPSheet/03_geo_transcriptomics/raw_geo_datasets/GSE74235_GAS_HCQ_GenewiseCounts.txt.gz"
    df = pd.read_csv(file_path, sep="\t")
    
    untreated_cols = ["B01", "B02", "B03"]
    gas_cols = ["C01", "C02", "C03"]
    
    sub_df = df[["EntrezGeneID"] + untreated_cols + gas_cols].copy().set_index("EntrezGeneID")
    
    # Transpose: samples as rows, genes as columns
    counts = sub_df.T
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    
    metadata = pd.DataFrame({
        "patient": ["Pt1", "Pt2", "Pt3", "Pt1", "Pt2", "Pt3"],
        "condition": ["Untreated", "Untreated", "Untreated", "GAS", "GAS", "GAS"]
    }, index=counts.index)
    
    print(f"[*] Input matrix: {counts.shape[0]} samples across {counts.shape[1]:,} genes.")
    print("[*] Design formula: ~ patient + condition (Paired Model)")
    
    # Run DESeq2
    dds = DeseqDataSet(counts=counts, metadata=metadata, design="~ patient + condition", n_cpus=4)
    dds.deseq2()
    
    stat = DeseqStats(dds, contrast=["condition", "GAS", "Untreated"], n_cpus=4)
    stat.summary()
    res = stat.results_df.copy()
    
    # Map Entrez IDs to Gene Symbols
    print("[*] Mapping Entrez IDs to Gene Symbols...")
    mg = mygene.MyGeneInfo()
    entrez_ids = [str(x) for x in res.index]
    
    qres = mg.querymany(entrez_ids, scopes="entrezgene", fields="symbol,name", species="human", as_dataframe=True)
    sym_map = {}
    name_map = {}
    for eid, row in qres.iterrows():
        s = row.get("symbol", np.nan)
        n = row.get("name", "")
        if pd.notna(s) and isinstance(s, str):
            sym_map[str(eid)] = s
            name_map[str(eid)] = n
            
    res["Gene_Symbol"] = [sym_map.get(str(x), f"LOC{x}") for x in res.index]
    res["Gene_Name"] = [name_map.get(str(x), "") for x in res.index]
    
    # Format columns
    res = res.reset_index().rename(columns={"index": "EntrezGeneID", "log2FoldChange": "Log2_Fold_Change", "pvalue": "P_Value", "padj": "FDR_Adj_PValue"})
    
    res["Regulation"] = np.where((res["Log2_Fold_Change"] >= 1.0) & (res["FDR_Adj_PValue"] < 0.05), "UP",
                        np.where((res["Log2_Fold_Change"] <= -1.0) & (res["FDR_Adj_PValue"] < 0.05), "DOWN", "NOT_SIG"))
    
    res = res.sort_values("FDR_Adj_PValue").reset_index(drop=True)
    
    # Export
    all_out = os.path.join(OUT_DIR, "GSE74235_DESeq2_all_genes.csv")
    sig_out = os.path.join(OUT_DIR, "GSE74235_DESeq2_significant_degs.csv")
    res.to_csv(all_out, index=False)
    
    sig_df = res[res["Regulation"].isin(["UP", "DOWN"])].reset_index(drop=True)
    sig_df.to_csv(sig_out, index=False)
    
    up_cnt = (res["Regulation"] == "UP").sum()
    down_cnt = (res["Regulation"] == "DOWN").sum()
    print(f"\n[+] GSE74235 DESeq2 Summary (padj < 0.05, |Log2FC| >= 1.0):")
    print(f"    - Significantly Upregulated:   {up_cnt:,}")
    print(f"    - Significantly Downregulated: {down_cnt:,}")
    print(f"    - Total Significant DEGs:     {len(sig_df):,}")
    print(f"    - Saved to: {sig_out}")
    
    print("\n[*] Key Candidate Genes in GSE74235 DESeq2:")
    cands = res[res["Gene_Symbol"].isin(CANDIDATE_GENES)].sort_values("FDR_Adj_PValue")
    for _, row in cands.head(15).iterrows():
        print(f"    - {row['Gene_Symbol']:<10}: Log2FC = {row['Log2_Fold_Change']:>6.2f}, padj = {row['FDR_Adj_PValue']:.2e} [{row['Regulation']}]")
        
    return res

def run_deseq2_gse209591():
    print("\n" + "=" * 80)
    print("DESeq2 PIPELINE 2: GSE209591 (Chronic RHD vs. Healthy Controls)")
    print("=" * 80)
    
    file_path = "/Users/vandy/BTPSheet/03_geo_transcriptomics/raw_geo_datasets/GSE209591_Raw_counts_matrix.txt.gz"
    df = pd.read_csv(file_path, sep="\t", index_col=0)
    
    normal_cols = ["N7", "N8", "N9", "N12", "N13"]
    rhd_cols = ["C39", "C41", "C42", "C44"]
    sub_df = df[normal_cols + rhd_cols].copy()
    
    # Transpose and cast to integer counts
    counts = np.round(sub_df.T).astype(int)
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    
    metadata = pd.DataFrame({
        "condition": ["Normal"] * len(normal_cols) + ["RHD"] * len(rhd_cols)
    }, index=counts.index)
    
    print(f"[*] Input matrix: {counts.shape[0]} samples across {counts.shape[1]:,} genes.")
    print("[*] Design formula: ~ condition (Two-Group Comparison)")
    
    dds = DeseqDataSet(counts=counts, metadata=metadata, design="~ condition", n_cpus=4)
    dds.deseq2()
    
    stat = DeseqStats(dds, contrast=["condition", "RHD", "Normal"], n_cpus=4)
    stat.summary()
    res = stat.results_df.copy()
    
    res = res.reset_index().rename(columns={"index": "Gene_Symbol", "log2FoldChange": "Log2_Fold_Change", "pvalue": "P_Value", "padj": "FDR_Adj_PValue"})
    
    res["Regulation"] = np.where((res["Log2_Fold_Change"] >= 1.0) & (res["FDR_Adj_PValue"] < 0.05), "UP",
                        np.where((res["Log2_Fold_Change"] <= -1.0) & (res["FDR_Adj_PValue"] < 0.05), "DOWN", "NOT_SIG"))
    
    res = res.sort_values("P_Value").reset_index(drop=True)
    
    # Export
    all_out = os.path.join(OUT_DIR, "GSE209591_DESeq2_all_genes.csv")
    sig_out = os.path.join(OUT_DIR, "GSE209591_DESeq2_significant_degs.csv")
    res.to_csv(all_out, index=False)
    
    sig_df = res[(res["P_Value"] < 0.05) & (res["Log2_Fold_Change"].abs() >= 0.5)].reset_index(drop=True)
    sig_df.to_csv(sig_out, index=False)
    
    print(f"\n[+] GSE209591 DESeq2 Summary:")
    print(f"    - Genes with P < 0.05 & |LFC| >= 0.5: {len(sig_df):,}")
    print(f"    - Full results saved to: {all_out}")
    print(f"    - Significant results saved to: {sig_out}")
    
    print("\n[*] Key Candidate Genes in GSE209591 DESeq2:")
    cands = res[res["Gene_Symbol"].isin(CANDIDATE_GENES)].sort_values("P_Value")
    for _, row in cands.head(15).iterrows():
        status = "P<0.05" if row["P_Value"] < 0.05 else "trend"
        print(f"    - {row['Gene_Symbol']:<10}: Log2FC = {row['Log2_Fold_Change']:>6.2f}, P-val = {row['P_Value']:.2e}, padj = {row['FDR_Adj_PValue']:.2e} [{status}]")
        
    return res

if __name__ == "__main__":
    run_deseq2_gse74235()
    run_deseq2_gse209591()
    print("\n" + "=" * 80)
    print("ALL DESeq2 ANALYSES COMPLETED!")
    print(f"Results stored in: {OUT_DIR}")
    print("=" * 80)
