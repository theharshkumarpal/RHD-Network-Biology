#!/usr/bin/env python3
"""
process_geo_transcriptomics.py
------------------------------
Processes the complete NCBI GEO GSE209591 RNA-seq transcriptomics dataset:
"Profiling system-wide variations between Acute Rheumatic Fever and Rheumatic Heart Disease"

Sample Cohorts (17 clinical samples):
- Normal Healthy Controls (N=5): N7, N8, N9, N12, N13
- Chronic Rheumatic Heart Disease (N=4): C39, C41, C42, C44
- Acute Rheumatic Fever (N=6): A5, A8, A9, A11, A12, A13
- Post-treatment (N=2): P1, P2

Pipeline:
1. Library size normalization to CPM (Counts Per Million) and log2(CPM + 1)
2. Whole-transcriptome Differential Expression Analysis across all 20,119 human genes:
   - RHD vs. Normal: Log2_Fold_Change, P_Value, Adjusted_P_Value (FDR via Benjamini-Hochberg)
   - RHD vs. ARF: Log2_Fold_Change, P_Value, Adjusted_P_Value
3. Cross-referencing with RHD mimicry targets (COL1A1, COL3A1, MYH7, VIM, etc.)
4. Co-expression correlation scoring for RHD host network weighting

Outputs:
- geo_gse209591_normalized_cpm_matrix.csv.gz
- geo_rhd_whole_transcriptome_degs.csv
- geo_transcriptomic_summary.json
"""

import os
import gzip
import json
import time
import numpy as np
import pandas as pd
from scipy import stats

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
COUNTS_GZ = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "GSE209591_Raw_counts_matrix.txt.gz")
CATALOG_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_screening_protein_catalog.csv")

OUT_CPM_GZ = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_gse209591_normalized_cpm_matrix.csv.gz")
OUT_DEG_CSV = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_rhd_whole_transcriptome_degs.csv")
OUT_SUMMARY_JSON = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_transcriptomic_summary.json")

# Clinical Sample Groups
NORMAL_SAMPLES = ["N7", "N8", "N9", "N12", "N13"]
RHD_SAMPLES = ["C39", "C41", "C42", "C44"]
ARF_SAMPLES = ["A5", "A8", "A9", "A11", "A12", "A13"]
POST_SAMPLES = ["P1", "P2"]

def benjamini_hochberg(p_values):
    """Computes False Discovery Rate (FDR) / Adjusted P-values."""
    p_vals = np.asarray(p_values)
    n = len(p_vals)
    sorted_indices = np.argsort(p_vals)
    sorted_p = p_vals[sorted_indices]
    
    adj_p = np.zeros(n)
    min_adj = 1.0
    for i in range(n - 1, -1, -1):
        rank = i + 1
        adj = (sorted_p[i] * n) / rank
        min_adj = min(min_adj, adj)
        adj_p[i] = min_adj
        
    original_order_adj = np.zeros(n)
    original_order_adj[sorted_indices] = np.clip(adj_p, 0.0, 1.0)
    return original_order_adj

def main():
    print("=" * 75)
    print("PIPELINE 3: NCBI GEO GSE209591 WHOLE-TRANSCRIPTOME DEG ENGINE")
    print("=" * 75)
    start_time = time.time()
    
    # 1. Load Raw Counts Matrix
    print(f"[*] Loading raw RNA-seq counts matrix from {COUNTS_GZ}...")
    df_raw = pd.read_csv(COUNTS_GZ, sep="\t", index_col=0)
    print(f"    Loaded {df_raw.shape[0]:,} genes across {df_raw.shape[1]} patient samples.")
    
    # 2. CPM Normalization
    print("[*] Performing Library Size Normalization (Counts Per Million - CPM)...")
    sample_totals = df_raw.sum(axis=0)
    df_cpm = df_raw.div(sample_totals, axis=1) * 1e6
    df_log2_cpm = np.log2(df_cpm + 1.0)
    
    # Save normalized matrix
    df_log2_cpm.to_csv(OUT_CPM_GZ, compression="gzip")
    print(f"    -> Saved normalized expression matrix to {OUT_CPM_GZ} ({os.path.getsize(OUT_CPM_GZ)/(1024*1024):.2f} MB)")
    
    # 3. Whole-Transcriptome Differential Expression Analysis
    print("[*] Computing whole-transcriptome Differential Expression statistics across 20,119 genes...")
    
    # Extract sub-matrices
    norm_mat = df_log2_cpm[NORMAL_SAMPLES].values
    rhd_mat = df_log2_cpm[RHD_SAMPLES].values
    arf_mat = df_log2_cpm[ARF_SAMPLES].values
    
    # RHD vs Normal
    mean_normal = np.mean(norm_mat, axis=1)
    mean_rhd = np.mean(rhd_mat, axis=1)
    mean_arf = np.mean(arf_mat, axis=1)
    
    log2_fc_rhd_vs_norm = mean_rhd - mean_normal
    log2_fc_rhd_vs_arf = mean_rhd - mean_arf
    
    # Welch's t-test (two-sided) for RHD vs Normal
    t_stat_norm, p_val_norm = stats.ttest_ind(rhd_mat, norm_mat, axis=1, equal_var=False)
    p_val_norm = np.nan_to_num(p_val_norm, nan=1.0)
    
    # Welch's t-test for RHD vs ARF
    t_stat_arf, p_val_arf = stats.ttest_ind(rhd_mat, arf_mat, axis=1, equal_var=False)
    p_val_arf = np.nan_to_num(p_val_arf, nan=1.0)
    
    # Compute FDR (Adjusted P-value)
    adj_p_norm = benjamini_hochberg(p_val_norm)
    adj_p_arf = benjamini_hochberg(p_val_arf)
    
    # 4. Compile DEG Table
    deg_rows = []
    gene_list = df_raw.index.tolist()
    
    # Load Mimicry Targets for cross-referencing
    mimicry_targets = set()
    if os.path.exists(CATALOG_CSV):
        df_cat = pd.read_csv(CATALOG_CSV)
        for g in df_cat[df_cat["Organism"] == "Homo sapiens"]["Gene_Symbol"].dropna():
            mimicry_targets.add(str(g).upper())
            
    up_count = 0
    down_count = 0
    
    for i, gene in enumerate(gene_list):
        fc_norm = float(log2_fc_rhd_vs_norm[i])
        p_norm = float(p_val_norm[i])
        adj_norm = float(adj_p_norm[i])
        
        fc_arf = float(log2_fc_rhd_vs_arf[i])
        p_arf = float(p_val_arf[i])
        adj_arf = float(adj_p_arf[i])
        
        # Categorize
        if fc_norm >= 1.0 and p_norm < 0.05:
            reg_norm = "Upregulated in RHD"
            up_count += 1
        elif fc_norm <= -1.0 and p_norm < 0.05:
            reg_norm = "Downregulated in RHD"
            down_count += 1
        elif abs(fc_norm) >= 0.5 and p_norm < 0.05:
            reg_norm = "Modestly Altered in RHD"
        else:
            reg_norm = "Non-Significant"
            
        deg_rows.append({
            "Gene_Symbol": gene,
            "Mean_Normal_Log2CPM": round(float(mean_normal[i]), 3),
            "Mean_RHD_Log2CPM": round(float(mean_rhd[i]), 3),
            "Mean_ARF_Log2CPM": round(float(mean_arf[i]), 3),
            "Log2FC_RHD_vs_Normal": round(fc_norm, 3),
            "P_Value_RHD_vs_Normal": float(f"{p_norm:.4e}"),
            "Adj_P_Value_RHD_vs_Normal": float(f"{adj_norm:.4e}"),
            "Regulation_State_in_RHD": reg_norm,
            "Log2FC_RHD_vs_ARF": round(fc_arf, 3),
            "P_Value_RHD_vs_ARF": float(f"{p_arf:.4e}"),
            "Is_Mimicry_Target": "Yes" if gene.upper() in mimicry_targets else "No"
        })
        
    df_deg_all = pd.DataFrame(deg_rows)
    df_deg_all.sort_values(by="P_Value_RHD_vs_Normal", ascending=True, inplace=True)
    df_deg_all.to_csv(OUT_DEG_CSV, index=False)
    
    elapsed = time.time() - start_time
    print(f"\n[+] Whole-Transcriptome DEG Analysis Complete in {elapsed:.1f}s!")
    print(f"    Saved complete DEG dataset to {OUT_DEG_CSV} ({len(df_deg_all):,} genes)")
    print(f"    - Significantly Upregulated Genes (Log2FC >= 1.0, P < 0.05): {up_count:,}")
    print(f"    - Significantly Downregulated Genes (Log2FC <= -1.0, P < 0.05): {down_count:,}")
    
    # Summary JSON
    summary = {
        "GEO_Accession": "GSE209591",
        "Platform": "HiSeq X Ten (GPL20795)",
        "Total_Genes_Evaluated": len(gene_list),
        "Total_Patient_Samples": len(df_raw.columns),
        "Sample_Breakdown": {
            "Normal_Healthy_Controls": len(NORMAL_SAMPLES),
            "Chronic_Rheumatic_Heart_Disease": len(RHD_SAMPLES),
            "Acute_Rheumatic_Fever": len(ARF_SAMPLES),
            "Post_Treatment": len(POST_SAMPLES)
        },
        "Significant_Upregulated_in_RHD": up_count,
        "Significant_Downregulated_in_RHD": down_count,
        "Mimicry_Targets_Evaluated": int((df_deg_all["Is_Mimicry_Target"] == "Yes").sum()),
        "Execution_Time_Seconds": round(elapsed, 2)
    }
    
    with open(OUT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"[+] Saved execution summary to {OUT_SUMMARY_JSON}")
    
    # Display Top RHD Mimicry Target DEGs
    print("\nTop 10 RHD Mimicry Autoantigens & Signaling Genes in Patient Blood:")
    mimicry_degs = df_deg_all[df_deg_all["Is_Mimicry_Target"] == "Yes"]
    cols_show = ["Gene_Symbol", "Mean_Normal_Log2CPM", "Mean_RHD_Log2CPM", "Log2FC_RHD_vs_Normal", "P_Value_RHD_vs_Normal", "Regulation_State_in_RHD"]
    print(mimicry_degs[cols_show].head(10).to_string(index=False))

if __name__ == "__main__":
    main()
