"""
DESeq2 Pipeline for Additional S. pyogenes GEO Datasets
======================================================
1. GSE309825: Acute Pharyngitis vs. Asymptomatic Carrier State (58 Human Throat Swabs)
2. GSE138408: Human Blood / Plasma Exposure Response (15 mins & 60 mins)

Outputs:
  - 03_geo_transcriptomics/deseq2_deg_results/GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE309825_Spyogenes_Acute_vs_Carrier_significant_degs.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE309825_Spyogenes_volcano_plot.png
  - 03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_Plasma_15min_significant_degs.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_Plasma_60min_significant_degs.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_volcano_plot.png
"""

import os
import sys
import gzip
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# Paths
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")
RES_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
os.makedirs(RES_DIR, exist_ok=True)

def run_gse309825():
    print("=" * 80)
    print("ANALYSIS 1: GSE309825 - ACUTE PHARYNGITIS VS. CARRIER (58 THROAT SWABS)")
    print("=" * 80)

    counts_path = os.path.join(RAW_DIR, "GSE309825_quant_counts.txt.gz")
    with gzip.open(counts_path, "rt") as f:
        counts = pd.read_csv(f, sep="\t", index_col=0)

    # Parse metadata
    sample_meta = {}
    for mat in ["GSE309825-GPL20656_series_matrix.txt.gz", "GSE309825-GPL35068_series_matrix.txt.gz"]:
        p = os.path.join(RAW_DIR, mat)
        with gzip.open(p, "rt") as f:
            titles, descs = [], []
            for line in f:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"\n ') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_description"):
                    descs = [x.strip('"\n ').replace("Library name: ", "") for x in line.split("\t")[1:]]
                elif line.startswith("!series_matrix_table_begin"):
                    break
            for t, d in zip(titles, descs):
                col_id = d.replace("-", "_")
                cond = "Acute" if t.startswith("Act") else ("Carrier" if t.startswith("Car") else "Unknown")
                stype = "Swab" if "Swab" in t else "Cultured"
                sample_meta[col_id] = {"title": t, "condition": cond, "sample_type": stype}

    meta_df = pd.DataFrame.from_dict(sample_meta, orient="index")
    counts = counts[meta_df.index].T

    # Filter low count genes
    genes_keep = counts.columns[counts.sum(axis=0) >= 10]
    counts_filtered = counts[genes_keep]
    print(f"[*] Counts matrix: {counts_filtered.shape[0]} samples x {counts_filtered.shape[1]} genes")
    print(f"    - Acute samples:   {(meta_df['condition'] == 'Acute').sum()}")
    print(f"    - Carrier samples: {(meta_df['condition'] == 'Carrier').sum()}")

    dds = DeseqDataSet(
        counts=counts_filtered,
        metadata=meta_df,
        design_factors="condition",
        refit_cooks=True,
        n_cpus=4
    )
    dds.deseq2()

    stat_res = DeseqStats(dds, contrast=["condition", "Acute", "Carrier"], n_cpus=4)
    stat_res.summary()
    res_df = stat_res.results_df.copy()

    # Regulation
    def classify(row):
        if row["padj"] < 0.05:
            if row["log2FoldChange"] >= 1.0:
                return "UP_IN_ACUTE"
            elif row["log2FoldChange"] <= -1.0:
                return "DOWN_IN_ACUTE"
        return "NOT_SIG"

    res_df["Regulation"] = res_df.apply(classify, axis=1)

    # Save CSVs
    all_csv = os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv")
    sig_csv = os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_significant_degs.csv")

    res_df.to_csv(all_csv)
    sig_df = res_df[res_df["Regulation"] != "NOT_SIG"].sort_values(by="padj")
    sig_df.to_csv(sig_csv)

    print(f"[+] GSE309825 DESeq2 Summary (padj < 0.05, |Log2FC| >= 1.0):")
    print(f"    - Significantly Upregulated in Acute:   {(sig_df['Regulation'] == 'UP_IN_ACUTE').sum()}")
    print(f"    - Significantly Downregulated in Acute: {(sig_df['Regulation'] == 'DOWN_IN_ACUTE').sum()}")
    print(f"    - Total Significant DEGs:               {len(sig_df)}")
    print(f"    - Saved to: {sig_csv}")

    # Volcano Plot
    plt.figure(figsize=(9, 7), dpi=300)
    valid = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    valid["neg_log10_padj"] = -np.log10(valid["padj"].clip(lower=1e-30))

    up = valid[valid["Regulation"] == "UP_IN_ACUTE"]
    down = valid[valid["Regulation"] == "DOWN_IN_ACUTE"]
    not_sig = valid[valid["Regulation"] == "NOT_SIG"]

    plt.scatter(not_sig["log2FoldChange"], not_sig["neg_log10_padj"], c="lightgray", s=15, alpha=0.5, label="Not Significant")
    plt.scatter(up["log2FoldChange"], up["neg_log10_padj"], c="#dc2626", s=30, alpha=0.8, label=f"Upregulated in Acute ({len(up)})")
    plt.scatter(down["log2FoldChange"], down["neg_log10_padj"], c="#2563eb", s=30, alpha=0.8, label=f"Downregulated in Acute ({len(down)})")

    # Annotate top genes
    for idx, r in up.head(5).iterrows():
        label = idx.replace("cds-", "")
        plt.annotate(label, (r["log2FoldChange"], r["neg_log10_padj"]), fontsize=8, fontweight="bold",
                     xytext=(5, 5), textcoords="offset points")

    plt.axvline(x=1.0, color="gray", linestyle="--", alpha=0.6)
    plt.axvline(x=-1.0, color="gray", linestyle="--", alpha=0.6)
    plt.axhline(y=-np.log10(0.05), color="gray", linestyle="--", alpha=0.6)

    plt.title("GSE309825: S. pyogenes Acute Pharyngitis vs. Asymptomatic Carrier\n(58 Human Clinical Throat Swabs - DESeq2)", fontsize=12, fontweight="bold")
    plt.xlabel("Log2 Fold Change (Acute / Carrier)", fontsize=11)
    plt.ylabel("-Log10 Adjusted P-Value", fontsize=11)
    plt.legend(frameon=True, loc="upper right")
    plt.grid(True, linestyle=":", alpha=0.4)

    plot_path = os.path.join(RES_DIR, "GSE309825_Spyogenes_volcano_plot.png")
    plt.tight_layout()
    plt.savefig(plot_path)
    plt.close()
    print(f"[+] Saved volcano plot to: {plot_path}")

def run_gse138408():
    print("\n" + "=" * 80)
    print("ANALYSIS 2: GSE138408 - S. PYOGENES HUMAN PLASMA EXPOSURE (15m & 60m)")
    print("=" * 80)

    f15_path = os.path.join(RAW_DIR, "GSE138408_Processed_file_15_mins.xlsx")
    f60_path = os.path.join(RAW_DIR, "GSE138408_Processed_file_60_mins.xlsx")

    df15 = pd.read_excel(f15_path)
    df60 = pd.read_excel(f60_path)

    # Standardize 15 mins
    pcol15 = [c for c in df15.columns if "p-value" in c.lower() or "fdr" in c.lower()][0]
    fccol15 = [c for c in df15.columns if "fold-change" in c.lower() or "fold change" in c.lower()][0]

    df15["Log2_Fold_Change"] = np.log2(df15[fccol15].abs().clip(lower=1e-5)) * np.sign(df15[fccol15])
    df15["FDR_PValue"] = df15[pcol15]

    def classify_15(row):
        if row["FDR_PValue"] < 0.05:
            if row["Log2_Fold_Change"] >= 1.0:
                return "UP_IN_PLASMA_WT"
            elif row["Log2_Fold_Change"] <= -1.0:
                return "DOWN_IN_PLASMA_WT"
        return "NOT_SIG"

    df15["Regulation"] = df15.apply(classify_15, axis=1)
    sig15 = df15[df15["Regulation"] != "NOT_SIG"].sort_values(by="FDR_PValue")
    out15 = os.path.join(RES_DIR, "GSE138408_Spyogenes_Plasma_15min_significant_degs.csv")
    sig15.to_csv(out15, index=False)
    print(f"[+] GSE138408 (15m Plasma) Summary (FDR < 0.05, |Log2FC| >= 1.0):")
    print(f"    - Significant DEGs: {len(sig15)} (Saved to {out15})")

    # Standardize 60 mins
    pcol60 = [c for c in df60.columns if "p-value" in c.lower() or "fdr" in c.lower()][0]
    fccol60 = [c for c in df60.columns if "fold-change" in c.lower() or "fold change" in c.lower()][0]

    df60["Log2_Fold_Change"] = np.log2(df60[fccol60].abs().clip(lower=1e-5)) * np.sign(df60[fccol60])
    df60["FDR_PValue"] = df60[pcol60]
    df60["Regulation"] = df60.apply(classify_15, axis=1)
    sig60 = df60[df60["Regulation"] != "NOT_SIG"].sort_values(by="FDR_PValue")
    out60 = os.path.join(RES_DIR, "GSE138408_Spyogenes_Plasma_60min_significant_degs.csv")
    sig60.to_csv(out60, index=False)
    print(f"[+] GSE138408 (60m Plasma) Summary (FDR < 0.05, |Log2FC| >= 1.0):")
    print(f"    - Significant DEGs: {len(sig60)} (Saved to {out60})")

    # Volcano Plot for GSE138408
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6), dpi=300)

    for ax, df, title, sig_cnt in [(ax1, df15, "15 Minutes Plasma Exposure", len(sig15)),
                                   (ax2, df60, "60 Minutes Plasma Exposure", len(sig60))]:
        v = df.dropna(subset=["Log2_Fold_Change", "FDR_PValue"]).copy()
        v["neg_log10_fdr"] = -np.log10(v["FDR_PValue"].clip(lower=1e-30))
        up = v[v["Regulation"] == "UP_IN_PLASMA_WT"]
        down = v[v["Regulation"] == "DOWN_IN_PLASMA_WT"]
        ns = v[v["Regulation"] == "NOT_SIG"]

        ax.scatter(ns["Log2_Fold_Change"], ns["neg_log10_fdr"], c="lightgray", s=15, alpha=0.5, label="Not Sig")
        ax.scatter(up["Log2_Fold_Change"], up["neg_log10_fdr"], c="#dc2626", s=25, alpha=0.8, label=f"UP ({len(up)})")
        ax.scatter(down["Log2_Fold_Change"], down["neg_log10_fdr"], c="#2563eb", s=25, alpha=0.8, label=f"DOWN ({len(down)})")

        for _, r in up.head(4).iterrows():
            ax.annotate(str(r["Gene name"]), (r["Log2_Fold_Change"], r["neg_log10_fdr"]), fontsize=8, fontweight="bold",
                        xytext=(4, 4), textcoords="offset points")

        ax.axvline(x=1.0, color="gray", linestyle="--", alpha=0.6)
        ax.axvline(x=-1.0, color="gray", linestyle="--", alpha=0.6)
        ax.axhline(y=-np.log10(0.05), color="gray", linestyle="--", alpha=0.6)
        ax.set_title(f"GSE138408: {title}\n(Total Sig: {sig_cnt})", fontsize=11, fontweight="bold")
        ax.set_xlabel("Log2 Fold Change", fontsize=10)
        ax.set_ylabel("-Log10 FDR", fontsize=10)
        ax.legend(frameon=True, loc="upper right")
        ax.grid(True, linestyle=":", alpha=0.4)

    plt.tight_layout()
    v_path = os.path.join(RES_DIR, "GSE138408_Spyogenes_volcano_plot.png")
    plt.savefig(v_path)
    plt.close()
    print(f"[+] Saved volcano plot to: {v_path}")
    print("=" * 80)

if __name__ == "__main__":
    run_gse309825()
    run_gse138408()
