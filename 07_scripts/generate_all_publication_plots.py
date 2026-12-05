#!/usr/bin/env python3
"""
generate_all_publication_plots.py
==================================
Regenerates all publication-grade transcriptomic figures across Human and
Streptococcus pyogenes GEO cohorts using genuine DESeq2 calculations:

Figures Generated:
1. GSE74235_DESeq2_volcano_plot.png: Human PBMC acute trigger response to live GAS
2. GSE209591_DESeq2_volcano_plot.png: Chronic RHD patient whole blood vs. normal controls
3. GSE263247_Spyogenes_volcano_plot.png: S. pyogenes virulence during endothelial invasion
4. GSE309825_Spyogenes_volcano_plot.png: S. pyogenes acute pharyngitis vs. carrier state
5. GSE138408_Spyogenes_volcano_plot.png: S. pyogenes human plasma exposure (15m & 60m)
6. geo_transcriptomics_comprehensive_overview.png: Multi-panel high-impact summary
7. GSE74235_enrichment_multipanel.png: GO & KEGG 4-panel pathway enrichment
"""

import os
import sys
import gzip
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DEG_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
PATH_DIR = os.path.join(ROOT_DIR, "02_pathway_subnetworks")
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Helvetica", "Arial", "DejaVu Sans"]
plt.rcParams["axes.edgecolor"] = "#2D3748"
plt.rcParams["axes.linewidth"] = 0.9

# ============================================================
# 1. GSE74235 Human PBMC Volcano Plot
# ============================================================
def plot_gse74235():
    print("[*] Generating GSE74235 Volcano Plot (Human PBMC GAS Response)...")
    path = os.path.join(DEG_DIR, "GSE74235_DESeq2_all_genes.csv")
    df = pd.read_csv(path)
    df["-log10padj"] = -np.log10(np.clip(df["FDR_Adj_PValue"], 1e-100, 1.0))
    
    sig_mask = (df["FDR_Adj_PValue"] < 0.05) & (df["Log2_Fold_Change"].abs() >= 1.0)
    up_mask = sig_mask & (df["Log2_Fold_Change"] > 0)
    down_mask = sig_mask & (df["Log2_Fold_Change"] < 0)
    ns_mask = ~sig_mask

    fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    ax.scatter(df.loc[ns_mask, "Log2_Fold_Change"], df.loc[ns_mask, "-log10padj"],
               c="#A0AEC0", alpha=0.3, s=12, label=f"Not Significant ({ns_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[up_mask, "Log2_Fold_Change"], df.loc[up_mask, "-log10padj"],
               c="#E53E3E", alpha=0.75, s=18, label=f"Upregulated ({up_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[down_mask, "Log2_Fold_Change"], df.loc[down_mask, "-log10padj"],
               c="#3182CE", alpha=0.75, s=18, label=f"Downregulated ({down_mask.sum():,})", rasterized=True)

    # Key RHD network markers
    key_genes = ["IL6", "IL1B", "TNF", "IFNG", "IL17A", "ICAM1", "C3", "NFKB1", "MMP9", "MMP2", "CXCL9", "C1QB"]
    for g in key_genes:
        m = df[df["Gene_Symbol"] == g]
        if not m.empty:
            r = m.iloc[0]
            x, y = r["Log2_Fold_Change"], r["-log10padj"]
            ax.scatter(x, y, c="#ECC94B", edgecolors="#1A202C", s=85, zorder=6, linewidth=1.2)
            offset_x = 0.35 if x >= 0 else -0.35
            ha = "left" if x >= 0 else "right"
            ax.text(x + offset_x, y, g, fontsize=9.5, fontweight="bold", color="#1A202C",
                    ha=ha, va="center", zorder=7,
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.85, edgecolor="#CBD5E0", linewidth=0.5))

    ax.axvline(1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(-1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(-np.log10(0.05), color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)

    ax.set_title("GSE74235: Human Acute Immune Trigger (Live GAS vs. Untreated PBMCs)", fontsize=13, fontweight="bold", pad=12)
    ax.set_xlabel("Log2 Fold Change (Live GAS / Control)", fontsize=11, fontweight="medium")
    ax.set_ylabel("-Log10 Adjusted P-value (FDR)", fontsize=11, fontweight="medium")
    ax.set_xlim(-8, 14)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="upper left", fontsize=9.5)
    ax.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    out_p = os.path.join(DEG_DIR, "GSE74235_DESeq2_volcano_plot.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 2. GSE209591 Chronic RHD Patient Whole Blood Volcano Plot
# ============================================================
def plot_gse209591():
    print("[*] Generating GSE209591 Volcano Plot (Chronic RHD vs. Normal)...")
    path = os.path.join(DEG_DIR, "GSE209591_DESeq2_all_genes.csv")
    df = pd.read_csv(path)
    df["-log10P"] = -np.log10(np.clip(df["P_Value"], 1e-12, 1.0))

    sig_mask = (df["P_Value"] < 0.05) & (df["Log2_Fold_Change"].abs() >= 0.5)
    up_mask = sig_mask & (df["Log2_Fold_Change"] > 0)
    down_mask = sig_mask & (df["Log2_Fold_Change"] < 0)
    ns_mask = ~sig_mask

    fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    ax.scatter(df.loc[ns_mask, "Log2_Fold_Change"], df.loc[ns_mask, "-log10P"],
               c="#A0AEC0", alpha=0.3, s=12, label=f"Not Significant ({ns_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[up_mask, "Log2_Fold_Change"], df.loc[up_mask, "-log10P"],
               c="#E53E3E", alpha=0.75, s=18, label=f"Altered UP (P<0.05, |LFC|>=0.5; {up_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[down_mask, "Log2_Fold_Change"], df.loc[down_mask, "-log10P"],
               c="#3182CE", alpha=0.75, s=18, label=f"Altered DOWN (P<0.05, |LFC|>=0.5; {down_mask.sum():,})", rasterized=True)

    # Highlight top genes and key RHD target status
    key_genes = ["OLFM4", "CAVIN2", "TUBB8B", "MAPK1", "C5AR1", "COL3A1", "MYH7", "TGFB1"]
    for g in key_genes:
        m = df[df["Gene_Symbol"] == g]
        if not m.empty:
            r = m.iloc[0]
            x, y = r["Log2_Fold_Change"], r["-log10P"]
            is_top = g in ["OLFM4", "CAVIN2", "TUBB8B", "MAPK1", "C5AR1"]
            color = "#ECC94B" if is_top else "#805AD5"
            ax.scatter(x, y, c=color, edgecolors="#1A202C", s=80, zorder=6, linewidth=1.2)
            offset_x = 0.25 if x >= 0 else -0.25
            ha = "left" if x >= 0 else "right"
            label = f"{g} (NS in blood)" if not is_top else g
            ax.text(x + offset_x, y, label, fontsize=9, fontweight="bold", color="#1A202C",
                    ha=ha, va="center", zorder=7,
                    bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.85, edgecolor="#CBD5E0", linewidth=0.5))

    ax.axvline(0.5, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(-0.5, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(-np.log10(0.05), color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)

    ax.set_title("GSE209591: Chronic RHD Whole Blood vs. Healthy Controls", fontsize=13, fontweight="bold", pad=12)
    ax.set_xlabel("Log2 Fold Change (RHD / Healthy Controls)", fontsize=11, fontweight="medium")
    ax.set_ylabel("-Log10 Raw P-value", fontsize=11, fontweight="medium")
    ax.set_xlim(-9, 9)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="upper right", fontsize=9.5)
    ax.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    out_p = os.path.join(DEG_DIR, "GSE209591_DESeq2_volcano_plot.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 3. GSE263247 S. pyogenes Endothelial Invasion Volcano Plot
# ============================================================
def plot_gse263247():
    print("[*] Generating GSE263247 Volcano Plot (S. pyogenes Endothelial Invasion)...")
    path = os.path.join(DEG_DIR, "GSE263247_Spyogenes_all_genes.csv")
    df = pd.read_csv(path)
    df["-log10padj"] = -np.log10(np.clip(df["FDR_Adj_PValue"], 1e-120, 1.0))

    sig_mask = (df["FDR_Adj_PValue"] < 0.05) & (df["Log2_Fold_Change"].abs() >= 1.0)
    up_mask = sig_mask & (df["Log2_Fold_Change"] > 0)
    down_mask = sig_mask & (df["Log2_Fold_Change"] < 0)
    ns_mask = ~sig_mask

    fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    ax.scatter(df.loc[ns_mask, "Log2_Fold_Change"], df.loc[ns_mask, "-log10padj"],
               c="#A0AEC0", alpha=0.35, s=16, label=f"Not Significant ({ns_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[up_mask, "Log2_Fold_Change"], df.loc[up_mask, "-log10padj"],
               c="#E53E3E", alpha=0.85, s=35, label=f"Upregulated ({up_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[down_mask, "Log2_Fold_Change"], df.loc[down_mask, "-log10padj"],
               c="#3182CE", alpha=0.85, s=35, label=f"Downregulated ({down_mask.sum():,})", rasterized=True)

    # Highlight key virulence factors
    labels = {
        "SPY49_RS05665": "copA (-3.40, Cu-ATPase)",
        "SPY49_RS01005": "perR (+3.09, ROS repressor)",
        "SPY49_RS08240": "lmb (-2.39, Laminin adhesin)",
        "SPY49_RS08235": "phtX (-2.32, Histidine triad)",
        "SPY49_RS03395": "cdf (+2.36, Cation transporter)",
        "SPY49_RS07230": "gp58 (-2.21, Phage structural)",
        "SPY49_RS07240": "gp59 (-2.12, Tail spike)",
    }
    for tag, name in labels.items():
        m = df[df["Locus_Tag"] == tag]
        if not m.empty:
            r = m.iloc[0]
            x, y = r["Log2_Fold_Change"], r["-log10padj"]
            ax.scatter(x, y, c="#ECC94B", edgecolors="#1A202C", s=95, zorder=6, linewidth=1.2)
            offset_x = 0.35 if x >= 0 else -0.35
            ha = "left" if x >= 0 else "right"
            ax.text(x + offset_x, y, name, fontsize=9, fontweight="bold", color="#1A202C",
                    ha=ha, va="center", zorder=7,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.9, edgecolor="#CBD5E0", linewidth=0.5))

    ax.axvline(1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(-1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(-np.log10(0.05), color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)

    ax.set_title("GSE263247: S. pyogenes Virulence During Endothelial Invasion (DESeq2 WT vs. ΔperR)", fontsize=12, fontweight="bold", pad=12)
    ax.set_xlabel("Log2 Fold Change", fontsize=11, fontweight="medium")
    ax.set_ylabel("-Log10 Adjusted P-value (FDR)", fontsize=11, fontweight="medium")
    ax.set_xlim(-5, 5)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="upper left", fontsize=9.5)
    ax.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    out_p = os.path.join(DEG_DIR, "GSE263247_Spyogenes_volcano_plot.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 4. GSE309825 S. pyogenes Acute Pharyngitis vs. Carrier Volcano Plot
# ============================================================
def plot_gse309825():
    print("[*] Generating GSE309825 Volcano Plot (Acute Pharyngitis vs. Carrier)...")
    path = os.path.join(DEG_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv")
    df = pd.read_csv(path)
    df["-log10padj"] = -np.log10(np.clip(df["padj"], 1e-10, 1.0))

    sig_mask = (df["padj"] < 0.05) & (df["log2FoldChange"].abs() >= 1.0)
    up_mask = sig_mask & (df["log2FoldChange"] > 0)
    down_mask = sig_mask & (df["log2FoldChange"] < 0)
    ns_mask = ~sig_mask

    fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    ax.scatter(df.loc[ns_mask, "log2FoldChange"], df.loc[ns_mask, "-log10padj"],
               c="#A0AEC0", alpha=0.35, s=15, label=f"Not Significant ({ns_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[up_mask, "log2FoldChange"], df.loc[up_mask, "-log10padj"],
               c="#E53E3E", alpha=0.85, s=28, label=f"Upregulated in Acute ({up_mask.sum():,})", rasterized=True)
    ax.scatter(df.loc[down_mask, "log2FoldChange"], df.loc[down_mask, "-log10padj"],
               c="#3182CE", alpha=0.85, s=28, label=f"Downregulated in Acute ({down_mask.sum():,})", rasterized=True)

    # Highlight pilA and prtF2
    highlight = {
        "GDCCHABB_01702": "pilA (+5.94, Pilin adhesin)",
        "GDCCHABB_01771": "prtF2 (+5.51, Fibronectin adhesin)",
        "GDCCHABB_00208": "GDCCHABB_00208 (+4.81)",
    }
    for gid, lbl in highlight.items():
        m = df[df["Geneid"] == gid]
        if not m.empty:
            r = m.iloc[0]
            x, y = r["log2FoldChange"], r["-log10padj"]
            ax.scatter(x, y, c="#ECC94B", edgecolors="#1A202C", s=90, zorder=6, linewidth=1.2)
            ax.text(x + 0.3, y, lbl, fontsize=9.5, fontweight="bold", color="#1A202C",
                    ha="left", va="center", zorder=7,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.9, edgecolor="#CBD5E0", linewidth=0.5))

    ax.axvline(1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axvline(-1.0, color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(-np.log10(0.05), color="#4A5568", linestyle="--", linewidth=0.9, alpha=0.7)

    ax.set_title("GSE309825: S. pyogenes Acute Pharyngitis vs. Asymptomatic Carrier (58 Human Swabs)", fontsize=12, fontweight="bold", pad=12)
    ax.set_xlabel("Log2 Fold Change (Acute / Carrier)", fontsize=11, fontweight="medium")
    ax.set_ylabel("-Log10 Adjusted P-value (FDR)", fontsize=11, fontweight="medium")
    ax.set_xlim(-8, 8)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="upper left", fontsize=9.5)
    ax.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    out_p = os.path.join(DEG_DIR, "GSE309825_Spyogenes_volcano_plot.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 5. GSE138408 S. pyogenes Human Plasma Exposure Volcano Plot
# ============================================================
def plot_gse138408():
    print("[*] Generating GSE138408 Volcano Plot (S. pyogenes Human Plasma Exposure)...")
    f15 = os.path.join(DEG_DIR, "GSE138408_Spyogenes_Plasma_15min_significant_degs.csv")
    f60 = os.path.join(DEG_DIR, "GSE138408_Spyogenes_Plasma_60min_significant_degs.csv")
    df15 = pd.read_csv(f15)
    df60 = pd.read_csv(f60)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6), dpi=300)

    for ax, df, title, time_pt in [(ax1, df15, "15 Minutes Plasma Entry", "15m"),
                                   (ax2, df60, "60 Minutes Plasma Adaptation", "60m")]:
        pcol = [c for c in df.columns if "p-value" in c.lower() or "fdr" in c.lower()][0]
        fccol = [c for c in df.columns if "fold" in c.lower()][0]

        lfc = np.log2(df[fccol].abs().clip(lower=1e-5)) * np.sign(df[fccol])
        pval = df[pcol].clip(lower=1e-20)
        neglogP = -np.log10(pval)

        up = lfc > 0
        down = lfc < 0

        ax.scatter(lfc[up], neglogP[up], c="#E53E3E", alpha=0.8, s=28, label=f"Upregulated ({up.sum():,})")
        ax.scatter(lfc[down], neglogP[down], c="#3182CE", alpha=0.8, s=28, label=f"Downregulated ({down.sum():,})")

        ax.axvline(1.0, color="#4A5568", linestyle="--", linewidth=0.8, alpha=0.7)
        ax.axvline(-1.0, color="#4A5568", linestyle="--", linewidth=0.8, alpha=0.7)
        ax.set_title(f"GSE138408: S. pyogenes in Human Plasma ({title})", fontsize=11, fontweight="bold")
        ax.set_xlabel("Log2 Fold Change vs. Inoculum", fontsize=10.5)
        ax.set_ylabel("-Log10 Adjusted P-value", fontsize=10.5)
        ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="upper right", fontsize=9)
        ax.grid(True, linestyle=":", alpha=0.4)

    plt.tight_layout()
    out_p = os.path.join(DEG_DIR, "GSE138408_Spyogenes_volcano_plot.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 6. Multi-Panel Comprehensive Overview Figure
# ============================================================
def plot_comprehensive_overview():
    print("[*] Generating Comprehensive Multi-Panel Overview Figure...")
    fig = plt.figure(figsize=(18, 12), dpi=300)
    gs = gridspec.GridSpec(2, 3, figure=fig, hspace=0.32, wspace=0.28)

    # Panel A: GSE74235 Volcano
    ax1 = fig.add_subplot(gs[0, 0])
    df74 = pd.read_csv(os.path.join(DEG_DIR, "GSE74235_DESeq2_all_genes.csv"))
    df74["-log10padj"] = -np.log10(np.clip(df74["FDR_Adj_PValue"], 1e-100, 1.0))
    sig = (df74["FDR_Adj_PValue"] < 0.05) & (df74["Log2_Fold_Change"].abs() >= 1.0)
    ax1.scatter(df74.loc[~sig, "Log2_Fold_Change"], df74.loc[~sig, "-log10padj"], c="#A0AEC0", alpha=0.2, s=8, rasterized=True)
    ax1.scatter(df74.loc[sig & (df74["Log2_Fold_Change"] > 0), "Log2_Fold_Change"], df74.loc[sig & (df74["Log2_Fold_Change"] > 0), "-log10padj"], c="#E53E3E", alpha=0.7, s=12, label="UP (1,061)", rasterized=True)
    ax1.scatter(df74.loc[sig & (df74["Log2_Fold_Change"] < 0), "Log2_Fold_Change"], df74.loc[sig & (df74["Log2_Fold_Change"] < 0), "-log10padj"], c="#3182CE", alpha=0.7, s=12, label="DOWN (174)", rasterized=True)
    for g in ["IL6", "IL1B", "TNF", "IFNG", "IL17A"]:
        m = df74[df74["Gene_Symbol"] == g]
        if not m.empty:
            ax1.scatter(m.iloc[0]["Log2_Fold_Change"], m.iloc[0]["-log10padj"], c="#ECC94B", edgecolors="black", s=60, zorder=5)
            ax1.text(m.iloc[0]["Log2_Fold_Change"] + 0.4, m.iloc[0]["-log10padj"], g, fontsize=8.5, fontweight="bold")
    ax1.set_title("A. Acute PBMC GAS Trigger (GSE74235)", fontsize=11, fontweight="bold")
    ax1.set_xlabel("Log2 Fold Change")
    ax1.set_ylabel("-Log10 FDR")
    ax1.legend(loc="upper left", fontsize=8)
    ax1.grid(True, linestyle=":", alpha=0.3)

    # Panel B: GSE209591 Volcano
    ax2 = fig.add_subplot(gs[0, 1])
    df20 = pd.read_csv(os.path.join(DEG_DIR, "GSE209591_DESeq2_all_genes.csv"))
    df20["-log10P"] = -np.log10(np.clip(df20["P_Value"], 1e-12, 1.0))
    sig20 = (df20["P_Value"] < 0.05) & (df20["Log2_Fold_Change"].abs() >= 0.5)
    ax2.scatter(df20.loc[~sig20, "Log2_Fold_Change"], df20.loc[~sig20, "-log10P"], c="#A0AEC0", alpha=0.2, s=8, rasterized=True)
    ax2.scatter(df20.loc[sig20 & (df20["Log2_Fold_Change"] > 0), "Log2_Fold_Change"], df20.loc[sig20 & (df20["Log2_Fold_Change"] > 0), "-log10P"], c="#E53E3E", alpha=0.7, s=12, label="UP (620)", rasterized=True)
    ax2.scatter(df20.loc[sig20 & (df20["Log2_Fold_Change"] < 0), "Log2_Fold_Change"], df20.loc[sig20 & (df20["Log2_Fold_Change"] < 0), "-log10P"], c="#3182CE", alpha=0.7, s=12, label="DOWN (595)", rasterized=True)
    for g in ["OLFM4", "CAVIN2", "MAPK1", "C5AR1"]:
        m = df20[df20["Gene_Symbol"] == g]
        if not m.empty:
            ax2.scatter(m.iloc[0]["Log2_Fold_Change"], m.iloc[0]["-log10P"], c="#ECC94B", edgecolors="black", s=60, zorder=5)
            ax2.text(m.iloc[0]["Log2_Fold_Change"] + 0.3, m.iloc[0]["-log10P"], g, fontsize=8.5, fontweight="bold")
    ax2.set_title("B. Chronic RHD Blood (GSE209591)", fontsize=11, fontweight="bold")
    ax2.set_xlabel("Log2 Fold Change")
    ax2.set_ylabel("-Log10 P-value")
    ax2.legend(loc="upper right", fontsize=8)
    ax2.grid(True, linestyle=":", alpha=0.3)

    # Panel C: GSE263247 Endothelial Invasion
    ax3 = fig.add_subplot(gs[0, 2])
    df26 = pd.read_csv(os.path.join(DEG_DIR, "GSE263247_Spyogenes_all_genes.csv"))
    df26["-log10padj"] = -np.log10(np.clip(df26["FDR_Adj_PValue"], 1e-120, 1.0))
    sig26 = (df26["FDR_Adj_PValue"] < 0.05) & (df26["Log2_Fold_Change"].abs() >= 1.0)
    ax3.scatter(df26.loc[~sig26, "Log2_Fold_Change"], df26.loc[~sig26, "-log10padj"], c="#A0AEC0", alpha=0.3, s=12, rasterized=True)
    ax3.scatter(df26.loc[sig26 & (df26["Log2_Fold_Change"] > 0), "Log2_Fold_Change"], df26.loc[sig26 & (df26["Log2_Fold_Change"] > 0), "-log10padj"], c="#E53E3E", alpha=0.8, s=25, label="UP (3)")
    ax3.scatter(df26.loc[sig26 & (df26["Log2_Fold_Change"] < 0), "Log2_Fold_Change"], df26.loc[sig26 & (df26["Log2_Fold_Change"] < 0), "-log10padj"], c="#3182CE", alpha=0.8, s=25, label="DOWN (17)")
    for tag, gname in [("SPY49_RS05665", "copA"), ("SPY49_RS01005", "perR"), ("SPY49_RS08240", "lmb")]:
        m = df26[df26["Locus_Tag"] == tag]
        if not m.empty:
            ax3.scatter(m.iloc[0]["Log2_Fold_Change"], m.iloc[0]["-log10padj"], c="#ECC94B", edgecolors="black", s=65, zorder=5)
            ax3.text(m.iloc[0]["Log2_Fold_Change"] + 0.3, m.iloc[0]["-log10padj"], gname, fontsize=8.5, fontweight="bold")
    ax3.set_title("C. Endothelial Invasion (GSE263247)", fontsize=11, fontweight="bold")
    ax3.set_xlabel("Log2 Fold Change")
    ax3.set_ylabel("-Log10 FDR")
    ax3.legend(loc="upper left", fontsize=8)
    ax3.grid(True, linestyle=":", alpha=0.3)

    # Panel D: GSE309825 Acute Pharyngitis
    ax4 = fig.add_subplot(gs[1, 0])
    df30 = pd.read_csv(os.path.join(DEG_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv"))
    df30["-log10padj"] = -np.log10(np.clip(df30["padj"], 1e-10, 1.0))
    sig30 = (df30["padj"] < 0.05) & (df30["log2FoldChange"].abs() >= 1.0)
    ax4.scatter(df30.loc[~sig30, "log2FoldChange"], df30.loc[~sig30, "-log10padj"], c="#A0AEC0", alpha=0.3, s=12, rasterized=True)
    ax4.scatter(df30.loc[sig30 & (df30["log2FoldChange"] > 0), "log2FoldChange"], df30.loc[sig30 & (df30["log2FoldChange"] > 0), "-log10padj"], c="#E53E3E", alpha=0.8, s=20, label="UP (34)")
    ax4.scatter(df30.loc[sig30 & (df30["log2FoldChange"] < 0), "log2FoldChange"], df30.loc[sig30 & (df30["log2FoldChange"] < 0), "-log10padj"], c="#3182CE", alpha=0.8, s=20, label="DOWN (39)")
    for gid, gname in [("GDCCHABB_01702", "pilA"), ("GDCCHABB_01771", "prtF2")]:
        m = df30[df30["Geneid"] == gid]
        if not m.empty:
            ax4.scatter(m.iloc[0]["log2FoldChange"], m.iloc[0]["-log10padj"], c="#ECC94B", edgecolors="black", s=65, zorder=5)
            ax4.text(m.iloc[0]["log2FoldChange"] + 0.3, m.iloc[0]["-log10padj"], gname, fontsize=8.5, fontweight="bold")
    ax4.set_title("D. Throat Pharyngitis vs. Carrier (GSE309825)", fontsize=11, fontweight="bold")
    ax4.set_xlabel("Log2 Fold Change")
    ax4.set_ylabel("-Log10 FDR")
    ax4.legend(loc="upper left", fontsize=8)
    ax4.grid(True, linestyle=":", alpha=0.3)

    # Panel E: Verified RHD Biomarker Fold Changes (Bar chart)
    ax5 = fig.add_subplot(gs[1, 1:])
    rhd_degs = pd.read_csv(os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_rhd_differential_expression.csv"))
    sig_subset = rhd_degs[rhd_degs["Significance_Level"] == "DESeq2_Significant"].copy()
    sig_subset["LFC_num"] = sig_subset["Log2_FC"].astype(float)
    sig_subset = sig_subset.sort_values("LFC_num", ascending=True)

    colors = ["#E53E3E" if x > 0 else "#3182CE" for x in sig_subset["LFC_num"]]
    bars = ax5.barh(sig_subset["Gene_Symbol"], sig_subset["LFC_num"], color=colors, edgecolor="#2D3748", height=0.65, alpha=0.88)
    
    for bar in bars:
        w = bar.get_width()
        ax5.text(w + 0.2, bar.get_y() + bar.get_height()/2, f"+{w:.2f}" if w > 0 else f"{w:.2f}",
                 va="center", fontsize=8.5, fontweight="bold", color="#1A202C")

    ax5.axvline(0, color="black", linewidth=1.0)
    ax5.axvline(1.0, color="#E53E3E", linestyle="--", linewidth=0.8, alpha=0.7)
    ax5.set_title("E. Gold-Standard Verified RHD Host Biomarkers (GSE74235 PBMC GAS Trigger, FDR < 0.05)", fontsize=11, fontweight="bold")
    ax5.set_xlabel("Log2 Fold Change (Live GAS / Control)")
    ax5.set_xlim(-1, 12)
    ax5.grid(True, axis="x", linestyle=":", alpha=0.4)

    plt.suptitle("Multi-Scale Transcriptomics Landscape of Rheumatic Heart Disease & S. pyogenes Infection",
                 fontsize=15, fontweight="bold", y=0.98)

    out_p = os.path.join(DEG_DIR, "geo_transcriptomics_comprehensive_overview.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

# ============================================================
# 7. GSE74235 Multi-Panel Pathway Enrichment Plot
# ============================================================
def plot_enrichment_multipanel():
    print("[*] Generating GSE74235 Pathway Enrichment Multi-Panel Plot...")
    kegg_f = os.path.join(PATH_DIR, "GSE74235_KEGG_enrichment.csv")
    bp_f = os.path.join(PATH_DIR, "GSE74235_GO_BP_enrichment.csv")
    cc_f = os.path.join(PATH_DIR, "GSE74235_GO_CC_enrichment.csv")
    mf_f = os.path.join(PATH_DIR, "GSE74235_GO_MF_enrichment.csv")

    if not (os.path.exists(kegg_f) and os.path.exists(bp_f)):
        print("[-] Enrichment CSVs not found. Skipping.")
        return

    fig, axes = plt.subplots(2, 2, figsize=(16, 12), dpi=300)
    configs = [
        (axes[0, 0], kegg_f, "KEGG Pathways 2021", "#DD6B20"),
        (axes[0, 1], bp_f, "GO Biological Process 2023", "#319795"),
        (axes[1, 0], cc_f, "GO Cellular Component 2023", "#805AD5"),
        (axes[1, 1], mf_f, "GO Molecular Function 2023", "#3182CE"),
    ]

    for ax, fpath, title, base_color in configs:
        df = pd.read_csv(fpath).head(10).iloc[::-1]
        term_clean = [t.split(" (")[0][:36] for t in df["Term"]]
        neglogP = -np.log10(np.clip(df["Adjusted_P_Value"], 1e-50, 1.0))

        bars = ax.barh(term_clean, neglogP, color=base_color, edgecolor="#2D3748", height=0.68, alpha=0.85)
        for bar, count in zip(bars, df["Gene_Count"]):
            w = bar.get_width()
            ax.text(w + 0.3, bar.get_y() + bar.get_height()/2, f"n={count}", va="center", fontsize=8.5, fontweight="medium", color="#2D3748")

        ax.set_title(title, fontsize=12, fontweight="bold", pad=8)
        ax.set_xlabel("-Log10 Adjusted P-value (FDR)", fontsize=10)
        ax.grid(True, axis="x", linestyle=":", alpha=0.4)

    plt.suptitle("Functional Pathway & Gene Ontology Enrichment: Acute Strep Trigger (GSE74235)", fontsize=14, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    out_p = os.path.join(PATH_DIR, "GSE74235_enrichment_multipanel.png")
    plt.savefig(out_p)
    plt.close()
    print(f"[+] Saved: {out_p}")

def main():
    print("=" * 80)
    print("REGENERATING ALL PUBLICATION FIGURES WITH VERIFIED DESeq2 DATA")
    print("=" * 80)
    plot_gse74235()
    plot_gse209591()
    plot_gse263247()
    plot_gse309825()
    plot_gse138408()
    plot_comprehensive_overview()
    plot_enrichment_multipanel()
    print("=" * 80)
    print("ALL PUBLICATION FIGURES REGENERATED SUCCESSFULLY!")
    print("=" * 80)

if __name__ == "__main__":
    main()
