#!/usr/bin/env python3
"""
generate_all_publication_plots.py
=================================
Volcano plots and overview figure, drawn from the result files. Every count in a
legend is computed from the data. Significance is always the adjusted P-value.

Figures (03_geo_transcriptomics/deseq2_deg_results/ unless noted):
1. GSE74235_DESeq2_volcano_plot.png      healthy PBMC, heat-killed GAS vs untreated
2. GSE209591_DESeq2_volcano_plot.png     RHD vs healthy blood (+ RHD vs ARF, RHD vs CHD panels)
3. GSE263247_Spyogenes_volcano_plot.png  S. pyogenes WT vs d-perR during endothelial infection
4. GSE309825_Spyogenes_volcano_plot.png  GAS in throat swabs, acute vs carrier
5. GSE138408_Spyogenes_volcano_plot.png  M28 WT vs dRD2 in human plasma, 15 and 60 min
6. geo_transcriptomics_comprehensive_overview.png
7. 02_pathway_subnetworks/GSE74235_enrichment_multipanel.png (unchanged inputs)
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DEG_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
PATH_DIR = os.path.join(ROOT_DIR, "02_pathway_subnetworks")

PADJ_CUT, LFC_CUT, Y_CAP = 0.05, 1.0, 50

plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
plt.rcParams["axes.edgecolor"] = "#2D3748"
plt.rcParams["axes.linewidth"] = 0.9


def volcano(ax, lfc, padj, title, xlabel, labels=None, names=None, up_lab="Up", down_lab="Down",
            ylabel="-Log10 adjusted P-value"):
    """Draw one volcano. Points with padj = NA (filtered low-count genes) are not drawn.
    y is capped at Y_CAP; capped points are drawn as triangles so the cap is visible."""
    lfc = pd.Series(np.asarray(lfc, float))
    padj = pd.Series(np.asarray(padj, float))
    ok = padj.notna() & lfc.notna()
    y_raw = -np.log10(padj.clip(lower=1e-300))
    y = y_raw.clip(upper=Y_CAP)
    capped = y_raw > Y_CAP
    sig = ok & (padj < PADJ_CUT) & (lfc.abs() >= LFC_CUT)
    up, down, ns = sig & (lfc > 0), sig & (lfc < 0), ok & ~sig
    ax.scatter(lfc[ns], y[ns], c="#A0AEC0", alpha=0.3, s=8, rasterized=True, label=f"Not significant ({ns.sum():,})")
    for m, col, lab in [(up, "#E53E3E", up_lab), (down, "#3182CE", down_lab)]:
        ax.scatter(lfc[m & ~capped], y[m & ~capped], c=col, alpha=0.75, s=14, rasterized=True, label=f"{lab} ({m.sum():,})")
        ax.scatter(lfc[m & capped], y[m & capped], c=col, alpha=0.9, s=22, marker="^", rasterized=True)
    if labels is not None and names is not None:
        names = pd.Series(np.asarray(names, object))
        for g in labels:
            idx = names.index[(names == g) & ok]
            if len(idx):
                i = idx[0]
                ax.scatter(lfc[i], y[i], c="#ECC94B", edgecolors="#1A202C", s=60, zorder=6)
                ax.annotate(g, (lfc[i], y[i]), xytext=(5, 4), textcoords="offset points", fontsize=8.5,
                            fontweight="bold", zorder=7)
    for x in (LFC_CUT, -LFC_CUT):
        ax.axvline(x, color="#4A5568", linestyle="--", linewidth=0.8, alpha=0.7)
    ax.axhline(-np.log10(PADJ_CUT), color="#4A5568", linestyle="--", linewidth=0.8, alpha=0.7)
    if capped.any():
        ax.text(0.99, 0.01, f"triangles: padj < 1e-{Y_CAP} (capped)", transform=ax.transAxes, ha="right",
                va="bottom", fontsize=7.5, color="#4A5568")
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel(ylabel, fontsize=10)
    ax.legend(frameon=True, facecolor="white", edgecolor="#CBD5E0", loc="best", fontsize=8.5)
    ax.grid(True, linestyle=":", alpha=0.4)


def save(fig, name, folder=DEG_DIR):
    out = os.path.join(folder, name)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print(f"[+] Saved: {out}")


def load(name):
    return pd.read_csv(os.path.join(DEG_DIR, name))


GAS_LABELS = ["IL6", "IL1B", "TNF", "TLR2", "ICAM1", "MMP14", "ITGB3", "CD14", "IFNG", "IL17A"]


def plot_gse74235(ax=None):
    df = load("GSE74235_DESeq2_all_genes.csv")
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    volcano(ax, df.Log2_Fold_Change, df.FDR_Adj_PValue,
            "GSE74235: healthy-donor PBMCs, heat-killed GAS vs untreated (24 h, paired)",
            "Log2 fold change (GAS / untreated)", GAS_LABELS, df.Gene_Symbol)
    if own:
        save(fig, "GSE74235_DESeq2_volcano_plot.png")


def plot_gse209591():
    fig, axes = plt.subplots(1, 3, figsize=(20, 6.5), dpi=300)
    for ax, (f, title) in zip(axes, [
            ("GSE209591_DESeq2_all_genes.csv", "RHD (n=5) vs healthy (n=2)"),
            ("GSE209591_RHD_vs_ARF_all_genes.csv", "RHD (n=5) vs acute rheumatic fever (n=5)"),
            ("GSE209591_RHD_vs_CHD_all_genes.csv", "RHD (n=5) vs congenital heart disease (n=5)")]):
        df = load(f)
        volcano(ax, df.Log2_Fold_Change, df.FDR_Adj_PValue, f"GSE209591 whole blood: {title}",
                "Log2 fold change (RHD / comparison group)", ["ITGB3", "ITGB5", "TLR4", "MMP14", "FURIN", "TNF"],
                df.Gene_Symbol, up_lab="Up in RHD", down_lab="Down in RHD")
    save(fig, "GSE209591_DESeq2_volcano_plot.png")


def plot_gse263247(ax=None):
    df = load("GSE263247_Spyogenes_all_genes.csv")
    own = ax is None
    if own:
        fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    top = df[(df.FDR_Adj_PValue < PADJ_CUT) & (df.Log2_Fold_Change.abs() >= LFC_CUT)].nsmallest(6, "FDR_Adj_PValue")
    volcano(ax, df.Log2_Fold_Change, df.FDR_Adj_PValue,
            "GSE263247: S. pyogenes NZ131 WT vs ΔperR during endothelial infection",
            "Log2 fold change (WT / ΔperR)", list(top.Gene_Symbol), df.Gene_Symbol,
            up_lab="Higher in WT", down_lab="Higher in ΔperR")
    if own:
        save(fig, "GSE263247_Spyogenes_volcano_plot.png")


def plot_gse309825():
    df = load("GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv")
    fig, ax = plt.subplots(figsize=(9, 7), dpi=300)
    volcano(ax, df.log2FoldChange, df.padj,
            "GSE309825: GAS in throat swabs, acute pharyngitis vs carrier\n(one swab per child; ~ platform + condition)",
            "Log2 fold change (acute / carrier)", up_lab="Up in acute", down_lab="Down in acute")
    save(fig, "GSE309825_Spyogenes_volcano_plot.png")


def plot_gse138408(ax_pair=None):
    own = ax_pair is None
    if own:
        fig, ax_pair = plt.subplots(1, 2, figsize=(15, 6), dpi=300)
    for ax, tp in zip(ax_pair, ["15min", "60min"]):
        df = load(f"GSE138408_Spyogenes_Plasma_{tp}_all_genes.csv")
        volcano(ax, df.Log2_Fold_Change, df.FDR_PValue, f"GSE138408: M28 WT vs ΔRD2 in human plasma, {tp}",
                "Log2 fold change (WT / ΔRD2)", up_lab="Higher in WT", down_lab="Higher in ΔRD2",
                ylabel="-Log10 FDR (authors' Kal's Z-test)")
    if own:
        save(fig, "GSE138408_Spyogenes_volcano_plot.png")


def plot_comprehensive_overview():
    fig, axes = plt.subplots(2, 2, figsize=(16, 13), dpi=300)
    plot_gse74235(axes[0, 0])
    df = load("GSE209591_RHD_vs_ARF_all_genes.csv")
    volcano(axes[0, 1], df.Log2_Fold_Change, df.FDR_Adj_PValue, "GSE209591 whole blood: RHD vs ARF",
            "Log2 fold change (RHD / ARF)", up_lab="Up in RHD", down_lab="Down in RHD")
    plot_gse263247(axes[1, 0])
    df = load("GSE138408_Spyogenes_Plasma_15min_all_genes.csv")
    volcano(axes[1, 1], df.Log2_Fold_Change, df.FDR_PValue, "GSE138408: M28 WT vs ΔRD2 in plasma, 15 min",
            "Log2 fold change (WT / ΔRD2)", up_lab="Higher in WT", down_lab="Higher in ΔRD2",
            ylabel="-Log10 FDR (authors' Kal's Z-test)")
    for ax, letter in zip(axes.flat, "ABCD"):
        ax.text(-0.08, 1.04, letter, transform=ax.transAxes, fontsize=16, fontweight="bold")
    fig.suptitle("Host and S. pyogenes differential expression (padj < 0.05, |log2FC| >= 1)",
                 fontsize=14, fontweight="bold")
    save(fig, "geo_transcriptomics_comprehensive_overview.png")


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
    plot_gse74235()
    plot_gse209591()
    plot_gse263247()
    plot_gse309825()
    plot_gse138408()
    plot_comprehensive_overview()
    plot_enrichment_multipanel()


if __name__ == "__main__":
    main()
