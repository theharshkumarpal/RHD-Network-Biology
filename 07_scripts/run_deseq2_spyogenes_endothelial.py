#!/usr/bin/env python3
"""
run_deseq2_spyogenes_endothelial.py
-----------------------------------
Calculates Differentially Expressed Genes (DEGs) for GSE263247 (dual RNA-seq of
human microvascular endothelial cells infected with S. pyogenes NZ131, M49):
1. Bacterial genes: wild type (WT) vs. the PerR deletion mutant (d-perR), both
   during infection of endothelial cells (n=4 vs n=4).
   This is a MUTANT comparison: it finds PerR-dependent genes. It does NOT compare
   invading vs. non-invading bacteria, so it is not an "invasion stage" profile.
   perR itself comes out as "UP in WT" only because it is deleted in the mutant.
2. Human genes: WT-infected vs. mock-infected endothelial cells (n=4 vs n=4).

Each replicate set (library prefix 0110, 0111, 0112, 0113) contains one mock, one
WT and one d-perR sample processed together, so both models use the paired
design ~ batch + condition.

Pipeline:
- Loads featureCounts outputs for all 12 samples
- Fetches NC_011375.1 RefSeq feature table to map locus tags to gene symbols & protein products
- Runs DESeq2 Negative Binomial GLM
- Generates volcano plots and exported CSV tables in 03_geo_transcriptomics/deseq2_deg_results/
"""

import os
import sys
import gzip
import urllib.request
import ssl
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets", "GSE263247")
OUT_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
os.makedirs(OUT_DIR, exist_ok=True)

print("=" * 80)
print("DESeq2 PIPELINE: GSE263247 dual RNA-seq (S. pyogenes NZ131 + human endothelial cells)")
print("=" * 80)

# 1. Fetch & Parse S. pyogenes NZ131 Feature Table (NC_011375.1)
annotation_file = os.path.join(RAW_DIR, "NC_011375.1_features.tsv")
if not os.path.exists(annotation_file):
    print("[*] Fetching S. pyogenes NZ131 feature table from NCBI...")
    ctx = ssl._create_unverified_context()
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_011375.1&rettype=ft&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
        ft_text = resp.read().decode("utf-8")
        
    locus_map = {}
    curr_locus = None
    curr_gene = None
    curr_product = None
    curr_prot_id = None
    
    for line in ft_text.split("\n"):
        line = line.strip()
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 3 and parts[2] in ["gene", "CDS"]:
            if curr_locus:
                locus_map[curr_locus] = {
                    "gene": curr_gene if curr_gene else curr_locus,
                    "product": curr_product if curr_product else "hypothetical protein",
                    "protein_id": curr_prot_id if curr_prot_id else ""
                }
            curr_locus = None
            curr_gene = None
            curr_product = None
            curr_prot_id = None
        elif "locus_tag" in parts:
            idx = parts.index("locus_tag")
            if idx + 1 < len(parts):
                curr_locus = parts[idx + 1]
        elif "gene" in parts:
            idx = parts.index("gene")
            if idx + 1 < len(parts):
                curr_gene = parts[idx + 1]
        elif "product" in parts:
            idx = parts.index("product")
            if idx + 1 < len(parts):
                curr_product = parts[idx + 1]
        elif "protein_id" in parts:
            idx = parts.index("protein_id")
            if idx + 1 < len(parts):
                curr_prot_id = parts[idx + 1].replace("ref|", "").replace("|", "")
                
    if curr_locus:
        locus_map[curr_locus] = {
            "gene": curr_gene if curr_gene else curr_locus,
            "product": curr_product if curr_product else "hypothetical protein",
            "protein_id": curr_prot_id if curr_prot_id else ""
        }
        
    df_anno = pd.DataFrame([
        {"locus_tag": k, "gene_symbol": v["gene"], "product": v["product"], "protein_id": v["protein_id"]}
        for k, v in locus_map.items()
    ])
    df_anno.to_csv(annotation_file, sep="\t", index=False)
    print(f"    Saved {len(df_anno):,} bacterial gene annotations to {annotation_file}")
else:
    df_anno = pd.read_csv(annotation_file, sep="\t")
    print(f"[*] Loaded {len(df_anno):,} bacterial gene annotations from cache.")

anno_dict = df_anno.set_index("locus_tag").to_dict(orient="index")

# 2. Build Count Matrices for Bacterial and Human Genes
samples = {
    "WT_1": "GSM8188389_0110_WT_02-featureCounts_output.txt.gz",
    "WT_2": "GSM8188392_0111_WT_02-featureCounts_output.txt.gz",
    "WT_3": "GSM8188395_0112_WT_02-featureCounts_output.txt.gz",
    "WT_4": "GSM8188398_0113_WT_02-featureCounts_output.txt.gz",
    "dPerR_1": "GSM8188390_0110_d-perR_02-featureCounts_output.txt.gz",
    "dPerR_2": "GSM8188393_0111_d-perR_02-featureCounts_output.txt.gz",
    "dPerR_3": "GSM8188396_0112_d-perR_02-featureCounts_output.txt.gz",
    "dPerR_4": "GSM8188399_0113_d-perR_02-featureCounts_output.txt.gz",
    "Mock_1": "GSM8188388_0110_mock_02-featureCounts_output.txt.gz",
    "Mock_2": "GSM8188391_0111_mock_02-featureCounts_output.txt.gz",
    "Mock_3": "GSM8188394_0112_mock_02-featureCounts_output.txt.gz",
    "Mock_4": "GSM8188397_0113_mock_02-featureCounts_output.txt.gz",
}

print("[*] Parsing featureCounts tables across all 12 samples...")
spy_counts = {}
human_counts = {}

for sname, fname in samples.items():
    fpath = os.path.join(RAW_DIR, fname)
    with gzip.open(fpath, "rt") as f:
        for line in f:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            parts = line.strip().split("\t")
            gid = parts[0]
            val = float(parts[6])
            
            if gid.startswith("SPY49_"):
                if gid not in spy_counts:
                    spy_counts[gid] = {}
                spy_counts[gid][sname] = val
            elif gid.startswith("ENSG"):
                if gid not in human_counts:
                    human_counts[gid] = {}
                human_counts[gid][sname] = val

df_spy_raw = pd.DataFrame(spy_counts).T
df_human_raw = pd.DataFrame(human_counts).T

print(f"    Loaded {df_spy_raw.shape[0]:,} S. pyogenes genes and {df_human_raw.shape[0]:,} Human genes.")

# ==============================================================================
# PART 1: Streptococcus pyogenes DESeq2 (WT vs. d-perR during invasion)
# ==============================================================================
print("\n" + "=" * 75)
print("ANALYSIS 1: S. PYOGENES PerR-DEPENDENT GENES (WT vs. d-perR during infection, n=4 vs n=4)")
print("=" * 75)

wt_cols = ["WT_1", "WT_2", "WT_3", "WT_4"]
dperr_cols = ["dPerR_1", "dPerR_2", "dPerR_3", "dPerR_4"]
spy_sub = df_spy_raw[wt_cols + dperr_cols].copy()

# Filter low counts (sum >= 10)
spy_counts_df = np.round(spy_sub.T).astype(int)
spy_counts_df = spy_counts_df.loc[:, spy_counts_df.sum(axis=0) >= 10]
print(f"[*] Filtered bacterial genes: {spy_counts_df.shape[1]:,} retained with sum >= 10.")

spy_meta = pd.DataFrame({
    "batch": ["B1", "B2", "B3", "B4"] * 2,
    "condition": ["WT"] * 4 + ["dPerR"] * 4
}, index=spy_counts_df.index)

dds_spy = DeseqDataSet(counts=spy_counts_df, metadata=spy_meta, design="~ batch + condition", n_cpus=4, quiet=True)
dds_spy.deseq2()

stat_spy = DeseqStats(dds_spy, contrast=["condition", "WT", "dPerR"], n_cpus=4, quiet=True)
stat_spy.summary()
res_spy = stat_spy.results_df.copy()

# Add gene symbols, products, and protein IDs
res_spy["Locus_Tag"] = res_spy.index
res_spy["Gene_Symbol"] = [anno_dict.get(x, {}).get("gene_symbol", x) for x in res_spy.index]
res_spy["Product_Name"] = [anno_dict.get(x, {}).get("product", "hypothetical protein") for x in res_spy.index]
res_spy["RefSeq_Protein_ID"] = [anno_dict.get(x, {}).get("protein_id", "") for x in res_spy.index]

res_spy = res_spy.rename(columns={"log2FoldChange": "Log2_Fold_Change", "pvalue": "P_Value", "padj": "FDR_Adj_PValue"})

res_spy["Regulation"] = np.where((res_spy["Log2_Fold_Change"] >= 1.0) & (res_spy["FDR_Adj_PValue"] < 0.05), "UP",
                        np.where((res_spy["Log2_Fold_Change"] <= -1.0) & (res_spy["FDR_Adj_PValue"] < 0.05), "DOWN", "NOT_SIG"))

res_spy["Comparison"] = "WT vs d-perR mutant (both infecting endothelial cells)"
res_spy["Note"] = np.where(res_spy["Gene_Symbol"].str.lower() == "perr",
                           "Deleted in the mutant: difference is the knockout itself, not biology", "")
res_spy = res_spy.sort_values("FDR_Adj_PValue").reset_index(drop=True)

# Export
spy_all_csv = os.path.join(OUT_DIR, "GSE263247_Spyogenes_all_genes.csv")
spy_sig_csv = os.path.join(OUT_DIR, "GSE263247_Spyogenes_significant_degs.csv")
res_spy.to_csv(spy_all_csv, index=False)

spy_sig = res_spy[res_spy["Regulation"].isin(["UP", "DOWN"])].reset_index(drop=True)
spy_sig.to_csv(spy_sig_csv, index=False)

print(f"\n[+] S. pyogenes DESeq2 Summary (padj < 0.05, |Log2FC| >= 1.0):")
print(f"    - Significantly Upregulated in WT:   {(res_spy['Regulation'] == 'UP').sum():,}")
print(f"    - Significantly Downregulated in WT: {(res_spy['Regulation'] == 'DOWN').sum():,}")
print(f"    - Total Significant Virulence DEGs:  {len(spy_sig):,}")
print(f"    - Saved to: {spy_sig_csv}")

# Highlight streptococcal mimicry & virulence targets
print("\n[*] S. pyogenes Key Virulence & Mimicry Genes:")
vir_genes = ["emm", "speB", "slo", "scpA", "dnaK", "sagA", "hasA", "scl", "hsp70", "perR", "spy"]
cands_spy = res_spy[res_spy["Gene_Symbol"].str.lower().apply(lambda g: any(v in g for v in vir_genes))].head(15)
for _, r in cands_spy.iterrows():
    print(f"    - {r['Gene_Symbol']:<12}: Log2FC = {r['Log2_Fold_Change']:>6.2f}, padj = {r['FDR_Adj_PValue']:.2e} | {r['Product_Name'][:45]}")

# ==============================================================================
# PART 2: Human Endothelial Host Response DESeq2 (Mock vs. WT-Infected)
# ==============================================================================
print("\n" + "=" * 75)
print("ANALYSIS 2: HUMAN ENDOTHELIAL (HMEC-1) HOST RESPONSE (WT-Infected vs. Mock)")
print("=" * 75)

mock_cols = ["Mock_1", "Mock_2", "Mock_3", "Mock_4"]
hum_sub = df_human_raw[mock_cols + wt_cols].copy()

hum_counts_df = np.round(hum_sub.T).astype(int)
hum_counts_df = hum_counts_df.loc[:, hum_counts_df.sum(axis=0) >= 10]
print(f"[*] Filtered human genes: {hum_counts_df.shape[1]:,} retained with sum >= 10.")

hum_meta = pd.DataFrame({
    "batch": ["B1", "B2", "B3", "B4"] * 2,
    "condition": ["Mock"] * 4 + ["GAS_WT"] * 4
}, index=hum_counts_df.index)

dds_hum = DeseqDataSet(counts=hum_counts_df, metadata=hum_meta, design="~ batch + condition", n_cpus=4, quiet=True)
dds_hum.deseq2()

stat_hum = DeseqStats(dds_hum, contrast=["condition", "GAS_WT", "Mock"], n_cpus=4, quiet=True)
stat_hum.summary()
res_hum = stat_hum.results_df.copy()

res_hum["Ensembl_ID"] = res_hum.index
res_hum = res_hum.rename(columns={"log2FoldChange": "Log2_Fold_Change", "pvalue": "P_Value", "padj": "FDR_Adj_PValue"})

res_hum["Regulation"] = np.where((res_hum["Log2_Fold_Change"] >= 1.0) & (res_hum["FDR_Adj_PValue"] < 0.05), "UP",
                        np.where((res_hum["Log2_Fold_Change"] <= -1.0) & (res_hum["FDR_Adj_PValue"] < 0.05), "DOWN", "NOT_SIG"))

res_hum = res_hum.sort_values("FDR_Adj_PValue").reset_index(drop=True)

hum_all_csv = os.path.join(OUT_DIR, "GSE263247_Human_Endothelial_all_genes.csv")
hum_sig_csv = os.path.join(OUT_DIR, "GSE263247_Human_Endothelial_significant_degs.csv")
res_hum.to_csv(hum_all_csv, index=False)

hum_sig = res_hum[res_hum["Regulation"].isin(["UP", "DOWN"])].reset_index(drop=True)
hum_sig.to_csv(hum_sig_csv, index=False)

print(f"\n[+] Human Endothelial DESeq2 Summary (padj < 0.05, |Log2FC| >= 1.0):")
print(f"    - Significantly Upregulated:   {(res_hum['Regulation'] == 'UP').sum():,}")
print(f"    - Significantly Downregulated: {(res_hum['Regulation'] == 'DOWN').sum():,}")
print(f"    - Total Significant DEGs:     {len(hum_sig):,}")
print(f"    - Saved to: {hum_sig_csv}")

# ==============================================================================
# PART 3: Generate Volcano Plots
# ==============================================================================
print("\n[*] Generating Volcano Plots for S. pyogenes and Human Endothelium...")

# 1. S. pyogenes Volcano Plot
plt.figure(figsize=(8, 6), dpi=300)
sig_m = (res_spy["FDR_Adj_PValue"] < 0.05) & (res_spy["Log2_Fold_Change"].abs() >= 1.0)
up_m = sig_m & (res_spy["Log2_Fold_Change"] > 0)
down_m = sig_m & (res_spy["Log2_Fold_Change"] < 0)
ns_m = ~sig_m

res_spy["-log10padj"] = -np.log10(np.clip(res_spy["FDR_Adj_PValue"], 1e-100, 1.0))

plt.scatter(res_spy.loc[ns_m, "Log2_Fold_Change"], res_spy.loc[ns_m, "-log10padj"], c="grey", alpha=0.3, s=12, label="Not Sig")
plt.scatter(res_spy.loc[up_m, "Log2_Fold_Change"], res_spy.loc[up_m, "-log10padj"], c="crimson", alpha=0.75, s=20, label=f"Upregulated ({up_m.sum():,})")
plt.scatter(res_spy.loc[down_m, "Log2_Fold_Change"], res_spy.loc[down_m, "-log10padj"], c="royalblue", alpha=0.75, s=20, label=f"Downregulated ({down_m.sum():,})")

plt.axvline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axvline(-1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.title("GSE263247: S. pyogenes NZ131 WT vs. ΔperR during endothelial infection", fontsize=11, fontweight="bold")
plt.xlabel("Log2 Fold Change (WT vs. d-perR)", fontsize=11)
plt.ylabel("-Log10 Adjusted P-value (padj)", fontsize=11)
plt.legend(frameon=True, loc="upper right")
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "GSE263247_Spyogenes_volcano_plot.png"))
plt.close()

print(f"[+] Successfully saved S. pyogenes Volcano Plot: {os.path.join(OUT_DIR, 'GSE263247_Spyogenes_volcano_plot.png')}")
print("=" * 80)
print("ALL ANALYSES COMPLETED SUCCESSFULLY!")
print("=" * 80)
