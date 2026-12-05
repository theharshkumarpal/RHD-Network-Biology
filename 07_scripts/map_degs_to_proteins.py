#!/usr/bin/env python3
"""
map_degs_to_proteins.py
-----------------------
Maps the gold-standard DESeq2 Differentially Expressed Genes (DEGs) from:
- GSE74235 (PBMC Response to Live GAS vs. Untreated)
- GSE209591 (Chronic RHD vs. Healthy Normal Controls)
to their corresponding translated human protein entities:

Outputs:
1. deg_encoded_proteins.csv: Full catalog of all DESeq2-encoded proteins
2. deg_top_candidate_proteins.csv: Curated high-impact subset for network integration
3. GSE74235_DESeq2_volcano_plot.png & GSE209591_DESeq2_volcano_plot.png
"""

import os
import sys
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import mygene

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
DEG_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
FASTA_PATH = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "human_reference_proteome.fasta")

OUT_ALL_CSV = os.path.join(DEG_DIR, "deg_encoded_proteins.csv")
OUT_TOP_CSV = os.path.join(DEG_DIR, "deg_top_candidate_proteins.csv")

print("=" * 80)
print("MAPPING GOLD-STANDARD DESeq2 DEGs TO HUMAN PROTEIN REPERTOIRE")
print("=" * 80)

# 1. Parse protein lengths from human_reference_proteome.fasta
print("[*] Parsing sequence lengths from human_reference_proteome.fasta...")
protein_lengths = {}
if os.path.exists(FASTA_PATH):
    current_id = None
    curr_len = 0
    with open(FASTA_PATH, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_id and curr_len > 0:
                    protein_lengths[current_id] = curr_len
                parts = line.split("|")
                if len(parts) >= 2:
                    current_id = parts[1]
                else:
                    current_id = None
                curr_len = 0
            else:
                curr_len += len(line)
        if current_id and curr_len > 0:
            protein_lengths[current_id] = curr_len
    print(f"    Loaded sequence lengths for {len(protein_lengths):,} Swiss-Prot human proteins.")

# 2. Load Network Gene Sets for Cross-Referencing
core_nodes_file = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
exp_nodes_file = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_expanded.csv")

core_genes = set()
if os.path.exists(core_nodes_file):
    df_core = pd.read_csv(core_nodes_file)
    core_genes = set(df_core["Gene_Symbol"].dropna().str.upper().unique())

exp_genes = set()
if os.path.exists(exp_nodes_file):
    df_exp = pd.read_csv(exp_nodes_file)
    exp_genes = set(df_exp["Gene_Symbol"].dropna().str.upper().unique())

# 3. Load Significant DESeq2 Results
file_gas = os.path.join(DEG_DIR, "GSE74235_DESeq2_significant_degs.csv")
file_rhd = os.path.join(DEG_DIR, "GSE209591_DESeq2_significant_degs.csv")

deg_records = []

if os.path.exists(file_gas):
    df_gas = pd.read_csv(file_gas)
    for _, row in df_gas.iterrows():
        sym = str(row["Gene_Symbol"]).strip().upper()
        if not sym or sym.startswith("LOC") or sym == "NAN":
            continue
        deg_records.append({
            "Gene_Symbol": sym,
            "Dataset_Source": "GSE74235 (PBMC GAS Trigger)",
            "Log2_Fold_Change": row["Log2_Fold_Change"],
            "P_Value": row["P_Value"],
            "FDR_Adj_PValue": row["FDR_Adj_PValue"],
            "Regulation": row["Regulation"],
            "Significance_Status": "DESeq2 Significant (padj < 0.05, |LFC| >= 1.0)"
        })

if os.path.exists(file_rhd):
    df_rhd = pd.read_csv(file_rhd)
    for _, row in df_rhd.iterrows():
        sym = str(row["Gene_Symbol"]).strip().upper()
        if not sym or sym == "NAN":
            continue
        deg_records.append({
            "Gene_Symbol": sym,
            "Dataset_Source": "GSE209591 (Chronic RHD Patient)",
            "Log2_Fold_Change": row["Log2_Fold_Change"],
            "P_Value": row["P_Value"],
            "FDR_Adj_PValue": row["FDR_Adj_PValue"],
            "Regulation": row["Regulation"],
            "Significance_Status": "DESeq2 Altered (P < 0.05, |LFC| >= 0.5)"
        })

df_all_degs = pd.DataFrame(deg_records)
unique_symbols = sorted(list(df_all_degs["Gene_Symbol"].unique()))
print(f"[*] Total unique DESeq2 gene symbols to query: {len(unique_symbols):,}")

# 4. Query MyGene for Protein Annotations
print("[*] Querying MyGene.info for UniProt IDs, protein names, and subcellular locations...")
mg = mygene.MyGeneInfo()

batch_size = 500
query_results = []
for i in range(0, len(unique_symbols), batch_size):
    batch = unique_symbols[i:i + batch_size]
    try:
        qres = mg.querymany(batch, scopes="symbol", fields="uniprot,name,go.CC", species="human", as_dataframe=False)
        query_results.extend(qres)
    except Exception as e:
        print(f"    [!] Batch error: {e}")

gene_to_protein = {}
for r in query_results:
    sym = str(r.get("query", "")).upper()
    if not sym or sym in gene_to_protein:
        continue
    
    name = r.get("name", "Uncharacterized protein")
    u = r.get("uniprot", {})
    sp = "N/A"
    if isinstance(u, dict):
        sp = u.get("Swiss-Prot", "N/A")
        if isinstance(sp, list):
            sp = sp[0]
            
    cc = r.get("go", {}).get("CC", [])
    if isinstance(cc, dict):
        cc = [cc]
    cc_terms = []
    if isinstance(cc, list):
        for item in cc:
            if isinstance(item, dict) and "term" in item:
                cc_terms.append(item["term"])
    loc = ", ".join(list(dict.fromkeys(cc_terms))[:3]) if cc_terms else "Unspecified"
    seq_len = protein_lengths.get(sp, np.nan)
    
    gene_to_protein[sym] = {
        "UniProt_ID": sp,
        "Protein_Name": name,
        "Subcellular_Location": loc,
        "Sequence_Length_AA": seq_len
    }

# 5. Merge and Assign Network Status
merged_rows = []
for _, row in df_all_degs.iterrows():
    sym = row["Gene_Symbol"]
    pinfo = gene_to_protein.get(sym, {
        "UniProt_ID": "N/A",
        "Protein_Name": "Uncharacterized protein",
        "Subcellular_Location": "Unspecified",
        "Sequence_Length_AA": np.nan
    })
    
    if sym in core_genes:
        net_status = "In_Core_Network"
    elif sym in exp_genes:
        net_status = "In_Expanded_Network"
    else:
        net_status = "Novel_Candidate"
        
    merged_rows.append({
        "Gene_Symbol": sym,
        "Protein_Name": pinfo["Protein_Name"],
        "UniProt_ID": pinfo["UniProt_ID"],
        "Sequence_Length_AA": pinfo["Sequence_Length_AA"],
        "Subcellular_Location": pinfo["Subcellular_Location"],
        "Dataset_Source": row["Dataset_Source"],
        "Log2_Fold_Change": row["Log2_Fold_Change"],
        "P_Value": row["P_Value"],
        "FDR_Adj_PValue": row["FDR_Adj_PValue"],
        "Regulation": row["Regulation"],
        "Significance_Status": row["Significance_Status"],
        "Network_Status": net_status
    })

df_output = pd.DataFrame(merged_rows)
df_output = df_output.sort_values(["Dataset_Source", "P_Value"]).reset_index(drop=True)
df_output.to_csv(OUT_ALL_CSV, index=False)
print(f"[+] Saved complete protein mapping table: {OUT_ALL_CSV} ({len(df_output):,} rows)")

# 6. Create Curated Top Candidate Table
top_candidates = df_output[
    (df_output["Network_Status"].isin(["In_Core_Network", "In_Expanded_Network"])) |
    ((df_output["P_Value"] < 0.001) & (df_output["Log2_Fold_Change"].abs() >= 2.0)) |
    (df_output["Gene_Symbol"].isin(["ITGB3", "ITGB5", "MMP14", "FURIN", "TLR2", "CD14", "ICAM1", "VCAM1", "IL6", "IL1B", "TNF", "MYH1", "MYH7", "COL1A1", "COL3A1", "VIM"]))
].copy()

top_candidates = top_candidates.sort_values(["Network_Status", "P_Value"]).reset_index(drop=True)
top_candidates.to_csv(OUT_TOP_CSV, index=False)
print(f"[+] Saved curated high-impact candidate table: {OUT_TOP_CSV} ({len(top_candidates):,} rows)")

# 7. Generate DESeq2 Volcano Plots
print("[*] Generating DESeq2 Volcano Plots...")

# GSE74235 Volcano Plot
all_gas = pd.read_csv(os.path.join(DEG_DIR, "GSE74235_DESeq2_all_genes.csv"))
all_gas["-log10padj"] = -np.log10(np.clip(all_gas["FDR_Adj_PValue"], 1e-100, 1.0))

plt.figure(figsize=(8, 6), dpi=300)
sig_mask = (all_gas["FDR_Adj_PValue"] < 0.05) & (all_gas["Log2_Fold_Change"].abs() >= 1.0)
up_mask = sig_mask & (all_gas["Log2_Fold_Change"] > 0)
down_mask = sig_mask & (all_gas["Log2_Fold_Change"] < 0)
ns_mask = ~sig_mask

plt.scatter(all_gas.loc[ns_mask, "Log2_Fold_Change"], all_gas.loc[ns_mask, "-log10padj"], c="grey", alpha=0.25, s=10, label="Not Sig")
plt.scatter(all_gas.loc[up_mask, "Log2_Fold_Change"], all_gas.loc[up_mask, "-log10padj"], c="crimson", alpha=0.7, s=15, label=f"Upregulated ({up_mask.sum():,})")
plt.scatter(all_gas.loc[down_mask, "Log2_Fold_Change"], all_gas.loc[down_mask, "-log10padj"], c="royalblue", alpha=0.7, s=15, label=f"Downregulated ({down_mask.sum():,})")

cands = ["IL6", "IL1B", "TNF", "TLR2", "ICAM1", "MMP14", "ITGB3", "CD14", "IFNG"]
for c in cands:
    m = all_gas[all_gas["Gene_Symbol"] == c]
    if not m.empty:
        r = m.iloc[0]
        plt.scatter(r["Log2_Fold_Change"], r["-log10padj"], c="gold", edgecolors="black", s=65, zorder=5)
        plt.text(r["Log2_Fold_Change"] + 0.3, r["-log10padj"], c, fontsize=9, fontweight="bold", zorder=6)

plt.axvline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axvline(-1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.title("GSE74235: DESeq2 Paired Model (Live GAS vs. Untreated)", fontsize=12, fontweight="bold")
plt.xlabel("Log2 Fold Change (GAS vs. Untreated)", fontsize=11)
plt.ylabel("-Log10 Adjusted P-value (padj)", fontsize=11)
plt.legend(frameon=True, loc="upper left")
plt.tight_layout()
plt.savefig(os.path.join(DEG_DIR, "GSE74235_DESeq2_volcano_plot.png"))
plt.close()

# GSE209591 Volcano Plot
all_rhd = pd.read_csv(os.path.join(DEG_DIR, "GSE209591_DESeq2_all_genes.csv"))
all_rhd["-log10P"] = -np.log10(np.clip(all_rhd["P_Value"], 1e-10, 1.0))

plt.figure(figsize=(8, 6), dpi=300)
sig_rhd = (all_rhd["P_Value"] < 0.05) & (all_rhd["Log2_Fold_Change"].abs() >= 0.5)
up_rhd = sig_rhd & (all_rhd["Log2_Fold_Change"] > 0)
down_rhd = sig_rhd & (all_rhd["Log2_Fold_Change"] < 0)
ns_rhd = ~sig_rhd

plt.scatter(all_rhd.loc[ns_rhd, "Log2_Fold_Change"], all_rhd.loc[ns_rhd, "-log10P"], c="grey", alpha=0.25, s=10, label="Not Sig")
plt.scatter(all_rhd.loc[up_rhd, "Log2_Fold_Change"], all_rhd.loc[up_rhd, "-log10P"], c="crimson", alpha=0.7, s=15, label=f"Upregulated ({up_rhd.sum():,})")
plt.scatter(all_rhd.loc[down_rhd, "Log2_Fold_Change"], all_rhd.loc[down_rhd, "-log10P"], c="royalblue", alpha=0.7, s=15, label=f"Downregulated ({down_rhd.sum():,})")

cands_rhd = ["ITGB3", "ITGB5", "TLR4", "MMP14", "MYH7", "COL3A1", "MYH1", "FURIN"]
for c in cands_rhd:
    m = all_rhd[all_rhd["Gene_Symbol"] == c]
    if not m.empty:
        r = m.iloc[0]
        plt.scatter(r["Log2_Fold_Change"], r["-log10P"], c="gold", edgecolors="black", s=65, zorder=5)
        plt.text(r["Log2_Fold_Change"] + 0.1, r["-log10P"], c, fontsize=9, fontweight="bold", zorder=6)

plt.axvline(0.5, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axvline(-0.5, color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.axhline(-np.log10(0.05), color="black", linestyle="--", linewidth=0.8, alpha=0.7)
plt.title("GSE209591: DESeq2 Analysis (Chronic RHD vs. Normal Controls)", fontsize=12, fontweight="bold")
plt.xlabel("Log2 Fold Change (RHD vs. Normal)", fontsize=11)
plt.ylabel("-Log10 P-value", fontsize=11)
plt.legend(frameon=True, loc="upper left")
plt.tight_layout()
plt.savefig(os.path.join(DEG_DIR, "GSE209591_DESeq2_volcano_plot.png"))
plt.close()

print("[+] Generated DESeq2 Volcano Plots in deg_results/")
