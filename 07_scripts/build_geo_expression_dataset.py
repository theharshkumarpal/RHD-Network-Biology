#!/usr/bin/env python3
"""
build_geo_expression_dataset.py
-------------------------------
Collects DESeq2 statistics for the network's human genes and the S. pyogenes DEGs.

Human genes: every dataset is reported in its own columns; nothing is chosen
per gene by "best p-value".
- GAS_PBMC_*        GSE74235: healthy-donor PBMCs + heat-killed GAS vs untreated
                    (an acute immune trigger in healthy cells, NOT RHD patients)
- RHD_vs_Healthy_*  GSE209591: RHD vs healthy whole blood (only 2 healthy controls)
- RHD_vs_ARF_*      GSE209591: RHD vs acute rheumatic fever whole blood
Network nodes get the GSE74235 values (fixed rule, chosen before looking at
results) in Log2_Fold_Change / P_Value / Adj_P_Value / Expression_Regulation,
plus the RHD-vs-Healthy values in separate RHD_Blood_* columns.

Bacterial genes: one row per significant gene per comparison (GSE309825,
GSE138408 15/60 min, GSE263247); the "Comparison" column says what was compared.

Outputs:
- 03_geo_transcriptomics/geo_rhd_differential_expression.csv: Gold-standard human DEG table
- 03_geo_transcriptomics/geo_spyogenes_differential_expression.csv: Gold-standard bacterial DEG table
- Enriches 01_cytoscape_network/network_nodes_expanded.csv and network_nodes_with_drugs.csv
"""

import csv
import os
import json
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
BASE = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DESEQ2 = os.path.join(BASE, "deseq2_deg_results")
OUTPUT_HUMAN = os.path.join(BASE, "geo_rhd_differential_expression.csv")
OUTPUT_BAC = os.path.join(BASE, "geo_spyogenes_differential_expression.csv")
NODES_EXPANDED = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_expanded.csv")
NODES_DRUGS = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_with_drugs.csv")

def load_gse209591_all(prefix="GSE209591_DESeq2"):
    results = {}
    path = os.path.join(DESEQ2, prefix + "_all_genes.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                try:
                    lfc = float(row["Log2_Fold_Change"])
                    pval = float(row["P_Value"]) if row["P_Value"] else None
                    fdr = float(row["FDR_Adj_PValue"]) if row.get("FDR_Adj_PValue") else None
                    reg = row.get("Regulation", "NOT_SIG")
                    results[gene] = {
                        "Log2FC": lfc, "P_Value": pval, "FDR": fdr,
                        "Regulation": reg, "Source": prefix
                    }
                except (ValueError, KeyError):
                    pass
    return results

def load_gse74235_all():
    results = {}
    path = os.path.join(DESEQ2, "GSE74235_DESeq2_all_genes.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                try:
                    lfc = float(row["Log2_Fold_Change"])
                    pval = float(row["P_Value"]) if row["P_Value"] else None
                    fdr = float(row["FDR_Adj_PValue"]) if row.get("FDR_Adj_PValue") else None
                    reg = row.get("Regulation", "NOT_SIG")
                    results[gene] = {
                        "Log2FC": lfc, "P_Value": pval, "FDR": fdr,
                        "Regulation": reg, "Source": "GSE74235"
                    }
                except (ValueError, KeyError):
                    pass
    return results

def load_whole_transcriptome():
    results = {}
    path = os.path.join(BASE, "geo_rhd_whole_transcriptome_degs.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                try:
                    lfc = float(row["Log2FC_RHD_vs_Normal"])
                    pval = float(row["P_Value_RHD_vs_Normal"]) if row.get("P_Value_RHD_vs_Normal") else None
                    adj_p = float(row["Adj_P_Value_RHD_vs_Normal"]) if row.get("Adj_P_Value_RHD_vs_Normal") else None
                    reg = row.get("Regulation_State_in_RHD", "Non-Significant")
                    results[gene] = {
                        "Log2FC": lfc, "P_Value": pval, "FDR": adj_p,
                        "Regulation": reg, "Source": "GSE209591_Transcriptome"
                    }
                except (ValueError, KeyError):
                    pass
    return results

def load_deg_candidate_proteins():
    results = {}
    path = os.path.join(DESEQ2, "deg_top_candidate_proteins.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                results[gene] = {
                    "Protein_Name": row.get("Protein_Name", ""),
                    "UniProt_ID": row.get("UniProt_ID", ""),
                    "Seq_Length": row.get("Sequence_Length_AA", ""),
                    "Subcellular": row.get("Subcellular_Location", ""),
                    "Log2FC": float(row["Log2_Fold_Change"]),
                    "P_Value": float(row["P_Value"]) if row.get("P_Value") else None,
                    "FDR": float(row["FDR_Adj_PValue"]) if row.get("FDR_Adj_PValue") else None,
                    "Regulation": row.get("Regulation", ""),
                    "Significance": row.get("Significance_Status", ""),
                    "Network": row.get("Network_Status", ""),
                    "Source": row.get("Dataset_Source", ""),
                }
    return results

def load_spyogenes_encoded_proteins():
    results = {}
    path = os.path.join(DESEQ2, "spyogenes_deg_encoded_proteins.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                results[gene] = row
    return results

def load_spyogenes_multistage():
    results = {}
    path = os.path.join(DESEQ2, "spyogenes_multistage_deg_proteins.csv")
    if not os.path.exists(path):
        return results
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            gene = row.get("Gene_Symbol", "").strip()
            if gene:
                if gene not in results or abs(float(row.get("Log2_Fold_Change", 0))) > abs(float(results[gene].get("Log2_Fold_Change", 0))):
                    results[gene] = row
    return results

UNIPROT_MAP = {
    "IFNG":     {"UniProt": "P01579", "Protein": "Interferon-gamma (IFN-γ)", "Subcellular": "Extracellular / secreted"},
    "TNF":      {"UniProt": "P01375", "Protein": "Tumor Necrosis Factor-alpha (TNF-α)", "Subcellular": "Extracellular / secreted"},
    "IL1B":     {"UniProt": "P01584", "Protein": "Interleukin-1 beta (IL-1β)", "Subcellular": "Extracellular / secreted"},
    "IL6":      {"UniProt": "P05231", "Protein": "Interleukin-6 (IL-6)", "Subcellular": "Extracellular / secreted"},
    "IL17A":    {"UniProt": "Q16552", "Protein": "Interleukin-17A (IL-17A)", "Subcellular": "Extracellular / secreted"},
    "IL4":      {"UniProt": "P05112", "Protein": "Interleukin-4 (IL-4)", "Subcellular": "Extracellular / secreted"},
    "CXCL9":    {"UniProt": "Q07325", "Protein": "C-X-C Motif Chemokine Ligand 9", "Subcellular": "Extracellular / secreted"},
    "CXCL16":   {"UniProt": "Q9H2A7", "Protein": "C-X-C Motif Chemokine Ligand 16", "Subcellular": "Cell membrane / secreted"},
    "CXCR3":    {"UniProt": "P49682", "Protein": "C-X-C Chemokine Receptor Type 3", "Subcellular": "Cell membrane"},
    "ICAM1":    {"UniProt": "P05362", "Protein": "Intercellular Adhesion Molecule 1", "Subcellular": "Cell membrane"},
    "VCAM1":    {"UniProt": "P19320", "Protein": "Vascular Cell Adhesion Molecule 1", "Subcellular": "Cell membrane"},
    "SELE":     {"UniProt": "P16581", "Protein": "E-Selectin", "Subcellular": "Cell membrane"},
    "ITGA4":    {"UniProt": "P13612", "Protein": "Integrin Subunit Alpha 4", "Subcellular": "Cell membrane"},
    "ITGB1":    {"UniProt": "P05556", "Protein": "Integrin Subunit Beta 1", "Subcellular": "Cell membrane"},
    "C3":       {"UniProt": "P01024", "Protein": "Complement C3", "Subcellular": "Extracellular / secreted"},
    "C5":       {"UniProt": "P01031", "Protein": "Complement C5", "Subcellular": "Extracellular / secreted"},
    "C5AR1":    {"UniProt": "P21730", "Protein": "Complement C5a Receptor 1", "Subcellular": "Cell membrane"},
    "C1QA":     {"UniProt": "P02745", "Protein": "Complement C1q A Chain", "Subcellular": "Extracellular / secreted"},
    "C1QB":     {"UniProt": "P02746", "Protein": "Complement C1q B Chain", "Subcellular": "Extracellular / secreted"},
    "NFKB1":    {"UniProt": "P19838", "Protein": "Nuclear Factor NF-kappa-B p105/p50", "Subcellular": "Cytoplasm / nucleus"},
    "RELA":     {"UniProt": "Q04206", "Protein": "NF-kappa-B p65 (RelA)", "Subcellular": "Cytoplasm / nucleus"},
    "IRAK1":    {"UniProt": "P51617", "Protein": "Interleukin-1 Receptor Associated Kinase 1", "Subcellular": "Cytoplasm"},
    "TRAF6":    {"UniProt": "Q9Y4K3", "Protein": "TNF Receptor Associated Factor 6", "Subcellular": "Cytoplasm"},
    "TGFB1":    {"UniProt": "P01137", "Protein": "Transforming Growth Factor Beta 1", "Subcellular": "Extracellular / secreted"},
    "SMAD2":    {"UniProt": "Q15796", "Protein": "SMAD Family Member 2", "Subcellular": "Cytoplasm / nucleus"},
    "SMAD3":    {"UniProt": "P84022", "Protein": "SMAD Family Member 3", "Subcellular": "Cytoplasm / nucleus"},
    "SMAD4":    {"UniProt": "Q13485", "Protein": "SMAD Family Member 4", "Subcellular": "Cytoplasm / nucleus"},
    "MAPK1":    {"UniProt": "P28482", "Protein": "Mitogen-Activated Protein Kinase 1 (ERK2)", "Subcellular": "Cytoplasm / nucleus"},
    "MAPK3":    {"UniProt": "P27361", "Protein": "Mitogen-Activated Protein Kinase 3 (ERK1)", "Subcellular": "Cytoplasm / nucleus"},
    "MMP2":     {"UniProt": "P08253", "Protein": "Matrix Metalloproteinase 2 (Gelatinase A)", "Subcellular": "Extracellular / secreted"},
    "MMP9":     {"UniProt": "P14780", "Protein": "Matrix Metalloproteinase 9 (Gelatinase B)", "Subcellular": "Extracellular / secreted"},
    "TIMP1":    {"UniProt": "P01033", "Protein": "Tissue Inhibitor of Metalloproteinases 1", "Subcellular": "Extracellular / secreted"},
    "COL1A1":   {"UniProt": "P02452", "Protein": "Collagen Type I Alpha 1 Chain", "Subcellular": "Extracellular matrix"},
    "COL3A1":   {"UniProt": "P02461", "Protein": "Collagen Type III Alpha 1 Chain", "Subcellular": "Extracellular matrix"},
    "ACTA2":    {"UniProt": "P62736", "Protein": "Alpha-Smooth Muscle Actin (α-SMA)", "Subcellular": "Cytoskeleton"},
    "VIM":      {"UniProt": "P08670", "Protein": "Vimentin", "Subcellular": "Cytoskeleton / endothelial surface"},
    "ELN":      {"UniProt": "P15502", "Protein": "Elastin", "Subcellular": "Extracellular matrix"},
    "MYH7":     {"UniProt": "P12883", "Protein": "Cardiac Myosin Heavy Chain Beta (β-MHC)", "Subcellular": "Sarcomere / intracellular"},
    "LAMA1":    {"UniProt": "P25391", "Protein": "Laminin Subunit Alpha 1", "Subcellular": "Extracellular matrix / basement membrane"},
    "TPM1":     {"UniProt": "P09493", "Protein": "Tropomyosin Alpha-1 Chain", "Subcellular": "Sarcomere / intracellular"},
    "ACTC1":    {"UniProt": "P68032", "Protein": "Cardiac Actin Alpha 1", "Subcellular": "Sarcomere / intracellular"},
    "PPP1R12B": {"UniProt": "O60890", "Protein": "Protein Phosphatase 1 Regulatory Subunit 12B", "Subcellular": "Intracellular"},
}

ROLES = {'IFNG': 'Th1 cytokine', 'TNF': 'Major effector cytokine', 'IL1B': 'Pro-inflammatory cytokine', 'IL6': 'Acute phase cytokine', 'IL17A': 'Th17 cytokine', 'IL4': 'Protective Th2 cytokine', 'CXCL9': 'IFN-gamma-induced chemokine', 'CXCL16': 'Scavenger chemokine', 'CXCR3': 'Chemokine receptor on Th1 cells', 'ICAM1': 'Adhesion molecule', 'VCAM1': 'Endothelial adhesion receptor', 'SELE': 'E-selectin', 'ITGA4': 'Integrin alpha-4', 'ITGB1': 'Integrin beta-1', 'C3': 'Central complement component', 'C5': 'Complement component', 'C5AR1': 'C5a receptor', 'C1QA': 'Classical complement initiator A chain', 'C1QB': 'Classical complement B chain', 'NFKB1': 'NF-kB p105/p50', 'RELA': 'NF-kB p65', 'IRAK1': 'IL-1R kinase', 'TRAF6': 'Ubiquitin ligase', 'TGFB1': 'TGF-beta master regulator', 'SMAD2': 'TGF-beta effector', 'SMAD3': 'TGF-beta effector', 'SMAD4': 'Common co-SMAD', 'MAPK1': 'ERK2', 'MAPK3': 'ERK1', 'MMP2': 'Gelatinase A', 'MMP9': 'Gelatinase B', 'TIMP1': 'MMP inhibitor', 'COL1A1': 'Fibrillar collagen', 'COL3A1': 'Reparative collagen', 'ACTA2': 'Alpha-SMA', 'VIM': 'Vimentin', 'ELN': 'Elastin', 'MYH7': 'Cardiac beta-myosin', 'LAMA1': 'Laminin alpha-1', 'TPM1': 'Tropomyosin', 'ACTC1': 'Cardiac actin', 'PPP1R12B': 'MYPT2'}

CALL_TEXT = {
    "UP": "UP", "DOWN": "DOWN", "SIG_LOW_LFC": "significant, |log2FC| < 1",
    "NOMINAL": "nominal only (P < 0.05, padj >= 0.05)", "NOT_SIG": "not significant",
}


def stats_for(gene, dataset):
    d = dataset.get(gene)
    if d is None:
        return None, None, None, "not tested"
    return d["Log2FC"], d["P_Value"], d["FDR"], d["Regulation"]


def fmt(x, spec):
    return "NA" if x is None or (isinstance(x, float) and x != x) else format(x, spec)


def describe(label, lfc, padj, call):
    if call == "not tested":
        return f"{label}: not tested (filtered as low count)"
    return f"{label}: log2FC {fmt(lfc, '.2f')}, padj {fmt(padj, '.2g')} ({CALL_TEXT.get(call, call)})"


def main():
    print("=" * 80)
    print("COLLECTING DESeq2 EXPRESSION STATISTICS")
    print("=" * 80)
    gas = load_gse74235_all()
    rhd_h = load_gse209591_all("GSE209591_DESeq2")
    rhd_arf = load_gse209591_all("GSE209591_RHD_vs_ARF")

    rows = []
    for gene, info in UNIPROT_MAP.items():
        row = {"Gene_Symbol": gene, "Protein_Name": info["Protein"], "UniProt_ID": info["UniProt"]}
        parts = []
        for prefix, label, data in [("GAS_PBMC", "GSE74235 PBMC + GAS", gas),
                                    ("RHD_vs_Healthy", "GSE209591 RHD vs healthy", rhd_h),
                                    ("RHD_vs_ARF", "GSE209591 RHD vs ARF", rhd_arf)]:
            lfc, p, padj, call = stats_for(gene, data)
            row[f"{prefix}_Log2FC"] = fmt(lfc, ".4f")
            row[f"{prefix}_P_Value"] = fmt(p, ".4e")
            row[f"{prefix}_Padj"] = fmt(padj, ".4e")
            row[f"{prefix}_Call"] = call
            parts.append(describe(label, lfc, padj, call))
        row["Role"] = ROLES.get(gene, "")
        row["Expression_Summary"] = "; ".join(parts)
        rows.append(row)

    out = pd.DataFrame(rows)
    order = {"UP": 0, "DOWN": 0, "SIG_LOW_LFC": 1, "NOMINAL": 2, "NOT_SIG": 3, "not tested": 4}
    out["_o"] = out["GAS_PBMC_Call"].map(order)
    out = out.sort_values(["_o", "Gene_Symbol"]).drop(columns="_o")
    out.to_csv(OUTPUT_HUMAN, index=False)
    print(f"[+] Wrote {len(out)} network host genes to: {OUTPUT_HUMAN}")
    print(out["GAS_PBMC_Call"].value_counts().rename("GSE74235 calls").to_string())
    print(out["RHD_vs_Healthy_Call"].value_counts().rename("RHD vs healthy calls").to_string())

    # Bacterial DEGs: straight from the combined per-comparison table
    multi_path = os.path.join(DESEQ2, "spyogenes_multistage_deg_proteins.csv")
    bac = pd.read_csv(multi_path) if os.path.exists(multi_path) else pd.DataFrame()
    if not bac.empty:
        bac = bac.assign(Statistic=np.where(bac["Dataset_Source"] == "GSE138408",
                                            "Authors' Kal's Z-test FDR (not DESeq2)", "DESeq2 padj"))
        bac["_abs"] = bac["Log2_Fold_Change"].abs()
        bac = bac.sort_values(["Dataset_Source", "Comparison", "_abs"], ascending=[True, True, False]).drop(columns="_abs")
    bac.to_csv(OUTPUT_BAC, index=False)
    print(f"[+] Wrote {len(bac)} S. pyogenes DEG rows to: {OUTPUT_BAC}")
    if not bac.empty:
        print(bac.groupby("Comparison").size().rename("rows").to_string())

    # Network nodes: fixed rule = GSE74235 values, plus RHD-vs-healthy in their own columns
    by_gene = out.set_index("Gene_Symbol")
    def num(x, default):
        return float(x) if x not in ("NA", None) else default
    for path in [NODES_EXPANDED, NODES_DRUGS]:
        if not os.path.exists(path):
            continue
        df_node = pd.read_csv(path)
        for col in ["Expression_Regulation", "Expression_Source", "RHD_Blood_Log2FC", "RHD_Blood_Padj", "RHD_Blood_Call"]:
            if col not in df_node.columns:
                df_node[col] = ""
            df_node[col] = df_node[col].astype(object)
        for idx, nrow in df_node.iterrows():
            gene = str(nrow.get("Gene_Symbol", "")).strip()
            if gene in by_gene.index:
                g = by_gene.loc[gene]
                call = g["GAS_PBMC_Call"]
                df_node.at[idx, "Log2_Fold_Change"] = num(g["GAS_PBMC_Log2FC"], np.nan)
                df_node.at[idx, "P_Value"] = num(g["GAS_PBMC_P_Value"], np.nan)
                df_node.at[idx, "Adj_P_Value"] = num(g["GAS_PBMC_Padj"], np.nan)
                df_node.at[idx, "Expression_Regulation"] = (
                    {"UP": "Up in GAS-stimulated PBMCs", "DOWN": "Down in GAS-stimulated PBMCs"}.get(call, CALL_TEXT.get(call, call)))
                df_node.at[idx, "Expression_Source"] = "GSE74235 (healthy PBMC + heat-killed GAS)"
                df_node.at[idx, "RHD_Blood_Log2FC"] = g["RHD_vs_Healthy_Log2FC"]
                df_node.at[idx, "RHD_Blood_Padj"] = g["RHD_vs_Healthy_Padj"]
                df_node.at[idx, "RHD_Blood_Call"] = g["RHD_vs_Healthy_Call"]
            else:
                # Not a measured human gene: leave the statistics empty rather than
                # writing placeholder values (log2FC 0, P 1) that look like results.
                for col in ["Log2_Fold_Change", "P_Value", "Adj_P_Value"]:
                    df_node.at[idx, col] = np.nan
                for col in ["Expression_Source", "RHD_Blood_Log2FC", "RHD_Blood_Padj", "RHD_Blood_Call"]:
                    df_node.at[idx, col] = ""
                df_node.at[idx, "Expression_Regulation"] = (
                    "Not evaluated (pathogen trigger)" if str(nrow.get("Node_Type", "")).startswith("GAS")
                    else "Not evaluated (not a measured gene)")
        df_node.to_csv(path, index=False)
        print(f"[+] Updated network node expression columns: {path}")


if __name__ == "__main__":
    main()
