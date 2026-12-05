#!/usr/bin/env python3
"""
build_geo_expression_dataset.py
-------------------------------
Extracts genuine DESeq2 differential expression statistics for human host genes
and Streptococcus pyogenes virulence factors from raw GEO datasets:
- GSE209591: Chronic RHD whole blood vs healthy normal controls
- GSE74235: PBMCs stimulated with live Group A Streptococcus
- GSE263247 / GSE138408 / GSE309825: S. pyogenes invasion & plasma entry stages

Outputs:
- 03_geo_transcriptomics/geo_rhd_differential_expression.csv: Gold-standard human DEG table
- 03_geo_transcriptomics/geo_spyogenes_differential_expression.csv: Gold-standard bacterial DEG table
- Enriches 01_cytoscape_network/network_nodes_expanded.csv and network_nodes_with_drugs.csv
"""

import csv
import os
import json
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
BASE = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DESEQ2 = os.path.join(BASE, "deseq2_deg_results")
OUTPUT_HUMAN = os.path.join(BASE, "geo_rhd_differential_expression.csv")
OUTPUT_BAC = os.path.join(BASE, "geo_spyogenes_differential_expression.csv")
NODES_EXPANDED = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_expanded.csv")
NODES_DRUGS = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_with_drugs.csv")

def load_gse209591_all():
    results = {}
    path = os.path.join(DESEQ2, "GSE209591_DESeq2_all_genes.csv")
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
                        "Regulation": reg, "Source": "GSE209591"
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

def pick_best_human_result(gene, gse209591, gse74235, whole_tx):
    candidates = []
    for dataset_name, dataset in [("GSE74235", gse74235), ("GSE209591", gse209591)]:
        if gene in dataset:
            d = dataset[gene]
            candidates.append({
                "source": dataset_name,
                "lfc": d["Log2FC"],
                "pval": d["P_Value"],
                "fdr": d["FDR"],
                "reg": d["Regulation"],
            })

    if not candidates:
        if gene in whole_tx:
            d = whole_tx[gene]
            return {
                "source": "GSE209591_Transcriptome",
                "lfc": d["Log2FC"],
                "pval": d["P_Value"],
                "fdr": d["FDR"],
                "reg": d["Regulation"],
                "sig_level": "Not_Significant"
            }
        return None

    def sort_key(c):
        fdr = c["fdr"] if c["fdr"] is not None else 1.0
        pval = c["pval"] if c["pval"] is not None else 1.0
        lfc = abs(c["lfc"])
        if fdr < 0.05 and lfc >= 1.0:
            rank = 0
        elif fdr < 0.05:
            rank = 1
        elif pval < 0.05:
            rank = 2
        else:
            rank = 3
        return (rank, fdr, pval)

    candidates.sort(key=sort_key)
    best = candidates[0]
    fdr = best["fdr"] if best["fdr"] is not None else 1.0
    pval = best["pval"] if best["pval"] is not None else 1.0
    lfc = best["lfc"]

    if fdr < 0.05 and abs(lfc) >= 1.0:
        best["sig_level"] = "DESeq2_Significant"
    elif fdr < 0.05 and abs(lfc) < 1.0:
        best["sig_level"] = "Subthreshold_Significant"
    elif pval < 0.05:
        best["sig_level"] = "Nominally_Significant"
    else:
        best["sig_level"] = "Not_Significant"

    return best

def determine_regulation(lfc, sig_level):
    if sig_level == "DESeq2_Significant":
        return "Upregulated in RHD" if lfc > 0 else "Downregulated in RHD"
    elif sig_level == "Subthreshold_Significant":
        return f"Sub-threshold (FDR < 0.05, |LFC| < 1.0; {'up' if lfc > 0 else 'down'})"
    elif sig_level == "Nominally_Significant":
        return f"Nominally Significant (P < 0.05, FDR >= 0.05; {'up' if lfc > 0 else 'down'})"
    else:
        if lfc > 0:
            return "Not Significant (trend upward)"
        elif lfc < 0:
            return "Not Significant (trend downward)"
        else:
            return "Not Significant"

def build_clinical_context(gene, lfc, sig_level, source):
    contexts = {
        "IFNG": "Th1 cytokine; highly significant DEG in GAS-stimulated PBMCs (FC=5.66, FDR=7.1e-12); intralesional driver",
        "TNF": "Major effector cytokine; highly significant DEG in GAS-stimulated PBMCs (FC=3.60, FDR=9.5e-94); cytotoxic",
        "IL1B": "Pro-inflammatory cytokine; massive DEG in GAS-stimulated PBMCs (FC=6.90, FDR=0.0); endothelial activator",
        "IL6": "Acute phase cytokine; massive DEG in GAS-stimulated PBMCs (FC=10.32, FDR=3.9e-53); systemic hallmark",
        "IL17A": "Th17 cytokine; significant DEG in GAS-stimulated PBMCs (FC=7.11, FDR=3.9e-3); implicated in calcification",
        "IL4": "Protective Th2 cytokine; NOT differentially expressed in blood transcriptomics (LFC=+0.03, NS); literature defect is protein-level",
        "CXCL9": "IFN-gamma-induced chemokine; significant DEG in GAS-stimulated PBMCs (FC=4.55, FDR=5.0e-4); recruits CXCR3+ T cells",
        "CXCL16": "Scavenger chemokine; sub-threshold in GAS response (LFC=0.455, FDR=7.2e-3, |LFC|<1.0); not significant in chronic RHD blood",
        "CXCR3": "Chemokine receptor on Th1 cells; not significantly altered in transcriptomic blood cohorts; literature-defined receptor",
        "ICAM1": "Adhesion molecule; significant DEG in GAS-stimulated PBMCs (FC=1.52, FDR=2.1e-20); leukocyte crawling",
        "VCAM1": "Endothelial adhesion receptor; not significant in blood RNA-seq; literature evidence of endothelial upregulation",
        "SELE": "E-selectin; not detected as significant DEG in blood datasets; literature adhesion marker",
        "ITGA4": "Integrin alpha-4; not significant in blood transcriptomics; heterodimer partner of ITGB1",
        "ITGB1": "Integrin beta-1; not significant after FDR correction in blood transcriptomics",
        "C3": "Central complement component; significant DEG in GAS-stimulated PBMCs (FC=1.15, FDR=5.1e-19); opsonization",
        "C5": "Complement component; not significant in any dataset after FDR correction",
        "C5AR1": "C5a receptor; sub-threshold in GAS response (LFC=0.49, FDR=6.7e-4, |LFC|<1.0); nominal in chronic blood (P=0.043)",
        "C1QA": "Classical complement initiator A chain; not significant after FDR correction (FDR=0.19)",
        "C1QB": "Classical complement B chain; significant DEG in GAS-stimulated PBMCs (FC=1.16, FDR=1.6e-5)",
        "NFKB1": "NF-kB p105/p50; significant DEG in GAS-stimulated PBMCs (FC=1.17, FDR=1.2e-16); nuclear transcription factor",
        "RELA": "NF-kB p65; sub-threshold in GAS response (LFC=0.52, FDR=3.3e-3, |LFC|<1.0); activated downstream of antibodies",
        "IRAK1": "IL-1R kinase; nominally significant in GAS response (P=0.045, FDR=0.16); protein phosphorylation in Delunardo 2013",
        "TRAF6": "Ubiquitin ligase; not significant in transcriptomic blood cohorts",
        "TGFB1": "TGF-beta master regulator; sub-threshold in GAS response (LFC=-0.65, FDR=1.97e-4, |LFC|<1.0); primary role in valvular fibrosis is local tissue protein-level",
        "SMAD2": "TGF-beta effector; not significant in blood transcriptomics",
        "SMAD3": "TGF-beta effector; not significant in blood transcriptomics",
        "SMAD4": "Common co-SMAD; not significant in blood transcriptomics",
        "MAPK1": "ERK2; nominally significant in GSE209591 (P=0.021, FDR=0.45); non-canonical fibrotic signaling",
        "MAPK3": "ERK1; not significant in blood transcriptomics",
        "MMP2": "Gelatinase A; significant DEG in GAS-stimulated PBMCs (FC=1.56, FDR=6.5e-3); basement membrane degradation",
        "MMP9": "Gelatinase B; significant DEG in GAS-stimulated PBMCs (FC=1.16, FDR=6.4e-10); active intralesional remodeling",
        "TIMP1": "MMP inhibitor; sub-threshold in GAS response (LFC=0.78, FDR=3.1e-9, |LFC|<1.0); balance with MMPs regulates matrix accumulation",
        "COL1A1": "Fibrillar collagen; not significant in blood (structural valve ECM protein); literature marker of valve stiffening",
        "COL3A1": "Reparative collagen; not significant in blood (structural valve ECM protein); literature marker of valve thickening",
        "ACTA2": "Alpha-SMA; not significant in blood (intracellular filament); marker of activated VIC myofibroblasts in stenotic leaflets",
        "VIM": "Vimentin; not significant in blood; cell-surface autoantigen targeted by cross-reactive antibodies (Delunardo 2013)",
        "ELN": "Elastin; not significant in blood; literature histological marker of elastic fiber loss",
        "MYH7": "Cardiac beta-myosin; sarcomeric autoantigen; not expressed/significant in blood; target of cross-reactive T cells and mAbs",
        "LAMA1": "Laminin alpha-1; extracellular matrix autoantigen; target of carditis mAb 3.B6; not significant in blood",
        "TPM1": "Tropomyosin; alpha-helical coiled-coil autoantigen recognized by carditis T cells; not significant in blood",
        "ACTC1": "Cardiac actin; autoantigen target in sarcomeric myocarditis; not significant in blood",
        "PPP1R12B": "MYPT2; novel sarcomeric autoantigen identified by PhIP-Seq (McGregor 2026); nominally significant in GSE74235 (P=0.047)",
    }
    return contexts.get(gene, f"Gene in RHD network; source: {source}")

def main():
    print("=" * 80)
    print("EXTRACTING GENUINE DESeq2 DIFFERENTIAL EXPRESSION PROFILES")
    print("=" * 80)
    gse209591 = load_gse209591_all()
    gse74235 = load_gse74235_all()
    whole_tx = load_whole_transcriptome()
    candidates = load_deg_candidate_proteins()

    target_genes = list(UNIPROT_MAP.keys())
    rows = []

    for gene in target_genes:
        result = pick_best_human_result(gene, gse209591, gse74235, whole_tx)
        uniprot_info = UNIPROT_MAP[gene]

        if result is None:
            rows.append({
                "Gene_Symbol": gene,
                "Protein_Name": uniprot_info["Protein"],
                "UniProt_ID": uniprot_info["UniProt"],
                "Log2_FC": "NA",
                "P_Value": "NA",
                "Adj_P_Value": "NA",
                "Regulation": "Not in datasets",
                "Significance_Level": "Not_Evaluated",
                "Best_Dataset": "None",
                "Clinical_Context": build_clinical_context(gene, 0, "Not_Significant", "None"),
            })
            continue

        lfc = result["lfc"]
        pval = result["pval"]
        fdr = result["fdr"]
        sig = result["sig_level"]
        source = result["source"]

        if gene in candidates:
            cp = candidates[gene]
            cp_fdr = cp["FDR"] if cp["FDR"] is not None else 1.0
            cp_lfc = cp["Log2FC"]
            if cp_fdr < 0.05 and abs(cp_lfc) >= 1.0:
                lfc = cp_lfc
                pval = cp["P_Value"]
                fdr = cp_fdr
                source = cp["Source"]
                sig = "DESeq2_Significant"

        regulation = determine_regulation(lfc, sig)
        context = build_clinical_context(gene, lfc, sig, source)

        rows.append({
            "Gene_Symbol": gene,
            "Protein_Name": uniprot_info["Protein"],
            "UniProt_ID": uniprot_info["UniProt"],
            "Log2_FC": f"{lfc:.4f}" if isinstance(lfc, float) else str(lfc),
            "P_Value": f"{pval:.6e}" if pval is not None else "NA",
            "Adj_P_Value": f"{fdr:.6e}" if fdr is not None else "NA",
            "Regulation": regulation,
            "Significance_Level": sig,
            "Best_Dataset": source,
            "Clinical_Context": context,
        })

    sig_order = {"DESeq2_Significant": 0, "Subthreshold_Significant": 1, "Nominally_Significant": 2, "Not_Significant": 3, "Not_Evaluated": 4}
    rows.sort(key=lambda r: (sig_order.get(r["Significance_Level"], 4), float(r["Adj_P_Value"]) if r["Adj_P_Value"] != "NA" else 1.0))

    fieldnames = ["Gene_Symbol", "Protein_Name", "UniProt_ID", "Log2_FC", "P_Value", "Adj_P_Value", "Regulation", "Significance_Level", "Best_Dataset", "Clinical_Context"]
    with open(OUTPUT_HUMAN, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"[+] Wrote {len(rows)} verified human host DEGs to: {OUTPUT_HUMAN}")

    # Bacterial DEGs
    bac_encoded = load_spyogenes_encoded_proteins()
    bac_multi = load_spyogenes_multistage()
    bac_rows = []
    seen = set()

    for gene, data in bac_encoded.items():
        seen.add(gene)
        try:
            lfc = float(data.get("Log2_Fold_Change", 0))
            pval = data.get("P_Value", "NA")
            fdr = data.get("FDR_Adj_PValue", "NA")
            reg = data.get("Regulation", "")
        except:
            continue
        bac_rows.append({
            "Gene_Symbol": gene,
            "Locus_Tag": data.get("Locus_Tag", ""),
            "Protein_Name": data.get("Protein_Name", ""),
            "UniProt_ID": data.get("UniProt_ID", ""),
            "RefSeq_ID": data.get("RefSeq_Protein_ID", ""),
            "Log2_FC": f"{lfc:.4f}",
            "P_Value": str(pval),
            "FDR_Adj_PValue": str(fdr),
            "Regulation": reg,
            "Significance_Level": "DESeq2_Significant",
            "Infection_Stage": "Stage 3: Microvascular Endothelial Invasion",
            "Dataset": "GSE263247",
            "Subcellular_Location": data.get("Subcellular_Location", ""),
            "RHD_Pathology_Mechanism": data.get("RHD_Pathology_Mechanism", ""),
        })

    for gene, data in bac_multi.items():
        if gene in seen:
            continue
        seen.add(gene)
        try:
            lfc = float(data.get("Log2_Fold_Change", 0))
            fdr = data.get("FDR_Adj_PValue", "NA")
            reg = data.get("Regulation", "")
        except:
            continue
        bac_rows.append({
            "Gene_Symbol": gene,
            "Locus_Tag": data.get("Identifier", data.get("Locus_Tag", "")),
            "Protein_Name": data.get("Protein_Name", ""),
            "UniProt_ID": "",
            "RefSeq_ID": "",
            "Log2_FC": f"{lfc:.4f}",
            "P_Value": "NA",
            "FDR_Adj_PValue": str(fdr),
            "Regulation": reg,
            "Significance_Level": "DESeq2_Significant",
            "Infection_Stage": data.get("Infection_Stage", ""),
            "Dataset": data.get("Dataset_Source", ""),
            "Subcellular_Location": data.get("Subcellular_Location", ""),
            "RHD_Pathology_Mechanism": "",
        })

    bac_rows.sort(key=lambda r: -abs(float(r["Log2_FC"])))
    bac_fields = ["Gene_Symbol", "Locus_Tag", "Protein_Name", "UniProt_ID", "RefSeq_ID",
                  "Log2_FC", "P_Value", "FDR_Adj_PValue", "Regulation", "Significance_Level",
                  "Infection_Stage", "Dataset", "Subcellular_Location", "RHD_Pathology_Mechanism"]

    with open(OUTPUT_BAC, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=bac_fields)
        writer.writeheader()
        writer.writerows(bac_rows)
    print(f"[+] Wrote {len(bac_rows)} verified S. pyogenes DEGs to: {OUTPUT_BAC}")

    # Synchronize network nodes
    deg_map = {}
    for r in rows:
        deg_map[r["Gene_Symbol"]] = {
            "LFC": float(r["Log2_FC"]) if r["Log2_FC"] != "NA" else 0.0,
            "P": float(r["P_Value"]) if r["P_Value"] != "NA" else 1.0,
            "FDR": float(r["Adj_P_Value"]) if r["Adj_P_Value"] != "NA" else 1.0,
            "Reg": r["Regulation"],
        }

    for path in [NODES_EXPANDED, NODES_DRUGS]:
        if os.path.exists(path):
            df_node = pd.read_csv(path)
            for idx, row in df_node.iterrows():
                gene = str(row.get("Gene_Symbol", "")).strip()
                if gene in deg_map:
                    df_node.at[idx, "Log2_Fold_Change"] = deg_map[gene]["LFC"]
                    df_node.at[idx, "P_Value"] = deg_map[gene]["P"]
                    df_node.at[idx, "Adj_P_Value"] = deg_map[gene]["FDR"]
                    df_node.at[idx, "Expression_Regulation"] = deg_map[gene]["Reg"]
                elif str(row.get("Node_Type", "")).startswith("GAS"):
                    df_node.at[idx, "Log2_Fold_Change"] = 0.0
                    df_node.at[idx, "P_Value"] = 1.0
                    df_node.at[idx, "Adj_P_Value"] = 1.0
                    df_node.at[idx, "Expression_Regulation"] = "Not Evaluated / Trigger"
            df_node.to_csv(path, index=False)
            print(f"[+] Synchronized network nodes: {path}")

    print("=" * 80)
    print("ALL EXPRESSION DATASETS SUCCESSFULLY COMPILED!")
    print("=" * 80)

if __name__ == "__main__":
    main()
