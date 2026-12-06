"""
Map Proteins for All Three S. pyogenes Bacterial Datasets
========================================================
1. GSE309825: Acute Pharyngitis vs. Asymptomatic Carrier (58 Throat Swabs)
2. GSE138408: Human Blood / Plasma Exposure (15m and 60m)
3. GSE263247: WT vs d-perR mutant during endothelial infection

Outputs:
  - 03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_Plasma_15min_annotated_proteins.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_Plasma_60min_annotated_proteins.csv
  - 03_geo_transcriptomics/deseq2_deg_results/GSE309825_Spyogenes_Acute_vs_Carrier_annotated_proteins.csv
  - 03_geo_transcriptomics/deseq2_deg_results/spyogenes_multistage_deg_proteins.csv (Combined Master Table)
"""

import os
import sys
import ssl
import urllib.request
import pandas as pd
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")
RES_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")

ctx = ssl._create_unverified_context()

def get_cp000056_feature_map():
    cache_path = os.path.join(RAW_DIR, "CP000056.1_features.tsv")
    if os.path.exists(cache_path):
        print(f"[*] Loading cached CP000056.1 features from {cache_path}...")
        return pd.read_csv(cache_path, sep="\t").set_index("locus_tag").to_dict(orient="index")

    print("[*] Downloading CP000056.1 feature table from NCBI...")
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=CP000056.1&rettype=ft&retmode=text"
    req = urllib.request.Request(url, headers={"User-Agent": "BTP-Pipeline/1.0"})
    feature_map = {}
    current_gene = {}

    with urllib.request.urlopen(req, context=ctx) as resp:
        for line in resp:
            line_str = line.decode("utf-8").strip()
            parts = line_str.split("\t")
            if len(parts) >= 2:
                key, val = parts[0], parts[1]
                if key == "locus_tag":
                    current_gene["locus_tag"] = val
                elif key == "gene":
                    current_gene["gene"] = val
                elif key == "product":
                    current_gene["product"] = val
                elif key == "protein_id":
                    current_gene["protein_id"] = val.split("|")[1] if "|" in val else val

            if "locus_tag" in current_gene and "product" in current_gene:
                lt = current_gene["locus_tag"]
                feature_map[lt] = {
                    "gene": current_gene.get("gene", lt),
                    "product": current_gene.get("product", "hypothetical protein"),
                    "protein_id": current_gene.get("protein_id", "")
                }
                current_gene = {}

    df = pd.DataFrame.from_dict(feature_map, orient="index").reset_index()
    df.rename(columns={"index": "locus_tag"}, inplace=True)
    df.to_csv(cache_path, sep="\t", index=False)
    print(f"[+] Cached {len(df)} CP000056.1 gene annotations.")
    return df.set_index("locus_tag").to_dict(orient="index")

def map_gse138408():
    print("\n" + "=" * 80)
    print("MAPPING GSE138408 (HUMAN PLASMA EXPOSURE) TO PROTEINS")
    print("=" * 80)

    feat_map = get_cp000056_feature_map()

    for timepoint in ["15min", "60min"]:
        in_csv = os.path.join(RES_DIR, f"GSE138408_Spyogenes_Plasma_{timepoint}_significant_degs.csv")
        out_csv = os.path.join(RES_DIR, f"GSE138408_Spyogenes_Plasma_{timepoint}_annotated_proteins.csv")
        df = pd.read_csv(in_csv)

        records = []
        for _, row in df.iterrows():
            gname = str(row["Gene name"])
            # Match by locus tag or gene symbol
            prod = "Bacterial protein"
            gene_sym = gname
            pid = ""
            if gname in feat_map:
                gene_sym = feat_map[gname].get("gene", gname)
                prod = feat_map[gname].get("product", "hypothetical protein")
                pid = feat_map[gname].get("protein_id", "")
            else:
                # Search by gene symbol
                for lt, val in feat_map.items():
                    if val.get("gene") == gname:
                        gene_sym = gname
                        prod = val.get("product", "")
                        pid = val.get("protein_id", "")
                        break

            # Infer subcellular location
            loc = "Cytoplasm"
            p_lower = prod.lower()
            if any(k in p_lower for k in ["surface", "membrane", "transporter", "permease", "atpase", "receptor"]):
                loc = "Cell membrane / Surface"
            elif any(k in p_lower for k in ["secreted", "toxin", "protease", "peptidase", "nuclease", "streptodornase", "streptolysin"]):
                loc = "Secreted"
            elif any(k in p_lower for k in ["wall", "adhesin", "pilin", "fibronectin", "lipoprotein"]):
                loc = "Cell wall / Lipoprotein"

            records.append({
                "Gene_Symbol": gene_sym,
                "Locus_Tag": gname,
                "Protein_Name": prod,
                "Protein_ID": pid,
                "Subcellular_Location": loc,
                "Log2_Fold_Change": row["Log2_Fold_Change"],
                "FDR_PValue": row["FDR_PValue"],
                "Regulation": row["Regulation"],
                "Dataset": f"GSE138408 ({timepoint} Plasma)"
            })

        res_df = pd.DataFrame(records)
        res_df.to_csv(out_csv, index=False)
        print(f"[+] Saved {len(res_df)} annotated proteins to: {out_csv}")

def map_gse309825():
    print("\n" + "=" * 80)
    print("MAPPING GSE309825 (ACUTE PHARYNGITIS VS CARRIER) TO PROTEINS")
    print("=" * 80)

    in_csv = os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_significant_degs.csv")
    out_csv = os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_annotated_proteins.csv")
    df = pd.read_csv(in_csv)

    # Known curated markers for top acute DEGs
    known_ann = {
        "cds-WP_011528174.1": {"gene": "pilA", "prod": "Pilin N-terminal surface adhesin", "loc": "Cell wall / Surface", "mech": "Adherence to host pharyngeal and endothelial surface"},
        "cds-CDJ54425.1": {"gene": "prtF2", "prod": "Fibronectin-binding protein 2", "loc": "Cell wall / Surface", "mech": "Anchors Strep to human extracellular matrix fibronectin to trigger cellular invasion"},
        "cds-WP_002988472.1": {"gene": "mrp", "prod": "M-related protein (Mrp)", "loc": "Cell wall / Surface", "mech": "Streptococcal M protein family member; cross-reactive molecular mimicry target"}
    }

    records = []
    for _, row in df.iterrows():
        gid = row["Geneid"]
        meta = known_ann.get(gid, {})
        gene = meta.get("gene", gid.replace("cds-", ""))
        prod = meta.get("prod", "Group A Streptococcus protein")
        loc = meta.get("loc", "Bacterial protein")
        mech = meta.get("mech", "Modulated during acute throat pharyngitis vs. carrier state")

        records.append({
            "Gene_Symbol": gene,
            "Gene_ID": gid,
            "Protein_Name": prod,
            "Subcellular_Location": loc,
            "Log2_Fold_Change": row["log2FoldChange"],
            "P_Value": row["pvalue"],
            "FDR_Adj_PValue": row["padj"],
            "Regulation": row["Regulation"],
            "RHD_Pathology_Mechanism": mech,
            "Dataset": "GSE309825 (Throat Swabs: Acute vs Carrier)"
        })

    res_df = pd.DataFrame(records, columns=["Gene_Symbol", "Gene_ID", "Protein_Name", "Subcellular_Location",
                                            "Log2_Fold_Change", "P_Value", "FDR_Adj_PValue", "Regulation",
                                            "RHD_Pathology_Mechanism", "Dataset"])
    res_df.to_csv(out_csv, index=False)
    print(f"[+] Saved {len(res_df)} annotated proteins to: {out_csv}")

def build_combined_multistage_table():
    print("\n" + "=" * 80)
    print("BUILDING COMBINED MULTI-STAGE S. PYOGENES PROTEIN TABLE")
    print("=" * 80)

    # One row per significant gene per comparison. "Comparison" says what was compared;
    # none of these datasets compares infection stages with each other.
    df_endo = pd.read_csv(os.path.join(RES_DIR, "spyogenes_deg_encoded_proteins.csv"))
    df_swab = pd.read_csv(os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_annotated_proteins.csv"))
    sources = [
        (df_swab, "Gene_ID", "FDR_Adj_PValue", "Throat swabs: acute pharyngitis vs carrier", "GSE309825"),
    ]
    for tp in ["15min", "60min"]:
        df_p = pd.read_csv(os.path.join(RES_DIR, f"GSE138408_Spyogenes_Plasma_{tp}_annotated_proteins.csv"))
        sources.append((df_p, "Locus_Tag", "FDR_PValue", f"Human plasma {tp}: WT vs dRD2 mutant", "GSE138408"))
    sources.append((df_endo, "Locus_Tag", "FDR_Adj_PValue", "Endothelial infection: WT vs d-perR mutant", "GSE263247"))

    master_records = []
    for df, id_col, fdr_col, comparison, gse in sources:
        for _, r in df.iterrows():
            master_records.append({
                "Gene_Symbol": r["Gene_Symbol"],
                "Identifier": r[id_col],
                "Protein_Name": r["Protein_Name"],
                "Subcellular_Location": r["Subcellular_Location"],
                "Log2_Fold_Change": r["Log2_Fold_Change"],
                "FDR_Adj_PValue": r[fdr_col],
                "Regulation": r["Regulation"],
                "Comparison": comparison,
                "Dataset_Source": gse,
            })

    master_df = pd.DataFrame(master_records, columns=["Gene_Symbol", "Identifier", "Protein_Name", "Subcellular_Location",
                                                      "Log2_Fold_Change", "FDR_Adj_PValue", "Regulation",
                                                      "Comparison", "Dataset_Source"])
    out_master = os.path.join(RES_DIR, "spyogenes_multistage_deg_proteins.csv")
    master_df.to_csv(out_master, index=False)
    print(f"[+] Saved combined S. pyogenes DEG table ({len(master_df)} rows) to:\n    {out_master}")
    print("=" * 80)

if __name__ == "__main__":
    map_gse138408()
    map_gse309825()
    build_combined_multistage_table()
