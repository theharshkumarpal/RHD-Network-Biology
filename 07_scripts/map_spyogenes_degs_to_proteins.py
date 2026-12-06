"""
Map Streptococcus pyogenes (GAS) DEGs to Encoded Proteins
=========================================================
This script maps all significantly dysregulated genes of S. pyogenes from GSE263247
(WT vs. d-perR mutant, both infecting endothelial cells) to their protein products, including:
  - Gene Symbols and Locus Tags (RefSeq NC_011375.1 / NZ131)
  - NCBI RefSeq Protein Accessions (WP_...)
  - UniProt Accessions
  - Sequence Lengths (Amino Acids)
  - Subcellular Localizations (Surface Adhesin / Secreted / Membrane / Cytoplasm)
  - Virulence Mechanisms and RHD Relevance (Endocardial Adhesion, Mimicry, NET evasion)

Outputs:
  - 03_geo_transcriptomics/deseq2_deg_results/spyogenes_deg_encoded_proteins.csv
"""

import os
import sys
import json
import ssl
import urllib.request
import pandas as pd

# Define paths
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
DEG_FILE = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results", "GSE263247_Spyogenes_significant_degs.csv")
OUT_FILE = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results", "spyogenes_deg_encoded_proteins.csv")

# Curated reference metadata for S. pyogenes virulence factors
PROTEIN_ANNOTATIONS = {
    "lmb": {
        "uniprot": "Q7DII5",
        "localization": "Cell surface, Lipoprotein",
        "category": "Adhesin / Virulence Factor",
        "rhd_relevance": "Directly adheres to human heart valve extracellular matrix laminins (LAMA1, LAMA2), promoting endocardial colonization"
    },
    "perR": {
        "uniprot": "A0A0H2UT39",
        "localization": "Cytoplasm, Nucleoid",
        "category": "Transcriptional Regulator",
        "rhd_relevance": "Master repressor of peroxide defenses; controls inducible resistance against host ROS during tissue invasion"
    },
    "sdaB": {
        "uniprot": "Q9ACN6",
        "localization": "Secreted / Extracellular",
        "category": "Exoenzyme / Virulence Factor",
        "rhd_relevance": "Streptodornase B nuclease; cleaves host Neutrophil Extracellular Traps (NETs) to escape innate immune entrapment"
    },
    "fabK": {
        "uniprot": "Q99XW2",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "Enoyl-ACP reductase; remodels bacterial membrane phospholipids; PerR-dependent during endothelial infection"
    },
    "fabZ": {
        "uniprot": "Q99XW6",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "3-hydroxyacyl-ACP dehydratase; essential for unsaturated fatty acid elongation and bacterial membrane fluidity"
    },
    "fabF": {
        "uniprot": "Q99XW4",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "Beta-ketoacyl-ACP synthase II; drives fatty acid chain elongation during adaptation to host tissues"
    },
    "fabG": {
        "uniprot": "Q99XW3",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "3-oxoacyl-ACP reductase; key step in de novo lipid membrane synthesis"
    },
    "fabD": {
        "uniprot": "Q99XW1",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "Malonyl-CoA:ACP transacylase; feeds precursors into the lipid bilayer synthesis pathway"
    },
    "pheS": {
        "uniprot": "Q99ZV8",
        "localization": "Cytoplasm",
        "category": "Translation Machinery",
        "rhd_relevance": "Phenylalanine-tRNA ligase; supports rapid protein translation and virulence factor expression"
    },
    "SPY49_RS06725": {
        "uniprot": "A2RCY0",
        "gene": "accA",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "Acetyl-CoA carboxylase alpha subunit; initiates fatty acid biosynthesis pathway"
    },
    "SPY49_RS06735": {
        "uniprot": "B5XJY8",
        "gene": "accC",
        "localization": "Cytoplasm",
        "category": "Fatty Acid Biosynthesis",
        "rhd_relevance": "Biotin carboxylase subunit; provides carboxylation energy for lipid synthesis"
    },
    "SPY49_RS02860": {
        "uniprot": "Q99ZM8",
        "gene": "adcA",
        "localization": "Cell surface, Lipoprotein",
        "category": "Transport / Virulence",
        "rhd_relevance": "Zinc ABC transporter substrate-binding protein AdcA; zinc acquisition and immune resistance"
    },
    "SPY49_RS05850": {
        "uniprot": "Q9A197",
        "gene": "dps",
        "localization": "Cytoplasm, Nucleoid",
        "category": "Stress Defense",
        "rhd_relevance": "Ferritin-like DNA protection protein Dps; sequesters iron and protects bacterial DNA from oxidative free radicals"
    },
    "SPY49_RS08235": {
        "uniprot": "Q9A0G8",
        "gene": "phtX",
        "localization": "Cell surface",
        "category": "Surface Antigen",
        "rhd_relevance": "Histidine triad surface protein; metal-binding immune evasion and complement inhibition"
    },
    "SPY49_RS05665": {
        "uniprot": "Q9A0G2",
        "gene": "copA",
        "localization": "Cell membrane",
        "category": "Transporter",
        "rhd_relevance": "Heavy metal translocating P-type ATPase; copper/metal detoxification during phagocyte attack"
    },
    "SPY49_RS05445": {
        "uniprot": "Q9A025",
        "gene": "nrdH",
        "localization": "Cytoplasm",
        "category": "Redox Homeostasis",
        "rhd_relevance": "Glutaredoxin-like redoxin NrdH; electron donor protecting bacterial enzymes from oxidative inactivation"
    },
    "SPY49_RS07230": {
        "uniprot": "B5XLD5",
        "gene": "gp58",
        "localization": "Cell membrane / Phage",
        "category": "Prophage Element",
        "rhd_relevance": "Bacteriophage-associated structural protein"
    },
    "SPY49_RS07240": {
        "uniprot": "B5XLD6",
        "gene": "gp59",
        "localization": "Phage tail",
        "category": "Prophage Element",
        "rhd_relevance": "Phage tail spike protein; mediates phage-host and bacterial envelope interactions"
    },
    "SPY49_RS07000": {
        "uniprot": "B5XKQ4",
        "gene": "scrB",
        "localization": "Cytoplasm",
        "category": "Metabolism",
        "rhd_relevance": "Sucrose-6-phosphate hydrolase; carbohydrate metabolism and nutritional fitness in host blood"
    },
    "SPY49_RS03395": {
        "uniprot": "B5XJD3",
        "gene": "cdf",
        "localization": "Cell membrane",
        "category": "Transporter",
        "rhd_relevance": "Cation diffusion facilitator family transporter; divalent cation efflux and metal tolerance"
    }
}

def main():
    print("=" * 80)
    print("MAPPING STREPTOCOCCUS PYOGENES DEGs TO ENCODED PROTEINS")
    print("=" * 80)

    if not os.path.exists(DEG_FILE):
        print(f"[!] Error: DEG file not found: {DEG_FILE}")
        sys.exit(1)

    deg_df = pd.read_csv(DEG_FILE)
    print(f"[*] Loaded {len(deg_df)} significant S. pyogenes DEGs.")

    # Batch query NCBI E-utilities for exact sequence lengths
    refseq_ids = deg_df["RefSeq_Protein_ID"].dropna().unique().tolist()
    id_str = ",".join(refseq_ids)
    ctx = ssl._create_unverified_context()
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=protein&id={id_str}&retmode=json"
    req = urllib.request.Request(url, headers={"User-Agent": "BTP-Researcher/1.0"})

    lengths = {}
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=10) as resp:
            data = json.loads(resp.read().decode("utf-8"))
            uids = data.get("result", {}).get("uids", [])
            for uid in uids:
                rec = data["result"][uid]
                caption = rec.get("caption")
                slen = rec.get("slen")
                if caption and slen:
                    # Match both with and without version
                    lengths[caption] = slen
                    for r_id in refseq_ids:
                        if r_id.startswith(caption):
                            lengths[r_id] = slen
        print(f"[+] Retrieved lengths for {len(lengths)} RefSeq proteins from NCBI.")
    except Exception as e:
        print(f"[!] Warning: Failed to fetch lengths from NCBI: {e}")

    # Build the mapped table
    records = []
    for _, row in deg_df.iterrows():
        locus = row["Locus_Tag"]
        gene = row["Gene_Symbol"]
        prod = row["Product_Name"]
        refseq = row["RefSeq_Protein_ID"]
        lfc = row["Log2_Fold_Change"]
        pval = row["P_Value"]
        padj = row["FDR_Adj_PValue"]
        reg = row["Regulation"]

        # Check curated metadata by gene or locus
        meta = PROTEIN_ANNOTATIONS.get(gene) or PROTEIN_ANNOTATIONS.get(locus) or {}
        assigned_gene = meta.get("gene", gene)
        uniprot = meta.get("uniprot", "N/A")
        loc = meta.get("localization", "Cytoplasm")
        cat = meta.get("category", "Bacterial Protein")
        rhd_info = meta.get("rhd_relevance", "Virulence and host interaction factor")
        length = lengths.get(refseq, "")

        records.append({
            "Locus_Tag": locus,
            "Gene_Symbol": assigned_gene,
            "Protein_Name": prod,
            "UniProt_ID": uniprot,
            "RefSeq_Protein_ID": refseq,
            "Sequence_Length_AA": length,
            "Subcellular_Location": loc,
            "Functional_Category": cat,
            "Log2_Fold_Change": lfc,
            "P_Value": pval,
            "FDR_Adj_PValue": padj,
            "Regulation": reg,
            "RHD_Pathology_Mechanism": rhd_info
        })

    out_df = pd.DataFrame(records)
    out_df.sort_values(by="FDR_Adj_PValue", inplace=True)
    out_df.to_csv(OUT_FILE, index=False)
    print(f"[+] Successfully saved {len(out_df)} mapped S. pyogenes proteins to:\n    {OUT_FILE}")

    print("\nSummary of Top Virulence & Mimicry Factors:")
    for _, r in out_df.head(10).iterrows():
        print(f"  - {r['Gene_Symbol']:<8} ({r['Locus_Tag']}) | UniProt: {r['UniProt_ID']:<10} | Len: {str(r['Sequence_Length_AA']):<4} AA | LFC: {r['Log2_Fold_Change']:+.2f} | Loc: {r['Subcellular_Location']}")
    print("=" * 80)

if __name__ == "__main__":
    main()
