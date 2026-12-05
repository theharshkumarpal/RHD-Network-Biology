#!/usr/bin/env python3
"""
build_protein_catalog.py
------------------------
Extracts all bacterial and human proteins used in the whole-proteome mimicry screen,
cross-references them with the screening results, and compiles a clean, comprehensive CSV:
- rhd_screening_protein_catalog.csv

Columns:
- Protein_ID (UniProt Accession)
- Organism (Streptococcus pyogenes vs Homo sapiens)
- Gene_Symbol
- Protein_Name / Description
- Sequence_Length_AA
- Protein_Category_or_Pathology_Role
- Total_Mimicry_Hits_in_Screen
- Top_Composite_Mimicry_Score
"""

import os
import re
import pandas as pd
from collections import defaultdict

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
GAS_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "gas_sf370_proteome.fasta")
HUMAN_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "human_reference_proteome.fasta")
SCREEN_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "proteome_wide_kmer_mimicry_screen.csv")
OUT_CATALOG_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_screening_protein_catalog.csv")

def parse_fasta_headers(filepath):
    proteins = {}
    current_header = None
    current_seq_len = 0
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_header:
                    proteins[current_header[0]] = (current_header[1], current_header[2], current_seq_len)
                
                header_line = line[1:]
                parts = header_line.split("|")
                pid = parts[1] if len(parts) >= 2 else header_line.split()[0]
                
                # Gene symbol
                m_gn = re.search(r'GN=([A-Za-z0-9_-]+)', header_line)
                gene = m_gn.group(1) if m_gn else (parts[2].split()[0] if len(parts) >= 3 else pid)
                
                # Description
                m_desc = re.search(r'\|\S+\s+(.*?)\s+OS=', header_line)
                if m_desc:
                    desc = m_desc.group(1)
                else:
                    desc = header_line.split("|")[-1].split(" OS=")[0].strip()
                    
                current_header = (pid, gene, desc)
                current_seq_len = 0
            else:
                current_seq_len += len(line)
                
        if current_header:
            proteins[current_header[0]] = (current_header[1], current_header[2], current_seq_len)
            
    return proteins

def main():
    print("=" * 70)
    print("BUILDING SCREENING PROTEIN CATALOG CSV")
    print("=" * 70)
    
    # 1. Parse Fastas
    print("[*] Parsing S. pyogenes complete proteome headers...")
    gas_meta = parse_fasta_headers(GAS_FASTA)
    print(f"    Extracted {len(gas_meta):,} bacterial proteins.")
    
    print("[*] Parsing Human reference proteome headers...")
    human_meta = parse_fasta_headers(HUMAN_FASTA)
    print(f"    Extracted {len(human_meta):,} human proteins.")
    
    # 2. Compute hit statistics from proteome_wide_kmer_mimicry_screen.csv
    print("[*] Reading screening results to compute protein-level hit metrics...")
    gas_hit_counts = defaultdict(int)
    gas_top_score = defaultdict(float)
    human_hit_counts = defaultdict(int)
    human_top_score = defaultdict(float)
    
    # Read screen CSV in chunks to be memory efficient
    chunksize = 250000
    for chunk in pd.read_csv(SCREEN_CSV, usecols=["GAS_Protein_ID", "Human_Protein_ID", "Composite_Mimicry_Score"], chunksize=chunksize):
        for g_id, h_id, score in zip(chunk["GAS_Protein_ID"], chunk["Human_Protein_ID"], chunk["Composite_Mimicry_Score"]):
            gas_hit_counts[g_id] += 1
            if score > gas_top_score[g_id]:
                gas_top_score[g_id] = score
                
            human_hit_counts[h_id] += 1
            if score > human_top_score[h_id]:
                human_top_score[h_id] = score
                
    print(f"    Processed hit metrics for {len(gas_hit_counts):,} bacterial and {len(human_hit_counts):,} human proteins.")
    
    # 3. Categorize & Build rows
    catalog_rows = []
    
    # Bacterial rows (All 1,693 proteins)
    for pid, (gene, desc, length) in gas_meta.items():
        # Assign functional role
        desc_l = desc.lower()
        if "m protein" in desc_l or gene.lower().startswith("emm"):
            role = "Surface Virulence Factor / M Protein (Primary Mimicry Trigger)"
        elif "streptopain" in desc_l or "speb" in gene.lower():
            role = "Secreted Cysteine Protease Exotoxin (SpeB)"
        elif "collagen-like" in desc_l or "scl" in gene.lower():
            role = "Streptococcal Collagen-like Surface Adhesin (Scl)"
        elif "chaperone" in desc_l or "heat shock" in desc_l or "dnak" in gene.lower():
            role = "Molecular Chaperone / HSP70 Family"
        elif "enolase" in desc_l or "eno" in gene.lower():
            role = "Surface-Associated Glycolytic Virulence Factor (Enolase)"
        elif "streptolysin" in desc_l or "slo" in gene.lower():
            role = "Pore-forming Cytotoxin (Streptolysin O)"
        elif "peptidase" in desc_l or "scpa" in gene.lower():
            role = "C5a Peptidase Complement Inhibitor"
        elif "membrane" in desc_l or "cell wall" in desc_l or "surface" in desc_l:
            role = "Cell Wall & Membrane Surface Protein"
        else:
            role = "Bacterial Proteome / Cellular Metabolism"
            
        hits = gas_hit_counts.get(pid, 0)
        top_s = gas_top_score.get(pid, 0.0)
        
        catalog_rows.append({
            "Protein_ID": pid,
            "Organism": "Streptococcus pyogenes",
            "Gene_Symbol": gene,
            "Protein_Name": desc,
            "Sequence_Length_AA": length,
            "Role_or_Pathology_Axis": role,
            "Screening_Status": "Scanned (100% Proteome)",
            "Total_Mimicry_Hits_in_Screen": hits,
            "Top_Composite_Mimicry_Score": round(top_s, 4) if hits > 0 else 0.0
        })
        
    # Human target rows (Proteins identified as target/hit in screen)
    for pid, (gene, desc, length) in human_meta.items():
        desc_l = desc.lower()
        hits = human_hit_counts.get(pid, 0)
        top_s = human_top_score.get(pid, 0.0)
        
        # Determine RHD Pathology Axis
        if "myosin" in desc_l:
            axis = "Sarcomeric & Cytoskeletal Myosin (Myocarditis / Sarcomere Target)"
        elif "collagen" in desc_l:
            axis = "Valvular Extracellular Matrix (ECM Valvular Fibrosis & Stenosis)"
        elif "vimentin" in desc_l:
            axis = "Endothelial & Fibroblast Cytoskeleton (Endothelial Activation)"
        elif "laminin" in desc_l:
            axis = "Valvular Basement Membrane (Cytotoxic Endothelial Adhesion)"
        elif "tropomyosin" in desc_l:
            axis = "Cardiac Sarcomeric Coiled-Coil Axis"
        elif "actin" in desc_l:
            axis = "Myofibroblast / VIC Activation (alpha-SMA)"
        elif "elastin" in desc_l:
            axis = "Valvular Elasticity & Leaflet Compliance"
        elif hits > 0:
            axis = "Cardiac / Endothelial Cross-Reactive Target"
        else:
            continue # Only include target/cardiac proteins in the catalog
            
        catalog_rows.append({
            "Protein_ID": pid,
            "Organism": "Homo sapiens",
            "Gene_Symbol": gene,
            "Protein_Name": desc,
            "Sequence_Length_AA": length,
            "Role_or_Pathology_Axis": axis,
            "Screening_Status": "Targeted Cardiac / Valvular Proteome",
            "Total_Mimicry_Hits_in_Screen": hits,
            "Top_Composite_Mimicry_Score": round(top_s, 4) if hits > 0 else 0.0
        })
        
    df_catalog = pd.DataFrame(catalog_rows)
    df_catalog.sort_values(by=["Organism", "Total_Mimicry_Hits_in_Screen"], ascending=[False, False], inplace=True)
    df_catalog.to_csv(OUT_CATALOG_CSV, index=False)
    
    print(f"\n[+] Successfully created protein catalog CSV:")
    print(f"    File: {OUT_CATALOG_CSV}")
    print(f"    Total Proteins Listed: {len(df_catalog):,}")
    print(f"    - Bacterial Proteins (S. pyogenes): {(df_catalog['Organism'] == 'Streptococcus pyogenes').sum():,}")
    print(f"    - Human Cardiac / Valvular Proteins: {(df_catalog['Organism'] == 'Homo sapiens').sum():,}")

if __name__ == "__main__":
    main()
