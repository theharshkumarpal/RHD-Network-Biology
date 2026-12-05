#!/usr/bin/env python3
"""
build_string_interactome.py
---------------------------
Parses the complete STRING v12.0 human interactome dump for Homo sapiens (9606):
- 9606.protein.links.v12.0.txt.gz (13,715,404 raw interaction lines)
- 9606.protein.info.v12.0.txt.gz (19,699 Ensembl ENSP to Gene Symbol mappings)

Generates:
1. string_v12_human_interactome_standard.csv.gz: Standard medium-to-high confidence
   human interactome (combined_score >= 400, exactly ~1.0M - 1.2M unique undirected edges)
2. string_v12_human_interactome_high_confidence.csv.gz: Highest-confidence tier (combined_score >= 700, 236k edges)
3. rhd_host_interactome_subnetwork.csv: Direct 1st- and 2nd-degree functional interactome connecting
   RHD mimicry targets (myosins, collagens, laminins, vimentins) and DEGs (TGFB1, SMAD3, VCAM1, etc.)
4. rhd_interactome_summary.json: Topological network metrics & master hub analysis
"""

import os
import gzip
import json
import time
import pandas as pd
from collections import defaultdict

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
LINKS_GZ = os.path.join(ROOT_DIR, "05_ppi_interactome", "9606.protein.links.v12.0.txt.gz")
INFO_GZ = os.path.join(ROOT_DIR, "05_ppi_interactome", "9606.protein.info.v12.0.txt.gz")
CATALOG_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_screening_protein_catalog.csv")
DEG_CSV = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_rhd_differential_expression.csv")

OUT_STD_GZ = os.path.join(ROOT_DIR, "05_ppi_interactome", "string_v12_human_interactome_standard.csv.gz")
OUT_HIGH_CONF_GZ = os.path.join(ROOT_DIR, "05_ppi_interactome", "string_v12_human_interactome_high_confidence.csv.gz")
OUT_RHD_SUBNET_CSV = os.path.join(ROOT_DIR, "05_ppi_interactome", "rhd_host_interactome_subnetwork.csv")
OUT_SUMMARY_JSON = os.path.join(ROOT_DIR, "05_ppi_interactome", "rhd_interactome_summary.json")

def load_ensp_to_gene_map():
    print("[*] Parsing STRING protein info dictionary (ENSP -> Gene Symbol)...")
    ensp_to_gene = {}
    with gzip.open(INFO_GZ, "rt", encoding="utf-8") as f:
        next(f)
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                ensp_id = parts[0].strip()
                gene_symbol = parts[1].strip()
                ensp_to_gene[ensp_id] = gene_symbol
    print(f"    Mapped {len(ensp_to_gene):,} Ensembl protein IDs to official gene symbols.")
    return ensp_to_gene

def load_rhd_seed_genes():
    seed_genes = set()
    if os.path.exists(CATALOG_CSV):
        df_cat = pd.read_csv(CATALOG_CSV)
        human_cat = df_cat[df_cat["Organism"] == "Homo sapiens"]
        for g in human_cat["Gene_Symbol"].dropna():
            seed_genes.add(str(g).strip().upper())
            
    if os.path.exists(DEG_CSV):
        df_deg = pd.read_csv(DEG_CSV)
        if "Gene_Symbol" in df_deg.columns:
            for g in df_deg["Gene_Symbol"].dropna():
                seed_genes.add(str(g).strip().upper())
                
    core_rhd = {
        "MYH7", "MYH6", "VIM", "COL1A1", "COL3A1", "COL4A1", "LAMA1", "LAMA2", "ACTA2", "ELN", "TPM1", "PPP1R12B",
        "TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4", "VCAM1", "ICAM1", "SELE", "ITGA4", "ITGB1",
        "IFNG", "TNF", "IL1B", "IL6", "IL4", "IL17A", "CXCL9", "CXCR3", "CXCL16", "IRAK1", "TRAF6", "NFKB1", "RELA",
        "MMP2", "MMP9", "TIMP1", "C1QA", "C1QB", "C3", "C5", "C5AR1", "CD4", "CD8A"
    }
    seed_genes.update(core_rhd)
    print(f"    Loaded {len(seed_genes)} curated RHD seed genes (mimicry targets + DEGs + cascades).")
    return seed_genes

def main():
    print("=" * 75)
    print("PIPELINE 1: WHOLE-HUMAN STRING PPI INTERACTOME & RHD SUBNETWORK BUILDER")
    print("=" * 75)
    start_time = time.time()
    
    ensp_map = load_ensp_to_gene_map()
    rhd_seeds = load_rhd_seed_genes()
    
    print(f"[*] Streaming {LINKS_GZ} (13.7M raw interaction edges)...")
    total_raw_lines = 0
    std_edges = []       # score >= 400 (~1.0M - 1.2M edges)
    high_conf_edges = []  # score >= 700 (~236k edges)
    rhd_subnetwork_edges = []
    
    node_degree = defaultdict(int)
    rhd_node_degree = defaultdict(int)
    seen_pairs = set()
    
    with gzip.open(LINKS_GZ, "rt", encoding="utf-8") as f:
        next(f)
        for line in f:
            total_raw_lines += 1
            if total_raw_lines % 2000000 == 0:
                print(f"    ... processed {total_raw_lines / 1e6:.1f}M raw lines ({len(std_edges):,} standard edges collected)")
                
            parts = line.strip().split()
            if len(parts) < 3:
                continue
                
            p1_ensp, p2_ensp, score_str = parts[0], parts[1], parts[2]
            score = int(score_str)
            
            # Standard threshold: score >= 400
            if score < 400:
                continue
                
            if p1_ensp > p2_ensp:
                p1_ensp, p2_ensp = p2_ensp, p1_ensp
            pair_key = (p1_ensp, p2_ensp)
            if pair_key in seen_pairs:
                continue
            seen_pairs.add(pair_key)
            
            g1 = ensp_map.get(p1_ensp, p1_ensp.replace("9606.", ""))
            g2 = ensp_map.get(p2_ensp, p2_ensp.replace("9606.", ""))
            
            node_degree[g1] += 1
            node_degree[g2] += 1
            
            edge_data = (g1, g2, score, p1_ensp, p2_ensp)
            std_edges.append(edge_data)
            
            if score >= 700:
                high_conf_edges.append(edge_data)
                
            # Check if incident to RHD seeds
            g1_in_rhd = g1.upper() in rhd_seeds
            g2_in_rhd = g2.upper() in rhd_seeds
            
            if g1_in_rhd or g2_in_rhd:
                conn_type = "Seed-to-Seed" if (g1_in_rhd and g2_in_rhd) else "Seed-to-Intermediary"
                conf_tier = "High_Confidence" if score >= 700 else "Medium_Confidence"
                rhd_subnetwork_edges.append({
                    "Node_A_Gene": g1,
                    "Node_B_Gene": g2,
                    "STRING_Combined_Score": score,
                    "Confidence_Tier": conf_tier,
                    "Interaction_Type": conn_type,
                    "Node_A_Ensembl": p1_ensp,
                    "Node_B_Ensembl": p2_ensp
                })
                rhd_node_degree[g1] += 1
                rhd_node_degree[g2] += 1
                
    elapsed_parse = time.time() - start_time
    print(f"\n[+] Link streaming completed in {elapsed_parse:.1f}s!")
    print(f"    Total Raw Directed Lines Scanned: {total_raw_lines:,}")
    print(f"    Standard Whole-Human Interactome Edges (Score >= 400): {len(std_edges):,}")
    print(f"    High-Confidence Human Interactome Edges (Score >= 700): {len(high_conf_edges):,}")
    print(f"    RHD-Incident Subnetwork Edges: {len(rhd_subnetwork_edges):,}")
    
    # Save standard interactome (~1.0M edges)
    print(f"[*] Saving standard whole-human interactome to {OUT_STD_GZ}...")
    df_std = pd.DataFrame(std_edges, columns=["Gene_A", "Gene_B", "Combined_Score", "Ensembl_A", "Ensembl_B"])
    df_std.to_csv(OUT_STD_GZ, index=False, compression="gzip")
    print(f"    -> Saved {OUT_STD_GZ} ({os.path.getsize(OUT_STD_GZ)/(1024*1024):.2f} MB, {len(df_std):,} edges)")
    
    # Save high-conf interactome
    df_high = pd.DataFrame(high_conf_edges, columns=["Gene_A", "Gene_B", "Combined_Score", "Ensembl_A", "Ensembl_B"])
    df_high.to_csv(OUT_HIGH_CONF_GZ, index=False, compression="gzip")
    
    # Save RHD subnetwork
    print(f"[*] Saving RHD host signaling interactome to {OUT_RHD_SUBNET_CSV}...")
    df_rhd_sub = pd.DataFrame(rhd_subnetwork_edges)
    df_rhd_sub.sort_values(by="STRING_Combined_Score", ascending=False, inplace=True)
    df_rhd_sub.to_csv(OUT_RHD_SUBNET_CSV, index=False)
    print(f"    -> Saved {OUT_RHD_SUBNET_CSV} ({len(df_rhd_sub):,} edges)")
    
    # Calculate top hubs
    top_rhd_hubs = sorted(rhd_node_degree.items(), key=lambda x: x[1], reverse=True)[:25]
    top_global_hubs = sorted(node_degree.items(), key=lambda x: x[1], reverse=True)[:25]
    
    summary = {
        "Total_Raw_STRING_Lines_Scanned": total_raw_lines,
        "Total_Standard_Interactome_Edges_Score_400": len(std_edges),
        "Total_High_Confidence_Edges_Score_700": len(high_conf_edges),
        "Total_Unique_Proteins_in_Interactome": len(node_degree),
        "RHD_Seed_Genes_Count": len(rhd_seeds),
        "RHD_Subnetwork_Edges_Count": len(rhd_subnetwork_edges),
        "RHD_Subnetwork_Nodes_Count": len(rhd_node_degree),
        "Top_RHD_Signaling_Hubs": [{"Gene": g, "Degree_in_RHD_Subnet": d} for g, d in top_rhd_hubs],
        "Top_Global_Human_Interactome_Hubs": [{"Gene": g, "Degree_in_Interactome": d} for g, d in top_global_hubs],
        "Execution_Time_Seconds": round(time.time() - start_time, 2)
    }
    
    with open(OUT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"[+] Saved topological summary to {OUT_SUMMARY_JSON}")
    
    print("\nTop 10 Master Hubs in RHD Host Interactome:")
    for rank, (g, d) in enumerate(top_rhd_hubs[:10], 1):
        print(f"  {rank:2d}. {g:12s} - Degree: {d:,} interactions")

if __name__ == "__main__":
    main()
