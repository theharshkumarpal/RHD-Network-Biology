#!/usr/bin/env python3
"""
fetch_string_ppi_cascades.py
----------------------------
Queries the STRING DB v12.0 API (species 9606: Homo sapiens) for high-confidence
protein-protein interactions connecting RHD autoantigen targets (MYH7, VIM, LAMA1, etc.)
to intermediate signaling cascades (IRAK1-NFKB, TGFB-SMAD3, VCAM1-integrin extravasation,
and the complement cascade) and downstream valvular fibrosis/remodeling endpoints.

Outputs:
- ppi_signaling_nodes.csv
- ppi_signaling_edges.csv
"""

import os
import ssl
import json
import urllib.request
import urllib.parse
import pandas as pd
import networkx as nx

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
NODES_OUT = os.path.join(ROOT_DIR, "05_ppi_interactome", "ppi_signaling_nodes.csv")
EDGES_OUT = os.path.join(ROOT_DIR, "05_ppi_interactome", "ppi_signaling_edges.csv")

# SSL context for macOS python
ctx = ssl._create_unverified_context()

# 1. Curated RHD host proteins and signaling cascade partners
SEED_GENES = [
    # Host Autoantigens (Tier 2)
    "MYH7", "VIM", "LAMA1", "TPM1", "ACTC1", "COL1A1", "ELN", "PPP1R12B",
    # Adhesion, Extravasation & Endothelial Activation (Tier 3)
    "VCAM1", "ICAM1", "SELE", "ITGA4", "ITGB1",
    # Inflammatory Cascades & Innate Signaling (Tier 3)
    "IRAK1", "TRAF6", "NFKB1", "RELA", "IL1B", "IL6", "TNF", "IFNG", "IL4", "IL17A",
    # Chemokines & Receptors
    "CXCL9", "CXCR3", "CXCL16",
    # Valvular Fibrosis & Remodeling (Tier 3 -> Tier 4)
    "TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD4", "MAPK1", "MAPK3",
    "ACTA2", "COL3A1", "MMP2", "MMP9", "TIMP1",
    # Complement Activation (Tier 3)
    "C1QA", "C1QB", "C3", "C5", "C5AR1",
    # T Cell Receptors / Coreceptors
    "CD4", "CD8A"
]

MODULE_MAP = {
    # Functional Module classification
    "MYH7": "Sarcomeric Autoantigen",
    "ACTC1": "Sarcomeric Autoantigen",
    "TPM1": "Sarcomeric Autoantigen",
    "PPP1R12B": "Sarcomeric Autoantigen",
    "VIM": "Endothelial & Cytoskeletal Autoantigen",
    "LAMA1": "Basement Membrane Autoantigen",
    "COL1A1": "Valvular ECM & Fibrosis",
    "COL3A1": "Valvular ECM & Fibrosis",
    "ELN": "Valvular ECM & Fibrosis",
    "ACTA2": "Valvular Interstitial Cell (VIC) Myofibroblast",
    "MMP2": "Valvular ECM Remodeling",
    "MMP9": "Valvular ECM Remodeling",
    "TIMP1": "Valvular ECM Remodeling",
    "VCAM1": "Endothelial Adhesion & Extravasation",
    "ICAM1": "Endothelial Adhesion & Extravasation",
    "SELE": "Endothelial Adhesion & Extravasation",
    "ITGA4": "T-Cell Extravasation (VLA-4)",
    "ITGB1": "T-Cell Extravasation (VLA-4)",
    "CD4": "Intralesional T-Cell Activation",
    "CD8A": "Cytotoxic T-Cell Activation",
    "IFNG": "Th1 Pro-inflammatory Cascade",
    "TNF": "Th1 Pro-inflammatory Cascade",
    "IL4": "Th2 Resolution Defect",
    "IL17A": "Th17 Autoimmune Amplification",
    "IL1B": "Innate Inflammatory Priming",
    "IL6": "Innate Inflammatory Priming",
    "CXCL9": "T-Cell Cardiac Chemotaxis",
    "CXCR3": "T-Cell Cardiac Chemotaxis",
    "CXCL16": "T-Cell Cardiac Chemotaxis",
    "IRAK1": "Endothelial Cross-Reactive Activation",
    "TRAF6": "Endothelial Cross-Reactive Activation",
    "NFKB1": "NF-kB Inflammatory Transcription",
    "RELA": "NF-kB Inflammatory Transcription",
    "TGFB1": "Valvular Fibrosis & Stenosis",
    "TGFBR1": "Valvular Fibrosis & Stenosis",
    "TGFBR2": "Valvular Fibrosis & Stenosis",
    "SMAD2": "Canonical TGF-b Signaling",
    "SMAD3": "Canonical TGF-b Signaling",
    "SMAD4": "Canonical TGF-b Signaling",
    "MAPK1": "Non-Canonical ERK Signaling",
    "MAPK3": "Non-Canonical ERK Signaling",
    "C1QA": "Complement Classical Pathway",
    "C1QB": "Complement Classical Pathway",
    "C3": "Complement Central Opsonization",
    "C5": "Complement Membrane Attack Complex",
    "C5AR1": "Complement Anaphylatoxin Receptor"
}

def fetch_string_network(genes, required_score=700):
    print(f"[*] Querying STRING DB v12.0 for {len(genes)} target genes (score >= {required_score})...")
    genes_str = "%0d".join(genes)
    url = f"https://string-db.org/api/json/network?identifiers={genes_str}&species=9606&required_score={required_score}"
    
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (RHD-BTP-Network/1.0)"})
    with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
        data = json.loads(resp.read().decode())
    print(f"[+] Received {len(data)} raw interaction records from STRING DB.")
    return data

def fetch_protein_info(genes):
    print(f"[*] Fetching protein functional annotations from STRING DB...")
    genes_str = "%0d".join(genes)
    url = f"https://string-db.org/api/json/get_string_ids?identifiers={genes_str}&species=9606"
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (RHD-BTP-Network/1.0)"})
    with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
        data = json.loads(resp.read().decode())
    
    protein_map = {}
    for item in data:
        p_name = item.get("preferredName")
        if p_name:
            protein_map[p_name] = {
                "string_id": item.get("stringId"),
                "annotation": item.get("annotation", "")
            }
    return protein_map

def main():
    raw_edges = fetch_string_network(SEED_GENES, required_score=700)
    protein_info = fetch_protein_info(SEED_GENES)

    # De-duplicate undirected interactions
    seen_pairs = set()
    cleaned_edges = []
    
    for row in raw_edges:
        gA = row["preferredName_A"]
        gB = row["preferredName_B"]
        if gA == gB:
            continue
        
        pair_key = tuple(sorted([gA, gB]))
        if pair_key in seen_pairs:
            continue
        seen_pairs.add(pair_key)
        
        score = float(row.get("score", 0.0))
        escore = float(row.get("escore", 0.0)) # Experimental
        dscore = float(row.get("dscore", 0.0)) # Curated Database
        ascore = float(row.get("ascore", 0.0)) # Coexpression
        tscore = float(row.get("tscore", 0.0)) # Textmining
        
        # Determine primary evidence channel
        channels = []
        if escore > 0.3: channels.append(f"Experimental({escore:.2f})")
        if dscore > 0.3: channels.append(f"Database({dscore:.2f})")
        if ascore > 0.3: channels.append(f"Coexpression({ascore:.2f})")
        if tscore > 0.5: channels.append(f"Textmining({tscore:.2f})")
        evidence_summary = "; ".join(channels) if channels else "Composite_Predictive"
        
        cleaned_edges.append({
            "Edge_ID": f"STRING_E{len(cleaned_edges)+1:03d}",
            "Source_Gene": gA,
            "Target_Gene": gB,
            "Source_ID": f"HUM_{gA}",
            "Target_ID": f"HUM_{gB}",
            "Interaction_Type": "PPI_physical_functional",
            "STRING_Combined_Score": score,
            "Experimental_Score": escore,
            "Database_Score": dscore,
            "Coexpression_Score": ascore,
            "Textmining_Score": tscore,
            "Evidence_Summary": evidence_summary,
            "Confidence_Level": "Highest Confidence (>=0.90)" if score >= 0.9 else "High Confidence (0.70-0.89)"
        })

    edges_df = pd.DataFrame(cleaned_edges)
    edges_df.to_csv(EDGES_OUT, index=False)
    print(f"[+] Saved {len(edges_df)} unique high-confidence PPI edges to: {EDGES_OUT}")

    # Build Node List
    nodes_present = set(edges_df["Source_Gene"]).union(set(edges_df["Target_Gene"]))
    # Add any seeds even if isolated
    for g in SEED_GENES:
        nodes_present.add(g)

    # Compute network topology on this signaling interactome
    G = nx.Graph()
    for _, r in edges_df.iterrows():
        G.add_edge(r["Source_Gene"], r["Target_Gene"], weight=r["STRING_Combined_Score"])

    deg = dict(G.degree())
    betweenness = nx.betweenness_centrality(G, weight="weight")
    closeness = nx.closeness_centrality(G)
    try:
        eigenvector = nx.eigenvector_centrality(G, weight="weight", max_iter=1000)
    except:
        eigenvector = {n: 0.0 for n in G.nodes()}

    node_records = []
    for g in sorted(nodes_present):
        info = protein_info.get(g, {})
        node_records.append({
            "Node_ID": f"HUM_{g}",
            "Gene_Symbol": g,
            "STRING_ID": info.get("string_id", ""),
            "Description": info.get("annotation", ""),
            "Functional_Module": MODULE_MAP.get(g, "Signaling Intermediary"),
            "Degree": deg.get(g, 0),
            "Betweenness_Centrality": round(betweenness.get(g, 0.0), 4),
            "Closeness_Centrality": round(closeness.get(g, 0.0), 4),
            "Eigenvector_Centrality": round(eigenvector.get(g, 0.0), 4),
            "Bottleneck_Status": "Critical Signaling Hub" if betweenness.get(g, 0.0) >= 0.05 else (
                "Key Pathway Intermediary" if betweenness.get(g, 0.0) >= 0.01 else "Peripheral Effector"
            )
        })

    nodes_df = pd.DataFrame(node_records)
    nodes_df.sort_values(by="Betweenness_Centrality", ascending=False, inplace=True)
    nodes_df.to_csv(NODES_OUT, index=False)
    print(f"[+] Saved {len(nodes_df)} annotated signaling nodes to: {NODES_OUT}")

    print("\n--- TOP 10 SIGNALING BOTTLENECK HUBS (Betweenness Centrality) ---")
    print(nodes_df[["Gene_Symbol", "Functional_Module", "Degree", "Betweenness_Centrality", "Bottleneck_Status"]].head(10).to_string(index=False))

if __name__ == "__main__":
    main()
