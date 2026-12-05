#!/usr/bin/env python3
"""
update_network_data.py
-----------------------
1. Enriches network_edges.csv with:
   - Evidence_Score (0.10 to 1.00 quantitative empirical weight)
   - Pathology_Axis (Valvulitis_ECM, Myocarditis_Sarcomere, Chorea_Neuronal,
                     Endothelial_Vimentin, Immunogenetic_HLA, Structural_Hierarchy)
   - Connects isolated nodes: HUM_GANGLIO (Sydenham chorea) and GAS_MEMB (Membrane cross-reactivity)
2. Enriches network_nodes.csv with:
   - Sequences for HUM_VIM_NTER and HUM_VIM_CTER
   - Missing UniProt IDs for human subdomains & keratins
   - Merged topological metrics from network_node_metrics.csv
"""

import csv, os, json
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR

def update_edges():
    edges_path = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_edges.csv")
    with open(edges_path, "r", encoding="utf-8") as f:
        edges = list(csv.DictReader(f))

    # Existing edge IDs
    max_id = max(int(r["Edge_ID"].replace("NE", "")) for r in edges if r["Edge_ID"].startswith("NE"))

    # Check if HUM_GANGLIO and GAS_MEMB edges already exist
    existing_pairs = set((r["Source_ID"], r["Target_ID"]) for r in edges)

    new_edges = []
    if ("GAS_CARB", "HUM_GANGLIO") not in existing_pairs:
        max_id += 1
        new_edges.append({
            "Edge_ID": f"NE{max_id:03d}", "Source_ID": "GAS_CARB", "Target_ID": "HUM_GANGLIO",
            "Relationship": "antibody_cross_reactivity",
            "Evidence_Type": "Cross-reactivity with lysoganglioside GM1",
            "Evidence_Codes": "Ab-XR, FUNC", "Study_ID": "S002e",
            "Source_Paper": "Cunningham 2019 review / Kirvan et al. 2003",
            "Evidence_Strength": "Direct",
            "Quantitative_Detail": "Anti-GlcNAc mAbs bind lysoganglioside GM1; activate CaMKII in neuronal cells",
            "Experimental_Model": "Human Sydenham chorea sera & neuronal cells"
        })

    if ("HUM_GANGLIO", "DIS_CHOREA") not in existing_pairs:
        max_id += 1
        new_edges.append({
            "Edge_ID": f"NE{max_id:03d}", "Source_ID": "HUM_GANGLIO", "Target_ID": "DIS_CHOREA",
            "Relationship": "disease_manifestation",
            "Evidence_Type": "Neuronal signaling activation in Sydenham chorea",
            "Evidence_Codes": "FUNC", "Study_ID": "S002e",
            "Source_Paper": "Cunningham 2019 review / Kirvan et al. 2003",
            "Evidence_Strength": "Direct",
            "Quantitative_Detail": "Serum anti-ganglioside/anti-GlcNAc titers correlate with chorea severity and CaMKII activity",
            "Experimental_Model": "Human Sydenham chorea clinical cohort"
        })

    if ("GAS_MEMB", "HUM_SARCOLEMMA") not in existing_pairs:
        max_id += 1
        new_edges.append({
            "Edge_ID": f"NE{max_id:03d}", "Source_ID": "GAS_MEMB", "Target_ID": "HUM_SARCOLEMMA",
            "Relationship": "cellular_hypersensitivity",
            "Evidence_Type": "Membrane-induced leukocyte migration inhibition",
            "Evidence_Codes": "ASSOC", "Study_ID": "S019a",
            "Source_Paper": "Read et al. 1974",
            "Evidence_Strength": "Direct",
            "Quantitative_Detail": "Trypsin-treated protoplast membranes cross-reactive with mammalian sarcolemma",
            "Experimental_Model": "Human ARF / RHD clinical cohort"
        })

    if ("GAS_CW_MEMB", "GAS_MEMB") not in existing_pairs:
        max_id += 1
        new_edges.append({
            "Edge_ID": f"NE{max_id:03d}", "Source_ID": "GAS_CW_MEMB", "Target_ID": "GAS_MEMB",
            "Relationship": "subfragment_of",
            "Evidence_Type": "Structural",
            "Evidence_Codes": "STR", "Study_ID": "",
            "Source_Paper": "",
            "Evidence_Strength": "Direct",
            "Quantitative_Detail": "GAS protoplast membrane subcomponent of cell wall/membrane complex",
            "Experimental_Model": ""
        })

    all_edges = edges + new_edges

    def get_axis(r):
        rel = r.get("Relationship", "")
        src = r.get("Source_ID", "")
        tgt = r.get("Target_ID", "")
        if rel in ["peptide_of", "domain_of", "subfragment_of"]:
            return "Structural_Hierarchy"
        if "HLA" in src or "HLA" in tgt or "HLA" in rel:
            return "Immunogenetic_HLA"
        if any(x in [src, tgt] for x in ["HUM_D2R", "HUM_GANGLIO", "DIS_CHOREA"]):
            return "Chorea_Neuronal"
        if any(x in [src, tgt] for x in ["HUM_VALVE_EXTRACT", "HUM_VALVE_43_65KD", "HUM_VALVE_90_150KD",
                                         "HUM_VALVE_30_43KD", "HUM_VALVE_43_50KD", "HUM_VIC", "HUM_LAM",
                                         "HUM_COL1A1", "HUM_ELN", "DIS_VALVULITIS", "DIS_RHD",
                                         "PATH_TGFB_SMAD3", "MED_CXCL9_CXCL16"]):
            return "Valvulitis_ECM"
        if any(x in [src, tgt] for x in ["HUM_MYH", "HUM_MYH_S2", "HUM_MYH_HMM", "HUM_MYH_LMM",
                                         "HUM_MYH_LMM25", "HUM_MYH_LMM48", "HUM_SARCOLEMMA",
                                         "HUM_TPM", "HUM_ACTA2", "DIS_MYOCARDITIS", "DIS_ARF",
                                         "ANIMAL_RABBIT_MYO", "ANIMAL_MURINE_MYO"]):
            return "Myocarditis_Sarcomere"
        return "Endothelial_Vimentin"

    def get_score(r):
        codes = r.get("Evidence_Codes", "")
        model = r.get("Experimental_Model", "")
        rel = r.get("Relationship", "")
        if rel in ["peptide_of", "domain_of", "subfragment_of"]:
            return 0.95
        if "REV" in codes or "review" in model.lower():
            return 0.40
        if "NEG" in codes or "negative" in rel.lower():
            return 0.35
        if "human rhd" in model.lower() or "surgical" in model.lower() or "carditis" in model.lower():
            return 1.00
        if "longitudinal" in model.lower() or "human clinical" in model.lower() or "patient" in model.lower():
            return 0.85
        if any(x in model.lower() for x in ["rat", "mouse", "rodent", "animal"]):
            return 0.75
        if "in-vitro" in model.lower() or "binding" in model.lower() or "hla" in codes.lower():
            return 0.65
        return 0.70

    for r in all_edges:
        r["Evidence_Score"] = f"{get_score(r):.2f}"
        r["Pathology_Axis"] = get_axis(r)

    fieldnames = list(edges[0].keys())
    if "Evidence_Score" not in fieldnames:
        fieldnames.append("Evidence_Score")
    if "Pathology_Axis" not in fieldnames:
        fieldnames.append("Pathology_Axis")

    with open(edges_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in all_edges:
            w.writerow(r)
    print(f"Updated network_edges.csv: {len(all_edges)} rows (+{len(new_edges)} new edges, Evidence_Score and Pathology_Axis added)")

def update_nodes():
    nodes_path = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
    metrics_path = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_node_metrics.csv")

    with open(nodes_path, "r", encoding="utf-8") as f:
        nodes = list(csv.DictReader(f))

    # Read metrics if available
    metrics_dict = {}
    if os.path.exists(metrics_path):
        with open(metrics_path, "r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                metrics_dict[r["Node_ID"]] = r

    # Curated sequence and UniProt additions
    uniprot_map = {
        "HUM_MYH_HMM": "P12883",
        "HUM_MYH_LMM": "P12883",
        "HUM_MYH_S2": "P12883",
        "HUM_MYH_LMM25": "P12883",
        "HUM_MYH_LMM48": "P12883",
        "HUM_VIM_CTER": "P08670",
        "HUM_VIM_NTER": "P08670",
        "HUM_KERATIN": "P04264",
        "ANIMAL_RABBIT_MYO": "P13541",
        "ANIMAL_MURINE_MYO": "P13540",
    }

    seq_map = {
        "HUM_VIM_NTER": ("GVRLL", "76-80"),
        "HUM_VIM_CTER": ("NDALRQA", "306-312"),
    }

    for n in nodes:
        nid = n["Node_ID"]
        if nid in uniprot_map and not n["UniProt_ID"]:
            n["UniProt_ID"] = uniprot_map[nid]
        if nid in seq_map:
            n["Sequence"] = seq_map[nid][0]
            n["Residues"] = seq_map[nid][1]

        # Merge metrics
        if nid in metrics_dict:
            m = metrics_dict[nid]
            n["Degree"] = m.get("Degree", "0")
            n["Betweenness_Centrality"] = m.get("Betweenness_Centrality", "0.0")
            n["Closeness_Centrality"] = m.get("Closeness_Centrality", "0.0")
            n["PageRank"] = m.get("PageRank", "0.0")
            n["Clustering_Coefficient"] = m.get("Clustering_Coefficient", "0.0")
        else:
            n["Degree"] = "0"
            n["Betweenness_Centrality"] = "0.0"
            n["Closeness_Centrality"] = "0.0"
            n["PageRank"] = "0.0"
            n["Clustering_Coefficient"] = "0.0"

    fieldnames = list(nodes[0].keys())
    metric_cols = ["Degree", "Betweenness_Centrality", "Closeness_Centrality", "PageRank", "Clustering_Coefficient"]
    for c in metric_cols:
        if c not in fieldnames:
            fieldnames.append(c)

    with open(nodes_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in nodes:
            w.writerow(r)
    print(f"Updated network_nodes.csv: {len(nodes)} rows (Sequences, UniProts, and Centrality metrics merged)")

if __name__ == "__main__":
    update_edges()
    update_nodes()
