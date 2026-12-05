#!/usr/bin/env python3
"""
generate_subnetworks.py
------------------------
Implements Option 2:
Decomposes the monolithic 82-node, 142-edge graph into 4 clean, dedicated
modular sub-networks for targeted visualization and thesis presentation:
1. subnetwork_myocarditis (Myocarditis & Sarcomere Axis)
2. subnetwork_valvulitis (Valvulitis & Fibrotic Remodeling Axis)
3. subnetwork_chorea (Sydenham Chorea & Neuropsychiatric Axis)
4. subnetwork_molecular_bipartite (Pure Foreign-Host Molecular Mimicry Bipartite Graph)
"""

import os, csv
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
NODES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
EDGES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_edges.csv")
ALIGN_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "sequence_mimicry_alignments.csv")

nodes_df = pd.read_csv(NODES_CSV)
edges_df = pd.read_csv(EDGES_CSV)
nodes_by_id = {r["Node_ID"]: r.to_dict() for _, r in nodes_df.iterrows()}

align_df = pd.read_csv(ALIGN_CSV) if os.path.exists(ALIGN_CSV) else None
align_dict = {}
if align_df is not None:
    for _, r in align_df.iterrows():
        key = (r["GAS_Entity"], r["Human_Target"])
        align_dict[key] = r.to_dict()

def export_subnetwork(name, edge_filter_fn, extra_edge_transform_fn=None):
    sub_edges = []
    for _, r in edges_df.iterrows():
        if edge_filter_fn(r):
            edge_dict = r.to_dict()
            if extra_edge_transform_fn:
                extra_edge_transform_fn(edge_dict)
            sub_edges.append(edge_dict)

    sub_node_ids = set()
    for e in sub_edges:
        sub_node_ids.add(e["Source_ID"])
        sub_node_ids.add(e["Target_ID"])

    sub_nodes = [nodes_by_id[nid] for nid in sorted(sub_node_ids) if nid in nodes_by_id]

    out_nodes_path = os.path.join(DIR, f"{name}_nodes.csv")
    out_edges_path = os.path.join(DIR, f"{name}_edges.csv")

    sub_nodes_df = pd.DataFrame(sub_nodes)
    sub_edges_df = pd.DataFrame(sub_edges)

    sub_nodes_df.to_csv(out_nodes_path, index=False)
    sub_edges_df.to_csv(out_edges_path, index=False)

    print(f"Exported {name}: {len(sub_nodes)} nodes, {len(sub_edges)} edges")
    return len(sub_nodes), len(sub_edges)

# -------------------------------------------------------------
# 1. SUB-NETWORK: MYOCARDITIS & SARCOMERE AXIS
# -------------------------------------------------------------
myo_targets = {
    "HUM_MYH", "HUM_MYH_S2", "HUM_MYH_HMM", "HUM_MYH_LMM", "HUM_MYH_LMM25", "HUM_MYH_LMM48",
    "HUM_SARCOLEMMA", "HUM_TPM", "HUM_ACTA2", "ANIMAL_RABBIT_MYO", "ANIMAL_MURINE_MYO",
    "DIS_MYOCARDITIS", "DIS_ARF", "CYT_IFNG", "CELL_CD4_T", "CELL_CD8_T"
}

def is_myocarditis_edge(e):
    src, tgt, axis, rel = e["Source_ID"], e["Target_ID"], e["Pathology_Axis"], e["Relationship"]
    if axis == "Myocarditis_Sarcomere":
        return True
    if any(x in [src, tgt] for x in ["DIS_MYOCARDITIS", "HUM_MYH", "HUM_MYH_S2", "HUM_MYH_LMM"]):
        return True
    if rel in ["peptide_of", "domain_of"] and (src in myo_targets or tgt in myo_targets or "M5" in src):
        # Include structural peptide edges if related to M5 or myosin
        return True
    return False

export_subnetwork("subnetwork_myocarditis", is_myocarditis_edge)

# -------------------------------------------------------------
# 2. SUB-NETWORK: VALVULITIS & FIBROTIC REMODELING AXIS
# -------------------------------------------------------------
valv_nodes = {
    "HUM_VALVE_EXTRACT", "HUM_VALVE_43_65KD", "HUM_VALVE_90_150KD", "HUM_VALVE_30_43KD",
    "HUM_VALVE_43_50KD", "HUM_VIC", "HUM_LAM", "HUM_COL1A1", "HUM_ELN", "MOL_VCAM1",
    "MAB_3B6", "TCR_BV13", "CELL_CD4_T", "CELL_CD8_T", "CYT_TNFA", "CYT_IL4",
    "PATH_TGFB_SMAD3", "MED_CXCL9_CXCL16", "HLA_DR7", "HLA_DR53", "DIS_VALVULITIS", "DIS_RHD"
}

def is_valvulitis_edge(e):
    src, tgt, axis = e["Source_ID"], e["Target_ID"], e["Pathology_Axis"]
    if axis in ["Valvulitis_ECM", "Immunogenetic_HLA"]:
        return True
    if src in valv_nodes or tgt in valv_nodes:
        return True
    return False

export_subnetwork("subnetwork_valvulitis", is_valvulitis_edge)

# -------------------------------------------------------------
# 3. SUB-NETWORK: SYDENHAM CHOREA & NEUROPSYCHIATRIC AXIS
# -------------------------------------------------------------
chorea_nodes = {"HUM_D2R", "HUM_GANGLIO", "DIS_CHOREA", "MAB_3B6", "GAS_CARB"}

def is_chorea_edge(e):
    src, tgt, axis = e["Source_ID"], e["Target_ID"], e["Pathology_Axis"]
    if axis == "Chorea_Neuronal":
        return True
    if src in chorea_nodes and tgt in chorea_nodes:
        return True
    return False

export_subnetwork("subnetwork_chorea", is_chorea_edge)

# -------------------------------------------------------------
# 4. SUB-NETWORK: PURE MOLECULAR MIMICRY BIPARTITE GRAPH
# -------------------------------------------------------------
def is_bipartite_mimicry_edge(e):
    rel = e["Relationship"]
    # Only keep physical cross-reactivity and sequence similarity
    if rel in ["T_cell_cross_reactivity", "antibody_cross_reactivity", "sequence_similarity"]:
        src_type = nodes_by_id.get(e["Source_ID"], {}).get("Node_Type", "")
        tgt_type = nodes_by_id.get(e["Target_ID"], {}).get("Node_Type", "")
        # Foreign entity -> Host molecular entity
        if src_type in ["GAS_protein", "GAS_peptide", "GAS_carbohydrate", "Cross_reactive_antibody"] and \
           tgt_type in ["Human_protein", "Human_glycolipid", "Human_tissue", "Animal_protein", "Adhesion_molecule"]:
            return True
    return False

def add_alignment_scores(e):
    key = (e["Source_ID"], e["Target_ID"])
    if key in align_dict:
        a = align_dict[key]
        e["Percent_Identity"] = a.get("Percent_Identity", "")
        e["Percent_Similarity"] = a.get("Percent_Similarity", "")
        e["BLOSUM62_Score"] = a.get("Alignment_Score_BLOSUM62", "")
    else:
        e["Percent_Identity"] = ""
        e["Percent_Similarity"] = ""
        e["BLOSUM62_Score"] = ""

export_subnetwork("subnetwork_molecular_bipartite", is_bipartite_mimicry_edge, add_alignment_scores)
print("\nOption 2 Completed: All 4 dedicated modular sub-networks exported successfully.")
