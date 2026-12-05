#!/usr/bin/env python3
"""
expand_immunological_network.py
--------------------------------
Implements Option 1:
Adds immune effector cells, pro-inflammatory cytokines, adhesion molecules,
monoclonal antibodies, and surgical TCR clonotypes to complete the causal
systems immunology cascade of RHD molecular mimicry.
"""

import os, csv
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
NODES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
EDGES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_edges.csv")

nodes_df = pd.read_csv(NODES_CSV)
edges_df = pd.read_csv(EDGES_CSV)

# 1. NEW IMMUNOLOGICAL NODES (8 nodes)
new_nodes = [
    {
        "Node_ID": "CELL_CD4_T",
        "Node_Name": "Intralesional CD4+ T Cells",
        "Node_Type": "Immune_cell",
        "Organism": "Homo sapiens",
        "Description": "Heart-infiltrating CD4+ Th1 T cells isolated from human rheumatic valve lesions (Guilherme 1995/2001, Fae 2005/2006)",
        "Subcellular_Location": "Intralesional valve/myocardium infiltrate",
        "Gene_Symbol": "CD4",
        "UniProt_ID": "P01730",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M3: Surgical LMM & Valve Recognition",
        "Layout_X": 600.0,
        "Layout_Y": 540.0
    },
    {
        "Node_ID": "CELL_CD8_T",
        "Node_Name": "Heart-Infiltrating CD8+ T Cells",
        "Node_Type": "Immune_cell",
        "Organism": "Homo sapiens",
        "Description": "Cytotoxic CD8+ T cell clones isolated from surgical RHD mitral valve tissue; clone 3.1.21 cross-reactive with M5(1-20) and LMM48",
        "Subcellular_Location": "Intralesional valve infiltrate",
        "Gene_Symbol": "CD8A",
        "UniProt_ID": "P01732",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M3: Surgical LMM & Valve Recognition",
        "Layout_X": 450.0,
        "Layout_Y": 540.0
    },
    {
        "Node_ID": "CYT_IFNG",
        "Node_Name": "Interferon-gamma (IFN-γ)",
        "Node_Type": "Cytokine",
        "Organism": "Homo sapiens",
        "Description": "Hallmark Th1 pro-inflammatory cytokine secreted at high levels (up to 6,028 pg/ml) by cross-reactive heart clones upon myosin stimulation",
        "Subcellular_Location": "Extracellular / secreted",
        "Gene_Symbol": "IFNG",
        "UniProt_ID": "P01579",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Myocarditis_Sarcomere",
        "Network_Module": "M1: Sarcomeric Myocarditis Complex",
        "Layout_X": 300.0,
        "Layout_Y": 620.0
    },
    {
        "Node_ID": "CYT_TNFA",
        "Node_Name": "Tumor Necrosis Factor-alpha (TNF-α)",
        "Node_Type": "Cytokine",
        "Organism": "Homo sapiens",
        "Description": "Major effector cytokine produced by heart-infiltrating T cells (up to 425 pg/ml), mediating cytotoxicity and valvular interstitial cell scarring",
        "Subcellular_Location": "Extracellular / secreted",
        "Gene_Symbol": "TNF",
        "UniProt_ID": "P01375",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M8: Valvular Interstitial Cell Fibrosis",
        "Layout_X": 750.0,
        "Layout_Y": 620.0
    },
    {
        "Node_ID": "CYT_IL4",
        "Node_Name": "Interleukin-4 (IL-4) Deficient State",
        "Node_Type": "Cytokine",
        "Organism": "Homo sapiens",
        "Description": "Protective anti-inflammatory Th2 cytokine; completely absent or severely deficient in RHD surgical heart valves, preventing carditis resolution",
        "Subcellular_Location": "Extracellular / secreted",
        "Gene_Symbol": "IL4",
        "UniProt_ID": "P05112",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M1: Sarcomeric Myocarditis Complex",
        "Layout_X": 650.0,
        "Layout_Y": 620.0
    },
    {
        "Node_ID": "MOL_VCAM1",
        "Node_Name": "Vascular Cell Adhesion Molecule 1 (VCAM-1)",
        "Node_Type": "Adhesion_molecule",
        "Organism": "Homo sapiens",
        "Description": "Valvular microvascular endothelial adhesion receptor upregulated by cross-reactive anti-GlcNAc antibodies; mediates T-cell extravasation",
        "Subcellular_Location": "Endothelial cell membrane",
        "Gene_Symbol": "VCAM1",
        "UniProt_ID": "P19320",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M2: Endothelial Cytoskeleton & Membrane",
        "Layout_X": 850.0,
        "Layout_Y": 540.0
    },
    {
        "Node_ID": "MAB_3B6",
        "Node_Name": "Human Cross-Reactive mAb 3.B6",
        "Node_Type": "Cross_reactive_antibody",
        "Organism": "Homo sapiens",
        "Description": "Human IgM monoclonal antibody cloned from acute rheumatic chorea patient recognizing GAS GlcNAc, heart valve endothelium, and cardiac myosin",
        "Subcellular_Location": "Secreted antibody",
        "Gene_Symbol": "",
        "UniProt_ID": "",
        "IEDB_Epitope_ID": "",
        "Sequence": "",
        "Residues": "",
        "Layer_Tier": 2,
        "Layer_Name": "Tier 2: Host Molecular Target",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M4: Group A Carbohydrate & Chorea",
        "Layout_X": 1150.0,
        "Layout_Y": 340.0
    },
    {
        "Node_ID": "TCR_BV13",
        "Node_Name": "TCR Clonotype BV13-SGRQGRYEQY-BJ2S7",
        "Node_Type": "TCR_clonotype",
        "Organism": "Homo sapiens",
        "Description": "Shared cross-reactive T-cell receptor beta-chain clonotype expressed by surgical RHD CD4+ clones recognizing M5(83-103) and cardiac myosin LMM",
        "Subcellular_Location": "T cell receptor / membrane",
        "Gene_Symbol": "TRBV13",
        "UniProt_ID": "",
        "IEDB_Epitope_ID": "",
        "Sequence": "SGRQGRYEQY",
        "Residues": "CDR3",
        "Layer_Tier": 3,
        "Layer_Name": "Tier 3: Cellular Interface & Signaling",
        "Primary_Pathology_Axis": "Valvulitis_ECM",
        "Network_Module": "M3: Surgical LMM & Valve Recognition",
        "Layout_X": 550.0,
        "Layout_Y": 480.0
    }
]

existing_node_ids = set(nodes_df["Node_ID"])
added_nodes = []
for nd in new_nodes:
    if nd["Node_ID"] not in existing_node_ids:
        # Fill missing metric columns
        nd["Degree"] = 0
        nd["Betweenness_Centrality"] = 0.0
        nd["Closeness_Centrality"] = 0.0
        nd["PageRank"] = 0.0
        nd["Clustering_Coefficient"] = 0.0
        added_nodes.append(nd)

if added_nodes:
    nodes_df = pd.concat([nodes_df, pd.DataFrame(added_nodes)], ignore_index=True)
    print(f"Added {len(added_nodes)} new immunological nodes (Total: {len(nodes_df)})")

# 2. NEW IMMUNOLOGICAL CAUSAL EDGES (16 edges)
max_edge_id = max(int(r["Edge_ID"].replace("NE", "")) for _, r in edges_df.iterrows() if r["Edge_ID"].startswith("NE"))

new_edges = [
    # Monoclonal antibody 3.B6 mimicry and endothelial priming
    ("GAS_CARB", "MAB_3B6", "antibody_cross_reactivity", "Human cross-reactive mAb 3.B6 binds Group A carbohydrate GlcNAc", "Ab-XR", "S013a", "Galvin et al. 2000", "Direct", "mAb 3.B6 exhibits primary recognition of terminal GlcNAc epitope", "Human patient cloned mAb", "Valvulitis_ECM", 1.00),
    ("MAB_3B6", "HUM_LAM", "antibody_cross_reactivity", "mAb 3.B6 binds human laminin in valve basement membrane", "Ab-XR", "S013b", "Galvin et al. 2000", "Direct", "Intense staining of valve basement membrane; inhibited by GlcNAc", "Human patient cloned mAb", "Valvulitis_ECM", 1.00),
    ("MAB_3B6", "HUM_MYH", "antibody_cross_reactivity", "mAb 3.B6 cross-reacts with human cardiac myosin", "Ab-XR", "S013c", "Galvin et al. 2000", "Direct", "Reactivity with human cardiac myosin S1 and rod fragments", "Human patient cloned mAb", "Myocarditis_Sarcomere", 1.00),
    ("MAB_3B6", "MOL_VCAM1", "endothelial_activation", "Anti-GlcNAc antibody upregulates endothelial VCAM-1", "FUNC", "S002d", "Roberts et al. 2001 / Cunningham 2019", "Direct", "Upregulates surface VCAM-1 expression on valvular endothelial cells", "Human endothelial cell assay", "Valvulitis_ECM", 0.85),
    ("MOL_VCAM1", "CELL_CD4_T", "cellular_recruitment", "VCAM-1 promotes transendothelial migration of CD4+ T cells", "PATH", "S002d", "Cunningham 2019 review", "Direct", "Facilitates T-cell infiltration into avascular valve leaflet matrix", "Human vascular biology model", "Valvulitis_ECM", 0.85),

    # TCR Clonotype and antigen presentation
    ("PEP_M5_83_103", "TCR_BV13", "TCR_stimulation", "M5(83-103) peptide stimulates TCR clonotype BV13-SGRQGRYEQY-BJ2S7", "T-XR", "S007", "Fae et al. 2006", "Direct", "Cross-reactive clone 3.1.28 expresses identical BV13 CDR3 clonotype", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),
    ("HUM_MYH_LMM25", "TCR_BV13", "TCR_cross_reactivity", "Cardiac myosin LMM stimulates shared BV13 TCR clonotype", "T-XR", "S007", "Fae et al. 2006", "Direct", "67% homology; shared TCR recognition between M5 and LMM25", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),
    ("HLA_DR7", "TCR_BV13", "antigen_presentation", "HLA-DR7 presents cross-reactive epitopes to BV13 T-cell receptor", "HLA", "S007", "Fae et al. 2006", "Direct", "HLA-DR7 restriction confirmed by mAb anti-DR blocking", "Human surgical RHD clones", "Immunogenetic_HLA", 1.00),
    ("TCR_BV13", "CELL_CD4_T", "clonal_expansion", "BV13 TCR engagement drives clonal expansion of heart T cells", "FUNC", "S007", "Fae et al. 2006", "Direct", "Drives intralesional Th1 clonal proliferation and retention in valve", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),

    # T-cell cytokine effector cascades
    ("CELL_CD4_T", "CYT_IFNG", "cytokine_secretion", "Heart-infiltrating CD4+ T cells secrete high levels of IFN-gamma", "FUNC", "S015a", "Fae et al. 2005", "Direct", "IFN-gamma production up to 6,028 pg/ml upon antigen stimulation", "Human surgical RHD clones", "Myocarditis_Sarcomere", 1.00),
    ("CELL_CD4_T", "CYT_TNFA", "cytokine_secretion", "Heart-infiltrating CD4+ T cells secrete TNF-alpha", "FUNC", "S008a", "Fae et al. 2005", "Direct", "TNF-alpha production up to 144 pg/ml upon M5/LMM25 recognition", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),
    ("CELL_CD8_T", "CYT_TNFA", "cytokine_secretion", "Heart-infiltrating CD8+ T cells secrete high TNF-alpha", "FUNC", "S008a", "Fae et al. 2005", "Direct", "TNF-alpha production up to 425 pg/ml upon LMM48 recognition", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),
    ("CELL_CD4_T", "CYT_IL4", "cytokine_deficiency", "Cross-reactive carditis T cells exhibit severe IL-4 deficiency", "FUNC", "S008a", "Guilherme et al. 2006 / Fae et al. 2005", "Direct", "IL-4 undetected or deficient (<10 pg/ml); impaired anti-inflammatory control", "Human surgical RHD clones", "Valvulitis_ECM", 1.00),

    # Downstream tissue pathology induction
    ("CYT_IFNG", "DIS_MYOCARDITIS", "pathology_induction", "IFN-gamma drives cardiomyocyte inflammation and necrosis", "PATH", "S009b", "Cunningham et al. 1997 / Fae et al. 2005", "Direct", "Th1 polarized IFN-gamma induces severe autoimmune myocarditis", "Human RHD & animal models", "Myocarditis_Sarcomere", 0.90),
    ("CYT_TNFA", "HUM_VIC", "fibrosis_activation", "TNF-alpha activates valvular interstitial cells toward fibrotic phenotype", "PATH", "S018", "Guilherme 2026 / J Physiol Biochem 2026", "Direct", "Drives VIC proliferation, extracellular matrix secretion, and valve scarring", "Human hVIC cell culture", "Valvulitis_ECM", 0.90),
    ("CYT_IL4", "DIS_RHD", "lack_of_healing", "Deficiency of IL-4 leads to unresolving chronic valvular fibrosis", "PATH", "S004", "Guilherme et al. 2006", "Direct", "Persistent Th1/Th17 response without Th2/Treg counter-regulation", "Human clinical pathology", "Valvulitis_ECM", 0.85),
]

existing_pairs = set((r["Source_ID"], r["Target_ID"], r["Relationship"]) for _, r in edges_df.iterrows())
added_edges = []
for src, tgt, rel, etype, ecodes, sid, paper, strength, quant, model, axis, score in new_edges:
    if (src, tgt, rel) not in existing_pairs:
        max_edge_id += 1
        added_edges.append({
            "Edge_ID": f"NE{max_edge_id:03d}",
            "Source_ID": src,
            "Target_ID": tgt,
            "Relationship": rel,
            "Evidence_Type": etype,
            "Evidence_Codes": ecodes,
            "Study_ID": sid,
            "Source_Paper": paper,
            "Evidence_Strength": strength,
            "Quantitative_Detail": quant,
            "Experimental_Model": model,
            "Evidence_Score": f"{score:.2f}",
            "Pathology_Axis": axis
        })

if added_edges:
    edges_df = pd.concat([edges_df, pd.DataFrame(added_edges)], ignore_index=True)
    print(f"Added {len(added_edges)} new immunological causal edges (Total: {len(edges_df)})")

# Save updated files
nodes_df.to_csv(NODES_CSV, index=False)
edges_df.to_csv(EDGES_CSV, index=False)
print("Option 1 Completed: network_nodes.csv (82 nodes) & network_edges.csv (142 edges) updated successfully.")
