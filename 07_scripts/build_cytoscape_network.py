#!/usr/bin/env python3
"""
build_cytoscape_network.py
--------------------------
Reads every evidence table in BTPSheet/ and produces two new files:

    network_nodes.csv   – Cytoscape node table
    network_edges.csv   – Cytoscape edge table

These files are designed for direct import into Cytoscape
(File → Import → Network from File… or Table from File…).

NO existing files are modified.
"""

import csv, re, os

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
NET_DIR = os.path.join(ROOT_DIR, "01_cytoscape_network")

# ──────────────────────────────────────────────────────────────
# 1.  NODE TABLE
# ──────────────────────────────────────────────────────────────
nodes = []

def add_node(nid, name, ntype, organism, description, **kwargs):
    for n in nodes:
        if n["Node_ID"] == nid:
            return
    node = {
        "Node_ID": nid,
        "Node_Name": name,
        "Node_Type": ntype,
        "Organism": organism,
        "Description": description,
        "Subcellular_Location": kwargs.get("location", ""),
        "Gene_Symbol": kwargs.get("gene", ""),
        "UniProt_ID": kwargs.get("uniprot", ""),
        "IEDB_Epitope_ID": kwargs.get("iedb", ""),
        "Sequence": kwargs.get("sequence", ""),
        "Residues": kwargs.get("residues", ""),
    }
    nodes.append(node)


# ── GAS protein-level nodes ──
add_node("GAS_M5", "GAS M5 Protein", "GAS_protein",
         "Streptococcus pyogenes",
         "Surface-exposed alpha-helical coiled-coil virulence factor; serotype M5",
         uniprot="P02977")
add_node("GAS_M6", "GAS M6 Protein", "GAS_protein",
         "Streptococcus pyogenes",
         "Streptococcal M6 protein; alpha-helical coiled-coil")
add_node("GAS_HSP70", "GAS Heat Shock Protein 70", "GAS_protein",
         "Streptococcus pyogenes",
         "Streptococcal molecular chaperone (NP_665335)")
add_node("GAS_SPEB", "GAS Streptopain (SpeB/STRP1)", "GAS_protein",
         "Streptococcus pyogenes",
         "Cysteine protease / exotoxin B (P0C0J1)",
         uniprot="P0C0J1")
add_node("GAS_CARB", "GAS Group A Carbohydrate (GlcNAc)", "GAS_carbohydrate",
         "Streptococcus pyogenes",
         "C-polysaccharide with terminal N-acetylglucosamine")
add_node("GAS_CW_MEMB", "GAS Cell Wall / Membrane", "GAS_protein",
         "Streptococcus pyogenes",
         "Cross-reactive membrane/cell-wall protein fractions")

# ── GAS peptide-level nodes ──
m5_peptides = [
    ("PEP_M5_NT4",   "M5 NT4",     "40-58",   "GLKTENEGLKTENEGLKTE",  ""),
    ("PEP_M5_NT5",   "M5 NT5",     "59-76",   "KKEHEAENDKLKQQRDTL",   ""),
    ("PEP_M5_NT6",   "M5 NT6",     "72-89",   "QRDTLSTQKETLEREVQN",   ""),
    ("PEP_M5_1_25",  "M5(1-25)",   "1-25",    "TVTRGTISDPQRAKEALDKYELENH", "52184"),
    ("PEP_M5_81_96", "M5(81-96)",  "81-96",   "DKLKQQRDTLSTQKET",     "8930"),
    ("PEP_M5_81_103","M5(81-103)", "81-103",  "KQQRDTLSTQKETLEREVQN", "33058"),
    ("PEP_M5_91_103","M5(91-103)", "91-103",  "STQKETLEREVQN",        ""),
    ("PEP_M5_11_25", "M5(11-25)",  "11-25",   "QRAKEALDKYELENH",      ""),
    ("PEP_M5_125_139","M5(125-139)","125-139", "TRQELANKQQESKEN",      ""),
    ("PEP_M5_163_177","M5(163-177)","163-177", "ETIGTLKKILDETVK",     "14426"),
    ("PEP_M5_B1A",   "M5 B1A",     "111-129", "TRQELANKQQESKENEKAL",  "33054"),
    ("PEP_M5_B1B2",  "M5 B1B2",    "137-154", "VKDKIAKEQENKETIGTL",   "69186"),
    ("PEP_M5_B2",    "M5 B2",      "150-167", "TIGTLKKILDETVKDKIA",   "64312"),
    ("PEP_M5_B2B3B", "M5 B2B3B",   "189-206", "DKLAKEQKSKQNIGALKQ",   "8920"),
    ("PEP_M5_B3A",   "M5 B3A",     "176-193", "IGTLKKILDETVKDKLAK",   "26328"),
    ("PEP_M5_B3B",   "M5 B3B",     "202-219", "GALKQELAKKDEANKISD",   ""),
    ("PEP_M5_C2A",   "M5 C2A",     "254-271", "EASRKGLRRDLDASREAK",   "31004"),
    ("PEP_M5_C3",    "M5 C3",      "293-308", "KGLRRDLDASREAKKQ",     "31004"),
]
for nid, name, res, seq, iedb in m5_peptides:
    add_node(nid, name, "GAS_peptide", "Streptococcus pyogenes",
             f"M5 peptide residues {res}",
             residues=res, sequence=seq, iedb=iedb)

add_node("PEP_HSP70_PEPA", "HSP70 Peptide A", "GAS_peptide",
         "Streptococcus pyogenes",
         "AYFNDAQRQATKDA; core NDAQRQA (residues 121-134)",
         sequence="AYFNDAQRQATKDA", residues="121-134")
add_node("PEP_SPEB_PEPB", "Streptopain Peptide B", "GAS_peptide",
         "Streptococcus pyogenes",
         "KKKLGVRLLSLLA; core GVRLL (residues 7-19)",
         sequence="KKKLGVRLLSLLA", residues="7-19")

# ── Human protein nodes ──
human_proteins = [
    ("HUM_MYH",       "Cardiac Myosin (MYH7)",           "Human_protein",
     "Sarcomeric beta heavy chain; major proposed mimicry target",
     "Sarcomere / intracellular", "MYH7", "P12883"),
    ("HUM_MYH_HMM",   "Cardiac Myosin HMM",              "Human_protein",
     "Heavy meromyosin subfragment",
     "Sarcomere / intracellular", "MYH7", ""),
    ("HUM_MYH_LMM",   "Cardiac Myosin LMM",              "Human_protein",
     "Light meromyosin coiled-coil tail",
     "Sarcomere / intracellular", "MYH7", ""),
    ("HUM_MYH_S2",    "Cardiac Myosin S2",               "Human_protein",
     "Subfragment-2 coiled-coil rod",
     "Sarcomere / intracellular", "MYH7", ""),
    ("HUM_VIM",       "Vimentin (VIM)",                   "Human_protein",
     "57 kDa intermediate filament; surface-associated on endothelial cells",
     "Cytoskeleton / endothelial surface", "VIM", "P08670"),
    ("HUM_VIM_CTER",  "Vimentin C-terminal (306-312)",    "Human_protein",
     "NDALRQA motif",
     "Endothelial surface", "VIM", ""),
    ("HUM_VIM_NTER",  "Vimentin N-terminal (76-80)",      "Human_protein",
     "GVRLL pentapeptide motif",
     "Endothelial surface", "VIM", ""),
    ("HUM_LAM",       "Laminin A Chain",                   "Human_protein",
     "Basement membrane glycoprotein; HTQNT motif (1002-1006)",
     "Extracellular matrix / basement membrane", "LAMA1", "P25391"),
    ("HUM_TPM",       "Tropomyosin",                       "Human_protein",
     "Alpha-helical coiled-coil sarcomeric protein",
     "Sarcomere / intracellular", "TPM1", "P09493"),
    ("HUM_ELASTIN",   "Valvular Elastin",                  "Human_protein",
     "Alpha-elastin fibres in valve spongiosa",
     "Extracellular matrix", "ELN", "P15502"),
    ("HUM_ACTIN",     "Actin",                             "Human_protein",
     "Cytoskeletal / contractile protein",
     "Cytoskeleton / intracellular", "ACTC1", "P68032"),
    ("HUM_KERATIN",   "Keratin",                           "Human_protein",
     "Intermediate filament protein",
     "Cytoskeleton / intracellular", "KRT", ""),
    ("HUM_COL1A1",    "Collagen (COL1A1)",                 "Human_protein",
     "Fibrillar extracellular matrix collagen",
     "Extracellular matrix", "COL1A1", "P02452"),
    ("HUM_PPP1R12B",  "PPP1R12B (MYPT2)",                  "Human_protein",
     "Myosin phosphatase target subunit 2; cardiac muscle",
     "Intracellular", "PPP1R12B", "O60890"),
    ("HUM_MYH1",      "MYH1",                              "Human_protein",
     "Myosin heavy chain isoform 1",
     "Sarcomere / intracellular", "MYH1", "P12882"),
    ("HUM_MYH4",      "MYH4",                              "Human_protein",
     "Myosin heavy chain isoform 4",
     "Sarcomere / intracellular", "MYH4", "Q9Y623"),
]
for nid, name, ntype, desc, loc, gene, uniprot in human_proteins:
    add_node(nid, name, ntype, "Homo sapiens", desc,
             location=loc, gene=gene, uniprot=uniprot)

# ── Human tissue / unresolved fraction nodes ──
add_node("HUM_VALVE_43_65KD", "Aortic Valve Fraction (43-65 kDa)",
         "Human_tissue", "Homo sapiens",
         "Unidentified 43-65 kDa protein fraction from human rheumatic aortic valve",
         location="Valve tissue")
add_node("HUM_VALVE_EXTRACT", "Rheumatic Valve Extract",
         "Human_tissue", "Homo sapiens",
         "Whole extract of human rheumatic mitral valve leaflet",
         location="Valve tissue")
add_node("HUM_SARCOLEMMA", "Cardiac Sarcolemma",
         "Human_tissue", "Homo sapiens",
         "Sarcolemma and subsarcolemmal sarcoplasm",
         location="Cardiac myofiber membrane")
add_node("HUM_VALVE_ENDO", "Valve Endothelium / Basement Membrane",
         "Human_tissue", "Homo sapiens",
         "Valve lining and subendothelial matrix",
         location="Valve surface")
add_node("HUM_VIC", "Valvular Interstitial Cells (VICs)",
         "Human_tissue", "Homo sapiens",
         "Resident valve connective-tissue cells",
         location="Valve interstitium")

# ── HLA nodes ──
add_node("HLA_DR53", "HLA-DR53", "HLA_molecule", "Homo sapiens",
         "Class II MHC; DRA*01:01/DRB4*01:01",
         gene="HLA-DRB4")
add_node("HLA_DR7",  "HLA-DR7", "HLA_molecule", "Homo sapiens",
         "Class II MHC allele DR7",
         gene="HLA-DRB1*07")
add_node("HLA_DQB1_0303", "HLA-DQB1*03:03", "HLA_molecule", "Homo sapiens",
         "Class II MHC susceptibility allele (GWAS)",
         gene="HLA-DQB1")

# ── Immune mediator / pathway nodes ──
add_node("SIG_IRAK1_NFKB", "IRAK1 / NF-kB Pathway", "Immune_mediator",
         "Homo sapiens",
         "Intracellular signalling cascade activated in endothelial cells",
         location="Cytoplasm / nucleus")
add_node("SIG_COMPLEMENT", "Complement System", "Immune_mediator",
         "Homo sapiens",
         "Classical complement pathway mediating cytotoxicity")
add_node("SIG_TGFB_SMAD", "TGFb/SMAD3 + ERK1/2", "Immune_mediator",
         "Homo sapiens",
         "Immune-fibrotic signalling in valve interstitial cells")

# ── Disease outcome nodes ──
add_node("DIS_RHD", "Rheumatic Heart Disease (RHD)", "Disease_outcome",
         "Homo sapiens",
         "Chronic autoimmune valvular disease following GAS infection")
add_node("DIS_ARF", "Acute Rheumatic Fever (ARF)", "Disease_outcome",
         "Homo sapiens",
         "Acute post-streptococcal inflammatory syndrome")
add_node("DIS_MYOCARDITIS", "Autoimmune Myocarditis", "Disease_outcome",
         "Homo sapiens",
         "Inflammatory myocardial infiltration")
add_node("DIS_VALVE_FIBROSIS", "Valvular Fibrosis / Remodelling", "Disease_outcome",
         "Homo sapiens",
         "End-stage immune-fibrotic valve damage")

# ──────────────────────────────────────────────────────────────
# 2.  EDGE TABLE
# ──────────────────────────────────────────────────────────────
edges = []
eid_counter = [0]

def add_edge(source, target, relationship, evidence_type, evidence_codes,
             study_id, source_paper, strength, quantitative_detail="",
             experimental_model=""):
    eid_counter[0] += 1
    edges.append({
        "Edge_ID":            f"NE{eid_counter[0]:03d}",
        "Source_ID":          source,
        "Target_ID":          target,
        "Relationship":       relationship,
        "Evidence_Type":      evidence_type,
        "Evidence_Codes":     evidence_codes,
        "Study_ID":           study_id,
        "Source_Paper":        source_paper,
        "Evidence_Strength":  strength,
        "Quantitative_Detail": quantitative_detail,
        "Experimental_Model": experimental_model,
    })

# ═══════════════════════════════════════════════════════════════
# LAYER 1 - GAS protein -> GAS peptide  (peptide_of)
# ═══════════════════════════════════════════════════════════════
for nid, _, _, _, _ in m5_peptides:
    add_edge("GAS_M5", nid, "peptide_of", "Structural",
             "STR", "", "Protein structure", "Direct")

add_edge("GAS_HSP70", "PEP_HSP70_PEPA", "peptide_of", "Structural",
         "STR", "", "Protein structure", "Direct")
add_edge("GAS_SPEB", "PEP_SPEB_PEPB", "peptide_of", "Structural",
         "STR", "", "Protein structure", "Direct")

# ═══════════════════════════════════════════════════════════════
# LAYER 2 - T-cell cross-reactivity edges
# ═══════════════════════════════════════════════════════════════

add_edge("PEP_M5_NT4", "HUM_MYH", "T_cell_cross_reactivity",
         "T-cell proliferation + myocarditis", "T-XR, FUNC",
         "S009a", "Cunningham et al. 1997", "Direct",
         "SI 3.4 low-dose; infiltrates 2/3 mice", "BALB/c mice")

add_edge("PEP_M5_NT5", "HUM_MYH", "T_cell_cross_reactivity",
         "T-cell proliferation + myocarditis", "T-XR, FUNC",
         "S009b", "Cunningham et al. 1997", "Direct",
         "SI 7.0; infiltrates 1/3 mice", "BALB/c mice")

add_edge("PEP_M5_B1B2", "HUM_MYH", "T_cell_cross_reactivity",
         "Dominant T-cell proliferation", "T-XR",
         "S009c", "Cunningham et al. 1997", "Direct",
         "SI 8.1 at 10ug/ml; SI 14.5 at 1ug/ml; no lesions", "BALB/c mice")

add_edge("PEP_M5_B2", "HUM_MYH", "T_cell_cross_reactivity",
         "T-cell + sequence similarity", "T-XR, SEQ",
         "S009d", "Cunningham et al. 1997", "Direct",
         "SI 11.1; ~47% identity with cardiac myosin", "BALB/c mice")

add_edge("PEP_M5_B3A", "HUM_MYH", "T_cell_cross_reactivity",
         "T-cell proliferation", "T-XR",
         "S009e", "Cunningham et al. 1997", "Direct",
         "SI 6.3", "BALB/c mice")

add_edge("PEP_M5_C3", "HUM_MYH_HMM", "T_cell_cross_reactivity",
         "T-cell + shared RRDL motif", "T-XR, SEQ",
         "S009f", "Cunningham et al. 1997", "Direct",
         "SI 6.3; RRDL motif shared", "BALB/c mice")

add_edge("PEP_M5_NT6", "DIS_MYOCARDITIS", "pathology_induction",
         "Myocarditis induction", "FUNC",
         "S009h", "Cunningham et al. 1997", "Direct",
         "Infiltrates 2/3 mice", "BALB/c mice")

add_edge("PEP_M5_B1A", "DIS_MYOCARDITIS", "pathology_induction",
         "Myocarditis induction (subdominant)", "FUNC",
         "S009h", "Cunningham et al. 1997", "Direct",
         "Infiltrates 1/3 mice", "BALB/c mice")

add_edge("PEP_M5_B3B", "DIS_MYOCARDITIS", "pathology_induction",
         "Myocarditis induction", "FUNC",
         "S009h", "Cunningham et al. 1997", "Direct",
         "Infiltrates 1/3 mice", "BALB/c mice")

add_edge("PEP_M5_81_96", "HUM_VALVE_43_65KD", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S005a", "Guilherme et al. 2001", "Direct",
         "46.0% severe RHD vs 8.6% controls; P=0.0005", "Human RHD patients")

add_edge("PEP_M5_1_25", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S003a", "Guilherme et al. 2001", "Direct",
         "35.1% severe RHD vs 8.6% controls; P=0.01", "Human RHD patients")

add_edge("PEP_M5_11_25", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S005a", "Guilherme et al. 2001", "Direct",
         "36.4% mild RHD vs 8.6% controls; P=0.008", "Human RHD patients")

add_edge("PEP_M5_91_103", "HUM_VALVE_43_65KD", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S005a", "Guilherme et al. 2001", "Direct",
         "24.3% severe RHD vs 3.0% controls; P=0.01", "Human RHD patients")

add_edge("PEP_M5_125_139", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S005a", "Guilherme et al. 2001", "Direct",
         "24.2% mild RHD vs 3.0% controls; P=0.01", "Human RHD patients")

add_edge("PEP_M5_163_177", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "Human PBMC recognition", "T-XR",
         "S005a", "Guilherme et al. 2001", "Direct",
         "24.3% severe + 24.2% mild vs 5.7% controls; P=0.04", "Human RHD patients")

add_edge("PEP_M5_81_103", "HUM_VALVE_43_65KD", "T_cell_cross_reactivity",
         "Heart-infiltrating T-cell clone", "T-XR",
         "S005b", "Guilherme et al. 2001", "Direct",
         "15/32 (46.9%) M5-reactive clones; 12/163 total cross-reactive", "Human RHD patients")

# ═══════════════════════════════════════════════════════════════
# LAYER 3 - HLA peptide binding
# ═══════════════════════════════════════════════════════════════

add_edge("PEP_M5_81_96", "HLA_DR53", "peptide_HLA_binding",
         "HLA class II binding", "HLA",
         "S005d", "Guilherme et al. 2001", "Direct",
         "IC50 670 nM; 71% DR7+ severe RHD recognized", "In-vitro binding")

add_edge("PEP_M5_1_25", "HLA_DR7", "no_HLA_binding",
         "Negative HLA binding", "HLA",
         "S005d", "Guilherme et al. 2001", "Direct",
         "IC50 >=35,000 nM (no binding)", "In-vitro binding")

add_edge("HLA_DQB1_0303", "DIS_RHD", "genetic_susceptibility",
         "GWAS association", "ASSOC",
         "S001", "Auckland et al. 2020", "Indirect",
         "OR 1.90; P=3.48e-10", "Human GWAS")

# ═══════════════════════════════════════════════════════════════
# LAYER 4 - Antibody cross-reactivity edges
# ═══════════════════════════════════════════════════════════════

add_edge("GAS_M5", "HUM_MYH", "antibody_cross_reactivity",
         "mAb 36.2.2 recognition", "Ab-XR",
         "S012a", "Gulizia et al. 1991", "Direct",
         "205-kDa band; strong valve staining", "Mouse mAb")
add_edge("GAS_M5", "HUM_ELASTIN", "antibody_cross_reactivity",
         "mAb 36.2.2 & 54.2.8 valve staining", "Ab-XR, STR",
         "S012c", "Gulizia et al. 1991", "Direct",
         "Alpha-elastin inhibits 36.2.2 and 54.2.8", "Mouse mAb")
add_edge("GAS_CW_MEMB", "HUM_VIM", "antibody_cross_reactivity",
         "mAb 49.8.9 recognition", "Ab-XR",
         "S012b", "Gulizia et al. 1991", "Direct",
         "57-kDa vimentin band; no 205-kDa myosin", "Mouse mAb")
add_edge("GAS_M5", "HUM_VIM", "antibody_cross_reactivity",
         "mAb 54.2.8 recognition (weaker)", "Ab-XR",
         "S012b", "Gulizia et al. 1991", "Direct",
         "Weaker 57-kDa vimentin band + 205-kDa myosin", "Mouse mAb")
add_edge("GAS_M5", "HUM_VIC", "antibody_cross_reactivity",
         "mAb staining of VICs", "Ab-XR",
         "S012a", "Gulizia et al. 1991", "Direct",
         "All 3 mAbs stained VICs", "Mouse mAb, IHC")
add_edge("GAS_M5", "HUM_VALVE_ENDO", "antibody_cross_reactivity",
         "mAb staining of endothelium", "Ab-XR",
         "S012a", "Gulizia et al. 1991", "Direct",
         "All 3 mAbs stained endothelium and basement membrane", "Mouse mAb, IHC")

add_edge("GAS_CARB", "HUM_MYH", "antibody_cross_reactivity",
         "Human mAb 3.B6", "Ab-XR",
         "S013a", "Galvin et al. 2000", "Direct",
         "3.B6 recognizes GlcNAc and cardiac myosin", "Human mAb")
add_edge("GAS_CARB", "HUM_LAM", "antibody_cross_reactivity",
         "Human mAb 3.B6 -> laminin", "Ab-XR, SEQ, FUNC",
         "S013b", "Galvin et al. 2000", "Direct",
         "HTQNT peptide inhibits valve staining; complement cytotoxicity", "Human mAb")
add_edge("GAS_CARB", "HUM_TPM", "antibody_cross_reactivity",
         "Human mAb 3.B6 polyreactivity", "Ab-XR",
         "S013c", "Galvin et al. 2000", "Direct",
         "Polyreactive profile of anti-GlcNAc antibodies", "Human mAb")

add_edge("PEP_HSP70_PEPA", "HUM_VIM_CTER", "antibody_cross_reactivity",
         "Cross-reactive anti-vimentin + endothelial activation", "Ab-XR, FUNC",
         "S011a", "Delunardo et al. 2013", "Direct",
         "9/9 C-vimentin+ sera react with Peptide A", "Human + rabbit")
add_edge("PEP_SPEB_PEPB", "HUM_VIM_NTER", "antibody_cross_reactivity",
         "Cross-reactive anti-vimentin + endothelial activation", "Ab-XR, FUNC",
         "S011b", "Delunardo et al. 2013", "Direct",
         "4/9 N-vimentin+ sera react with Peptide B", "Human + rabbit")

add_edge("PEP_M5_B2B3B", "HUM_MYH", "antibody_cross_reactivity",
         "Mouse anti-peptide sera", "Ab-XR",
         "S009g", "Cunningham et al. 1997", "Direct",
         "Strong antimyosin antibody induction; QKSKQ motif", "BALB/c mice")

add_edge("PEP_M5_B2B3B", "HUM_MYH", "antibody_cross_reactivity",
         "Human ARF antimyosin antibody", "Ab-XR, SEQ",
         "S006a", "Cunningham et al. 1997; Cunningham 2019", "Direct",
         "QKSKQ epitope in M5 recognized by affinity-purified ARF sera", "Human ARF")

add_edge("PEP_M5_C2A", "HUM_MYH_HMM", "antibody_cross_reactivity",
         "mAb 10B6 + human sera", "Ab-XR, SEQ",
         "S006a", "Ellis et al. 1998", "Direct",
         "Shared RRDL motif; 10B6 cross-reactivity", "Human + mouse mAb")

add_edge("DIS_ARF", "HUM_PPP1R12B", "autoantibody_target",
         "PhIP-Seq discovery", "ASSOC",
         "S016a", "McGregor et al. 2026", "Indirect",
         "AUC 0.804; sensitivity 66.7%; specificity 81.4%", "Human PhIP-Seq")
add_edge("DIS_ARF", "HUM_MYH1", "autoantibody_target",
         "PhIP-Seq sarcomere enrichment", "ASSOC",
         "S016b", "McGregor et al. 2026", "Indirect",
         "Sarcomere-enriched autoantigen set", "Human PhIP-Seq")
add_edge("DIS_ARF", "HUM_MYH4", "autoantibody_target",
         "PhIP-Seq sarcomere enrichment", "ASSOC",
         "S016b", "McGregor et al. 2026", "Indirect",
         "Sarcomere-enriched autoantigen set", "Human PhIP-Seq")
add_edge("DIS_ARF", "HUM_COL1A1", "autoantibody_target",
         "PhIP-Seq collagen enrichment", "ASSOC",
         "S016c", "McGregor et al. 2026", "Indirect",
         "Collagen biology P<0.0001", "Human PhIP-Seq")

# ═══════════════════════════════════════════════════════════════
# LAYER 5 - Sequence / structural similarity edges
# ═══════════════════════════════════════════════════════════════
add_edge("GAS_M6", "HUM_TPM", "sequence_similarity",
         "Alpha-helical coiled-coil homology", "SEQ, STR",
         "S002c", "Cunningham 2019 review", "Inferred",
         "~31% homology in aligned region", "Structural comparison")

add_edge("GAS_M5", "HUM_MYH_LMM", "sequence_similarity",
         "Coiled-coil structural homology", "SEQ, STR",
         "S002a", "Cunningham 2019 review", "Inferred",
         "Alpha-helical coiled-coil structural mimicry", "Structural comparison")

add_edge("GAS_M5", "HUM_LAM", "sequence_similarity",
         "Coiled-coil homology with laminin", "SEQ",
         "S002a", "Cunningham 2019 review", "Inferred",
         "M protein-laminin structural analogy", "Structural comparison")

# ═══════════════════════════════════════════════════════════════
# LAYER 6 - Functional / signalling pathway edges
# ═══════════════════════════════════════════════════════════════

add_edge("PEP_HSP70_PEPA", "SIG_IRAK1_NFKB", "pathway_activation",
         "Endothelial inflammatory activation", "FUNC",
         "S011a", "Delunardo et al. 2013", "Direct",
         "IRAK1 phosphorylation; NF-kB p65; IL-6, IL-8, MCP-1, PDGF, VCAM-1, TF", "HMVEC-C")
add_edge("PEP_SPEB_PEPB", "SIG_IRAK1_NFKB", "pathway_activation",
         "Endothelial inflammatory activation", "FUNC",
         "S011b", "Delunardo et al. 2013", "Direct",
         "IRAK1/NF-kB activation; IL-8, VCAM-1, TF", "HMVEC-C")

add_edge("GAS_CARB", "SIG_COMPLEMENT", "pathway_activation",
         "Complement-dependent cytotoxicity", "FUNC",
         "S013b", "Galvin et al. 2000", "Direct",
         "mAb 3.B6 induces complement-mediated endothelial lysis", "HUVEC + guinea pig complement")

add_edge("HUM_VIC", "SIG_TGFB_SMAD", "pathway_activation",
         "Immune-fibrotic signalling", "FUNC",
         "S018", "Proteomic study 2026", "Indirect",
         "TGFb/SMAD3 and ERK1/2 in hVICs", "Primary hVIC culture")

# ═══════════════════════════════════════════════════════════════
# LAYER 7 - Host autoantibody / clinical association edges
# ═══════════════════════════════════════════════════════════════

add_edge("GAS_M5", "HUM_MYH_S2", "autoantibody_persistence",
         "Longitudinal anti-S2 autoantibody", "ASSOC",
         "S010a", "Nuzhat et al. 2021", "Indirect",
         "Anti-S2 elevated in RHD on prophylaxis", "Human longitudinal cohort")
add_edge("GAS_M5", "HUM_TPM", "autoantibody_persistence",
         "Longitudinal anti-tropomyosin", "ASSOC",
         "S010b", "Nuzhat et al. 2021", "Indirect",
         "Anti-tropomyosin elevated in RHD", "Human longitudinal cohort")
add_edge("GAS_M5", "HUM_LAM", "autoantibody_persistence",
         "Longitudinal anti-laminin", "ASSOC",
         "S010c", "Nuzhat et al. 2021", "Indirect",
         "Anti-laminin persists across disease stages", "Human longitudinal cohort")

add_edge("GAS_CW_MEMB", "HUM_SARCOLEMMA", "cellular_hypersensitivity",
         "Leukocyte migration inhibition", "ASSOC",
         "S019a", "Read et al. 1974", "Direct",
         "ARF 40.2% vs uncomplicated GAS 11.6% at 1.0 ug", "Human clinical")

add_edge("GAS_CARB", "DIS_RHD", "autoantibody_persistence",
         "Anti-A carbohydrate persistence", "ASSOC",
         "S020a", "Dudding & Ayoub 1968", "Indirect",
         "Elevated 20-25 years in chronic valvulitis", "Human longitudinal")

add_edge("GAS_CW_MEMB", "HUM_VALVE_EXTRACT", "antibody_cross_reactivity",
         "Heart-absorbed precipitin antibody", "Ab-XR",
         "S021", "Kaplan & Svec 1964", "Direct",
         "28/51 ARF (55%); heart absorbed; kidney did not", "Human sera")

# ═══════════════════════════════════════════════════════════════
# LAYER 8 - Disease progression edges
# ═══════════════════════════════════════════════════════════════
add_edge("SIG_IRAK1_NFKB", "DIS_RHD", "pathogenic_mechanism",
         "Endothelial inflammation -> valve damage", "FUNC",
         "", "Delunardo 2013; Cunningham 2019", "Inferred")
add_edge("SIG_COMPLEMENT", "HUM_VALVE_ENDO", "pathogenic_mechanism",
         "Complement-mediated endothelial lysis", "FUNC",
         "S013b", "Galvin et al. 2000", "Direct",
         "51Cr-release cytotoxicity", "HUVEC in vitro")
add_edge("SIG_TGFB_SMAD", "DIS_VALVE_FIBROSIS", "pathogenic_mechanism",
         "Fibrotic remodelling of valve", "FUNC",
         "S018", "Proteomic study 2026", "Indirect",
         "TGFb/SMAD3 drives myofibroblast transition", "Primary hVIC")
add_edge("DIS_ARF", "DIS_RHD", "disease_progression",
         "Clinical progression", "ASSOC",
         "", "Clinical", "Established",
         "Repeated ARF episodes -> chronic RHD")
add_edge("DIS_MYOCARDITIS", "DIS_RHD", "disease_progression",
         "Inflammatory -> chronic", "ASSOC",
         "", "Clinical", "Established")

add_edge("GAS_M5", "HUM_MYH_LMM", "T_cell_cross_reactivity",
         "Heart-intralesional T-cell clones", "T-XR",
         "S007", "Fae et al. 2006", "Direct",
         "LMM peptide recognition; IFN-g and TNF-a", "Human RHD clones")

add_edge("GAS_M5", "HUM_MYH", "T_cell_cross_reactivity",
         "T-cell lines (normal + RF)", "T-XR",
         "S014a", "Pruksakorn et al. 1994", "Direct",
         "Cross-reactive T-cell lines from normal + RF donors", "Human T-cell lines")
add_edge("GAS_M5", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "T-cell lines cross-react with valve", "T-XR",
         "S014b", "Pruksakorn et al. 1994", "Direct",
         "M-peptide-specific lines recognized RF mitral valve extract", "Human T-cell lines")

add_edge("PEP_M5_B2", "HUM_VALVE_EXTRACT", "T_cell_cross_reactivity",
         "T-cell clone cross-reactivity", "T-XR",
         "S015b", "Fae et al. 2005", "Direct",
         "11 cross-reactive clones from carditis patients", "Human T-cell clones")
add_edge("PEP_M5_B2", "HUM_TPM", "T_cell_cross_reactivity",
         "T-cell clone cross-reactivity", "T-XR",
         "S015c", "Fae et al. 2005", "Direct",
         "Structural alpha-helical mimicry", "Human T-cell clones")

add_edge("HUM_VIM_CTER", "HUM_VIM", "domain_of", "Structural",
         "STR", "", "Protein structure", "Direct")
add_edge("HUM_VIM_NTER", "HUM_VIM", "domain_of", "Structural",
         "STR", "", "Protein structure", "Direct")

add_edge("HUM_MYH_HMM", "HUM_MYH", "domain_of", "Structural",
         "STR", "", "Protein structure", "Direct")
add_edge("HUM_MYH_LMM", "HUM_MYH", "domain_of", "Structural",
         "STR", "", "Protein structure", "Direct")
add_edge("HUM_MYH_S2", "HUM_MYH", "domain_of", "Structural",
         "STR", "", "Protein structure", "Direct")

# Polyreactive cross-reactivity edges for actin and keratin (Gulizia et al. 1991, Galvin et al. 2000)
add_edge("GAS_M5", "HUM_ACTIN", "antibody_cross_reactivity",
         "mAb 36.2.2 polyreactivity", "Ab-XR",
         "S012a", "Gulizia et al. 1991", "Direct",
         "Prior characterization cited by 1991 paper", "Mouse mAb")
add_edge("GAS_M5", "HUM_KERATIN", "antibody_cross_reactivity",
         "mAb / mAb 3.B6 weak recognition", "Ab-XR",
         "S012a", "Gulizia et al. 1991; Galvin et al. 2000", "Direct",
         "Weak recognition reported in prior characterization", "Mouse + human mAb")


# ──────────────────────────────────────────────────────────────
# 3.  WRITE OUTPUT FILES
# ──────────────────────────────────────────────────────────────
NODE_FIELDS = [
    "Node_ID", "Node_Name", "Node_Type", "Organism", "Description",
    "Subcellular_Location", "Gene_Symbol", "UniProt_ID",
    "IEDB_Epitope_ID", "Sequence", "Residues",
]
EDGE_FIELDS = [
    "Edge_ID", "Source_ID", "Target_ID", "Relationship",
    "Evidence_Type", "Evidence_Codes", "Study_ID",
    "Source_Paper", "Evidence_Strength",
    "Quantitative_Detail", "Experimental_Model",
]

node_path = os.path.join(NET_DIR, "network_nodes.csv")
with open(node_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=NODE_FIELDS)
    writer.writeheader()
    writer.writerows(nodes)
print(f"Wrote {len(nodes)} nodes -> {node_path}")

edge_path = os.path.join(NET_DIR, "network_edges.csv")
with open(edge_path, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=EDGE_FIELDS)
    writer.writeheader()
    writer.writerows(edges)
print(f"Wrote {len(edges)} edges -> {edge_path}")

# ── Summary stats ──
node_types = {}
for n in nodes:
    t = n["Node_Type"]
    node_types[t] = node_types.get(t, 0) + 1

edge_types = {}
for e in edges:
    t = e["Relationship"]
    edge_types[t] = edge_types.get(t, 0) + 1

print("\n-- Node type breakdown --")
for k, v in sorted(node_types.items()):
    print(f"  {k:25s}  {v}")

print("\n-- Edge type breakdown --")
for k, v in sorted(edge_types.items()):
    print(f"  {k:35s}  {v}")

print(f"\nTotal: {len(nodes)} nodes, {len(edges)} edges")
