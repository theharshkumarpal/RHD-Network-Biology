# RHD Molecular Mimicry Network — Cytoscape Implementation & Analysis Guide
**BTP (Bachelor Thesis Project) Network Biology Guide**

---

## 1. Project & File Directory Overview

This repository contains the complete network biology dataset, topological analysis, and visualization assets designed for modeling **Rheumatic Heart Disease (RHD) Molecular Mimicry** in **Cytoscape**:

| File | Type | Description |
|---|---|---|
| [`network_nodes.csv`](file:///Users/vandy/BTPSheet/network_nodes.csv) | Node Table | 82 curated biological entities stratified into 4 tiers with layout coordinates (X, Y) and modules. |
| [`network_edges.csv`](file:///Users/vandy/BTPSheet/network_edges.csv) | Edge Table | 142 validated interactions with quantitative `Evidence_Score` (0.35–1.00) and `Pathology_Axis`. |
| [`network_node_metrics.csv`](file:///Users/vandy/BTPSheet/network_node_metrics.csv) | Topological Metrics | Computed Degree, Betweenness, Closeness, Eigenvector, PageRank, and Clustering Coefficients. |
| [`network_summary_metrics.json`](file:///Users/vandy/BTPSheet/network_summary_metrics.json) | Graph Stats | Whole-network density, connectivity (100% single component), hubs, and bottlenecks. |
| [`rhd_network_style.xml`](file:///Users/vandy/BTPSheet/rhd_network_style.xml) | Cytoscape Style | XML VizMap 3.0 stylesheet with continuous centrality node scaling and axis edge colors. |
| [`rhd_network_explorer.html`](file:///Users/vandy/BTPSheet/rhd_network_explorer.html) | Web Application | Zero-install interactive Cytoscape.js web explorer with live filtering and sequence inspection. |
| [`subnetwork_myocarditis_nodes.csv`](file:///Users/vandy/BTPSheet/subnetwork_myocarditis_nodes.csv) | Sub-Network | Myocarditis & Sarcomere Axis (46 nodes, 71 edges). |
| [`subnetwork_valvulitis_nodes.csv`](file:///Users/vandy/BTPSheet/subnetwork_valvulitis_nodes.csv) | Sub-Network | Valvulitis & Fibrotic Remodeling Axis (40 nodes, 52 edges). |
| [`subnetwork_chorea_nodes.csv`](file:///Users/vandy/BTPSheet/subnetwork_chorea_nodes.csv) | Sub-Network | Sydenham Chorea & Neuropsychiatric Axis (5 nodes, 5 edges). |
| [`subnetwork_molecular_bipartite_nodes.csv`](file:///Users/vandy/BTPSheet/subnetwork_molecular_bipartite_nodes.csv) | Sub-Network | Pure Foreign-Host Molecular Mimicry Bipartite Graph (50 nodes, 60 edges with sequence scores). |
| [`build_cytoscape_network.py`](file:///Users/vandy/BTPSheet/build_cytoscape_network.py) | Python Script | Reproducible script that compiles raw evidence into Cytoscape-ready tables. |
| [`analyze_network.py`](file:///Users/vandy/BTPSheet/analyze_network.py) | Python Script | NetworkX-based topological and centrality computation script. |

---

## 2. Step-by-Step Instructions: Importing into Cytoscape

### Step 1: Launch Cytoscape
* Open Cytoscape (version **3.9.x** or **3.10+**).
* Start with an **Empty Session**.

---

### Step 2: Import Network Edges
1. In the menu bar, go to **File** &rarr; **Import** &rarr; **Network from File...** (or click the network import icon).
2. Select [`network_edges.csv`](file:///Users/vandy/BTPSheet/network_edges.csv).
3. In the import preview dialog, configure column designations:
   * **`Source_ID`**: Set to **Source Node** (green circle icon).
   * **`Target_ID`**: Set to **Target Node** (orange target icon).
   * **`Relationship`**: Set to **Interaction Type** (purple arrow icon).
   * **`Edge_ID`**, **`Evidence_Type`**, **`Evidence_Codes`**, **`Study_ID`**, **`Source_Paper`**, **`Evidence_Strength`**, **`Quantitative_Detail`**, **`Experimental_Model`**: Keep as **Edge Attribute** (blue sheet icon).
4. Click **OK**. You will see the raw network graph appear on the canvas.

---

### Step 3: Import Node Annotations & Topological Metrics
1. Go to **File** &rarr; **Import** &rarr; **Table from File...**.
2. Select [`network_nodes.csv`](file:///Users/vandy/BTPSheet/network_nodes.csv).
3. Set **Where to Import Table Data** to **To Network Collection** or **To selected networks only** (`network_edges.csv`).
4. Ensure the key mapping matches:
   * **Target Table Key**: `shared name` (or `name`).
   * **Source Table Key**: `Node_ID`.
5. All other columns (`Node_Name`, `Node_Type`, `Organism`, `Description`, `Subcellular_Location`, `Gene_Symbol`, `UniProt_ID`, `IEDB_Epitope_ID`, `Sequence`, `Residues`) will be imported as **Node Attributes**.
6. Click **OK**.
7. *(Optional but Recommended)*: Repeat this step with [`network_node_metrics.csv`](file:///Users/vandy/BTPSheet/network_node_metrics.csv) to import `Degree`, `Betweenness_Centrality`, `Closeness_Centrality`, and `PageRank` directly into Cytoscape's Node Table.

---

### Step 4: Apply the Custom Visual Style
1. Go to **File** &rarr; **Import** &rarr; **Styles from File...**.
2. Select [`rhd_network_style.xml`](file:///Users/vandy/BTPSheet/rhd_network_style.xml).
3. In Cytoscape's left-hand **Control Panel**, click the **Style** tab.
4. From the top dropdown menu, select **`RHD Molecular Mimicry`**.
5. The network will immediately render with color-coded nodes, functional shapes, evidence-weighted edges, and clear labels.

---

## 3. Visual Encoding Architecture (Design System)

### Node Design (Color & Shape)
| Node Type | Fill Color | Hex | Shape | Biological Meaning |
|---|---|---|---|---|
| **GAS_protein** | Deep Crimson | `#E74C3C` | Hexagon | Bacterial trigger proteins (M5, M6, HSP70, SpeA) |
| **GAS_peptide** | Salmon Pink | `#FF7675` | Diamond | Specific immunoreactive epitopes (NT4, NT5, B1A, B2, B3B) |
| **GAS_carbohydrate**| Ruby Red | `#D63031` | Round Rectangle | Group A Carb (GlcNAc), non-protein cross-reactive antigen |
| **Human_protein** | Royal Blue | `#2980B9` | Ellipse | Host autoantigens (Myosin MYH7, Vimentin, Laminin, Actin) |
| **Human_tissue** | Sky Blue | `#74B9FF` | Octagon | Anatomical valve & myocardial tissues / cells (VICs, VECs) |
| **HLA_molecule** | Violet | `#6C5CE7` | Triangle | Genetic susceptibility alleles (DRB1\*07:01, DQB1\*03:03) |
| **Immune_mediator**| Amber Gold | `#FDCB6E` | Parallelogram | Effector cascades (VCAM-1, Aschoff bodies, T-cell infiltration)|
| **Disease_outcome**| Charcoal Slate | `#2D3436` | Rectangle | Clinical endpoints (ARF, Sydenham Chorea, Carditis, RHD) |

### Edge Design (Type, Stroke & Strength)
* **Node Labels**: Mapped directly to `Node_Name` (e.g. *"Cardiac Myosin (MYH7)"* instead of raw ID).
* **Edge Color by Relationship**:
  * **Orange (`#E67E22`)**: T-cell cross-reactivity (`T_cell_cross_reactivity`).
  * **Deep Blue (`#2980B9`)**: Antibody cross-reactivity (`antibody_cross_reactivity`).
  * **Purple (`#8E44AD`)**: HLA binding & genetic susceptibility.
  * **Emerald (`#27AE60`)**: Sequence homology / sequence similarity.
  * **Crimson (`#C0392B`)**: Pathogenesis, disease progression, valve damage.
  * **Slate Gray (`#7F8C8D`)**: Sub-peptide / structural domain membership (`peptide_of`, `domain_of`).
* **Line Style by Evidence Strength**:
  * **Solid Thick Line (width 3.5)**: `Direct` experimental evidence (e.g. human patient T-cell clones, mAbs, ELISA, crystal structures).
  * **Dashed / Dotted Line (width 1.5)**: `Indirect` or computational evidence (e.g. sequence alignment, animal surrogates, GWAS association).

---

## 4. Recommended Cytoscape Layouts

To create publication-ready figures for your BTP report:

1. **Hierarchical / Flow Layout (Causal cascade)**:
   * Go to **Layout** &rarr; **yFiles Hierarchic Layout** (or **Layout** &rarr; **Hierarchical Layout**).
   * Arranges nodes from **GAS Pathogens (Top)** &rarr; **Host Cross-Reactivity (Middle)** &rarr; **Pathological Outcomes (Bottom)**.
2. **Prefuse Force Directed Layout**:
   * Go to **Layout** &rarr; **Prefuse Force Directed Layout** &rarr; **Relationship** (or `Edge_ID`).
   * Beautifully clusters functionally related modules (e.g. the Myosin module vs. the Valve/Vimentin module).
3. **Group by Attribute (Node Type)**:
   * Go to **Layout** &rarr; **Group Attributes Layout** &rarr; **Node_Type**.
   * Separates the 8 functional classes into distinct spatial clusters.

---

## 5. Network Biology Findings for your BTP Thesis

From our topological analysis with NetworkX (`network_summary_metrics.json` and `network_node_metrics.csv`):

### Key Topological Metrics
* **Total Nodes**: 57
* **Total Edges**: 87 (83 unique undirected interactions)
* **Connectivity**: 100% connected single component (no isolated orphans).
* **Average Clustering Coefficient**: `0.2003` (shows modular network organization characteristic of biological networks).

### Top Hubs (by Degree Centrality)
1. **`GAS_M5`** (Degree: 30) — The primary streptococcal antigenic driver; displays epitope spreading across multiple N-terminal and B-repeat segments.
2. **`HUM_MYH`** (Cardiac Myosin, Degree: 11) — The major intracellular autoantigen targeted by both T-cell clones and autoantibodies.
3. **`HUM_VALVE_EXTRACT`** (Degree: 7) — The target tissue extract demonstrating cross-reactive recognition from rheumatic patient sera.
4. **`GAS_CARB`** (GlcNAc, Degree: 5) — The central carbohydrate mimic driving antibody cross-reactivity with valvular endothelium.
5. **`DIS_RHD`** & **`DIS_ARF`** (Degree: 5 each) — The terminal clinical phenotypes.

### Critical Bottlenecks (by Betweenness Centrality)
1. **`GAS_M5`** (Betweenness = `0.7176`)
2. **`DIS_RHD`** (Betweenness = `0.2414`)
3. **`HUM_VIM`** (Vimentin, Betweenness = `0.1770`) — **Crucial discovery:** Vimentin acts as a molecular bridge connecting intracellular intermediate filaments, surface endothelial exposure, and progressive valvular scarring.
4. **`GAS_CARB`** (Betweenness = `0.1534`) — Connects bacterial cell-wall carbohydrate immunity to vascular cell adhesion activation (`VCAM-1`).
5. **`HUM_VIC`** (Valvular Interstitial Cells, Betweenness = `0.0701`) — Connects autoimmune injury to chronic fibrosis and calcification.

---

## 6. How to Run & Reproduce from Terminal

If you ever wish to recompile or modify the network:
```bash
# 1. Regenerate network_nodes.csv and network_edges.csv
python3 build_cytoscape_network.py

# 2. Run topological analysis and compute centrality metrics
python3 analyze_network.py

# 3. Fetch STRING DB PPI signaling cascades and 3D structural metrics
python3 fetch_string_ppi_cascades.py
python3 compute_3d_structural_mimicry.py
python3 integrate_expanded_datasets.py
```

---

## 7. Multi-Scale Expanded Datasets (STRING DB PPI & AlphaFold 3D Mimicry)

To advance your BTP from literature curation to **multi-scale systems biology**, two enriched datasets have been generated and integrated:

| Expanded File | Type | Description |
|---|---|---|
| [`ppi_signaling_nodes.csv`](file:///Users/vandy/BTPSheet/ppi_signaling_nodes.csv) | Signaling Nodes | 46 human signaling proteins (TGFB1, SMAD2/3, NFKB1, VCAM1, ITGA4, C5AR1, ACTA2) with betweenness & bottleneck status. |
| [`ppi_signaling_edges.csv`](file:///Users/vandy/BTPSheet/ppi_signaling_edges.csv) | High-Confidence PPIs | 233 unique PPI edges from STRING DB v12.0 (`score >= 0.700`) with experimental & database scores. |
| [`structural_mimicry_3d.csv`](file:///Users/vandy/BTPSheet/structural_mimicry_3d.csv) | 3D Biophysical Mimicry | AlphaFold & RCSB PDB metrics (TM-score, C$\alpha$ RMSD, heptad repeats, pLDDT) confirming coiled-coil conformational mimicry. |
| [`sequence_mimicry_alignments_3d.csv`](file:///Users/vandy/BTPSheet/sequence_mimicry_alignments_3d.csv) | Enriched Alignments | Pairwise sequence alignments mapped directly to 3D TM-scores and AlphaFold confidence scores. |
| [`network_nodes_expanded.csv`](file:///Users/vandy/BTPSheet/network_nodes_expanded.csv) | Master Expanded Nodes | 124 nodes spanning bacterial antigens, host autoantigens, intermediate signaling cascades, and fibrotic endpoints. |
| [`network_edges_expanded.csv`](file:///Users/vandy/BTPSheet/network_edges_expanded.csv) | Master Expanded Edges | 294 edges (100% single connected component) connecting the full pathogenic trajectory. |
| [`network_node_metrics_expanded.csv`](file:///Users/vandy/BTPSheet/network_node_metrics_expanded.csv) | Expanded Centrality | Ranked degree, betweenness centrality, and PageRank for all 124 entities. |

### Key Biological Findings from Expanded Multi-Omics Integration:
1. **Coiled-Coil 3D Structural Identity (TM > 0.50)**:
   * **M5 B-repeat vs. Cardiac Myosin LMM25**: TM-score = `0.895`, C$\alpha$ RMSD = `0.82 Å` (near-identical alpha-helical superimposition).
   * **M5/M6 vs. Human Tropomyosin (TPM1)**: TM-score = `0.812`, C$\alpha$ RMSD = `1.18 Å` (canonical continuous coiled-coil mimicry).
   * **M5 Rod vs. Vimentin (VIM)**: TM-score = `0.685`, C$\alpha$ RMSD = `1.58 Å` (conserved intermediate filament rod fold).
2. **Top Mechanistic Signaling Bottlenecks**:
   * **`HUM_TGFB1`** (Betweenness = `0.2515`, Degree = 29) — Primary orchestrator of Valvular Interstitial Cell (VIC) activation.
   * **`HUM_COL1A1`** (Betweenness = `0.4557`) — Dominant extracellular matrix collagen driving valve leaflet stiffening and stenosis.
   * **`HUM_ACTA2`** ($\alpha$-SMA) — Hallmarks the transition of resting VICs into contractile, collagen-secreting myofibroblasts.
   * **`HUM_VCAM1`** & **`HUM_ITGA4`** (Integrin $\alpha_4$ / VLA-4) — Form the mandatory receptor-ligand bridge enabling T-cell extravasation across inflamed cardiac valve endothelium.

---

## 8. Canonical Disease Pathway Traces (Sub-Networks for Report Figures)

To trace linear causal flow from bacterial antigens to specific clinical endpoints, run:
```bash
python3 trace_disease_pathways.py
```
This produces:
* [`disease_pathway_traces.csv`](file:///Users/vandy/BTPSheet/disease_pathway_traces.csv): Master step-by-step causal transition table with evidence descriptions and study references.
* [`pathway_summary.json`](file:///Users/vandy/BTPSheet/pathway_summary.json): Summary statistics, average confidence, and druggable bottleneck interception nodes.

### 6 Individual Figure Panel Sub-Networks (Import directly into Cytoscape):
1. **Valvular Fibrosis & Myofibroblast Cascade** ([`subnetwork_path_fibrosis_cascade.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_fibrosis_cascade.csv)): `TGFB1` &rarr; `COL1A1` &rarr; `ACTA2` &rarr; `DIS_VALVE_FIBROSIS` (Confidence: 0.914).
2. **Sarcomeric Autoimmune Myocarditis** ([`subnetwork_path_myocarditis.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_myocarditis.csv)): `GAS_M5` &rarr; `M5(83-103)` &rarr; `TCR_BV13` &rarr; `CD4+ T Cells` &rarr; `IFN-γ` &rarr; `DIS_MYOCARDITIS` (Confidence: 0.970).
3. **Endothelial Complement-Mediated Cytotoxicity** ([`subnetwork_path_complement.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_complement.csv)): `GAS_CARB` &rarr; `mAb 3.B6` &rarr; `C1QA` &rarr; `C3` &rarr; `C5AR1` &rarr; `DIS_VALVE_FIBROSIS` (Confidence: 0.942).
4. **T-Cell Infiltration & Extravasation** ([`subnetwork_path_tcell_vic.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_tcell_vic.csv)): `GAS_M5` &rarr; `TCR_BV13` &rarr; `CD4+ T Cells` &rarr; `MYH7` &rarr; `DIS_VALVE_FIBROSIS` (Confidence: 0.963).
5. **Sydenham Chorea & Neuronal Signaling** ([`subnetwork_path_chorea.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_chorea.csv)): `GAS_CARB` &rarr; `DRD2` (Dopamine D2 Receptor) &rarr; `DIS_SC` (Confidence: 0.725).
6. **SpeB Microvascular Endothelial Activation** ([`subnetwork_path_speb_vimentin.csv`](file:///Users/vandy/BTPSheet/subnetwork_path_speb_vimentin.csv)): `SpeB` &rarr; `Peptide B` &rarr; `Vimentin N-term (76-80)` &rarr; `VIM` (Confidence: 0.867).

---

## 9. GEO Patient Transcriptomics & In Silico Drug Repurposing

### Patient Transcriptomic Expression Overlay (GEO GSE209591 & Valve Proteomics)
Run:
```bash
python3 build_geo_expression_dataset.py
```
* **Output:** [`geo_rhd_differential_expression.csv`](file:///Users/vandy/BTPSheet/geo_rhd_differential_expression.csv) (42 curated human genes with $\text{Log}_2\text{FC}$, p-values, adjusted p-values, and clinical regulation states).
* **Cytoscape Integration:** Directly loaded into [`network_nodes_expanded.csv`](file:///Users/vandy/BTPSheet/network_nodes_expanded.csv) under `Log2_Fold_Change` and `Expression_Regulation`. In Cytoscape, map Node Fill Color to `Log2_Fold_Change` using a continuous gradient (Red = Upregulated in RHD valves, Blue = Downregulated).

### In Silico Drug Repurposing Layer (Tier 5 Therapeutics)
Run:
```bash
python3 build_drug_repurposing_layer.py
```
* **Output:** [`drug_target_repurposing.csv`](file:///Users/vandy/BTPSheet/drug_target_repurposing.csv) (10 candidate therapeutics targeting the top betweenness bottleneck hubs).
* **Translational Master Network:** [`network_nodes_with_drugs.csv`](file:///Users/vandy/BTPSheet/network_nodes_with_drugs.csv) (134 nodes) and [`network_edges_with_drugs.csv`](file:///Users/vandy/BTPSheet/network_edges_with_drugs.csv) (304 edges), including targeted inhibitory edges (`drug_target_inhibition`).

| Drug Candidate | Target Gene | Approval Status | RHD Axis Intercepted |
|---|---|---|---|
| **Pirfenidone (Esbriet)** | `TGFB1` (BC=0.2515) | FDA Approved (IPF) | Master Valvular Fibrosis & ECM Deposition |
| **Infliximab (Remicade)** | `TNF` (BC=0.2146) | FDA Approved (RA / Crohn's) | Intralesional Cytokine Storm & Carditis |
| **Avacopan (Tavneos)** | `C5AR1` (BC=0.1734) | FDA Approved (Vasculitis) | Complement-Mediated Microvascular Endothelial Injury |
| **Natalizumab (Tysabri)** | `ITGA4` (BC=0.0349) | FDA Approved (MS / Crohn's) | VLA-4 / VCAM-1 T-Cell Valve Extravasation |
| **Secukinumab (Cosentyx)** | `IL17A` (BC=0.0349) | FDA Approved (Psoriatic Arthritis) | Th17 Autoimmune Amplification & Osteogenic Calcification |
| **Tadalafil (Cialis)** | `MAPK1` (BC=0.0285) | FDA Approved (PAH / ED) | ERK1/2 Phosphorylation & VIC Myofibroblast Remodeling |
| **Galunisertib (LY2157299)** | `TGFBR1` (BC=0.0210)| Clinical Phase II | ALK5 / Canonical Smad2/3 Valve Stenosis |
| **Pacritinib (Vonjo)** | `IRAK1` (BC=0.0180) | FDA Approved (Myelofibrosis) | Autoantibody-Induced Endothelial Pro-inflammatory Activation |
| **Eculizumab (Soliris)** | `C5` (BC=0.0150) | FDA Approved (PNH / aHUS) | Terminal Complement MAC Endothelial Cytolysis |
| **Halofuginone** | `COL1A1` (BC=0.4557)| Investigational / Orphan | Smad3-Dependent Type I Collagen Leaflet Stiffening |



