# RHD Molecular Mimicry Systems Biology & Transcriptomics Atlas
**BTP (Bachelor Thesis Project) — Multi-Scale Network & Multi-Omics Repository**

---

## 📁 Repository Directory Structure

This project has been reorganized into clean, thematic folders categorizing data, networks, algorithms, and transcriptomics:

```
BTPSheet/
│
├── 📁 01_cytoscape_network/            # Primary Cytoscape Network & Visualization
│   ├── network_nodes.csv              # Curated 82-node network table (4 tiers)
│   ├── network_edges.csv              # Curated 142 validated molecular interactions
│   ├── network_node_metrics.csv       # Topological centralities (Degree, Betweenness, PageRank)
│   ├── network_summary_metrics.json   # Graph density, diameter, and clustering coefficients
│   ├── network_nodes_expanded.csv     # Multi-scale 124-node expanded interactome
│   ├── network_edges_expanded.csv     # Multi-scale expanded edge table
│   ├── rhd_network_style.xml          # Cytoscape VizMap 3.0 visual style specification
│   ├── rhd_pathway_style.xml          # Cytoscape style for directional pathway traces
│   ├── rhd_network_explorer.html      # Interactive zero-install Cytoscape.js web browser
│   └── CYTOSCAPE_USER_GUIDE.md        # Step-by-step import & visualization instructions
│
├── 📁 02_pathway_subnetworks/          # Disease Axis & Module Subnetworks
│   ├── subnetwork_myocarditis_*.csv   # Myocarditis & Sarcomeric Contractile Axis
│   ├── subnetwork_valvulitis_*.csv    # Valvulitis, Endothelium & Fibrotic Axis
│   ├── subnetwork_chorea_*.csv        # Sydenham Chorea & Basal Ganglia Axis
│   ├── subnetwork_molecular_bipartite_*.csv # Pure Foreign-Host Cross-Reactivity Graph
│   ├── subnetwork_path_*.csv          # Mechanistic signal cascade sub-graphs
│   └── disease_pathway_traces.csv     # End-to-end paths from GAS triggers to lesions
│
├── 📁 03_geo_transcriptomics/          # RNA-seq Transcriptomics & DEG Analysis
│   ├── raw_geo_datasets/              # Raw data from NCBI GEO (GSE209591, GSE74235, etc.)
│   ├── deseq2_deg_results/            # Gold-standard DESeq2 differential expression results
│   │   ├── GSE74235_DESeq2_significant_degs.csv  # 1,235 significant DEGs in Strep infection
│   │   ├── GSE74235_DESeq2_volcano_plot.png      # Volcano plot of Strep immune surge
│   │   ├── GSE209591_DESeq2_significant_degs.csv # 1,215 altered genes in chronic RHD
│   │   ├── GSE209591_DESeq2_volcano_plot.png     # Volcano plot of chronic RHD targets
│   │   ├── deg_encoded_proteins.csv              # All DEGs mapped to UniProt IDs & proteins
│   │   └── deg_top_candidate_proteins.csv        # Curated top candidate targets (406 rows)
│   └── geo_rhd_whole_transcriptome_degs.csv      # Whole-blood transcriptomic summary
│
├── 📁 04_sequence_structural_mimicry/  # Sequence Alignments & AlphaFold 3D Structures
│   ├── gas_sf370_proteome.fasta       # Complete Streptococcus pyogenes SF370 proteome
│   ├── human_reference_proteome.fasta # Canonical Swiss-Prot human proteome (20,414 proteins)
│   ├── rhd_sequences.fasta            # Curated peptide sequences for mimicry pairs
│   ├── proteome_wide_kmer_mimicry_screen.csv # 100% Proteome k-mer mimicry screen (266 MB)
│   ├── structural_mimicry_3d.csv      # AlphaFold 3D TM-scores & RMSD alignments
│   ├── sequence_mimicry_alignments_3d.csv   # Combined sequence & structural evidence
│   └── iedb_gas_m5_epitopes.csv       # IEDB experimentally validated GAS epitopes
│
├── 📁 05_ppi_interactome/              # STRING DB v12.0 Human Interactome
│   ├── 9606.protein.info.v12.0.txt.gz # STRING protein metadata
│   ├── 9606.protein.links.v12.0.txt.gz# Complete human interactome links
│   ├── string_v12_human_interactome_high_confidence.csv.gz # Score >= 700 PPIs
│   ├── ppi_signaling_nodes.csv        # Signaling cascade nodes
│   └── ppi_signaling_edges.csv        # Intermediate signaling interactions
│
├── 📁 06_literature_evidence/          # Literature Curation & MeSH Text Mining
│   ├── rhd_molecular_mimicry_evidence_atlas.xlsx # Consolidated multi-sheet Excel atlas
│   ├── mesh_rhd_literature_evidence.csv         # MeSH literature search matches
│   ├── molecular_mimicry_evidence_classification.csv # Stratified evidence levels
│   └── paper_index.csv                          # Primary literature references
│
└── 📁 07_scripts/                      # Reproducible Python Execution Pipelines
    ├── paths_config.py                # Centralized path configuration module
    ├── run_deseq2_analysis.py         # DESeq2 Negative Binomial GLM pipeline
    ├── map_degs_to_proteins.py        # Maps DESeq2 DEGs to UniProt IDs & structures
    ├── download_geo_deg_datasets.py   # NCBI GEO automatic dataset downloader
    ├── build_cytoscape_network.py     # Generates primary Cytoscape network tables
    ├── analyze_network.py             # NetworkX topological centrality calculator
    ├── generate_subnetworks.py        # Extracts axis-specific subgraphs
    ├── screen_full_pathogen_mimicry.py# Multi-core proteome-wide k-mer screen
    ├── compute_3d_structural_mimicry.py# Computes TM-scores & AlphaFold alignments
    └── fetch_string_ppi_cascades.py   # Fetches STRING v12 signaling interactors
```

---

## 🚀 Quick Execution Guide

All analysis scripts can be executed directly from the project root or from `07_scripts/`:

```bash
# 1. Run DESeq2 Differential Expression Analysis:
python3 07_scripts/run_deseq2_analysis.py

# 2. Map DEGs to Human Proteins and Generate Volcano Plots:
python3 07_scripts/map_degs_to_proteins.py

# 3. Calculate Network Topologies & Centralities:
python3 07_scripts/analyze_network.py
```
