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
│   ├── deseq2_deg_results/            # DESeq2 results (padj < 0.05 & |log2FC| >= 1)
│   │   ├── GSE74235_DESeq2_*              # Healthy PBMCs + heat-killed GAS vs untreated: 766 up, 466 down
│   │   ├── GSE209591_DESeq2_*             # Whole blood, RHD vs healthy (n=5 vs 2): 4 up, 36 down
│   │   ├── GSE209591_RHD_vs_ARF_*         # Whole blood, RHD vs ARF (n=5 vs 5): 396 up, 1,379 down
│   │   ├── GSE209591_RHD_vs_CHD_*         # Whole blood, RHD vs congenital heart disease: 1 up, 1 down
│   │   ├── GSE263247_*                    # Endothelial dual RNA-seq (WT vs ΔperR; infected vs mock)
│   │   ├── GSE309825_*                    # GAS in throat swabs, acute vs carrier: 0 DEGs
│   │   ├── GSE138408_*                    # M28 WT vs ΔRD2 in human plasma (authors' statistics)
│   │   ├── sensitivity_checks.csv         # How DEG counts change under alternative models
│   │   ├── deg_encoded_proteins.csv       # Host DEGs mapped to UniProt (1,241 rows)
│   │   └── deg_top_candidate_proteins.csv # Network / strongly changed / candidate subset (430 rows)
│   ├── segregated_clean_degs/         # DEG tables split by dataset, comparison and direction
│   ├── README_DATA_QUALITY_ASSESSMENT.md # Corrections made and caveats for each dataset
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
pip install -r requirements.txt

# Differential expression (run in this order)
python3 07_scripts/run_deseq2_analysis.py                  # GSE74235, GSE209591
python3 07_scripts/run_deseq2_spyogenes_endothelial.py     # GSE263247
python3 07_scripts/run_deseq2_other_spyogenes_datasets.py  # GSE309825, GSE138408
python3 07_scripts/process_geo_transcriptomics.py          # GSE209591 summary table
python3 07_scripts/map_degs_to_proteins.py
python3 07_scripts/map_spyogenes_degs_to_proteins.py
python3 07_scripts/map_all_spyogenes_datasets_proteins.py
python3 07_scripts/build_geo_expression_dataset.py         # also updates network node expression columns
python3 07_scripts/export_segregated_degs.py
python3 07_scripts/generate_all_publication_plots.py
python3 07_scripts/sensitivity_checks.py

# Network topology
python3 07_scripts/analyze_network.py
```

On Windows, clone to a short path (for example `C:hd`): some file paths in this
repository are long enough to hit the 260-character limit.

## Evidence-weighted network (`08_evidence_network/`)
Rebuilt from data by fixed rules: unbiased sequence screen with a shuffle null, curated experimental mimicry
edges, STRING bridges to GWAS / literature / blood-DEG disease genes, GTEx tissue expression, UniProt localisation,
per-node evidence scores, degree-matched proximity test and weight-sensitivity analysis. Read
`08_evidence_network/README.md` for the results and their limits (the sequence screen did not recover the
experimental mimics; targets are not significantly closer to disease genes than chance).
Run: `screen_mimicry_unbiased.py`, `fetch_gwas_rhd_associations.py`, `fetch_gtex_cardiac_expression.py`,
`fetch_uniprot_localization.py`, `build_evidence_network.py`, `plot_evidence_network.py`.
