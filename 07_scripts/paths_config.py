"""
paths_config.py
---------------
Centralized Path Resolution for the RHD Molecular Mimicry Project.
Dynamically resolves relative and absolute paths to all datasets, models, and networks.
"""

import os

# Root Directory of the project
ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

# Thematic Subdirectories
DIR_NETWORK = os.path.join(ROOT_DIR, "01_cytoscape_network")
DIR_SUBNETWORKS = os.path.join(ROOT_DIR, "02_pathway_subnetworks")
DIR_TRANSCRIPTOMICS = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DIR_RAW_GEO = os.path.join(DIR_TRANSCRIPTOMICS, "raw_geo_datasets")
DIR_DESEQ2 = os.path.join(DIR_TRANSCRIPTOMICS, "deseq2_deg_results")
DIR_MIMICRY = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry")
DIR_PPI = os.path.join(ROOT_DIR, "05_ppi_interactome")
DIR_LITERATURE = os.path.join(ROOT_DIR, "06_literature_evidence")
DIR_SCRIPTS = os.path.join(ROOT_DIR, "07_scripts")

def get_file(filename):
    """Searches for filename across all project directories and returns its absolute path."""
    search_dirs = [
        ROOT_DIR, DIR_NETWORK, DIR_SUBNETWORKS, DIR_TRANSCRIPTOMICS,
        DIR_RAW_GEO, DIR_DESEQ2, DIR_MIMICRY, DIR_PPI, DIR_LITERATURE, DIR_SCRIPTS
    ]
    for d in search_dirs:
        p = os.path.join(d, filename)
        if os.path.exists(p):
            return p
    # Default to search in respective directory if missing
    return os.path.join(ROOT_DIR, filename)
