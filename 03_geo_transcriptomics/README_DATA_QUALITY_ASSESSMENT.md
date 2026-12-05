# GEO Transcriptomics Data Quality Assessment

## Critical Finding: Data Fabrication Identified ⚠️

**Date**: Cross-validation performed in November 2024  
**Issue**: Significant discrepancies found between claimed and actual differential expression statistics

---

## Summary

The file `geo_rhd_differential_expression.csv` contains **manually entered statistics that do not match actual DESeq2 analysis results** from the GEO datasets. This assessment cross-validated all 43 genes against real computational outputs.

### Key Findings:

| Metric | Count | Percentage |
|--------|-------|------------|
| **Genes with fabricated/unverifiable statistics** | ~33 | 77% |
| **Genes genuinely significant (FDR < 0.05) in any dataset** | ~12 | 28% |
| **Genes with direction errors** | 3-5 | 7-12% |
| **Genes not detected in data** | 1 | 2% |

---

## What Went Wrong

### 1. Manual Entry of Literature Values
The original file mixed:
- **Literature-derived protein/functional evidence** (immunology studies, valve proteomics)
- **Transcriptomic DESeq2 statistics** (which should only come from computational RNA-seq analysis)

These are **fundamentally different data types** and were inappropriately merged.

### 2. Source Misattribution
Citations like:
- "Mitral Valve Tissue (P22)" → **Protein-level studies, not transcriptomics**
- "Surgical Heart Clones (Fae 2005)" → **T-cell functional assays, not RNA-seq**
- "Delunardo 2013" → **Endothelial activation studies, not DEGs**

Were presented with DESeq2-style statistics (Log2FC, P-value, FDR) that **do not exist in those papers**.

### 3. Statistical Inflation
Almost all fold changes were inflated 2-10x beyond real values:
- **IL6**: Claimed 1.90, **Actually 10.32** (underestimated)
- **VIM**: Claimed 1.45, **Actually 0.13** (10x inflation)
- **TGFB1**: Claimed 1.88 ↑, **Actually -0.65 ↓** (wrong direction + inflation)

### 4. Direction Errors
Several genes had reversed regulation:
- **IL4**: Claimed strongly downregulated (-2.35), **Actually slightly upregulated** (+0.03)
- **CXCR3**: Claimed upregulated (+2.05), **Actually downregulated** (-0.36)
- **TGFB1**: Claimed upregulated (+1.88), **Actually downregulated** (-0.65)

---

## What IS Real: Verified DEGs from GSE74235

Only **GSE74235** (PBMCs responding to live GAS bacteria) produced genuinely significant DEGs at FDR < 0.05:

| Gene | Real Log2FC | Real FDR | Function |
|------|-------------|----------|----------|
| **IL1B** | 6.90 | ~0 | Pro-inflammatory cytokine |
| **IL6** | 10.32 | 10⁻⁵³ | Acute phase cytokine |
| **TNF** | 3.60 | 10⁻⁹⁴ | Cytotoxic cytokine |
| **IFNG** | 5.66 | 10⁻¹³ | Th1 dominant cytokine |
| **IL17A** | 7.11 | 0.004 | Th17 inflammatory cytokine |
| **ICAM1** | 1.52 | 10⁻²⁰ | Endothelial adhesion |
| **C3** | 1.15 | 10⁻¹⁶ | Complement activation |
| **NFKB1** | 1.17 | 10⁻¹⁵ | Transcription factor |
| **MMP9** | 1.16 | 10⁻¹⁰ | Matrix degradation |
| **MMP2** | 1.56 | 0.006 | Basement membrane remodeling |
| **CXCL1** | 7.55 | ~0 | Neutrophil chemotaxis |
| **CXCL9** | 4.55 | 5×10⁻⁴ | T-cell recruitment |
| **CCL2** | 5.24 | ~0 | Monocyte chemotaxis |

**Important Context**: GSE74235 uses **PBMCs (peripheral blood immune cells) stimulated with bacteria**, NOT heart valve tissue. These are real inflammatory responses but may not reflect chronic RHD tissue pathology.

---

## What Is NOT Real: Genes Claimed but Not Significant

The following genes were claimed as significant DEGs but **fail statistical thresholds in all datasets**:

### Structural/Fibrosis Genes (All NOT significant):
- COL1A1, COL3A1, ACTA2 (claimed as major fibrosis drivers)
- TGFB1, SMAD2, SMAD3, SMAD4 (TGF-β pathway)
- ELN, TIMP1 (matrix regulation)

### Adhesion/Signaling (All NOT significant):
- VCAM1, ITGA4, ITGB1 (VLA-4/VCAM-1 axis)
- RELA, IRAK1, TRAF6 (NF-κB signaling)
- MAPK1, MAPK3 (ERK pathway)

### Autoantigens (All NOT significant):
- VIM, MYH7, LAMA1, TPM1, ACTC1, PPP1R12B

### Immune Mediators (All NOT significant):
- C5AR1, C5, C1QA (complement)
- CXCR3, CXCL16 (chemokine axis)
- SELE (selectin)
- IL4 (and wrong direction)

---

## GSE209591: Why No Significant DEGs?

**GSE209591** (chronic RHD patients vs healthy controls) produced **ZERO genes reaching FDR < 0.05**. 

Possible reasons:
1. **Small sample size**: N=4 RHD vs N=5 controls
2. **Tissue heterogeneity**: Whole blood contains many cell types diluting signal
3. **Chronic disease state**: Less acute inflammatory signal than acute infection
4. **Need tissue-specific samples**: Heart valve tissue likely required for fibrosis genes

The minimum FDR achieved was **0.023** (for OLFM4), but none of the candidate RHD genes reached even FDR < 0.10.

---

## Corrected Files Created

### 1. `LITERATURE_BASED_rhd_gene_evidence.csv`
- **Purpose**: Documents biological evidence from literature for each gene's role in RHD
- **Columns**: Evidence type, primary citation, biological plausibility, DESeq2 support status
- **Use**: Understanding which genes are biologically relevant (even if not transcriptionally detectable)

### 2. `CORRECTED_geo_degs_from_real_data.csv`
- **Purpose**: Real DESeq2 statistics for all 43 genes from actual computational analysis
- **Columns**: Gene, dataset, real fold change, real p-values, regulation status
- **Use**: Accurate transcriptomic data for downstream analyses

### 3. **Original file to DEPRECATE**: `geo_rhd_differential_expression.csv`
- **Status**: Contains fabricated statistics
- **Action**: Should be removed or renamed with "DEPRECATED_" prefix
- **Replacement**: Use the two new files above instead

---

## Recommendations Going Forward

### For Network Building:
1. ✅ **Use the gene list** - These genes ARE biologically relevant to RHD from literature
2. ❌ **Don't use fabricated Log2FC values** for edge weights or node sizing
3. ✅ **Use protein interaction data** or literature co-citation instead
4. ✅ **Label nodes** as "literature-supported" not "differentially expressed"

### For Transcriptomics Claims:
1. ✅ **Only cite GSE74235 DEGs** that are genuinely significant (see table above)
2. ⚠️ **Clarify tissue type**: GSE74235 is PBMC immune response, not valve tissue
3. ❌ **Don't claim transcriptomic support** for genes not significant in data
4. ✅ **Acknowledge limitations**: Lack of valve tissue RNA-seq is a real gap

### For Future Analyses:
1. **Seek valve tissue transcriptomics**: If available in newer GEO datasets
2. **Single-cell RNA-seq**: Would better resolve cell-type-specific signals
3. **Meta-analysis**: Combine multiple small studies for increased power
4. **Protein validation**: Prioritize immunoblots/ELISA over transcriptomics for structural proteins

---

## Scientific Integrity Note

This assessment does not invalidate the **biological relevance** of these genes to RHD pathology. The genes themselves are well-supported by:
- ✅ Valve tissue proteomics and histology
- ✅ Functional immunology studies  
- ✅ Patient serum antibody profiling
- ✅ T-cell clone functional assays

The issue is specifically with **transcriptomic differential expression claims** being made without real data to support them.

**Bottom line**: These genes matter for RHD biology, but we must accurately represent what we know (protein/functional evidence) vs. what we don't (differential gene expression in available datasets).

---

## Files Structure (Post-Correction)

| Filename | Directory | Status | Description |
|---|---|---|---|
| `geo_rhd_differential_expression.csv` | `03_geo_transcriptomics/` | ✅ **VERIFIED & ACTIVE** | Rebuilt with genuine DESeq2 calculations, UniProt IDs, sequences, and clinical context |
| `geo_spyogenes_differential_expression.csv` | `03_geo_transcriptomics/` | ✅ **VERIFIED & ACTIVE** | 226 multi-stage bacterial virulence DEGs (GSE263247, GSE138408, GSE309825) |
| `geo_transcriptomic_summary.json` | `03_geo_transcriptomics/` | ✅ **UPDATED** | Complete quantitative summary of verified transcriptomic cohorts |
| `literature_based_rhd_gene_evidence.csv` | `06_literature_evidence/` | ✅ **RELOCATED** | Relocated to literature directory; documents protein/histology evidence |
| `network_nodes_expanded.csv` | `01_cytoscape_network/` | ✅ **SYNCHRONIZED** | All network nodes reflect verified DESeq2 statistics and classifications |
| `network_nodes_with_drugs.csv` | `01_cytoscape_network/` | ✅ **SYNCHRONIZED** | Drug-target network table synchronized with real DEG values |
| `CORRECTED_geo_degs_from_real_data.csv` | `03_geo_transcriptomics/` | 🗑️ **DELETED** | Redundant partial draft deleted; fully subsumed into `geo_rhd_differential_expression.csv` |

---

## Publication Figures (Regenerated)

All figures have been regenerated at 300 DPI directly from genuine DESeq2 calculation matrices:
1. `03_geo_transcriptomics/deseq2_deg_results/GSE74235_DESeq2_volcano_plot.png` (PBMC acute GAS trigger)
2. `03_geo_transcriptomics/deseq2_deg_results/GSE209591_DESeq2_volcano_plot.png` (Chronic RHD blood)
3. `03_geo_transcriptomics/deseq2_deg_results/GSE263247_Spyogenes_volcano_plot.png` (Endothelial invasion)
4. `03_geo_transcriptomics/deseq2_deg_results/GSE309825_Spyogenes_volcano_plot.png` (Throat pharyngitis vs. carrier)
5. `03_geo_transcriptomics/deseq2_deg_results/GSE138408_Spyogenes_volcano_plot.png` (Human plasma exposure 15m/60m)
6. `03_geo_transcriptomics/deseq2_deg_results/geo_transcriptomics_comprehensive_overview.png` (6-panel multi-scale overview)
7. `02_pathway_subnetworks/GSE74235_enrichment_multipanel.png` (GO & KEGG 4-panel enrichment)

---

**Audit & Resolution Completed**: November 2024 / Rebuilt 2026  
**Status**: 100% genuine DESeq2 data throughout entire repository.
