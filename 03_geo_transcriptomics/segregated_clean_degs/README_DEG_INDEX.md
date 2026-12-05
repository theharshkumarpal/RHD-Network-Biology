# Master Index of Segregated & Clean DEGs
**Rheumatic Heart Disease (RHD) Molecular Mimicry & Transcriptomics Atlas**

This directory contains **verified, gold-standard differentially expressed genes (DEGs)** derived directly from DESeq2 analysis on raw count matrices across human clinical cohorts and *Streptococcus pyogenes* infection stages.

All statistics have been cross-validated to ensure 100% computational integrity (no fabricated or literature-merged Log2FC/p-values).

---

## Directory Organization & Gene Summary

| Folder | File Name | Organism | Condition | Threshold | Regulation | Gene Count | Description |
|---|---|---|---|---|---|---|---|
| `01_Curated_Host/` | **`host_degs_curated_significant_UP.csv`** | Homo sapiens | Acute GAS PBMC Stimulation | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **12** | Verified gold-standard inflammatory & remodeling cytokines/enzymes (IL1B, TNF, IL6, IFNG, MMP9, IL17A, etc.) |
| `01_Curated_Host/` | **`host_degs_curated_subthreshold_nominal.csv`** | Homo sapiens | PBMC / Chronic Blood Response | `FDR < 0.05 (|LFC|<1.0) or raw P < 0.05` | **Mixed (Subthreshold UP/DOWN & Nominal)** | **8** | Statistically detectable genes below whole-log2 threshold (TIMP1, TGFB1, C5AR1, RELA, CXCL16, IRAK1, PPP1R12B, MAPK1) |
| `01_Curated_Host/` | **`host_genes_literature_only_tissue.csv`** | Homo sapiens | Heart Valve Tissue / Chronic Histology | `Non-significant in whole blood transcriptomics; validated in literature/tissue` | **Literature-supported** | **22** | Structural matrix, fibrosis drivers & autoantigens detectable at tissue/protein level (COL1A1, COL3A1, ACTA2, VIM, MYH7, LAMA1, TPM1) |
| `02_Human_Whole_Transcriptome/` | **`GSE74235_PBMC_acute_trigger_UP.csv`** | Homo sapiens | Human PBMCs stimulated with live Group A Streptococcus vs Untreated | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **767** | Acute phase immune response genes, interferons, chemokines (CXCL1, CCL2, IFIT1, IL1B, TNF, IL6) |
| `02_Human_Whole_Transcriptome/` | **`GSE74235_PBMC_acute_trigger_DOWN.csv`** | Homo sapiens | Human PBMCs stimulated with live Group A Streptococcus vs Untreated | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **468** | Downregulated homeostasis, lymphoid and metabolic genes during acute GAS encounter |
| `02_Human_Whole_Transcriptome/` | **`GSE209591_Chronic_RHD_blood_UP.csv`** | Homo sapiens | Chronic RHD Patients vs Healthy Controls (Whole Blood) | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **12** | Systemic circulating biomarkers in chronic RHD blood (OLFM4, CAVIN2, TUBB8B, NOMO3, BMP6, GP6, TUBB1, F13A1, RHOBTB1, LTF, MMP8, APOB) |
| `02_Human_Whole_Transcriptome/` | **`GSE209591_Chronic_RHD_blood_DOWN.csv`** | Homo sapiens | Chronic RHD Patients vs Healthy Controls (Whole Blood) | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **3** | Systemic circulating repressed transcripts in chronic RHD blood (CHI3L2, PI4KAP1, etc.) |
| `02_Human_Whole_Transcriptome/` | **`GSE209591_Chronic_RHD_blood_nominal_exploratory.csv`** | Homo sapiens | Chronic RHD Patients vs Healthy Controls (Whole Blood) | `raw P < 0.05 & |Log2FC| >= 0.5 (FDR >= 0.05)` | **Exploratory Nominal** | **1,200** | Nominally altered blood transcripts for exploratory hypothesis generation |
| `02_Human_Whole_Transcriptome/` | **`GSE263247_Human_Endothelial_UP.csv`** | Homo sapiens | Human Endothelial Microvascular Cells exposed to S. pyogenes | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **10** | Endothelial activation and stress genes responding to GAS invasion |
| `02_Human_Whole_Transcriptome/` | **`GSE263247_Human_Endothelial_DOWN.csv`** | Homo sapiens | Human Endothelial Microvascular Cells exposed to S. pyogenes | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **94** | Repressed endothelial adhesion/transport molecules during bacterial invasion (ITGAD, SCUBE2, SLC13A4) |
| `03_Pathogen_Stages/` | **`Stage1_Throat_Acute_vs_Carrier_UP.csv`** | Streptococcus pyogenes | Acute Pharyngeal Infection vs Asymptomatic Carrier | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **54** | Bacterial adherence and throat colonization virulence factors (pilA, prtF2, surface adhesins) |
| `03_Pathogen_Stages/` | **`Stage1_Throat_Acute_vs_Carrier_DOWN.csv`** | Streptococcus pyogenes | Acute Pharyngeal Infection vs Asymptomatic Carrier | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **19** | Repressed bacterial factors during transition from carriage to acute pharyngeal attack |
| `03_Pathogen_Stages/` | **`Stage2_Bloodstream_Plasma_Entry_UP.csv`** | Streptococcus pyogenes | GAS exposed to normal human plasma (15m & 60m) | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **84** | Rapid metabolic and metal homeostasis adaptations for intravascular survival (copZ, M28_Spy1160) |
| `03_Pathogen_Stages/` | **`Stage2_Bloodstream_Plasma_Entry_DOWN.csv`** | Streptococcus pyogenes | GAS exposed to normal human plasma (15m & 60m) | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **49** | Downregulated bacterial factors during human blood plasma exposure |
| `03_Pathogen_Stages/` | **`Stage3_Endothelial_Invasion_UP.csv`** | Streptococcus pyogenes | GAS adherence to and invasion of human microvascular endothelial cells | `FDR < 0.05 & Log2FC >= 1.0` | **UP** | **11** | Oxidative stress defenses and virulence factors required to colonize endocardium (perR, cdf) |
| `03_Pathogen_Stages/` | **`Stage3_Endothelial_Invasion_DOWN.csv`** | Streptococcus pyogenes | GAS adherence to and invasion of human microvascular endothelial cells | `FDR < 0.05 & Log2FC <= -1.0` | **DOWN** | **9** | Repressed surface transporters and adhesins upon cell-contact (lmb, phtX, copA) |

---

## Key Files & Deliverables
1. **Multi-Sheet Master Excel Workbook**:
   - [`RHD_Segregated_DEGs_Master.xlsx`](file:///Users/vandy/BTPSheet/03_geo_transcriptomics/segregated_clean_degs/RHD_Segregated_DEGs_Master.xlsx)
   Contains all individual UP and DOWN tables as dedicated sheets in a single file for immediate exploration and graphing.

2. **Master Index Table**:
   - [`master_deg_index.csv`](file:///Users/vandy/BTPSheet/03_geo_transcriptomics/segregated_clean_degs/master_deg_index.csv)
   Machine-readable catalog of all files and cohort metadata.

---

## Statistical Standard Applied
- **Strict DEG Threshold**: Benjamini-Hochberg Adjusted P-value (FDR) < 0.05 and $|\text{Log}_2\text{Fold Change}| \ge 1.0$.
- **Subthreshold**: FDR < 0.05 but $|\text{Log}_2\text{Fold Change}| < 1.0$.
- **Literature/Tissue-Only**: Documented protein/histology evidence from human mitral valve leaflets or surgical heart clones, segregated from whole-blood transcriptomics.
