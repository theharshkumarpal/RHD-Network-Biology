# Analysis log: DEG review, corrections and evidence-weighted network

Summary of the review and rebuild done in December 2026 on branch `fix/deg-analysis-corrections`.
It is a summary of the work and the questions discussed, not a verbatim transcript.

Thesis topic: *Evidence-Weighted, Population-Stratified Host-Pathogen Molecular Mimicry on Rheumatic Heart Disease*.
The population (HLA) layer has not been started.

---

## 1. DEG review and corrections (commit 1e01708)

DEG rule everywhere: padj (Benjamini-Hochberg) < 0.05 and |log2FC| >= 1. Method: PyDESeq2 0.7.0.

| Problem found | Fix |
|---|---|
| GSE209591: the CHD (congenital heart disease) patients N7-N13 were used as "healthy controls"; the real healthy controls P1, P2 were unused; RHD sample A5 was dropped and also put in ARF | Groups now follow GEO: RHD = A5, C39, C41, C42, C44; ARF = A8, A9, A11, A12, A13; CHD = N7, N8, N9, N12, N13; Healthy = P1, P2. One 4-group model, three contrasts |
| "1,215 altered genes" used raw P < 0.05 and |log2FC| >= 0.5; volcano plot used raw P | Calls and plots use padj |
| GSE138408 (S. pyogenes) direction reversed: authors' column is mutant/WT | Converted to log2(WT / dRD2) |
| GSE309825 mixed throat swabs with lab-grown isolates (20 of 21 cultures were acute cases) and repeat swabs per child | Swabs only, one per child, `~ platform + condition`; 73 DEGs became 0 |
| GSE263247 ignored the paired replicate sets | Design `~ batch + condition` |
| S. pyogenes datasets presented as infection "stages" | Relabelled as the real comparisons (WT vs mutant, acute vs carrier) |
| Per-gene "best dataset" picked the smallest p-value; GSE74235 labelled "Upregulated in RHD" | Separate columns per dataset |
| Hand-typed counts in figures and READMEs (e.g. "1,061 up" for GSE74235, really 766) | Counts computed from result files |

Results after correction (up / down, "up" = higher in the first group named):

| Dataset and comparison | DEGs |
|---|---|
| GSE74235, healthy PBMC + heat-killed GAS vs untreated | 766 / 466 |
| GSE209591, RHD vs healthy | 4 / 36 |
| GSE209591, RHD vs ARF | 396 / 1,379 |
| GSE209591, RHD vs CHD | 1 / 1 |
| GSE263247, endothelial GAS vs mock | 9 / 49 |
| GSE263247, S. pyogenes WT vs dPerR | 12 / 7 |
| GSE309825, acute vs carrier swabs | 0 / 0 |
| GSE138408, WT vs dRD2 at 15 / 60 min | 49 / 86 and 22 / 51 |

Sensitivity (`deseq2_deg_results/sensitivity_checks.csv`): RHD vs healthy gives 40 DEGs in the 4-group model and 186 in a
two-group model; RHD vs ARF drops from 1,578 to 272 without samples A11 and A13. The top RHD-vs-healthy hit (C4A, log2FC about 27)
is an artefact: zero reads in both healthy samples.

Other points settled:
- Python (PyDESeq2) is adequate for the RNA-seq data. R is not installed. GSE130033 is a microarray and needs limma (R) or InMoose (Python); it is optional and has not been analysed.
- GSE74235 contains no RHD patients; it shows the response of healthy cells to heat-killed GAS.
- Both human and bacterial DEGs were calculated (bacterial from the five S. pyogenes datasets above).

## 2. Downstream re-run (commit d28222a)

Re-ran the STRING, MeSH literature, network integration, drug layer, expression annotation, pathway tracing and network metrics scripts.
Network structure did not change (it is built from curated interactions and STRING, not expression). Two bugs fixed:
- Nodes that were never measured or could not be tested by DESeq2 carried placeholder log2FC 0 / P 1. They are now empty and marked "Not evaluated".
- `trace_disease_pathways.py` wrote its six subnetwork files to the repo root instead of `02_pathway_subnetworks/`.

## 3. The old network and why it was replaced

The old network (124 nodes, `01_cytoscape_network/`) is hand-curated: not reproducible, mixes proteins with diseases, cell types and
HLA alleles in one graph, and its metrics are not interpretable. The old "proteome-wide" mimicry screen only indexed about 550
human proteins chosen beforehand, had no null model, and its "Gold_Standard_Verified" flag only checked whether one peptide overlapped a published epitope.
The old network is kept as a summary of known biology.

## 4. The new evidence-weighted network (commit d9ac5f3, `08_evidence_network/`)

Pipeline, in order: `screen_mimicry_unbiased.py`, `fetch_gwas_rhd_associations.py`, `fetch_gtex_cardiac_expression.py`,
`fetch_uniprot_localization.py`, `build_evidence_network.py`, `plot_evidence_network.py`.

- **Screen:** every S. pyogenes protein against all 20,414 human proteins (shared 5-mer seed, BLOSUM62 extension), with global and
  block-shuffle nulls for an empirical FDR; low-complexity and P-loop hits flagged.
- **Disease genes (80):** GWAS Catalog, curated literature, RHD blood DEGs.
- **Nodes:** 89 human proteins and 8 S. pyogenes molecules; 728 STRING edges (>= 700), 6 curated experimental mimicry edges, 4 screen-only edges (weight capped at 0.30).
- **Node evidence score (0-1):** mimicry 0.25, immunology 0.20, network 0.15, tissue expression 0.10, blood DEG call 0.10, GAS-trigger response 0.10, genetics 0.10.
  Genes that cannot be measured (cardiac genes in blood) are left out of the denominator, not scored 0.

### Results, including the negative ones
- The sequence screen does **not** recover the experimentally supported pairs: M5 vs MYH7 FDR 0.73; SpeB vs vimentin FDR 0.95; DnaK vs vimentin shares no pentapeptide.
  Most pairs at FDR <= 0.05 are conserved enzyme or ABC/P-loop families.
- Mimicry targets are **not** significantly closer to disease genes than degree-matched random sets (curated n = 4: z = -1.4, p = 0.18; with autoantigens n = 9: p = 0.12; screen targets p = 0.57). Low power.
- Rankings depend on the weights: median Spearman 0.73 against random weights; MYH7 stays in the top 10 in 96% of draws.

### Problems found in the data
- The file `gas_sf370_proteome.fasta` contains one *Staphylococcus aureus* protein (protein A, P02976), which the repo labels as M6. Excluded from the screen. The M6 UniProt accession is unverified.
- LAMA1 is barely expressed in heart or vessel (GTEx 0.4 TPM); the laminin in the literature probably refers to another chain (LAMA2, 4 or 5).
- The 3D structure columns in `04_sequence_structural_mimicry` were not used because their origin could not be verified.

## 5. What this means for the thesis

- **Is there no molecular mimicry?** The results do not say that. They say a linear sequence screen is too insensitive to show it. The known mimics (M5-myosin, SpeB/DnaK-vimentin, GlcNAc-myosin/laminin) rest on coiled-coil structure, short epitopes and antibody/T-cell experiments.
- **Can mimicry be proven computationally?** No. Proof needs cross-reactivity, specificity (epitope mutation), patient relevance and causality (animal transfer or immunisation). A computational thesis can grade the evidence per pair and say what experiment would settle it.
- **Role of DEGs:** supporting evidence only. They show the host response to the trigger (GSE74235), differences in patients (GSE209591) and which targets can be measured. They cannot show that a pair is a mimic, and the RHD datasets are small (2 healthy controls).
- **Is the topic justified?** Yes, framed as evidence synthesis, not discovery. The population (HLA) layer is the most original part and is still missing.
- **Suggested next steps:** overlap of screen hits with IEDB epitopes; HLA-DR53/DR7 binding prediction (e.g. NetMHCIIpan); AlphaFold comparison of shared regions;
  HLA allele frequencies by population; an evidence-level column per pair (sequence, in vitro cross-reactivity, human patient data, animal causality); optional GSE130033 analysis.

## 6. Open items
- The branch has not been pushed: the saved GitHub account (`ikp69`) has no write access to `theharshkumarpal/RHD-Network-Biology` (HTTP 403).
  Options discussed: collaborator invite (affects only this repository), fork and pull request, a private repo, or a git bundle.
- Audit of the strain mismatch: the mimicry screen uses SF370 (M1) plus M5; the network was built around M5; expression data come from NZ131 (M49), MGAS6180 (M28) and clinical isolates.
