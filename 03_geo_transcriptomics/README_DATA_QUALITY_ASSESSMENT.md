# GEO Transcriptomics: Data Quality Assessment

This file records how each dataset is analysed, what was corrected in December 2026,
and the caveats to state when the results are used. All numbers below come from
the current scripts in `07_scripts/` (see the run order in the main README).

DEG rule throughout: **padj (Benjamini-Hochberg) < 0.05 and |log2FC| >= 1**.
Genes with P < 0.05 but padj >= 0.05 are labelled `NOMINAL` and are exploratory only.

---

## Results at a glance

| Dataset | What is compared | Method | DEGs (up / down) |
|---|---|---|---|
| GSE74235 | Healthy-donor PBMCs: heat-killed GAS vs untreated, 24 h (3 donors, paired) | DESeq2 `~ patient + condition` | 766 / 466 |
| GSE209591 | Whole blood: RHD (5) vs healthy (2) | DESeq2, one 4-group model | 4 / 36 |
| GSE209591 | Whole blood: RHD (5) vs acute rheumatic fever (5) | same model | 396 / 1,379 |
| GSE209591 | Whole blood: RHD (5) vs congenital heart disease (5) | same model | 1 / 1 |
| GSE263247 | Endothelial cells: GAS-infected vs mock (4 paired sets) | DESeq2 `~ batch + condition` | 9 / 49 |
| GSE263247 | S. pyogenes NZ131: WT vs ΔperR, both infecting endothelial cells | DESeq2 `~ batch + condition` | 12 / 7 |
| GSE309825 | GAS in throat swabs: acute (28) vs carrier (6), one swab per child | DESeq2 `~ platform + condition` | 0 / 0 |
| GSE138408 | M28 WT vs ΔRD2, both in human plasma, 15 min | Authors' Kal's Z-test (FDR) | 49 / 86 |
| GSE138408 | same, 60 min | Authors' Kal's Z-test (FDR) | 22 / 51 |

"Up" means higher in the first group named in the comparison.

---

## Corrections made (December 2026)

1. **GSE209591 sample groups.** The GEO series matrix lists RHD = A5, C39, C41, C42, C44;
   ARF = A8, A9, A11, A12, A13; CHD (congenital heart disease) = N7, N8, N9, N12, N13;
   Healthy = P1, P2. The earlier analysis used the CHD patients as "healthy controls",
   left out the real healthy controls, and dropped RHD sample A5 without a reason
   (A5 is not an outlier). `process_geo_transcriptomics.py` also put A5 in the ARF group
   and called P1/P2 "post-treatment". All of this is fixed; the former "RHD vs normal"
   result was really RHD vs CHD.
2. **GSE209591 thresholds.** The earlier "1,215 altered genes" used raw P < 0.05 and
   |log2FC| >= 0.5 with no multiple-testing correction, and the volcano plot used raw P.
   DEG calls and plots now use padj.
3. **GSE138408 direction.** The authors' fold-change column is "M28ΔRD2 vs MGAS6180"
   (mutant / WT). The earlier script labelled positive values "up in WT", so every
   up/down call was reversed. Values are now converted to log2(WT / ΔRD2).
4. **GSE309825 confounding.** The series mixes throat swabs with isolates re-grown in lab
   broth; 20 of 21 lab cultures were acute cases, so disease state and growth condition
   were confounded, and several children contributed two swabs. Analysis now uses swabs
   only, one per child, with sequencing platform as a covariate. The earlier 73 DEGs came
   from the confounded design; with it removed no gene passes the DEG rule.
5. **GSE263247 pairing.** Each replicate set (0110-0113) has one mock, one WT and one
   ΔperR sample; the model now includes this batch term.
6. **Labels.** The S. pyogenes datasets were presented as infection "stages" (throat,
   bloodstream entry, endothelial invasion). GSE138408 and GSE263247 compare wild type
   with a deletion mutant under one condition, and GSE309825 compares acute with carrier
   isolates; none compares stages. Files and columns now describe the actual comparison.
   GSE74235 used heat-killed, not live, GAS.
7. **No per-gene "best dataset".** `build_geo_expression_dataset.py` used to pick, for each
   gene, whichever dataset gave the smallest p-value, and labelled GSE74235 results
   "Upregulated in RHD". Each dataset now has its own columns. Network nodes carry the
   GSE74235 values (a fixed rule) plus the RHD-vs-healthy values in `RHD_Blood_*` columns.
8. **Hardcoded numbers removed.** Figure legends and README tables were partly typed by
   hand (e.g. "UP (1,061) / DOWN (174)" for GSE74235, which is really 766 / 466). All
   counts are now computed from the result files.

---

## Caveats to state in the thesis

- **GSE74235 has no RHD patients.** It shows the acute response of healthy immune cells
  to GAS, the trigger of rheumatic fever, not RHD itself.
- **RHD vs healthy rests on two controls.** DEG counts change a lot with the model
  (40 in the 4-group model, 186 in a two-group model; `sensitivity_checks.csv`). The top
  hit, C4A (log2FC about 27), is an artefact: both healthy samples have zero reads, and
  counts swing from 0 to about 2,700 across the other groups, as expected for reads shared
  between the near-identical C4A and C4B genes.
- **RHD vs ARF is driven largely by two ARF samples.** A11 and A13 have the lowest
  correlation with the other samples; in a two-group RHD-vs-ARF model DEGs drop from 1,578 to 272 without them.
- **Cardiac and matrix autoantigens are not measurable in blood.** MYH7, MYH6, ACTC1,
  COL3A1 have near-zero counts and are filtered or have padj = NA. Their role in RHD rests
  on protein, histology and immunology literature (`06_literature_evidence/`), not on
  these transcriptomes.
- **GSE138408 statistics are the authors'**, not DESeq2, because no count matrix was
  deposited.
- **Strains differ.** Pathogen data come from NZ131 (M49), MGAS6180 (M28) and clinical
  isolates; the mimicry screen uses SF370 (M1) and the network is built around M5. Say
  how genes were matched across strains, or state this as a limitation.
- **perR** appears as a top "higher in WT" gene in GSE263247 only because it is deleted in
  the mutant.

---

## Earlier audit (November 2024)

An earlier version of `geo_rhd_differential_expression.csv` contained hand-entered
statistics that did not match any DESeq2 output (inflated fold changes, reversed
directions, literature values presented as RNA-seq results). That file was rebuilt from
DESeq2 output, and the literature evidence moved to
`06_literature_evidence/literature_based_rhd_gene_evidence.csv`. The rule from that
audit still applies: do not present literature-supported genes as differentially
expressed unless a dataset above supports it.
