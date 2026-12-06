# Evidence-weighted host-pathogen mimicry network

Built by `07_scripts/build_evidence_network.py` by fixed rules. The older hand-curated network in
`01_cytoscape_network/` is kept as a summary of known biology; this one is the reproducible,
testable network.

## What it contains
- **S. pyogenes molecules** with a mimicry edge (diamonds).
- **Human mimicry targets and autoantigens**, **disease genes** (GWAS + curated literature + RHD blood DEGs)
  and **bridge proteins** from STRING (combined score >= 700) that link them.
- **Mimicry edges**: *curated* (experimental cross-reactivity, `06_literature_evidence/curated_mimicry_edges.csv`)
  and *screen* (unbiased sequence screen, capped at 0.30 because the screen did not recover the experimental pairs).
- **Evidence score** per node, 0 to 1: mimicry 0.25, immunology 0.20, network proximity 0.15, tissue expression 0.10,
  blood DEG call 0.10, GAS-trigger response 0.10, genetics 0.10. Genes that cannot be measured (cardiac genes in blood)
  are left out of the denominator instead of scored 0.

Files: `network_nodes.csv`, `network_edges.csv` (import into Cytoscape), `network_summary.json`,
`weight_sensitivity.csv`, `evidence_network.png`.

## Run order
`run_deseq2_analysis.py` > `process_geo_transcriptomics.py` > `screen_mimicry_unbiased.py` >
`fetch_gwas_rhd_associations.py`, `fetch_gtex_cardiac_expression.py`, `fetch_uniprot_localization.py` (need internet;
outputs are committed) > `build_evidence_network.py` > `plot_evidence_network.py`.

## What the tests show (state these in the thesis)
1. **The sequence screen does not recover the experimental mimics.** Against the 20,414 human proteins with a shuffle null,
   M5 vs MYH7 scores FDR 0.73 (rank 166 of 4,138 proteins sharing a pentapeptide); SpeB vs vimentin (GVRLL) FDR 0.95;
   DnaK vs vimentin shares no pentapeptide. Of 846 pairs at FDR <= 0.05, most are conserved enzyme or ABC/P-loop
   families. Sequence similarity alone is weak evidence, so experimental evidence carries the network.
2. **Targets are not significantly closer to disease genes than chance** (degree-matched, 1,000 permutations):
   curated targets z = -1.4, p = 0.18 (n = 4); with autoantigens z = -1.3, p = 0.12 (n = 9); screen targets p = 0.57.
   Low power; do not claim network proximity as a finding.
3. **Rankings depend on the weights.** Median Spearman 0.73 between default and random weights (5th percentile 0.43).
   MYH7 stays top 10 in 96% of draws; most other ranks move.
4. **LAMA1 is barely expressed in heart or vessel** (GTEx 0.4 TPM). The laminin target in the literature table probably
   refers to another chain (LAMA2/4/5); check before using it.

## Limits
- Blood RNA-seq cannot measure MYH7, ACTC1, ELN, COL1A1; GTEx has no valve tissue (ventricle, atrium, aorta, coronary artery used).
- Only 6 curated experimental edges; M6 has no verified UniProt accession (the repo's earlier P02976 is *S. aureus* protein A,
  which was also inside the "SF370" FASTA and is now excluded from the screen).
- The 3D structure columns in `04_sequence_structural_mimicry` are not used: their origin was not verified.
- Disease gene set mixes small-sample RHD DEGs (n = 5 vs 2) with literature genes; GWAS hits are few.
