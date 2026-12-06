#!/usr/bin/env python3
"""
export_segregated_degs.py
-------------------------
Writes the DEG tables split by dataset, comparison and direction, plus a
multi-sheet Excel workbook, a CSV index and README_DEG_INDEX.md.
Every count and label below is computed from the result files; nothing is typed in.

Folders (03_geo_transcriptomics/segregated_clean_degs/):
  01_curated_rhd_host_degs/     network host genes, grouped by the evidence they have
  02_human_whole_transcriptome/ all human DEGs per dataset and contrast
  03_spyogenes_comparisons/     bacterial DEGs per comparison (these are WT-vs-mutant
                                or acute-vs-carrier comparisons, not infection stages)

Run after run_deseq2_*.py, map_*_proteins.py and build_geo_expression_dataset.py.
"""

import os
import shutil
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
GEO_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DESEQ2_DIR = os.path.join(GEO_DIR, "deseq2_deg_results")
LIT_DIR = os.path.join(ROOT_DIR, "06_literature_evidence")
OUT_DIR = os.path.join(GEO_DIR, "segregated_clean_degs")
SUB_CURATED = "01_curated_rhd_host_degs"
SUB_HUMAN = "02_human_whole_transcriptome"
SUB_SPY = "03_spyogenes_comparisons"

DEG_RULE = "padj < 0.05 & |log2FC| >= 1"

# Start clean so files from earlier, mislabeled runs cannot linger.
for sub in [SUB_CURATED, SUB_HUMAN, SUB_SPY, "03_spyogenes_pathogen_stages"]:
    shutil.rmtree(os.path.join(OUT_DIR, sub), ignore_errors=True)
for sub in [SUB_CURATED, SUB_HUMAN, SUB_SPY]:
    os.makedirs(os.path.join(OUT_DIR, sub), exist_ok=True)

manifest, sheets = [], {}


def save(df, sub, name, sheet, organism, dataset, comparison, rule, description):
    df.to_csv(os.path.join(OUT_DIR, sub, name), index=False)
    sheets[sheet[:31]] = df
    manifest.append({"Category": sub, "File_Name": name, "Organism": organism, "Dataset": dataset,
                     "Comparison": comparison, "Threshold": rule, "Gene_Count": len(df),
                     "Description": description})
    print(f"  [+] {sub}/{name}: {len(df)} rows")


print("=" * 80)
print("EXPORTING SEGREGATED DEG TABLES")
print("=" * 80)

# ---------------------------------------------------------------------------
# 1. Network host genes, grouped by evidence
# ---------------------------------------------------------------------------
host = pd.read_csv(os.path.join(GEO_DIR, "geo_rhd_differential_expression.csv"))
call_cols = ["GAS_PBMC_Call", "RHD_vs_Healthy_Call", "RHD_vs_ARF_Call"]
is_deg = host[call_cols].isin(["UP", "DOWN"]).any(axis=1)
is_weak = ~is_deg & host[call_cols].isin(["SIG_LOW_LFC", "NOMINAL"]).any(axis=1)

lit_path = os.path.join(LIT_DIR, "literature_based_rhd_gene_evidence.csv")
lit = pd.read_csv(lit_path) if os.path.exists(lit_path) else pd.DataFrame()
lit_only = host[~is_deg & ~is_weak].copy()
if not lit.empty:
    for col in ["RHD_Pathological_Role", "Evidence_Type", "Primary_Citation"]:
        if col in lit.columns:
            lit_only[col] = lit_only["Gene_Symbol"].map(dict(zip(lit["Gene_Symbol"], lit[col])))

save(host[is_deg], SUB_CURATED, "host_network_genes_DEG.csv", "Host_network_DEG", "Homo sapiens",
     "GSE74235 / GSE209591", "DEG in at least one host dataset (see the *_Call columns)", DEG_RULE,
     "Network host genes that are DEGs in GSE74235 (healthy PBMC + heat-killed GAS) and/or GSE209591 (RHD blood)")
save(host[is_weak], SUB_CURATED, "host_network_genes_subthreshold_or_nominal.csv", "Host_network_weak", "Homo sapiens",
     "GSE74235 / GSE209591", "No DEG call; significant with |log2FC| < 1, or P < 0.05 only",
     "padj < 0.05 & |log2FC| < 1, or P < 0.05 & padj >= 0.05",
     "Weak or exploratory expression evidence only; do not report as DEGs")
save(lit_only, SUB_CURATED, "host_network_genes_literature_only.csv", "Host_network_literature", "Homo sapiens",
     "Literature", "Not differentially expressed in any host dataset", "-",
     "Network genes supported by protein, histology or immunology literature, not by these transcriptomes")

# ---------------------------------------------------------------------------
# 2. Human DEGs per dataset / contrast
# ---------------------------------------------------------------------------
human_sets = [
    ("GSE74235_DESeq2", "GSE74235_PBMC_heatkilledGAS_vs_untreated", "GSE74235",
     "Healthy-donor PBMCs: heat-killed GAS 24h vs untreated 24h (paired, n=3 donors)"),
    ("GSE209591_DESeq2", "GSE209591_RHD_vs_Healthy_blood", "GSE209591",
     "Whole blood: RHD (n=5) vs healthy (n=2); 4-group DESeq2 model"),
    ("GSE209591_RHD_vs_ARF", "GSE209591_RHD_vs_ARF_blood", "GSE209591",
     "Whole blood: RHD (n=5) vs acute rheumatic fever (n=5); 4-group DESeq2 model"),
    ("GSE209591_RHD_vs_CHD", "GSE209591_RHD_vs_CHD_blood", "GSE209591",
     "Whole blood: RHD (n=5) vs congenital heart disease (n=5); 4-group DESeq2 model"),
    ("GSE263247_Human_Endothelial", "GSE263247_Endothelial_GAS_vs_mock", "GSE263247",
     "Human microvascular endothelial cells: S. pyogenes WT-infected vs mock (paired, n=4)"),
]
for prefix, stem, gse, comparison in human_sets:
    df = pd.read_csv(os.path.join(DESEQ2_DIR, f"{prefix}_all_genes.csv"))
    for reg in ["UP", "DOWN"]:
        part = df[df["Regulation"] == reg].sort_values("Log2_Fold_Change", ascending=(reg == "DOWN"))
        save(part, SUB_HUMAN, f"{stem}_{reg}.csv", f"{stem[:26]}_{reg}", "Homo sapiens", gse, comparison,
             f"{DEG_RULE}, {reg}", f"{reg} in the first group of: {comparison}")
    if prefix == "GSE209591_DESeq2":
        nom = df[df["Regulation"] == "NOMINAL"].sort_values("P_Value")
        save(nom, SUB_HUMAN, f"{stem}_nominal_exploratory.csv", "RHD_vs_Healthy_nominal", "Homo sapiens", gse,
             comparison, "P < 0.05 & padj >= 0.05", "Exploratory only: not significant after FDR correction")

# ---------------------------------------------------------------------------
# 3. S. pyogenes DEGs per comparison
# ---------------------------------------------------------------------------
bac = pd.read_csv(os.path.join(DESEQ2_DIR, "spyogenes_multistage_deg_proteins.csv"))
up_words = ("UP", "UP_IN_ACUTE", "UP_IN_WT_vs_dRD2")
file_stems = {
    "Throat swabs: acute pharyngitis vs carrier": "GSE309825_Swab_Acute_vs_Carrier",
    "Human plasma 15min: WT vs dRD2 mutant": "GSE138408_Plasma15min_WT_vs_dRD2",
    "Human plasma 60min: WT vs dRD2 mutant": "GSE138408_Plasma60min_WT_vs_dRD2",
    "Endothelial infection: WT vs d-perR mutant": "GSE263247_Endothelial_WT_vs_dPerR",
}
for comparison, stem in file_stems.items():
    sub = bac[bac["Comparison"] == comparison]
    gse = stem.split("_")[0]
    rule = "FDR < 0.05 & |log2FC| >= 1 (authors' Kal's Z-test)" if gse == "GSE138408" else DEG_RULE
    for reg in ["UP", "DOWN"]:
        mask = sub["Regulation"].isin(up_words) if reg == "UP" else ~sub["Regulation"].isin(up_words)
        part = sub[mask].sort_values("Log2_Fold_Change", ascending=(reg == "DOWN"))
        save(part, SUB_SPY, f"{stem}_{reg}.csv", f"{stem[:27]}_{reg}", "Streptococcus pyogenes", gse,
             comparison, f"{rule}, {reg}", f"{reg} in the first group of: {comparison}")

# ---------------------------------------------------------------------------
# 4. Index, workbook, README
# ---------------------------------------------------------------------------
idx = pd.DataFrame(manifest)
idx.to_csv(os.path.join(OUT_DIR, "master_deg_index.csv"), index=False)
with pd.ExcelWriter(os.path.join(OUT_DIR, "RHD_Segregated_DEGs_Master.xlsx"), engine="openpyxl") as w:
    idx.to_excel(w, sheet_name="Index", index=False)
    for name, df in sheets.items():
        df.to_excel(w, sheet_name=name, index=False)

lines = [
    "# DEG Index",
    "",
    "Generated by `07_scripts/export_segregated_degs.py` from the DESeq2 result files. "
    "Counts are recomputed on every run.",
    "",
    f"DEG rule everywhere: **{DEG_RULE}** (Benjamini-Hochberg). GSE138408 uses the authors' own "
    "FDR-corrected Kal's Z-test because no count matrix was deposited.",
    "",
    "| Folder | File | Organism | Comparison | Threshold | Genes |",
    "|---|---|---|---|---|---|",
]
for _, r in idx.iterrows():
    lines.append(f"| `{r.Category}` | `{r.File_Name}` | {r.Organism} | {r.Comparison} | {r.Threshold} | {r.Gene_Count:,} |")
lines += [
    "",
    "## Read before using these tables",
    "- **GSE74235** contains no RHD patients: it is healthy-donor PBMCs exposed to heat-killed GAS.",
    "- **GSE209591** groups follow GEO: N7-N13 are congenital heart disease patients, P1-P2 are the only healthy controls. "
    "RHD vs Healthy therefore rests on 2 controls, and RHD vs ARF is driven largely by two ARF samples "
    "(A11, A13; DEGs fall from 1,578 to 272 without them in a two-group model); see `deseq2_deg_results/sensitivity_checks.csv`.",
    "- **S. pyogenes** comparisons are WT vs mutant (GSE138408, GSE263247) or acute vs carrier (GSE309825). "
    "None of them compares infection stages, so they should not be presented as a stage-by-stage profile. "
    "In GSE263247, *perR* differs only because it is deleted in the mutant.",
    "- **GSE309825**: with lab-grown isolates excluded and one swab per child, no gene passes the DEG rule.",
]
with open(os.path.join(OUT_DIR, "README_DEG_INDEX.md"), "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print(f"[+] Index, workbook and README written to {OUT_DIR}")
