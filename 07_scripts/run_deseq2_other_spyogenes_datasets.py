"""
Differential expression for two more S. pyogenes GEO datasets
=============================================================
1. GSE309825 - GAS transcriptomes from children's throat swabs: acute
   pharyngitis vs. asymptomatic carriage.
   The series also contains "Liq" samples, i.e. the isolates re-grown in lab
   broth. 20 of the 21 Liq samples are from acute cases, so mixing them with
   swabs would confound disease state with growth condition. Analysis is
   therefore restricted to throat SWABS (in vivo), one swab per child
   (Swab1, or the only swab available), to avoid counting a child twice.
   Samples were sequenced on two platforms (GPL20656, GPL35068) and carriers are
   over-represented on the older one, so the design is ~ platform + condition.

2. GSE138408 - M28 strain MGAS6180 (WT) vs. its RD2-island deletion mutant
   (dRD2), both incubated in human plasma for 15 and 60 min (3 replicates each).
   This is a WT-vs-mutant comparison IN plasma; it does not compare bacteria in
   plasma vs. outside plasma, so it is not a "bloodstream entry" profile.
   No count matrix is deposited; the authors' processed tables are used as-is
   (CLC Genomics, Kal's Z-test with FDR correction - not DESeq2).
   The authors' fold-change column is "M28dRD2 vs MGAS6180" (mutant / WT).
   It is converted here to WT / mutant, so UP means higher in WT.

Thresholds: padj (FDR) < 0.05 and |log2FC| >= 1.

Outputs (03_geo_transcriptomics/deseq2_deg_results/):
  GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv / _significant_degs.csv / _volcano_plot.png
  GSE138408_Spyogenes_Plasma_{15min,60min}_all_genes.csv / _significant_degs.csv
  GSE138408_Spyogenes_volcano_plot.png
"""

import os
import re
import gzip
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
RAW_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")
RES_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "deseq2_deg_results")
os.makedirs(RES_DIR, exist_ok=True)

PADJ_CUT, LFC_CUT = 0.05, 1.0


def read_gse309825_metadata():
    rows = []
    for platform in ["GPL20656", "GPL35068"]:
        path = os.path.join(RAW_DIR, f"GSE309825-{platform}_series_matrix.txt.gz")
        titles, descs = [], []
        with gzip.open(path, "rt", encoding="utf-8") as f:
            for line in f:
                if line.startswith("!Sample_title"):
                    titles = [x.strip('"\n ') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_description"):
                    descs = [x.strip('"\n ').replace("Library name: ", "") for x in line.split("\t")[1:]]
                elif line.startswith("!series_matrix_table_begin"):
                    break
        for t, d in zip(titles, descs):
            m = re.match(r"(Act|Car)(\d+)", t)
            rows.append({
                "column": d.replace("-", "_"),
                "title": t,
                "condition": "Acute" if m.group(1) == "Act" else "Carrier",
                "child": m.group(1) + m.group(2),
                "sample_type": "Swab" if "Swab" in t else "Culture",
                "swab_no": int(re.search(r"Swab(\d+)", t).group(1)) if "Swab" in t else None,
                "platform": platform,
            })
    return pd.DataFrame(rows)


def run_gse309825():
    print("=" * 80)
    print("GSE309825 - GAS in throat swabs: acute pharyngitis vs. carrier")
    print("=" * 80)

    with gzip.open(os.path.join(RAW_DIR, "GSE309825_quant_counts.txt.gz"), "rt") as f:
        counts = pd.read_csv(f, sep="\t", index_col=0)

    meta = read_gse309825_metadata()
    print(f"[*] Series: {len(meta)} samples ({(meta.sample_type == 'Swab').sum()} swabs, "
          f"{(meta.sample_type == 'Culture').sum()} lab cultures)")
    swabs = meta[meta.sample_type == "Swab"].sort_values(["child", "swab_no"])
    swabs = swabs.groupby("child", as_index=False).first()
    meta_df = swabs.set_index("column")[["condition", "platform", "child", "title"]]
    print(f"[*] Using one swab per child: {(meta_df.condition == 'Acute').sum()} acute, "
          f"{(meta_df.condition == 'Carrier').sum()} carrier")
    print(pd.crosstab(meta_df.platform, meta_df.condition).to_string())

    counts = counts[meta_df.index].T
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    print(f"[*] Count matrix: {counts.shape[0]} samples x {counts.shape[1]} genes; design ~ platform + condition")

    dds = DeseqDataSet(counts=counts, metadata=meta_df[["condition", "platform"]],
                       design="~ platform + condition", refit_cooks=True, n_cpus=4, quiet=True)
    dds.deseq2()
    stat = DeseqStats(dds, contrast=["condition", "Acute", "Carrier"], n_cpus=4, quiet=True)
    stat.summary()
    res = stat.results_df.copy()

    sig = res["padj"] < PADJ_CUT
    res["Regulation"] = np.where(sig & (res["log2FoldChange"] >= LFC_CUT), "UP_IN_ACUTE",
                        np.where(sig & (res["log2FoldChange"] <= -LFC_CUT), "DOWN_IN_ACUTE", "NOT_SIG"))
    res["Comparison"] = "Acute vs carrier (throat swabs, one per child; ~ platform + condition)"

    res.to_csv(os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_all_genes.csv"))
    sig_df = res[res["Regulation"] != "NOT_SIG"].sort_values("padj")
    sig_csv = os.path.join(RES_DIR, "GSE309825_Spyogenes_Acute_vs_Carrier_significant_degs.csv")
    sig_df.to_csv(sig_csv)
    print(f"[+] {(sig_df.Regulation == 'UP_IN_ACUTE').sum()} UP, {(sig_df.Regulation == 'DOWN_IN_ACUTE').sum()} DOWN "
          f"in acute (padj < {PADJ_CUT}, |LFC| >= {LFC_CUT}) -> {sig_csv}")

    valid = res.dropna(subset=["log2FoldChange", "padj"]).copy()
    valid["y"] = -np.log10(valid["padj"].clip(lower=1e-30))
    plt.figure(figsize=(9, 7), dpi=300)
    for reg, col, lab in [("NOT_SIG", "lightgray", "Not significant"), ("UP_IN_ACUTE", "#dc2626", "Up in acute"),
                          ("DOWN_IN_ACUTE", "#2563eb", "Down in acute")]:
        v = valid[valid.Regulation == reg]
        plt.scatter(v["log2FoldChange"], v["y"], c=col, s=15 if reg == "NOT_SIG" else 30,
                    alpha=0.5 if reg == "NOT_SIG" else 0.8, label=f"{lab} ({len(v)})")
    for x in (LFC_CUT, -LFC_CUT):
        plt.axvline(x=x, color="gray", linestyle="--", alpha=0.6)
    plt.axhline(y=-np.log10(PADJ_CUT), color="gray", linestyle="--", alpha=0.6)
    n_a, n_c = (meta_df.condition == "Acute").sum(), (meta_df.condition == "Carrier").sum()
    plt.title(f"GSE309825: S. pyogenes in throat swabs, acute pharyngitis vs. carrier\n"
              f"({n_a} acute vs {n_c} carrier children; DESeq2 ~ platform + condition)", fontsize=12, fontweight="bold")
    plt.xlabel("Log2 fold change (acute / carrier)", fontsize=11)
    plt.ylabel("-Log10 adjusted P-value", fontsize=11)
    plt.legend(frameon=True, loc="upper right")
    plt.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    plt.savefig(os.path.join(RES_DIR, "GSE309825_Spyogenes_volcano_plot.png"))
    plt.close()


def load_gse138408(timepoint):
    df = pd.read_excel(os.path.join(RAW_DIR, f"GSE138408_Processed_file_{timepoint}s.xlsx"))
    fc_col = [c for c in df.columns if "fold-change" in c.lower()][0]
    p_col = [c for c in df.columns if "fdr" in c.lower()][0]
    assert "vs MGAS6180" in fc_col, f"Unexpected fold-change column: {fc_col}"
    # CLC signed fold change (mutant / WT): |FC| >= 1, sign = direction. Convert to log2(WT / mutant).
    log2_mut_vs_wt = np.log2(df[fc_col].abs()) * np.sign(df[fc_col])
    out = pd.DataFrame({
        "Gene name": df["Gene name"],
        "WT_Normalized_Expression": df["WT normalized expression value"],
        "dRD2_Normalized_Expression": df[[c for c in df.columns
                                          if "normalized expression" in c and not c.startswith("WT")][0]],
        "Log2_Fold_Change": -log2_mut_vs_wt,
        "FDR_PValue": df[p_col],
    })
    sig = out["FDR_PValue"] < PADJ_CUT
    out["Regulation"] = np.where(sig & (out["Log2_Fold_Change"] >= LFC_CUT), "UP_IN_WT_vs_dRD2",
                        np.where(sig & (out["Log2_Fold_Change"] <= -LFC_CUT), "DOWN_IN_WT_vs_dRD2", "NOT_SIG"))
    out["Comparison"] = f"MGAS6180 WT vs dRD2 mutant, both in human plasma {timepoint.replace('_', ' ')}"
    out["Statistic"] = "Authors' processed table: CLC Kal's Z-test, FDR-corrected (not DESeq2)"
    return out


def run_gse138408():
    print("\n" + "=" * 80)
    print("GSE138408 - M28 WT vs dRD2 mutant in human plasma (15 and 60 min)")
    print("=" * 80)
    results = {}
    for tp, label in [("15_min", "15min"), ("60_min", "60min")]:
        df = load_gse138408(tp)
        df.to_csv(os.path.join(RES_DIR, f"GSE138408_Spyogenes_Plasma_{label}_all_genes.csv"), index=False)
        sig = df[df.Regulation != "NOT_SIG"].sort_values("FDR_PValue")
        out = os.path.join(RES_DIR, f"GSE138408_Spyogenes_Plasma_{label}_significant_degs.csv")
        sig.to_csv(out, index=False)
        print(f"[+] {label}: {(sig.Regulation == 'UP_IN_WT_vs_dRD2').sum()} higher in WT, "
              f"{(sig.Regulation == 'DOWN_IN_WT_vs_dRD2').sum()} higher in dRD2 -> {out}")
        results[label] = df

    fig, axes = plt.subplots(1, 2, figsize=(15, 6), dpi=300)
    for ax, (label, df) in zip(axes, results.items()):
        v = df.dropna(subset=["Log2_Fold_Change", "FDR_PValue"]).copy()
        v["y"] = -np.log10(v["FDR_PValue"].clip(lower=1e-30))
        for reg, col, lab in [("NOT_SIG", "lightgray", "Not significant"), ("UP_IN_WT_vs_dRD2", "#dc2626", "Higher in WT"),
                              ("DOWN_IN_WT_vs_dRD2", "#2563eb", "Higher in ΔRD2")]:
            s = v[v.Regulation == reg]
            ax.scatter(s["Log2_Fold_Change"], s["y"], c=col, s=15 if reg == "NOT_SIG" else 25,
                       alpha=0.5 if reg == "NOT_SIG" else 0.8, label=f"{lab} ({len(s)})")
        for x in (LFC_CUT, -LFC_CUT):
            ax.axvline(x=x, color="gray", linestyle="--", alpha=0.6)
        ax.axhline(y=-np.log10(PADJ_CUT), color="gray", linestyle="--", alpha=0.6)
        ax.set_title(f"GSE138408: WT vs ΔRD2 in human plasma, {label}", fontsize=11, fontweight="bold")
        ax.set_xlabel("Log2 fold change (WT / ΔRD2)", fontsize=10)
        ax.set_ylabel("-Log10 FDR (authors' Kal's Z-test)", fontsize=10)
        ax.legend(frameon=True, loc="upper right")
        ax.grid(True, linestyle=":", alpha=0.4)
    plt.tight_layout()
    plt.savefig(os.path.join(RES_DIR, "GSE138408_Spyogenes_volcano_plot.png"))
    plt.close()


if __name__ == "__main__":
    run_gse309825()
    run_gse138408()
