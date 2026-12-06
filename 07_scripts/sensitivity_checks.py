#!/usr/bin/env python3
"""
sensitivity_checks.py
---------------------
Re-fits the small-sample DESeq2 models under reasonable alternatives to show how
much the DEG counts depend on model and sample choices. Report these numbers
next to the main results.

GSE209591 (whole blood)
  - main 4-group model vs. two-group models
  - RHD vs ARF without ARF samples A11 and A13 (lowest correlation with the rest)
GSE309825 (GAS in throat swabs)
  - main model (one swab per child, ~ platform + condition) vs. alternatives,
    and the original analysis that mixed swabs with lab-cultured isolates

Output: 03_geo_transcriptomics/deseq2_deg_results/sensitivity_checks.csv
"""

import os
import sys
import gzip
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_deseq2_analysis as host  # noqa: E402
import run_deseq2_other_spyogenes_datasets as spy  # noqa: E402

OUT = os.path.join(host.OUT_DIR, "sensitivity_checks.csv")
rows = []


def fit(counts, meta, design, contrasts, dataset, label, used=False):
    counts = counts.loc[:, counts.sum(axis=0) >= 10]
    dds = DeseqDataSet(counts=counts, metadata=meta, design=design, quiet=True)
    dds.deseq2()
    for test, ref in contrasts:
        st = DeseqStats(dds, contrast=["condition", test, ref], quiet=True)
        st.summary()
        r = st.results_df
        n = int(((r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)).sum())
        rows.append({"Dataset": dataset, "Contrast": f"{test} vs {ref}", "Model": label, "Design": design,
                     "Samples": len(meta), "DEGs": n, "Min_padj": float(np.nanmin(r.padj)),
                     "Main_analysis": "yes" if used else ""})
        print(f"{dataset:9s} {test} vs {ref:8s} {label:48s} DEGs={n}")


# GSE209591
raw = pd.read_csv(os.path.join(host.RAW_DIR, "GSE209591_Raw_counts_matrix.txt.gz"), sep="\t", index_col=0)
G = host.GSE209591_GROUPS


def blood(groups, label, contrasts, used=False):
    s = [x for v in groups.values() for x in v]
    lab = [g for g, v in groups.items() for _ in v]
    c = np.round(raw[s].T).astype(int)
    fit(c, pd.DataFrame({"condition": lab}, index=c.index), "~ condition", contrasts, "GSE209591", label, used)


blood(G, "4-group model, all 17 samples", [("RHD", "Healthy"), ("RHD", "ARF"), ("RHD", "CHD")], used=True)
blood({"Healthy": G["Healthy"], "RHD": G["RHD"]}, "RHD + Healthy only", [("RHD", "Healthy")])
blood({"ARF": G["ARF"], "RHD": G["RHD"]}, "RHD + ARF only", [("RHD", "ARF")])
blood({"ARF": [x for x in G["ARF"] if x not in ("A11", "A13")], "RHD": G["RHD"]},
      "RHD + ARF without A11, A13", [("RHD", "ARF")])

# GSE309825
with gzip.open(os.path.join(spy.RAW_DIR, "GSE309825_quant_counts.txt.gz"), "rt") as f:
    sc = pd.read_csv(f, sep="\t", index_col=0)
meta = spy.read_gse309825_metadata()
swabs = meta[meta.sample_type == "Swab"]
one = swabs.sort_values(["child", "swab_no"]).groupby("child", as_index=False).first()


def throat(md, design, label, used=False):
    md = md.set_index("column")
    fit(sc[md.index].T, md[["condition", "platform"]], design, [("Acute", "Carrier")], "GSE309825", label, used)


throat(one, "~ platform + condition", "one swab per child", used=True)
throat(one, "~ condition", "one swab per child")
throat(swabs, "~ platform + condition", "all swabs (repeat swabs kept)")
throat(meta, "~ condition", "original: swabs + lab cultures mixed")

pd.DataFrame(rows).to_csv(OUT, index=False)
print(f"[+] Saved {OUT}")
