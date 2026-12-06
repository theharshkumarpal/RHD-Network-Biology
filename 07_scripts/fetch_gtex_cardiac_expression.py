#!/usr/bin/env python3
"""
fetch_gtex_cardiac_expression.py
--------------------------------
Median TPM in cardiovascular tissues from the GTEx portal API (v8, GENCODE v26) for
every gene in the STRING high-confidence network and every gene in the screen / evidence
tables. Blood RNA-seq cannot measure cardiac autoantigens (MYH7, ACTC1, ...), so the
evidence score needs tissue expression to show whether a mimicry target is present
where the disease happens.

GTEx has no heart-valve tissue. Left ventricle, atrial appendage, aorta and coronary
artery are used as the closest proxies; this is a limitation to state in the thesis.

Output: 03_geo_transcriptomics/gtex_cardiovascular_expression.csv
Needs internet access; the output is committed so the pipeline runs offline.
"""
import os
import io
import json
import gzip
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "gtex_cardiovascular_expression.csv")
API = "https://gtexportal.org/api/v2"
TISSUES = ["Heart_Left_Ventricle", "Heart_Atrial_Appendage", "Artery_Aorta", "Artery_Coronary"]
BATCH = 40


def get(path, params):
    url = f"{API}/{path}?" + urllib.parse.urlencode(params, doseq=True)
    err = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            err = e
            time.sleep(2 * (attempt + 1))
    raise err


def gene_ids(batch):
    js = get("reference/gene", {"geneId": batch, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38",
                               "itemsPerPage": 250})
    return [(g["geneSymbol"], g["gencodeId"]) for g in js["data"]]


def medians(pairs):
    ids = [p[1] for p in pairs]
    rows, page = [], 0
    while True:
        js = get("expression/medianGeneExpression",
                 {"gencodeId": ids, "tissueSiteDetailId": TISSUES, "datasetId": "gtex_v8",
                  "itemsPerPage": 1000, "page": page})
        rows += js["data"]
        page += 1
        if page >= js["paging_info"]["numberOfPages"]:
            return rows


def work(batch):
    pairs = gene_ids(batch)
    return medians(pairs) if pairs else []


def candidate_genes():
    genes = set()
    with gzip.open(os.path.join(ROOT_DIR, "05_ppi_interactome",
                                "string_v12_human_interactome_high_confidence.csv.gz"), "rt", encoding="utf-8") as f:
        st = pd.read_csv(f, usecols=["Gene_A", "Gene_B"])
    genes |= set(st.Gene_A) | set(st.Gene_B)
    for rel, col in [("06_literature_evidence/literature_based_rhd_gene_evidence.csv", "Gene_Symbol"),
                     ("06_literature_evidence/gwas_rhd_associations.csv", "Gene_Symbol"),
                     ("04_sequence_structural_mimicry/unbiased_screen/gas_human_pair_hits.csv.gz", "Human_Gene")]:
        p = os.path.join(ROOT_DIR, *rel.split("/"))
        if os.path.exists(p):
            genes |= set(pd.read_csv(p)[col].dropna())
    return sorted(g for g in genes if isinstance(g, str) and g and not g.startswith("HLA-"))


def main():
    genes = candidate_genes()
    print(f"[*] {len(genes):,} genes to look up in GTEx")
    batches = [genes[i:i + BATCH] for i in range(0, len(genes), BATCH)]
    rows = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for i, r in enumerate(ex.map(work, batches), 1):
            rows += r
            if i % 50 == 0:
                print(f"    {i}/{len(batches)} batches")
    df = pd.DataFrame(rows)
    wide = df.pivot_table(index="geneSymbol", columns="tissueSiteDetailId", values="median", aggfunc="max")
    wide.columns = [f"GTEx_{c}_TPM" for c in wide.columns]
    wide["GTEx_Cardiovascular_Max_TPM"] = wide.max(axis=1)
    wide = wide.reset_index().rename(columns={"geneSymbol": "Gene_Symbol"})
    wide.to_csv(OUT, index=False)
    print(f"[+] {len(wide):,} genes with GTEx data ({len(genes) - len(wide):,} not found) -> {OUT}")


if __name__ == "__main__":
    main()
