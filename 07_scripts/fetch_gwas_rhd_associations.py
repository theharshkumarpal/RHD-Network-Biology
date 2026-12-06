#!/usr/bin/env python3
"""
fetch_gwas_rhd_associations.py
------------------------------
Downloads GWAS Catalog (REST API v2) associations for rheumatic heart disease and
rheumatic fever traits, and writes one row per association and mapped gene.
This is the genetic-evidence source for the disease gene set
(build_evidence_network.py).

Output: 06_literature_evidence/gwas_rhd_associations.csv
Needs internet access. The output is committed, so the rest of the pipeline runs offline.
"""
import os
import time
import json
import urllib.parse
import urllib.request
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT_DIR, "06_literature_evidence", "gwas_rhd_associations.csv")
API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
HEADERS = {"Accept": "application/json"}
# Exact EFO/MONDO trait names; checked against the catalog's trait list.
TRAITS = ["rheumatic heart disease", "rheumatic fever", "acute rheumatic fever",
          "rheumatic disease of mitral valve", "rheumatic disease of aortic valve",
          "chronic rheumatic heart disease"]


def get(url, **params):
    full = url + "?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(full, headers=HEADERS), timeout=60) as r:
                return json.load(r)
        except Exception as e:  # network hiccup or 5xx: wait and retry
            err = e
            time.sleep(2 * (attempt + 1))
    raise err


rows = []
for trait in TRAITS:
    page = 0
    while True:
        js = get(f"{API}/associations", efo_trait=trait, size=200, page=page)
        for a in js.get("_embedded", {}).get("associations", []):
            genes = a.get("mapped_genes") or []
            genes = [g for g in genes if g] or [""]
            for g in genes:
                rows.append({
                    "Query_Trait": trait, "Gene_Symbol": g,
                    "Association_ID": a.get("association_id"), "P_Value": a.get("p_value"),
                    "Reported_Trait": "; ".join(a.get("reported_trait") or []),
                    "Variant": "; ".join(a.get("snp_effect_allele") or []),
                    "PubMed_ID": a.get("pubmed_id"), "Study_Accession": a.get("accession_id"),
                    "First_Author": a.get("first_author"),
                })
        total = js.get("page", {}).get("totalPages", 1)
        page += 1
        if page >= total:
            break
    print(f"{trait}: {sum(r['Query_Trait'] == trait for r in rows)} rows so far")

df = pd.DataFrame(rows).drop_duplicates(["Association_ID", "Gene_Symbol"])
os.makedirs(os.path.dirname(OUT), exist_ok=True)
df.to_csv(OUT, index=False)
print(f"[+] {len(df)} rows, {df.Gene_Symbol.replace('', pd.NA).nunique()} mapped genes -> {OUT}")
