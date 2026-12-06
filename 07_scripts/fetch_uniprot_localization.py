#!/usr/bin/env python3
"""
fetch_uniprot_localization.py
-----------------------------
UniProt subcellular-location annotation for every protein in the sequence-screen hit table.
A mimicry edge is only plausible when the bacterial protein is exposed to the immune system
(secreted, cell wall, cell surface) and the human protein is reachable by antibodies
(secreted, extracellular matrix, plasma membrane). The screen alone cannot tell.

Output: 06_literature_evidence/uniprot_subcellular_location.csv  (Accession, Gene, Location_Text, Exposure_Class)
Needs internet access; the output is committed.
"""
import os
import io
import time
import urllib.parse
import urllib.request
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
HITS = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "unbiased_screen", "gas_human_pair_hits.csv.gz")
OUT = os.path.join(ROOT_DIR, "06_literature_evidence", "uniprot_subcellular_location.csv")
URL = "https://rest.uniprot.org/uniprotkb/accessions"
BATCH = 100

EXPOSED = ("secreted", "extracellular", "cell surface", "cell wall", "cell membrane", "cell projection",
           "basement membrane", "extracellular matrix", "extracellular space")


def exposure_class(text):
    t = str(text).lower()
    if t in ("", "nan"):
        return "Unannotated"
    if any(k in t for k in ("secreted", "extracellular", "cell surface", "cell wall", "basement membrane")):
        return "Secreted / surface"
    if "cell membrane" in t or "plasma membrane" in t:
        return "Membrane"
    return "Intracellular / organelle"


def fetch(accs):
    q = urllib.parse.urlencode({"accessions": ",".join(accs), "fields": "accession,gene_primary,cc_subcellular_location",
                                "format": "tsv"})
    err = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(f"{URL}?{q}", timeout=90) as r:
                return pd.read_csv(io.StringIO(r.read().decode("utf-8")), sep="\t")
        except Exception as e:
            err = e
            time.sleep(2 * (attempt + 1))
    raise err


def main():
    hits = pd.read_csv(HITS)
    accs = sorted(set(hits.GAS_Protein_ID) | set(hits.Human_Protein_ID))
    print(f"[*] {len(accs):,} accessions")
    frames = [fetch(accs[i:i + BATCH]) for i in range(0, len(accs), BATCH)]
    df = pd.concat(frames, ignore_index=True)
    df.columns = ["Accession", "Gene", "Location_Text"]
    df["Exposure_Class"] = df.Location_Text.map(exposure_class)
    df.to_csv(OUT, index=False)
    print(df.Exposure_Class.value_counts().to_string())
    print(f"[+] -> {OUT}")


if __name__ == "__main__":
    main()
