#!/usr/bin/env python3
"""
download_reference_sequences.py
--------------------------------
Generates rhd_sequences.fasta containing:
1. All 26 curated peptide sequences from network_nodes.csv
2. Full reference protein sequences retrieved from UniProt
"""

import csv, os, urllib.request, ssl

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
OUT_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_sequences.fasta")

uniprots = {
    "GAS_M5": ("P02977", "Streptococcal M protein serotype 5 (Streptococcus pyogenes)"),
    "GAS_M6": ("P02976", "Streptococcal M protein serotype 6 (Streptococcus pyogenes)"),
    "GAS_SPEB": ("P0C0J1", "Streptopain / Cysteine protease SpeB (Streptococcus pyogenes)"),
    "GAS_HSP70": ("Q99XV4", "Chaperone protein DnaK / HSP70 (Streptococcus pyogenes)"),
    "HUM_MYH": ("P12883", "Myosin-7 / Cardiac myosin heavy chain beta (Homo sapiens)"),
    "HUM_VIM": ("P08670", "Vimentin (Homo sapiens)"),
    "HUM_TPM": ("P09493", "Tropomyosin alpha-1 chain (Homo sapiens)"),
    "HUM_LAM": ("P25391", "Laminin subunit alpha-1 (Homo sapiens)"),
    "HUM_COL1A1": ("P02452", "Collagen alpha-1(I) chain (Homo sapiens)"),
    "HUM_D2R": ("P14416", "Dopamine D2 receptor (Homo sapiens)"),
    "HUM_ACTA2": ("P62736", "Actin, aortic smooth muscle / alpha-cardiac (Homo sapiens)"),
    "HUM_PPP1R12B": ("O60237", "Protein phosphatase 1 regulatory subunit 12B / MYPT2 (Homo sapiens)"),
    "HUM_KERATIN": ("P04264", "Keratin, type II cytoskeletal 1 (Homo sapiens)"),
    "HUM_ELN": ("P15502", "Elastin (Homo sapiens)"),
    "HUM_CD226": ("Q15762", "CD226 antigen (Homo sapiens)"),
}

ctx = ssl._create_unverified_context()

entries = []

# 1. Peptides from network_nodes.csv
nodes_path = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
with open(nodes_path, "r", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        seq = r.get("Sequence", "").strip()
        if seq:
            header = f">{r['Node_ID']} | {r['Node_Name']} | Residues: {r.get('Residues','')} | {r['Organism']}"
            entries.append((header, seq))

print(f"Loaded {len(entries)} peptides from network_nodes.csv")

# 2. UniProt Full Sequences
for nid, (uid, desc) in uniprots.items():
    url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, context=ctx, timeout=10) as resp:
            data = resp.read().decode("utf-8")
            lines = data.strip().split("\n")
            seq = "".join(lines[1:])
            header = f">{nid} | {desc} | UniProt:{uid} | Length:{len(seq)}aa"
            entries.append((header, seq))
            print(f"  + Downloaded {nid} ({uid}): {len(seq)} aa")
    except Exception as e:
        print(f"  ! Error downloading {nid} ({uid}): {e}")

# Write to FASTA
with open(OUT_FASTA, "w", encoding="utf-8") as f:
    for header, seq in entries:
        f.write(header + "\n")
        # 60 chars per line
        for i in range(0, len(seq), 60):
            f.write(seq[i:i+60] + "\n")

print(f"\nSaved {len(entries)} sequences to {OUT_FASTA}")

if __name__ == "__main__":
    pass
