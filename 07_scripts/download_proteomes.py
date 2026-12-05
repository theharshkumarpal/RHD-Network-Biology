#!/usr/bin/env python3
"""
download_proteomes.py
---------------------
Downloads full reference proteomes from UniProt:
1. Streptococcus pyogenes (strain SF370 / serotype M1, UP000000750) + M5/M6/M19 variants
2. Homo sapiens Swiss-Prot canonical reviewed proteome (UP000005640, 20,400 proteins)

Outputs:
- gas_sf370_proteome.fasta
- human_reference_proteome.fasta
"""

import os
import sys
import ssl
import time
import urllib.request

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
GAS_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "gas_sf370_proteome.fasta")
HUMAN_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "human_reference_proteome.fasta")

ctx = ssl._create_unverified_context()
HEADERS = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) RHD-BTP/1.0"}

def download_stream(url, output_path, desc):
    print(f"[*] Downloading {desc}...")
    start = time.time()
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, context=ctx, timeout=180) as resp, open(output_path, "wb") as f_out:
        total_bytes = 0
        while True:
            chunk = resp.read(65536)
            if not chunk:
                break
            f_out.write(chunk)
            total_bytes += len(chunk)
            if total_bytes % (2 * 1024 * 1024) < 65536:
                print(f"    ... downloaded {total_bytes / (1024*1024):.1f} MB", end="\r", flush=True)
    elapsed = time.time() - start
    print(f"\n    -> Successfully saved {output_path} ({total_bytes / (1024*1024):.2f} MB in {elapsed:.1f}s)")

def count_fasta(fasta_path):
    count = 0
    total_aa = 0
    with open(fasta_path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith(">"):
                count += 1
            else:
                total_aa += len(line.strip())
    return count, total_aa

def main():
    print("=" * 70)
    print("STEP 1: ACQUIRING BACTERIAL & HUMAN REFERENCE DATASETS")
    print("=" * 70)
    
    # 1. S. pyogenes complete proteome
    gas_url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=(proteome:UP000000750)"
    download_stream(gas_url, GAS_FASTA, "Streptococcus pyogenes M1 (SF370) Complete Proteome")
    
    # Also append M5 protein (P02977) and M6 protein (P02976) if not in SF370 (M1)
    extra_uids = ["P02977", "P02976", "Q99XV4"]
    with open(GAS_FASTA, "a", encoding="utf-8") as f_out:
        for uid in extra_uids:
            try:
                e_url = f"https://rest.uniprot.org/uniprotkb/{uid}.fasta"
                req = urllib.request.Request(e_url, headers=HEADERS)
                with urllib.request.urlopen(req, context=ctx, timeout=15) as resp:
                    f_out.write("\n" + resp.read().decode("utf-8"))
            except Exception as e:
                pass
                
    gas_count, gas_aa = count_fasta(GAS_FASTA)
    print(f"    [GAS Proteome Complete] Proteins: {gas_count:,} | Total Amino Acids: {gas_aa:,}")
    
    # 2. Human Swiss-Prot Reviewed Canonical Proteome
    human_url = "https://rest.uniprot.org/uniprotkb/stream?format=fasta&query=(proteome:UP000005640)+AND+(reviewed:true)"
    download_stream(human_url, HUMAN_FASTA, "Homo sapiens Canonical Reviewed Proteome (Swiss-Prot)")
    human_count, human_aa = count_fasta(HUMAN_FASTA)
    print(f"    [Human Proteome Complete] Proteins: {human_count:,} | Total Amino Acids: {human_aa:,}")
    
    print("\n" + "=" * 70)
    print("DATASET ACQUISITION COMPLETE!")
    print(f"Bacterial Search Space: {gas_count:,} proteins ({gas_aa:,} residues)")
    print(f"Human Search Space:     {human_count:,} proteins ({human_aa:,} residues)")
    print("=" * 70)

if __name__ == "__main__":
    main()
