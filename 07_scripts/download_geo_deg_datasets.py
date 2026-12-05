#!/usr/bin/env python3
"""
download_geo_deg_datasets.py
----------------------------
Downloads the optimal files for Differential Expression Gene (DEG) analysis
from NCBI GEO for the requested accessions:
- GSE209591 (RNA-seq: RHD / ARF / Normal)
- GSE185581 (tsRNA-seq: RHD vs Normal)
- GSE130033 (Microarray: Exosomal RNA in RHD)
- GSE88803  (Microarray: Valve Interstitial Cells normal vs calcified)
- GSE74235  (RNA-seq: PBMC response to Group A Streptococcus)
- GSE84003  (Microarray: RHD DNA Methylation profiling)
"""

import os
import sys
import ssl
import time
import urllib.request

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "raw_geo_datasets")
os.makedirs(DATA_DIR, exist_ok=True)

# Define dataset downloads
DOWNLOADS = [
    {
        "acc": "GSE209591",
        "type": "RNA-seq (RHD / ARF / Normal)",
        "files": [
            {
                "name": "GSE209591_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE209nnn/GSE209591/matrix/GSE209591_series_matrix.txt.gz",
                "purpose": "Sample clinical metadata & phenodata"
            },
            {
                "name": "GSE209591_Raw_counts_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE209nnn/GSE209591/suppl/GSE209591_Raw_counts_matrix.txt.gz",
                "purpose": "Raw gene counts matrix for DESeq2/edgeR DEG analysis"
            }
        ]
    },
    {
        "acc": "GSE185581",
        "type": "tsRNA-seq (RHD vs Normal)",
        "files": [
            {
                "name": "GSE185581_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185581/matrix/GSE185581_series_matrix.txt.gz",
                "purpose": "Sample metadata & sequencing annotations"
            },
            {
                "name": "GSE185581_Sample_All_Comparisons_of_Expresseds_tDR.xlsx",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE185nnn/GSE185581/suppl/GSE185581_Sample_All_Comparisons_of_Expresseds_tDR.xlsx",
                "purpose": "Processed expression & comparison tables across all samples"
            }
        ]
    },
    {
        "acc": "GSE130033",
        "type": "Microarray (Circulating Exosomal lncRNA/mRNA in RHD)",
        "files": [
            {
                "name": "GSE130033_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE130nnn/GSE130033/matrix/GSE130033_series_matrix.txt.gz",
                "purpose": "Expression matrix of probes + sample phenotype metadata"
            }
        ]
    },
    {
        "acc": "GSE88803",
        "type": "Microarray (Valve Interstitial Cells normal vs calcified)",
        "files": [
            {
                "name": "GSE88803_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE88nnn/GSE88803/matrix/GSE88803_series_matrix.txt.gz",
                "purpose": "Expression matrix of probes + sample phenotype metadata"
            }
        ]
    },
    {
        "acc": "GSE74235",
        "type": "RNA-seq (Group A Streptococcus PBMC response)",
        "files": [
            {
                "name": "GSE74235_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74235/matrix/GSE74235_series_matrix.txt.gz",
                "purpose": "Sample metadata & experimental conditions"
            },
            {
                "name": "GSE74235_GAS_HCQ_GenewiseCounts.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE74nnn/GSE74235/suppl/GSE74235_GAS_HCQ_GenewiseCounts.txt.gz",
                "purpose": "Raw gene-wise count matrix for DEG analysis"
            }
        ]
    },
    {
        "acc": "GSE84003",
        "type": "DNA Methylation (RHD Epigenetic profiling)",
        "files": [
            {
                "name": "GSE84003_series_matrix.txt.gz",
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84003/matrix/GSE84003_series_matrix.txt.gz",
                "purpose": "Differential methylation beta-values & clinical metadata"
            }
        ]
    }
]

def download_file(url, out_path, desc):
    if os.path.exists(out_path) and os.path.getsize(out_path) > 0:
        print(f"    [SKIP] Already exists: {os.path.basename(out_path)} ({os.path.getsize(out_path)/(1024*1024):.2f} MB)")
        return True
    
    print(f"    [DOWNLOADING] {os.path.basename(out_path)} ({desc})...")
    ctx = ssl._create_unverified_context()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    
    start = time.time()
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=60) as resp, open(out_path, "wb") as f_out:
            total_size = int(resp.headers.get("content-length", 0))
            downloaded = 0
            block_size = 1024 * 128
            while True:
                buf = resp.read(block_size)
                if not buf:
                    break
                f_out.write(buf)
                downloaded += len(buf)
                if total_size > 0:
                    percent = downloaded * 100 / total_size
                    print(f"\r      -> {downloaded / (1024*1024):.2f} MB / {total_size / (1024*1024):.2f} MB ({percent:.1f}%)", end="", flush=True)
                else:
                    print(f"\r      -> {downloaded / (1024*1024):.2f} MB", end="", flush=True)
            print()
        elapsed = time.time() - start
        final_size = os.path.getsize(out_path) / (1024 * 1024)
        print(f"    [DONE] Saved in {elapsed:.1f}s ({final_size:.2f} MB)")
        return True
    except Exception as e:
        print(f"\n    [ERROR] Failed to download {url}: {e}")
        if os.path.exists(out_path):
            os.remove(out_path)
        return False

def main():
    print("=" * 80)
    print("NCBI GEO DATASET DOWNLOADER FOR DEG ANALYSIS")
    print(f"Target Directory: {DATA_DIR}")
    print("=" * 80)
    
    success_count = 0
    total_files = sum(len(d["files"]) for d in DOWNLOADS)
    
    for item in DOWNLOADS:
        print(f"\n[+] {item['acc']} - {item['type']}")
        for f in item["files"]:
            out_file = os.path.join(DATA_DIR, f["name"])
            ok = download_file(f["url"], out_file, f["purpose"])
            if ok:
                success_count += 1
                
    print("\n" + "=" * 80)
    print(f"DOWNLOAD SUMMARY: {success_count}/{total_files} files ready in {DATA_DIR}")
    print("=" * 80)

if __name__ == "__main__":
    main()
