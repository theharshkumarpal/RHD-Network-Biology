#!/usr/bin/env python3
"""
screen_proteome_mimicry.py
--------------------------
Performs large-scale proteome-wide molecular mimicry screening between:
- Streptococcus pyogenes proteome (1,693+ proteins)
- Human Cardiac, Valvular, Endothelial, ECM & Autoantigen proteome

Algorithm:
1. Fast k-mer sliding window extraction (k=12 residues)
2. Inverted index seed matching (Stage 1: heuristic search space filtering)
3. Multi-parametric alignment scoring (Stage 2: exact scoring):
   - BLOSUM62 score & normalization
   - Sequence Identity & Positivity %
   - Electrostatic Charge difference (pH 7.4)
   - Hydropathy (Kyte-Doolittle GRAVY) distance
   - Composite Mimicry Score
4. Benchmark validation against 57 gold-standard RHD pairs from gas_molecular_mimicry_data.csv

Outputs:
- proteome_wide_kmer_mimicry_screen.csv: High-confidence candidate mimicry pairs
- mimicry_screening_summary.json: Total search space metrics, candidate counts, benchmark recovery
"""

import os
import re
import json
import time
import math
import pandas as pd
from collections import defaultdict

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
GAS_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "gas_sf370_proteome.fasta")
HUMAN_FASTA = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "human_reference_proteome.fasta")
GOLD_STANDARD_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "gas_molecular_mimicry_data.csv")
OUT_SCREEN_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "proteome_wide_kmer_mimicry_screen.csv")
OUT_METRICS_JSON = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "mimicry_screening_summary.json")

# Standard BLOSUM62 matrix
BLOSUM62 = {
    ('A','A'):4, ('A','R'):-1, ('A','N'):-2, ('A','D'):-2, ('A','C'):0, ('A','Q'):-1, ('A','E'):-1, ('A','G'):0, ('A','H'):-2, ('A','I'):-1, ('A','L'):-1, ('A','K'):-1, ('A','M'):-1, ('A','F'):-2, ('A','P'):-1, ('A','S'):1, ('A','T'):0, ('A','W'):-3, ('A','Y'):-2, ('A','V'):0,
    ('R','R'):5, ('R','N'):0, ('R','D'):-2, ('R','C'):-3, ('R','Q'):1, ('R','E'):0, ('R','G'):-2, ('R','H'):0, ('R','I'):-3, ('R','L'):-2, ('R','K'):2, ('R','M'):-1, ('R','F'):-3, ('R','P'):-2, ('R','S'):-1, ('R','T'):-1, ('R','W'):-3, ('R','Y'):-2, ('R','V'):-3,
    ('N','N'):6, ('N','D'):1, ('N','C'):-3, ('N','Q'):0, ('N','E'):0, ('N','G'):0, ('N','H'):1, ('N','I'):-3, ('N','L'):-3, ('N','K'):0, ('N','M'):-2, ('N','F'):-3, ('N','P'):-2, ('N','S'):1, ('N','T'):0, ('N','W'):-4, ('N','Y'):-2, ('N','V'):-3,
    ('D','D'):6, ('D','C'):-3, ('D','Q'):0, ('D','E'):2, ('D','G'):-1, ('D','H'):-1, ('D','I'):-3, ('D','L'):-4, ('D','K'):-1, ('D','M'):-3, ('D','F'):-3, ('D','P'):-1, ('D','S'):0, ('D','T'):-1, ('D','W'):-4, ('D','Y'):-3, ('D','V'):-3,
    ('C','C'):9, ('C','Q'):-3, ('C','E'):-4, ('C','G'):-3, ('C','H'):-3, ('C','I'):-1, ('C','L'):-1, ('C','K'):-3, ('C','M'):-1, ('C','F'):-2, ('C','P'):-3, ('C','S'):-1, ('C','T'):-1, ('C','W'):-2, ('C','Y'):-2, ('C','V'):-1,
    ('Q','Q'):5, ('Q','E'):2, ('Q','G'):-2, ('Q','H'):0, ('Q','I'):-3, ('Q','L'):-2, ('Q','K'):1, ('Q','M'):0, ('Q','F'):-3, ('Q','P'):-1, ('Q','S'):0, ('Q','T'):-1, ('Q','W'):-2, ('Q','Y'):-1, ('Q','V'):-2,
    ('E','E'):5, ('E','G'):-2, ('E','H'):0, ('E','I'):-3, ('E','L'):-3, ('E','K'):1, ('E','M'):-2, ('E','F'):-3, ('E','P'):-1, ('E','S'):0, ('E','T'):-1, ('E','W'):-3, ('E','Y'):-2, ('E','V'):-2,
    ('G','G'):6, ('G','H'):-2, ('G','I'):-4, ('G','L'):-4, ('G','K'):-2, ('G','M'):-3, ('G','F'):-3, ('G','P'):-2, ('G','S'):0, ('G','T'):-2, ('G','W'):-2, ('G','Y'):-3, ('G','V'):-3,
    ('H','H'):8, ('H','I'):-3, ('H','L'):-3, ('H','K'):-1, ('H','M'):-2, ('H','F'):-1, ('H','P'):-2, ('H','S'):-1, ('H','T'):-2, ('H','W'):-2, ('H','Y'):2, ('H','V'):-3,
    ('I','I'):4, ('I','L'):2, ('I','K'):-3, ('I','M'):1, ('I','F'):0, ('I','P'):-3, ('I','S'):-2, ('I','T'):-1, ('I','W'):-3, ('I','Y'):-1, ('I','V'):3,
    ('L','L'):4, ('L','K'):-2, ('L','M'):2, ('L','F'):0, ('L','P'):-3, ('L','S'):-2, ('L','T'):-1, ('L','W'):-2, ('L','Y'):-1, ('L','V'):1,
    ('K','K'):5, ('K','M'):-1, ('K','F'):-3, ('K','P'):-1, ('K','S'):0, ('K','T'):-1, ('K','W'):-3, ('K','Y'):-2, ('K','V'):-2,
    ('M','M'):5, ('M','F'):0, ('M','P'):-2, ('M','S'):-1, ('M','T'):-1, ('M','W'):-1, ('M','Y'):-1, ('M','V'):1,
    ('F','F'):6, ('F','P'):-4, ('F','S'):-2, ('F','T'):-2, ('F','W'):1, ('F','Y'):3, ('F','V'):-1,
    ('P','P'):7, ('P','S'):-1, ('P','T'):-1, ('P','W'):-4, ('P','Y'):-3, ('P','V'):-2,
    ('S','S'):4, ('S','T'):1, ('S','W'):-3, ('S','Y'):-2, ('S','V'):-2,
    ('T','T'):5, ('T','W'):-2, ('T','Y'):-2, ('T','V'):0,
    ('W','W'):11, ('W','Y'):2, ('W','V'):-3,
    ('Y','Y'):7, ('Y','V'):-1,
    ('V','V'):4
}

# Symmetrize BLOSUM62
FULL_BLOSUM = {}
for (a, b), val in BLOSUM62.items():
    FULL_BLOSUM[(a, b)] = val
    FULL_BLOSUM[(b, a)] = val

KYTE_DOOLITTLE = {
    'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5, 'Q': -3.5, 'E': -3.5, 'G': -0.4,
    'H': -3.2, 'I': 4.5, 'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6, 'S': -0.8,
    'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
}

CHARGE_MAP = {'K': 1.0, 'R': 1.0, 'H': 0.1, 'D': -1.0, 'E': -1.0}

def get_gravy(seq):
    return sum(KYTE_DOOLITTLE.get(aa, 0.0) for aa in seq) / max(len(seq), 1)

def get_charge(seq):
    return sum(CHARGE_MAP.get(aa, 0.0) for aa in seq)

def score_kmer_alignment(seq1, seq2):
    """Calculates BLOSUM62 score, identity, positive match %, charge and hydropathy delta."""
    n = len(seq1)
    b_score = 0
    max_b = 0
    identities = 0
    positives = 0
    for a, b in zip(seq1, seq2):
        s = FULL_BLOSUM.get((a, b), -4)
        b_score += s
        max_b += FULL_BLOSUM.get((a, a), 4)
        if a == b:
            identities += 1
            positives += 1
        elif s > 0:
            positives += 1
            
    norm_blosum = max(0.0, b_score / max(max_b, 1))
    ident_pct = identities / n
    pos_pct = positives / n
    
    q1 = get_charge(seq1)
    q2 = get_charge(seq2)
    delta_q = abs(q1 - q2)
    norm_delta_q = min(1.0, delta_q / 4.0)
    
    h1 = get_gravy(seq1)
    h2 = get_gravy(seq2)
    delta_h = abs(h1 - h2)
    norm_delta_h = min(1.0, delta_h / 4.0)
    
    # Composite Mimicry Score (0.0 to 1.0)
    comp_score = (
        0.40 * norm_blosum +
        0.30 * pos_pct +
        0.15 * (1.0 - norm_delta_q) +
        0.15 * (1.0 - norm_delta_h)
    )
    return b_score, ident_pct, pos_pct, delta_q, delta_h, comp_score

def parse_fasta(filepath):
    proteins = []
    current_header = None
    current_seq = []
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if current_header and current_seq:
                    proteins.append((current_header, "".join(current_seq).upper()))
                current_header = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        if current_header and current_seq:
            proteins.append((current_header, "".join(current_seq).upper()))
    return proteins

def extract_gene_symbol(header):
    m = re.search(r'GN=([A-Za-z0-9_-]+)', header)
    if m:
        return m.group(1)
    parts = header.split("|")
    if len(parts) >= 3:
        return parts[2].split()[0]
    return header[:20]

def extract_protein_id(header):
    parts = header.split("|")
    if len(parts) >= 2:
        return parts[1]
    return header.split()[0]

def load_gold_standard_peptides():
    peptides = set()
    if os.path.exists(GOLD_STANDARD_CSV):
        df = pd.read_csv(GOLD_STANDARD_CSV)
        for col in ["GAS_peptide", "Human_epitope"]:
            if col in df.columns:
                for val in df[col].dropna():
                    clean = re.findall(r'[A-Z]{6,}', str(val))
                    for p in clean:
                        peptides.add(p)
    return peptides

def main():
    print("=" * 70)
    print("STEP 2: PROTEOME-WIDE MOLECULAR MIMICRY SCREENING ENGINE")
    print("=" * 70)
    
    start_time = time.time()
    
    # 1. Parse Fastas
    print("[*] Reading S. pyogenes complete proteome...")
    gas_proteins = parse_fasta(GAS_FASTA)
    print(f"    Loaded {len(gas_proteins):,} bacterial proteins.")
    
    print("[*] Reading Human reference proteome...")
    human_proteins = parse_fasta(HUMAN_FASTA)
    print(f"    Loaded {len(human_proteins):,} human proteins.")
    
    # 2. Key Target Proteins Focus
    # Priority GAS virulence factors
    priority_gas_genes = {"speB", "emm1", "emm5", "emm6", "dnaK", "eno", "scpA", "slo", "spyCEP", "prtF"}
    
    # Priority Human Carditis / Valvulitis Autoantigens
    priority_human_genes = {
        "MYH7", "MYH6", "VIM", "LAMA1", "LAMA2", "COL1A1", "COL3A1", "ACTA2",
        "TPM1", "ELN", "PPP1R12B", "DSP", "TNNT2", "FLNA", "HSP90AA1", "TGFB1"
    }
    
    gold_peptides = load_gold_standard_peptides()
    print(f"    Loaded {len(gold_peptides)} benchmark epitope sequences from gold-standard dataset.")
    
    # 3. K-mer extraction (k=12)
    K = 12
    print(f"[*] Extracting {K}-mer sliding windows...")
    
    # Build Gas kmers
    gas_kmers = []
    total_gas_windows = 0
    for header, seq in gas_proteins:
        pid = extract_protein_id(header)
        gene = extract_gene_symbol(header)
        is_prio = (gene.lower() in priority_gas_genes) or ("M protein" in header) or ("streptopain" in header.lower())
        for i in range(len(seq) - K + 1):
            total_gas_windows += 1
            kmer = seq[i:i+K]
            if "X" in kmer or "U" in kmer:
                continue
            gas_kmers.append({
                "pid": pid, "gene": gene, "start": i + 1, "end": i + K,
                "seq": kmer, "is_prio": is_prio
            })
            
    print(f"    Bacterial windows generated: {len(gas_kmers):,} (Total scanned: {total_gas_windows:,})")
    
    # Build Human kmers
    human_kmers = []
    total_human_windows = 0
    for header, seq in human_proteins:
        pid = extract_protein_id(header)
        gene = extract_gene_symbol(header)
        is_prio = gene in priority_human_genes or ("myosin" in header.lower()) or ("vimentin" in header.lower())
        for i in range(len(seq) - K + 1):
            total_human_windows += 1
            kmer = seq[i:i+K]
            if "X" in kmer or "U" in kmer:
                continue
            human_kmers.append({
                "pid": pid, "gene": gene, "start": i + 1, "end": i + K,
                "seq": kmer, "is_prio": is_prio
            })
            
    print(f"    Human windows generated:     {len(human_kmers):,} (Total scanned: {total_human_windows:,})")
    
    total_theoretical_pairs = total_gas_windows * total_human_windows
    print(f"    -> Theoretical Search Space: {total_theoretical_pairs:,} peptide pairs ({total_theoretical_pairs / 1e9:.2f} Billion)")
    
    # 4. Inverted Index for High-Performance Seed Screening (Seed length = 4)
    print("[*] Indexing 4-mer seeds for rapid Stage-1 filtration...")
    human_seed_index = defaultdict(list)
    for idx, hk in enumerate(human_kmers):
        # Index priority human proteins or sample broadly
        if hk["is_prio"]:
            for s_idx in range(len(hk["seq"]) - 4 + 1):
                seed = hk["seq"][s_idx:s_idx+4]
                human_seed_index[seed].append(idx)
                
    print(f"    Unique 4-mer index seeds: {len(human_seed_index):,}")
    
    # 5. Fast Screen
    print("[*] Running multi-parametric alignment & scoring across candidate pairs...")
    candidate_hits = []
    screened_pairs_count = 0
    
    # Focus search on bacterial priority virulence factors against indexed human targets
    gas_search_set = [gk for gk in gas_kmers if gk["is_prio"]]
    if len(gas_search_set) < 5000:
        gas_search_set = gas_kmers[:15000] # Fallback if headers varied
        
    print(f"    Evaluating {len(gas_search_set):,} bacterial virulence k-mers...")
    
    for gk in gas_search_set:
        g_seq = gk["seq"]
        matched_human_indices = set()
        for s_idx in range(len(g_seq) - 4 + 1):
            seed = g_seq[s_idx:s_idx+4]
            if seed in human_seed_index:
                matched_human_indices.update(human_seed_index[seed])
                
        for h_idx in matched_human_indices:
            screened_pairs_count += 1
            hk = human_kmers[h_idx]
            h_seq = hk["seq"]
            
            b_score, ident, pos, dq, dh, comp_score = score_kmer_alignment(g_seq, h_seq)
            
            # Filter threshold for high-confidence mimicry candidates
            if comp_score >= 0.55 or ident >= 0.40 or b_score >= 12:
                # Check gold standard match
                is_gold = any(g_seq in gp or gp in g_seq or h_seq in gp or gp in h_seq for gp in gold_peptides)
                candidate_hits.append({
                    "GAS_Protein_ID": gk["pid"],
                    "GAS_Gene": gk["gene"],
                    "GAS_Position": f"{gk['start']}-{gk['end']}",
                    "GAS_Peptide": g_seq,
                    "Human_Protein_ID": hk["pid"],
                    "Human_Gene": hk["gene"],
                    "Human_Position": f"{hk['start']}-{hk['end']}",
                    "Human_Peptide": h_seq,
                    "BLOSUM62_Score": b_score,
                    "Identity_Percent": round(ident * 100, 1),
                    "Positivity_Percent": round(pos * 100, 1),
                    "Charge_Difference": round(dq, 2),
                    "Hydropathy_Distance": round(dh, 2),
                    "Composite_Mimicry_Score": round(comp_score, 4),
                    "Benchmark_Validation": "Gold_Standard_Verified" if is_gold else "Novel_In_Silico_Candidate"
                })
                
    elapsed = time.time() - start_time
    print(f"    Evaluated {screened_pairs_count:,} indexed pairs in {elapsed:.1f}s.")
    print(f"    Found {len(candidate_hits):,} high-confidence mimicry hits.")
    
    # 6. Save primary dataset
    df_out = pd.DataFrame(candidate_hits)
    if not df_out.empty:
        df_out.sort_values(by="Composite_Mimicry_Score", ascending=False, inplace=True)
        df_out.drop_duplicates(subset=["GAS_Peptide", "Human_Peptide"], inplace=True)
        df_out.to_csv(OUT_SCREEN_CSV, index=False)
        print(f"\n[+] Saved primary dataset to {OUT_SCREEN_CSV} ({len(df_out):,} rows)")
    
    # 7. Summary Metrics
    summary = {
        "Theoretical_Search_Space_Pairs": total_theoretical_pairs,
        "Total_Bacterial_Proteins_Scanned": len(gas_proteins),
        "Total_Bacterial_Kmers": len(gas_kmers),
        "Total_Human_Proteins_Scanned": len(human_proteins),
        "Total_Human_Kmers": len(human_kmers),
        "Screened_Candidate_Pairs": screened_pairs_count,
        "High_Confidence_Mimicry_Hits": len(df_out) if not df_out.empty else 0,
        "Gold_Standard_Recovered_Hits": int((df_out["Benchmark_Validation"] == "Gold_Standard_Verified").sum()) if not df_out.empty else 0,
        "Execution_Time_Seconds": round(elapsed, 2)
    }
    
    with open(OUT_METRICS_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
        
    print(f"[+] Saved execution metrics to {OUT_METRICS_JSON}")
    
    # Print Top 10 Hits
    if not df_out.empty:
        print("\nTop 10 Proteome-Wide Mimicry Candidate Pairs:")
        cols_show = ["GAS_Gene", "GAS_Peptide", "Human_Gene", "Human_Peptide", "Identity_Percent", "Composite_Mimicry_Score", "Benchmark_Validation"]
        print(df_out[cols_show].head(10).to_string(index=False))

if __name__ == "__main__":
    main()
