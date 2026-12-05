#!/usr/bin/env python3
"""
align_sequences.py
-------------------
Performs pairwise local alignment (Smith-Waterman with BLOSUM62 matrix)
between Streptococcal antigens/epitopes and Human cross-reactive targets.
Generates sequence_mimicry_alignments.csv.
"""

import os, csv

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
FASTA_PATH = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_sequences.fasta")
OUT_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "sequence_mimicry_alignments.csv")

# Standard BLOSUM62 scoring matrix
BLOSUM62 = {
    ('A', 'A'): 4, ('A', 'R'): -1, ('A', 'N'): -2, ('A', 'D'): -2, ('A', 'C'): 0, ('A', 'Q'): -1, ('A', 'E'): -1, ('A', 'G'): 0, ('A', 'H'): -2, ('A', 'I'): -1, ('A', 'L'): -1, ('A', 'K'): -1, ('A', 'M'): -1, ('A', 'F'): -2, ('A', 'P'): -1, ('A', 'S'): 1, ('A', 'T'): 0, ('A', 'W'): -3, ('A', 'Y'): -2, ('A', 'V'): 0,
    ('R', 'R'): 5, ('R', 'N'): 0, ('R', 'D'): -2, ('R', 'C'): -3, ('R', 'Q'): 1, ('R', 'E'): 0, ('R', 'G'): -2, ('R', 'H'): 0, ('R', 'I'): -3, ('R', 'L'): -2, ('R', 'K'): 2, ('R', 'M'): -1, ('R', 'F'): -3, ('R', 'P'): -2, ('R', 'S'): -1, ('R', 'T'): -1, ('R', 'W'): -3, ('R', 'Y'): -2, ('R', 'V'): -3,
    ('N', 'N'): 6, ('N', 'D'): 1, ('N', 'C'): -3, ('N', 'Q'): 0, ('N', 'E'): 0, ('N', 'G'): 0, ('N', 'H'): 1, ('N', 'I'): -3, ('N', 'L'): -3, ('N', 'K'): 0, ('N', 'M'): -2, ('N', 'F'): -3, ('N', 'P'): -2, ('N', 'S'): 1, ('N', 'T'): 0, ('N', 'W'): -4, ('N', 'Y'): -2, ('N', 'V'): -3,
    ('D', 'D'): 6, ('D', 'C'): -3, ('D', 'Q'): 0, ('D', 'E'): 2, ('D', 'G'): -1, ('D', 'H'): -1, ('D', 'I'): -3, ('D', 'L'): -4, ('D', 'K'): -1, ('D', 'M'): -3, ('D', 'F'): -3, ('D', 'P'): -1, ('D', 'S'): 0, ('D', 'T'): -1, ('D', 'W'): -4, ('D', 'Y'): -3, ('D', 'V'): -3,
    ('C', 'C'): 9, ('C', 'Q'): -3, ('C', 'E'): -4, ('C', 'G'): -3, ('C', 'H'): -3, ('C', 'I'): -1, ('C', 'L'): -1, ('C', 'K'): -3, ('C', 'M'): -1, ('C', 'F'): -2, ('C', 'P'): -3, ('C', 'S'): -1, ('C', 'T'): -1, ('C', 'W'): -2, ('C', 'Y'): -2, ('C', 'V'): -1,
    ('Q', 'Q'): 5, ('Q', 'E'): 2, ('Q', 'G'): -2, ('Q', 'H'): 0, ('Q', 'I'): -3, ('Q', 'L'): -2, ('Q', 'K'): 1, ('Q', 'M'): 0, ('Q', 'F'): -3, ('Q', 'P'): -1, ('Q', 'S'): 0, ('Q', 'T'): -1, ('Q', 'W'): -2, ('Q', 'Y'): -1, ('Q', 'V'): -2,
    ('E', 'E'): 5, ('E', 'G'): -2, ('E', 'H'): 0, ('E', 'I'): -3, ('E', 'L'): -3, ('E', 'K'): 1, ('E', 'M'): -2, ('E', 'F'): -3, ('E', 'P'): -1, ('E', 'S'): 0, ('E', 'T'): -1, ('E', 'W'): -3, ('E', 'Y'): -2, ('E', 'V'): -2,
    ('G', 'G'): 6, ('G', 'H'): -2, ('G', 'I'): -4, ('G', 'L'): -4, ('G', 'K'): -2, ('G', 'M'): -3, ('G', 'F'): -3, ('G', 'P'): -2, ('G', 'S'): 0, ('G', 'T'): -2, ('G', 'W'): -2, ('G', 'Y'): -3, ('G', 'V'): -3,
    ('H', 'H'): 8, ('H', 'I'): -3, ('H', 'L'): -3, ('H', 'K'): -1, ('H', 'M'): -2, ('H', 'F'): -1, ('H', 'P'): -2, ('H', 'S'): -1, ('H', 'T'): -2, ('H', 'W'): -2, ('H', 'Y'): 2, ('H', 'V'): -3,
    ('I', 'I'): 4, ('I', 'L'): 2, ('I', 'K'): -3, ('I', 'M'): 1, ('I', 'F'): 0, ('I', 'P'): -3, ('I', 'S'): -2, ('I', 'T'): -1, ('I', 'W'): -3, ('I', 'Y'): -1, ('I', 'V'): 3,
    ('L', 'L'): 4, ('L', 'K'): -2, ('L', 'M'): 2, ('L', 'F'): 0, ('L', 'P'): -3, ('L', 'S'): -2, ('L', 'T'): -1, ('L', 'W'): -2, ('L', 'Y'): -1, ('L', 'V'): 1,
    ('K', 'K'): 5, ('K', 'M'): -1, ('K', 'F'): -3, ('K', 'P'): -1, ('K', 'S'): 0, ('K', 'T'): -1, ('K', 'W'): -3, ('K', 'Y'): -2, ('K', 'V'): -2,
    ('M', 'M'): 5, ('M', 'F'): 0, ('M', 'P'): -2, ('M', 'S'): -1, ('M', 'T'): -1, ('M', 'W'): -1, ('M', 'Y'): -1, ('M', 'V'): 1,
    ('F', 'F'): 6, ('F', 'P'): -4, ('F', 'S'): -2, ('F', 'T'): -2, ('F', 'W'): 1, ('F', 'Y'): 3, ('F', 'V'): -1,
    ('P', 'P'): 7, ('P', 'S'): -1, ('P', 'T'): -1, ('P', 'W'): -4, ('P', 'Y'): -3, ('P', 'V'): -2,
    ('S', 'S'): 4, ('S', 'T'): 1, ('S', 'W'): -3, ('S', 'Y'): -2, ('S', 'V'): -2,
    ('T', 'T'): 5, ('T', 'W'): -2, ('T', 'Y'): -2, ('T', 'V'): 0,
    ('W', 'W'): 11, ('W', 'Y'): 2, ('W', 'V'): -3,
    ('Y', 'Y'): 7, ('Y', 'V'): -1,
    ('V', 'V'): 4,
}

def get_blosum(a, b):
    pair = (a.upper(), b.upper())
    if pair in BLOSUM62:
        return BLOSUM62[pair]
    rev = (b.upper(), a.upper())
    if rev in BLOSUM62:
        return BLOSUM62[rev]
    return -1

def smith_waterman(seq1, seq2, gap_open=-8, gap_extend=-2):
    n, m = len(seq1), len(seq2)
    H = [[0]*(m+1) for _ in range(n+1)]
    max_score = 0
    max_pos = (0, 0)

    for i in range(1, n+1):
        for j in range(1, m+1):
            match = H[i-1][j-1] + get_blosum(seq1[i-1], seq2[j-1])
            del_score = H[i-1][j] + gap_open
            ins_score = H[i][j-1] + gap_open
            H[i][j] = max(0, match, del_score, ins_score)
            if H[i][j] > max_score:
                max_score = H[i][j]
                max_pos = (i, j)

    # Traceback
    align1, align2 = [], []
    i, j = max_pos
    while i > 0 and j > 0 and H[i][j] > 0:
        score = H[i][j]
        diag = H[i-1][j-1]
        up = H[i-1][j]
        left = H[i][j-1]
        s_val = get_blosum(seq1[i-1], seq2[j-1])

        if score == diag + s_val:
            align1.append(seq1[i-1])
            align2.append(seq2[j-1])
            i -= 1
            j -= 1
        elif score == up + gap_open:
            align1.append(seq1[i-1])
            align2.append('-')
            i -= 1
        elif score == left + gap_open:
            align1.append('-')
            align2.append(seq2[j-1])
            j -= 1
        else:
            break

    align1 = "".join(reversed(align1))
    align2 = "".join(reversed(align2))
    start1 = i + 1
    end1 = max_pos[0]
    start2 = j + 1
    end2 = max_pos[1]

    # Metrics
    matches = sum(1 for a, b in zip(align1, align2) if a == b)
    positives = sum(1 for a, b in zip(align1, align2) if a != '-' and b != '-' and a != b and get_blosum(a, b) > 0)
    alen = len(align1)
    ident_pct = round(100.0 * matches / alen, 1) if alen else 0.0
    sim_pct = round(100.0 * (matches + positives) / alen, 1) if alen else 0.0

    match_line = []
    for a, b in zip(align1, align2):
        if a == b:
            match_line.append('|')
        elif a != '-' and b != '-' and get_blosum(a, b) > 0:
            match_line.append('+')
        else:
            match_line.append(' ')
    match_str = "".join(match_line)

    return {
        "score": max_score,
        "length": alen,
        "identity_pct": ident_pct,
        "similarity_pct": sim_pct,
        "align1": align1,
        "match_str": match_str,
        "align2": align2,
        "start1": start1, "end1": end1,
        "start2": start2, "end2": end2
    }

# Read sequences from FASTA
seq_dict = {}
with open(FASTA_PATH, "r", encoding="utf-8") as f:
    cur_id = None
    cur_seq = []
    for line in f:
        line = line.strip()
        if line.startswith(">"):
            if cur_id:
                seq_dict[cur_id] = "".join(cur_seq)
            cur_id = line[1:].split(" | ")[0].strip()
            cur_seq = []
        else:
            cur_seq.append(line)
    if cur_id:
        seq_dict[cur_id] = "".join(cur_seq)

print(f"Loaded {len(seq_dict)} sequences from FASTA.")

# Documented molecular mimicry pairs
pairs = [
    ("PEP_SPEB_PEPB", "HUM_VIM_NTER", "Direct 5/5 pentapeptide core identity (SpeB vs Endothelial Vimentin)", "S011a"),
    ("PEP_SPEB_PEPB", "HUM_VIM", "SpeB vs Full Human Vimentin (P08670)", "S011a"),
    ("PEP_HSP70_PEPA", "HUM_VIM_CTER", "Chaperone HSP70 vs Endothelial Vimentin C-terminal (6/7 match)", "S011b"),
    ("PEP_HSP70_PEPA", "HUM_VIM", "HSP70 vs Full Human Vimentin (P08670)", "S011b"),
    ("PEP_M5_163_177", "HUM_MYH_LMM25", "Dominant RHD CD4+ surgical clone cross-reactive pair (67% homology)", "S007, S008a"),
    ("PEP_M5_163_177", "HUM_MYH", "M5(163-177) vs Full Human Cardiac Myosin (P12883)", "S002b, S007"),
    ("PEP_M5_1_25", "HUM_MYH_LMM48", "CD8+ surgical clone cross-reactive pair (M5 N-terminal vs LMM48)", "S008a"),
    ("PEP_M5_83_103", "HUM_MYH", "Cross-reactive surgical clone TCR clonotype pair (87% homology with LMM10)", "S007"),
    ("PEP_M5_81_96", "HUM_MYH", "M5(81-96) HLA-DR53 binder vs Human Cardiac Myosin", "S003b, S008c"),
    ("PEP_M5_NT6", "HUM_MYH", "M5 NT6 carditis trigger vs Human Cardiac Myosin S2/rod", "S009b"),
    ("PEP_M5_B2", "HUM_MYH", "M5 B2 dominant T-cell epitope vs Human Cardiac Myosin", "S009a, S015a"),
    ("PEP_M5_C3", "HUM_MYH", "M5 conserved C3 epitope vs Human Cardiac Myosin", "S006a, S009c"),
    ("PEP_M5_P145", "HUM_MYH", "Conserved M5 Peptide 145 vs Cardiac Myosin", "S014a"),
    ("PEP_M5_P146", "HUM_MYH", "Conserved M5 Peptide 146 vs Cardiac Myosin", "S014a"),
    ("PEP_M5_P151", "HUM_MYH", "Conserved M5 Peptide 151 vs Cardiac Myosin", "S014a"),
    ("PEP_M5_B2", "HUM_TPM", "M5 B-repeat vs Human Tropomyosin (P09493)", "S015c"),
    ("PEP_M5_B3A", "HUM_TPM", "M5 B3A repeat vs Human Tropomyosin (P09493)", "S015c"),
    ("PEP_M5_163_177", "HUM_TPM", "M5(163-177) vs Human Tropomyosin (P09493)", "S015c"),
]

results = []
for p1, p2, desc, sids in pairs:
    if p1 not in seq_dict or p2 not in seq_dict:
        print(f"Skipping {p1} vs {p2} (one missing)")
        continue
    s1, s2 = seq_dict[p1], seq_dict[p2]
    res = smith_waterman(s1, s2)
    results.append({
        "GAS_Entity": p1,
        "GAS_Sequence": s1,
        "Human_Target": p2,
        "Target_Sequence_or_Length": s2 if len(s2) <= 30 else f"Full Protein ({len(s2)} aa)",
        "Alignment_Score_BLOSUM62": res["score"],
        "Percent_Identity": f"{res['identity_pct']}%",
        "Percent_Similarity": f"{res['similarity_pct']}%",
        "Aligned_Length": res["length"],
        "GAS_Align_Segment": f"{res['align1']} ({res['start1']}-{res['end1']})",
        "Match_Pattern": res["match_str"],
        "Human_Align_Segment": f"{res['align2']} ({res['start2']}-{res['end2']})",
        "Biological_Mimicry_Role": desc,
        "Study_IDs": sids,
    })

fieldnames = list(results[0].keys())
with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=fieldnames)
    w.writeheader()
    for r in results:
        w.writerow(r)

print(f"\nSuccessfully generated {OUT_CSV} with {len(results)} aligned mimicry pairs.")

print("\n=== TOP 6 MIMICRY ALIGNMENTS BY PERCENT SIMILARITY ===")
sorted_res = sorted(results, key=lambda x: float(x["Percent_Similarity"].replace("%","")), reverse=True)
for r in sorted_res[:6]:
    print(f"\n{r['GAS_Entity']} vs {r['Human_Target']} ({r['Percent_Identity']} Ident, {r['Percent_Similarity']} Sim, Score: {r['Alignment_Score_BLOSUM62']}):")
    print(f"  GAS   : {r['GAS_Align_Segment']}")
    print(f"  Match : {r['Match_Pattern']}")
    print(f"  Human : {r['Human_Align_Segment']}")
    print(f"  Role  : {r['Biological_Mimicry_Role']}")
