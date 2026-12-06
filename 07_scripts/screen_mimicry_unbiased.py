#!/usr/bin/env python3
"""
screen_mimicry_unbiased.py
--------------------------
Unbiased, null-calibrated sequence-mimicry screen: every S. pyogenes protein against
EVERY human protein (20,414 UniProt reviewed entries).

Why this replaces screen_full_pathogen_mimicry.py as the basis of the network
  * That screen only indexed ~550 human proteins that were chosen beforehand
    (myosins, vimentin, laminin, collagens, ...), so it could only "find" targets that
    were already believed in.
  * It had no null model, so a score had no meaning, and its "Gold_Standard_Verified"
    flag only checked whether EITHER peptide overlapped a published epitope.

Method (BLAST-like, ungapped, vectorised)
  1. Seed: an exact shared 5-mer (pentapeptide) with >= 3 distinct residues.
  2. Extend the seed in both directions (up to 12 residues each side) with BLOSUM62 and
     keep the best-scoring segment: the HSP score.
  3. Per (S. pyogenes protein, human protein) pair keep the best HSP.
  4. Two nulls, each N_SHUFFLES times, through the identical pipeline:
       global : every S. pyogenes protein shuffled (composition kept);
       local  : residues shuffled inside 20-residue blocks, so coiled-coil and other
                locally biased compositions are kept (the stricter, more realistic null).
     The empirical FDR of a score s is
         mean(null pairs with best HSP >= s) / observed pairs with best HSP >= s,
     made monotone (q-value style). The reported FDR is the larger of the two nulls.
  5. HSPs where either aligned segment has < 50% distinct residues (collagen GXY repeats,
     poly-Q, ...) are flagged Low_Complexity. Shuffling destroys repeats, so the null
     does not cover them and they must not be reported as statistically significant.
  6. HSPs containing a Walker-A (P-loop) or ABC-signature motif are flagged Conserved_Motif:
     they reflect deep homology of nucleotide-binding domains, not mimicry of an exposed epitope.

Outputs (04_sequence_structural_mimicry/unbiased_screen/)
  gas_human_pair_hits.csv.gz        one row per pair with FDR <= 0.25
  curated_pair_recovery.csv         how the screen scores each experimentally supported pair
  unbiased_screen_summary.json      counts, null calibration, parameters
"""

import os
import re
import sys
import json
import time
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from screen_full_pathogen_mimicry import FULL_BLOSUM, parse_fasta  # noqa: E402

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SEQ_DIR = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry")
OUT_DIR = os.path.join(SEQ_DIR, "unbiased_screen")

SEED = 5            # exact shared k-mer that starts a hit
FLANK = 12          # residues the seed may extend on each side
N_SHUFFLES = 5
RNG_SEED = 20261206
FDR_KEEP = 0.25     # pairs above this are not written
MIN_DISTINCT_SEED = 3
AA = "ACDEFGHIKLMNPQRSTVWY"
PAD = 20


def blosum_matrix():
    m = np.full((21, 21), -4, dtype=np.int16)
    for (a, b), v in FULL_BLOSUM.items():
        m[AA.index(a), AA.index(b)] = v
    return m


M = blosum_matrix()
LUT = np.full(256, PAD, dtype=np.int8)
for i, a in enumerate(AA):
    LUT[ord(a)] = i


def meta(header):
    pid = header.split("|")[1] if "|" in header else header.split()[0]
    gm = re.search(r"GN=([A-Za-z0-9_.-]+)", header)
    name = header.split(" OS=")[0].split(" ", 1)[1] if " " in header else header
    return pid, (gm.group(1) if gm else pid), name


def encode(seqs):
    """Concatenate sequences with a PAD gap so extensions never cross a protein boundary."""
    gap = np.full(FLANK + SEED, PAD, dtype=np.int8)
    parts, starts, pos = [gap], [], len(gap)
    for s in seqs:
        arr = LUT[np.frombuffer(s.encode("ascii", "ignore"), dtype=np.uint8)]
        starts.append(pos)
        parts += [arr, gap]
        pos += len(arr) + len(gap)
    return np.concatenate(parts), np.array(starts, dtype=np.int64)


def seed_codes(arr):
    n = len(arr) - SEED + 1
    code = np.zeros(n, dtype=np.int64)
    ok = np.ones(n, dtype=bool)
    for k in range(SEED):
        col = arr[k:k + n].astype(np.int64)
        ok &= col < PAD
        code = code * 20 + np.where(col < PAD, col, 0)
    # at least MIN_DISTINCT_SEED distinct residues in the seed
    win = np.stack([arr[k:k + n] for k in range(SEED)], axis=1)
    srt = np.sort(win, axis=1)
    distinct = 1 + (np.diff(srt, axis=1) != 0).sum(axis=1)
    ok &= distinct >= MIN_DISTINCT_SEED
    return code, ok


class HumanIndex:
    def __init__(self, seqs):
        self.arr, self.starts = encode(seqs)
        code, ok = seed_codes(self.arr)
        self.pos = np.nonzero(ok)[0].astype(np.int64)
        c = code[self.pos]
        order = np.argsort(c, kind="stable")
        self.pos = self.pos[order]
        self.codes = c[order]

    def protein_of(self, p):
        return np.searchsorted(self.starts, p, side="right") - 1


def extend(g_arr, h_arr, gp, hp):
    """Best ungapped segment containing the seed at (gp, hp): score, left, right, identities."""
    offs = np.arange(SEED)
    seed_sc = M[g_arr[gp[:, None] + offs], h_arr[hp[:, None] + offs]].sum(axis=1).astype(np.int32)
    seed_id = (g_arr[gp[:, None] + offs] == h_arr[hp[:, None] + offs]).sum(axis=1)
    lo = np.arange(1, FLANK + 1)
    # left: residues gp-1, gp-2, ...
    gl, hl = g_arr[gp[:, None] - lo], h_arr[hp[:, None] - lo]
    cl = np.cumsum(M[gl, hl], axis=1, dtype=np.int32)
    il = np.cumsum(gl == hl, axis=1)
    # right: residues gp+SEED, ...
    gr, hr = g_arr[gp[:, None] + SEED + lo - 1], h_arr[hp[:, None] + SEED + lo - 1]
    cr = np.cumsum(M[gr, hr], axis=1, dtype=np.int32)
    ir = np.cumsum(gr == hr, axis=1)
    ln = np.where(cl.max(axis=1) > 0, cl.argmax(axis=1) + 1, 0)
    rn = np.where(cr.max(axis=1) > 0, cr.argmax(axis=1) + 1, 0)
    lsc = np.where(ln > 0, cl[np.arange(len(gp)), np.maximum(ln - 1, 0)], 0)
    rsc = np.where(rn > 0, cr[np.arange(len(gp)), np.maximum(rn - 1, 0)], 0)
    lid = np.where(ln > 0, il[np.arange(len(gp)), np.maximum(ln - 1, 0)], 0)
    rid = np.where(rn > 0, ir[np.arange(len(gp)), np.maximum(rn - 1, 0)], 0)
    return seed_sc + lsc + rsc, ln, rn, seed_id + lid + rid


def screen(g_seqs, hidx, chunk=60000):
    """Return one row per (gas protein index, human protein index): best HSP."""
    g_arr, g_starts = encode(g_seqs)
    gcode, gok = seed_codes(g_arr)
    gpos_all = np.nonzero(gok)[0].astype(np.int64)
    frames, n_pairs_evaluated = [], 0
    for i in range(0, len(gpos_all), chunk):
        gp = gpos_all[i:i + chunk]
        c = gcode[gp]
        lo = np.searchsorted(hidx.codes, c, side="left")
        hi = np.searchsorted(hidx.codes, c, side="right")
        cnt = hi - lo
        if cnt.sum() == 0:
            continue
        rep_g = np.repeat(gp, cnt)
        within = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        hp = hidx.pos[np.repeat(lo, cnt) + within]
        n_pairs_evaluated += len(hp)
        score, ln, rn, ident = extend(g_arr, hidx.arr, rep_g, hp)
        gi = np.searchsorted(g_starts, rep_g, side="right") - 1
        hi_ = hidx.protein_of(hp)
        df = pd.DataFrame({
            "g": gi, "h": hi_, "score": score,
            "g_start": rep_g - g_starts[gi] - ln, "h_start": hp - hidx.starts[hi_] - ln,
            "length": SEED + ln + rn, "identities": ident, "n_seeds": 1})
        frames.append(reduce_pairs(df))
    out = reduce_pairs(pd.concat(frames, ignore_index=True)) if frames else pd.DataFrame()
    return out, n_pairs_evaluated


def reduce_pairs(df):
    n = df.groupby(["g", "h"], sort=False)["n_seeds"].sum().rename("n_seeds")
    best = df.sort_values("score", ascending=False, kind="stable").drop_duplicates(["g", "h"])
    return best.drop(columns="n_seeds").merge(n, left_on=["g", "h"], right_index=True)


def block_shuffle(seq, rng, block=20):
    out = []
    for i in range(0, len(seq), block):
        out.append("".join(rng.permutation(list(seq[i:i + block]))))
    return "".join(out)


def empirical_fdr(obs_scores, null_scores):
    """q-value style FDR for every integer score from the null score lists (each sorted)."""
    obs_scores = np.sort(obs_scores)
    grid = np.arange(int(obs_scores.min()), int(obs_scores.max()) + 1)
    n_obs_ge = len(obs_scores) - np.searchsorted(obs_scores, grid, side="left")
    n_null_ge = np.mean([len(ns) - np.searchsorted(ns, grid, side="left") for ns in null_scores], axis=0)
    raw = np.where(n_obs_ge > 0, n_null_ge / np.maximum(n_obs_ge, 1), 1.0)
    return dict(zip(grid.tolist(), np.minimum.accumulate(np.minimum(raw, 1.0)).tolist()))


WALKER_A = re.compile(r"G.{4}GK[ST]")
ABC_SIGNATURE = re.compile(r"LSGGQ")


def conserved_motif(*segments):
    return any(WALKER_A.search(x) or ABC_SIGNATURE.search(x) for x in segments)


def low_complexity(seq, start, length):
    seg = seq[start:start + length]
    return len(seg) > 0 and len(set(seg)) / len(seg) < 0.5


def main():
    t0 = time.time()
    print("=" * 78)
    print("UNBIASED MIMICRY SCREEN: all S. pyogenes proteins x all human proteins, with shuffle null")
    print("=" * 78)
    # The file named "SF370 proteome" also holds one S. aureus entry (protein A, P02976); keep S. pyogenes only.
    gas = [(h, q) for h, q in parse_fasta(os.path.join(SEQ_DIR, "gas_sf370_proteome.fasta"))
           if "OS=Streptococcus pyogenes" in h]
    hum = parse_fasta(os.path.join(SEQ_DIR, "human_reference_proteome.fasta"))
    g_meta = [meta(h) for h, _ in gas]
    h_meta = [meta(h) for h, _ in hum]
    g_seq = [s for _, s in gas]
    h_seq = [s for _, s in hum]
    print(f"[*] {len(gas):,} S. pyogenes proteins, {len(hum):,} human proteins")

    hidx = HumanIndex(h_seq)
    print(f"[*] Human 5-mer index: {len(hidx.pos):,} seed positions")

    obs, n_eval = screen(g_seq, hidx)
    print(f"[+] Observed: {len(obs):,} protein pairs with a shared pentapeptide "
          f"({n_eval:,} seed pairs extended), {time.time() - t0:.0f}s")

    rng = np.random.default_rng(RNG_SEED)
    nulls = {"global": [], "local": []}
    for kind in nulls:
        for k in range(N_SHUFFLES):
            if kind == "global":
                shuf = ["".join(rng.permutation(list(x))) for x in g_seq]
            else:
                shuf = [block_shuffle(x, rng) for x in g_seq]
            nul, _ = screen(shuf, hidx)
            nulls[kind].append(np.sort(nul["score"].to_numpy()))
            print(f"    {kind} null {k + 1}/{N_SHUFFLES}: {len(nul):,} pairs, max score {int(nul['score'].max())}")
    fdr_global = empirical_fdr(obs["score"].to_numpy(), nulls["global"])
    fdr_local = empirical_fdr(obs["score"].to_numpy(), nulls["local"])
    fdr_of = {k: max(fdr_global[k], fdr_local[k]) for k in fdr_global}
    null_scores = nulls["global"] + nulls["local"]
    obs["FDR_Global_Null"] = obs["score"].map(fdr_global)
    obs["FDR_Local_Null"] = obs["score"].map(fdr_local)
    obs["FDR"] = obs["score"].map(fdr_of)

    keep = obs[obs["FDR"] <= FDR_KEEP].copy()
    keep["GAS_Protein_ID"] = [g_meta[i][0] for i in keep["g"]]
    keep["GAS_Gene"] = [g_meta[i][1] for i in keep["g"]]
    keep["GAS_Protein_Name"] = [g_meta[i][2] for i in keep["g"]]
    keep["Human_Protein_ID"] = [h_meta[i][0] for i in keep["h"]]
    keep["Human_Gene"] = [h_meta[i][1] for i in keep["h"]]
    keep["Human_Protein_Name"] = [h_meta[i][2] for i in keep["h"]]
    keep["GAS_Segment"] = [g_seq[g][s:s + L] for g, s, L in zip(keep["g"], keep["g_start"], keep["length"])]
    keep["Human_Segment"] = [h_seq[h][s:s + L] for h, s, L in zip(keep["h"], keep["h_start"], keep["length"])]
    keep["Low_Complexity"] = [low_complexity(g_seq[g], s, L) or low_complexity(h_seq[h], t, L)
                              for g, h, s, t, L in zip(keep["g"], keep["h"], keep["g_start"], keep["h_start"], keep["length"])]
    keep["Conserved_Motif"] = [conserved_motif(a, b) for a, b in zip(keep["GAS_Segment"], keep["Human_Segment"])]
    keep["Identity_Percent"] = (100 * keep["identities"] / keep["length"]).round(1)
    keep = keep.rename(columns={"score": "HSP_BLOSUM62_Score", "length": "Segment_Length",
                                "g_start": "GAS_Start0", "h_start": "Human_Start0", "n_seeds": "Shared_Pentapeptides"})
    keep["GAS_Start"] = keep["GAS_Start0"] + 1
    keep["Human_Start"] = keep["Human_Start0"] + 1
    for c in ["FDR", "FDR_Global_Null", "FDR_Local_Null"]:
        keep[c] = keep[c].round(5)
    cols = ["GAS_Protein_ID", "GAS_Gene", "GAS_Protein_Name", "Human_Protein_ID", "Human_Gene", "Human_Protein_Name",
            "HSP_BLOSUM62_Score", "Segment_Length", "Identity_Percent", "GAS_Start", "Human_Start",
            "GAS_Segment", "Human_Segment", "Shared_Pentapeptides", "FDR", "FDR_Global_Null", "FDR_Local_Null",
            "Low_Complexity", "Conserved_Motif"]
    keep = keep[cols].sort_values(["FDR", "HSP_BLOSUM62_Score"], ascending=[True, False])
    os.makedirs(OUT_DIR, exist_ok=True)
    keep.to_csv(os.path.join(OUT_DIR, "gas_human_pair_hits.csv.gz"), index=False, compression="gzip")

    # How does the screen score the pairs that experiments support? (06_literature_evidence/curated_mimicry_edges.csv)
    cur_path = os.path.join(ROOT_DIR, "06_literature_evidence", "curated_mimicry_edges.csv")
    if os.path.exists(cur_path):
        cur = pd.read_csv(cur_path)
        gid = {m[0]: i for i, m in enumerate(g_meta)}
        hid = {}
        for i, m in enumerate(h_meta):
            hid.setdefault(m[1], i)
        by_g = obs.groupby("g")
        rec = []
        for _, r in cur.iterrows():
            g, h = gid.get(r["GAS_Protein_ID"]), hid.get(r["Human_Gene"])
            row = {"Edge_ID": r["Edge_ID"], "GAS_Protein_ID": r["GAS_Protein_ID"], "Human_Gene": r["Human_Gene"],
                   "In_Screened_Proteome": g is not None}
            if g is not None and h is not None:
                sub = by_g.get_group(g) if g in by_g.groups else obs.iloc[0:0]
                hit = sub[sub["h"] == h]
                best = int(hit["score"].iloc[0]) if len(hit) else None
                row["Best_HSP_Score"] = best
                row["FDR"] = round(fdr_of.get(best, 1.0), 4) if best is not None else None
                row["Rank_Among_Human_Proteins"] = int((sub["score"] > best).sum() + 1) if best is not None else None
                row["Human_Proteins_With_Shared_Pentapeptide"] = int(len(sub))
                row["Recovered_FDR_le_0.05"] = bool(best is not None and fdr_of.get(best, 1.0) <= 0.05)
            rec.append(row)
        pd.DataFrame(rec).to_csv(os.path.join(OUT_DIR, "curated_pair_recovery.csv"), index=False)

    sig = keep[(keep["FDR"] <= 0.05) & ~keep["Low_Complexity"] & ~keep["Conserved_Motif"]]
    summary = {
        "Method": "Exact shared 5-mer seed, ungapped BLOSUM62 extension (+/-12), best HSP per protein pair, "
                  "shuffle-null empirical FDR",
        "GAS_Proteins": len(gas), "Human_Proteins": len(hum),
        "Protein_Pairs_Tested": len(gas) * len(hum),
        "Pairs_With_Shared_Pentapeptide": int(len(obs)),
        "Seed_Pairs_Extended": int(n_eval),
        "Null_Shuffles_Each_Of_Global_And_Local": N_SHUFFLES, "RNG_Seed": RNG_SEED,
        "Null_Pairs_Per_Shuffle_Mean": float(np.mean([len(x) for x in null_scores])),
        "Pairs_FDR_le_0.25_written": int(len(keep)),
        "Pairs_FDR_le_0.05": int((keep["FDR"] <= 0.05).sum()),
        "Pairs_FDR_le_0.05_excluding_low_complexity_and_conserved_motifs": int(len(sig)),
        "Conserved_Motif_Pairs_FDR_le_0.05": int(((keep["FDR"] <= 0.05) & keep["Conserved_Motif"]).sum()),
        "Low_Complexity_Pairs_FDR_le_0.05": int(((keep["FDR"] <= 0.05) & keep["Low_Complexity"]).sum()),
        "Distinct_Human_Proteins_FDR_le_0.05": int(sig["Human_Protein_ID"].nunique()),
        "Distinct_GAS_Proteins_FDR_le_0.05": int(sig["GAS_Protein_ID"].nunique()),
        "Score_Needed_For_FDR_0.05": int(min([s for s, f in fdr_of.items() if f <= 0.05], default=-1)),
        "Runtime_Seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(OUT_DIR, "unbiased_screen_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
