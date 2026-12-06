#!/usr/bin/env python3
"""
build_evidence_network.py
-------------------------
Builds the evidence-weighted host-pathogen mimicry network from data, by fixed rules.
Nothing here is typed in by hand except two small curated tables
(06_literature_evidence/curated_mimicry_edges.csv and curated_host_immunology.csv).

Design (see 08_evidence_network/README.md)
  Layer 1  S. pyogenes molecules that have a mimicry edge
  Layer 2  human mimicry targets and autoantigens
  Layer 3  human bridge proteins (STRING >= 700) that connect targets to disease genes
  Layer 4  human disease genes (GWAS + curated literature + RHD blood DEGs)

  Mimicry edges
    curated  experimentally shown cross-reactivity, scored by evidence tier
    screen   unbiased sequence screen (FDR <= 0.05, no low-complexity or P-loop hits), human protein
             expressed in heart/vessel, within 2 STRING steps of a disease gene. Scored at most
             SCREEN_CAP because the screen failed to recover the experimental pairs (see validation).

  Node evidence score = weighted mean of seven components in [0, 1]. Positive-only evidence
  (mimicry, immunology, genetics) counts as 0 when absent; measurements (tissue expression,
  blood DEG calls, trigger response, network proximity) are left out of the denominator when the
  gene could not be measured (e.g. cardiac genes in blood RNA-seq).

  Tests: degree-matched proximity of mimicry targets to disease genes, weight sensitivity,
  and recovery of curated pairs by the unbiased screen.

Run after: run_deseq2_analysis.py, process_geo_transcriptomics.py, screen_mimicry_unbiased.py,
           fetch_gwas_rhd_associations.py, fetch_gtex_cardiac_expression.py, fetch_uniprot_localization.py
Output: 08_evidence_network/
"""

import os
import gzip
import json
import numpy as np
import pandas as pd
import networkx as nx
from scipy import sparse
from scipy.sparse import csgraph
from scipy.stats import spearmanr

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
GEO = os.path.join(ROOT_DIR, "03_geo_transcriptomics")
DEG = os.path.join(GEO, "deseq2_deg_results")
LIT = os.path.join(ROOT_DIR, "06_literature_evidence")
SEQ = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry")
OUT = os.path.join(ROOT_DIR, "08_evidence_network")

# ---- parameters (all reported in network_summary.json) ----------------------------------------
SCREEN_FDR = 0.05
SCREEN_CAP = 0.30           # highest edge score a screen-only edge can get
MIN_CV_TPM = 5.0            # human screen targets must be expressed in heart/vessel (GTEx median TPM)
# screen edges also need: S. pyogenes protein secreted / cell-surface, human protein secreted or membrane (UniProt)
UNREACHABLE = 10            # distance used when two proteins are not connected in STRING
MAX_DIST_TO_DISEASE = 2     # screen targets must lie within this many STRING steps of a disease gene
N_SCREEN_TARGETS = 20       # screen-only human targets kept in the network (best by score)
BRIDGE_K = 40
DISEASE_IN_NETWORK = 30
DISEASE_MIN_SCORE = 0.5
RESTART = 0.4
N_PERM = 1000
N_WEIGHT_DRAWS = 1000
SEED = 20261206
WEIGHTS = {"Mimicry": 0.25, "Immunology": 0.20, "Tissue_Expression": 0.10, "Disease_Expression": 0.10,
           "Trigger_Expression": 0.10, "Genetic": 0.10, "Network": 0.15}
POSITIVE_ONLY = {"Mimicry", "Immunology", "Genetic"}   # missing = 0; the others are NaN when unmeasured
rng = np.random.default_rng(SEED)


# =================================================================================================
# helpers
# =================================================================================================
def reg_score(reg, p):
    """Score a DESeq2 call; NaN if the gene could not be tested."""
    if pd.isna(p):
        return np.nan
    return {"UP": 1.0, "DOWN": 1.0, "SIG_LOW_LFC": 0.5, "NOMINAL": 0.25, "NOT_SIG": 0.0}.get(reg, np.nan)


def gwas_score(p):
    return 1.0 if p <= 5e-8 else 0.7 if p <= 1e-6 else 0.5


def tissue_score(tpm):
    return np.nan if pd.isna(tpm) else float(min(1.0, np.log10(1.0 + tpm) / 2.0))   # 100 TPM -> 1


EXPOSURE_SCORE = {"Secreted / surface": 1.0, "Membrane": 0.5, "Intracellular / organelle": 0.0}


def rwr(W, restart_idx, alpha=RESTART, iters=60):
    n = W.shape[0]
    p0 = np.zeros(n)
    p0[restart_idx] = 1.0 / max(len(restart_idx), 1)
    p = p0.copy()
    for _ in range(iters):
        p = alpha * p0 + (1 - alpha) * (W @ p)
    return p


def pct_rank(x):
    return pd.Series(x).rank(pct=True).to_numpy()


# =================================================================================================
# 1. inputs
# =================================================================================================
print("=" * 80)
print("EVIDENCE-WEIGHTED HOST-PATHOGEN MIMICRY NETWORK")
print("=" * 80)
os.makedirs(OUT, exist_ok=True)

with gzip.open(os.path.join(ROOT_DIR, "05_ppi_interactome", "string_v12_human_interactome_high_confidence.csv.gz"),
               "rt", encoding="utf-8") as f:
    st = pd.read_csv(f, usecols=["Gene_A", "Gene_B", "Combined_Score"])
st = st[st.Gene_A != st.Gene_B]
st["a"], st["b"] = np.minimum(st.Gene_A, st.Gene_B), np.maximum(st.Gene_A, st.Gene_B)
st = st.groupby(["a", "b"], as_index=False)["Combined_Score"].max()
genes = sorted(set(st.a) | set(st.b))
gidx = {g: i for i, g in enumerate(genes)}
N = len(genes)
ia, ib = st.a.map(gidx).to_numpy(), st.b.map(gidx).to_numpy()
w = (st.Combined_Score / 1000.0).to_numpy()
A = sparse.coo_matrix((np.r_[w, w], (np.r_[ia, ib], np.r_[ib, ia])), shape=(N, N)).tocsr()
A_bin = (A > 0).astype(np.int8)
degree = np.asarray(A_bin.sum(axis=1)).ravel()
colsum = np.asarray(A.sum(axis=0)).ravel()
W = A @ sparse.diags(1.0 / np.maximum(colsum, 1e-12))
print(f"[*] STRING (combined score >= 700): {N:,} proteins, {len(st):,} interactions")


def dist_from(idx):
    idx = [i for i in idx if i is not None]
    if not idx:
        return np.full(N, np.inf)
    return csgraph.dijkstra(A_bin, directed=False, indices=idx, unweighted=True, min_only=True)


gtex = pd.read_csv(os.path.join(GEO, "gtex_cardiovascular_expression.csv")).set_index("Gene_Symbol")
cv_tpm = gtex["GTEx_Cardiovascular_Max_TPM"]

gse209 = pd.read_csv(os.path.join(DEG, "GSE209591_DESeq2_all_genes.csv")).set_index("Gene_Symbol")
gse74 = pd.read_csv(os.path.join(DEG, "GSE74235_DESeq2_all_genes.csv")).drop_duplicates("Gene_Symbol").set_index("Gene_Symbol")
wt = pd.read_csv(os.path.join(GEO, "geo_rhd_whole_transcriptome_degs.csv")).set_index("Gene_Symbol")
zero_in_healthy = set(wt.index[wt["Mean_Normal_Log2CPM"] < 0.5])      # e.g. C4A: no reads in both healthy samples

# =================================================================================================
# 2. disease gene set D (independent of the mimicry evidence)
# =================================================================================================
gw = pd.read_csv(os.path.join(LIT, "gwas_rhd_associations.csv"))
gw = gw[gw.Gene_Symbol.notna() & gw.Gene_Symbol.isin(gidx)]
gwas = gw.groupby("Gene_Symbol")["P_Value"].min().map(gwas_score)

lit = pd.read_csv(os.path.join(LIT, "literature_based_rhd_gene_evidence.csv"))
lit = lit[~lit.Evidence_Type.str.contains("Ab Target", na=False)]
strength = {"Very Strong": 1.0, "Strong": 0.8, "Moderate": 0.5, "Weak": 0.25}
litd = lit.set_index("Gene_Symbol")["Evidence_Strength"].map(strength)

deg_rhd = gse209[(gse209.Regulation.isin(["UP", "DOWN"])) & ~gse209.index.isin(zero_in_healthy)]
deg_rhd_s = pd.Series(0.6, index=deg_rhd.index)

disease = pd.DataFrame({"GWAS": gwas, "Literature": litd, "RHD_Blood_DEG": deg_rhd_s})
disease = disease[disease.index.isin(gidx)]
disease["Disease_Score"] = 1 - (1 - disease.fillna(0)).prod(axis=1)
disease["Sources"] = disease[["GWAS", "Literature", "RHD_Blood_DEG"]].notna().apply(
    lambda r: "+".join(c for c in r.index if r[c]), axis=1)
D_all = disease[disease.Disease_Score >= DISEASE_MIN_SCORE]
print(f"[*] Disease genes: {len(D_all)} with score >= {DISEASE_MIN_SCORE} "
      f"(GWAS {int(disease.GWAS.notna().sum())}, literature {int(disease.Literature.notna().sum())}, "
      f"RHD blood DEG {int(disease.RHD_Blood_DEG.notna().sum())}; {len(zero_in_healthy & set(gse209[gse209.Regulation.isin(['UP','DOWN'])].index))} artefact DEGs excluded)")

# =================================================================================================
# 3. mimicry edges
# =================================================================================================
cur = pd.read_csv(os.path.join(LIT, "curated_mimicry_edges.csv"))
imm = pd.read_csv(os.path.join(LIT, "curated_host_immunology.csv")).set_index("Gene_Symbol")

loc = pd.read_csv(os.path.join(LIT, "uniprot_subcellular_location.csv")).drop_duplicates("Accession").set_index("Accession")["Exposure_Class"]
hits = pd.read_csv(os.path.join(SEQ, "unbiased_screen", "gas_human_pair_hits.csv.gz"))
scr = hits[(hits.FDR <= SCREEN_FDR) & ~hits.Low_Complexity & ~hits.Conserved_Motif].copy()
n0 = len(scr)
scr = scr[scr.Human_Gene.isin(gidx)]
scr["CV_TPM"] = scr.Human_Gene.map(cv_tpm)
scr = scr[scr.CV_TPM >= MIN_CV_TPM]
n1 = len(scr)
scr = scr[(scr.GAS_Protein_ID.map(loc) == "Secreted / surface") &
          scr.Human_Protein_ID.map(loc).isin(["Secreted / surface", "Membrane"])]
n1b = len(scr)
scr_pre_distance = scr.copy()
D_idx = [gidx[g] for g in D_all.index]
T_core = set(cur.Human_Gene) | set(imm.index[imm.Immunology_Score >= 0.4])
T_core_in = sorted(g for g in T_core if g in gidx)
D_for_scr = [gidx[g] for g in D_all.index if g not in T_core]
d_to_D = dist_from(D_for_scr)
scr["Dist_To_Disease"] = scr.Human_Gene.map(lambda g: d_to_D[gidx[g]])
scr = scr[scr.Dist_To_Disease <= MAX_DIST_TO_DISEASE]
n2 = len(scr)
scr["Edge_Score"] = (SCREEN_CAP * np.minimum(1.0, -np.log10(np.maximum(scr.FDR, 1e-4)) / 4.0)).round(3)
scr = scr.sort_values(["Edge_Score", "HSP_BLOSUM62_Score"], ascending=False)
best_h = scr.groupby("Human_Gene")["Edge_Score"].max().sort_values(ascending=False)
keep_h = list(best_h.index[:N_SCREEN_TARGETS])
scr_net = scr[scr.Human_Gene.isin(keep_h)].drop_duplicates(["GAS_Protein_ID", "Human_Gene"])
scr_net = scr_net.sort_values("Edge_Score", ascending=False).groupby("Human_Gene").head(2)
print(f"[*] Screen edges: {n0} significant -> {n1} expressed in heart/vessel -> {n1b} exposed on both sides (UniProt) -> {n2} within "
      f"{MAX_DIST_TO_DISEASE} steps of a disease gene -> {len(scr_net)} edges to {scr_net.Human_Gene.nunique()} targets kept")

# =================================================================================================
# 4. proximity test (degree-matched), before choosing bridges
# =================================================================================================
order = np.argsort(degree, kind="stable")
bin_of = np.empty(N, dtype=int)
BIN = 100
bin_of[order] = np.arange(N) // BIN
bins = [order[i:i + BIN] for i in range(0, N, BIN)]


def matched_random(idx):
    return [int(rng.choice(bins[bin_of[i]])) for i in idx]


def proximity(T_names, D_names, label):
    T = [gidx[g] for g in T_names if g in gidx and g not in D_names]
    D = [gidx[g] for g in D_names if g in gidx and g not in T_names]
    if len(T) < 3 or len(D) < 3:
        return {"Test": label, "n_targets": len(T), "n_disease": len(D), "Note": "too few genes"}
    dD = dist_from(D)
    obs = float(np.mean(np.minimum(dD[T], UNREACHABLE)))
    null = np.empty(N_PERM)
    for k in range(N_PERM):
        Tr, Dr = matched_random(T), matched_random(D)
        null[k] = np.mean(np.minimum(dist_from(Dr)[Tr], UNREACHABLE))
    z = (obs - null.mean()) / null.std()
    p = (np.sum(null <= obs) + 1) / (N_PERM + 1)
    return {"Test": label, "n_targets": len(T), "n_disease": len(D), "Observed_Mean_Distance": round(obs, 3),
            "Null_Mean": round(float(null.mean()), 3), "Null_SD": round(float(null.std()), 3),
            "Z": round(float(z), 2), "Empirical_P_closer": round(float(p), 4)}


D_names = set(D_all.index)
T_cur = sorted(set(cur.Human_Gene))
T_auto = sorted(T_core)
T_screen = sorted(scr_pre_distance.Human_Gene.unique())   # before the distance filter, so the test is not circular
prox = [proximity(T_cur, D_names, "Curated mimicry targets vs disease genes"),
        proximity(T_auto, D_names, "Curated targets + immunology-supported autoantigens vs disease genes"),
        proximity(T_screen, D_names, "Screen targets (FDR<=0.05, heart/vessel-expressed, exposed on both sides) vs disease genes")]
for r in prox:
    print("   ", r)

# =================================================================================================
# 5. choose nodes
# =================================================================================================
T_final = sorted(set(T_core_in) | set(scr_net.Human_Gene))
d_to_T = dist_from([gidx[g] for g in T_final])
D_nt = [g for g in D_all.index if g not in T_final]
d_to_D2 = dist_from([gidx[g] for g in D_nt])
rT, rD = rwr(W, [gidx[g] for g in T_final]), rwr(W, [gidx[g] for g in D_nt])
bridge_score = np.sqrt(pct_rank(rT) * pct_rank(rD))
cand = [i for i in range(N) if genes[i] not in T_final and genes[i] not in D_nt and d_to_T[i] <= 2 and d_to_D2[i] <= 2]
bridges = sorted(cand, key=lambda i: -bridge_score[i])[:BRIDGE_K]
bridge_names = [genes[i] for i in bridges]

near = [g for g in D_nt if d_to_T[gidx[g]] <= 2]
D_in = sorted(near, key=lambda g: -D_all.loc[g, "Disease_Score"])[:DISEASE_IN_NETWORK]
print(f"[*] Nodes: {len(T_final)} targets, {len(D_in)} disease genes (of {len(near)} within 2 steps), {len(bridge_names)} bridges")

human_nodes = list(dict.fromkeys(T_final + D_in + bridge_names))


def connect_islands(nodes, max_added=2):
    """Add the intermediates of the shortest STRING path from every node outside the main
    component to the main component (at most max_added proteins per path)."""
    added = []
    for _ in range(3):
        sub_idx = [gidx[g] for g in nodes]
        Gs = nx.Graph()
        Gs.add_nodes_from(nodes)
        e = A_bin[sub_idx][:, sub_idx].tocoo()
        Gs.add_edges_from((nodes[a], nodes[b]) for a, b in zip(e.row, e.col) if a < b)
        comps = sorted(nx.connected_components(Gs), key=len, reverse=True)
        if len(comps) == 1:
            break
        main = comps[0]
        main_idx = np.array([gidx[g] for g in main])
        for comp in comps[1:]:
            best = None
            for g in comp:
                d, pred = csgraph.dijkstra(A_bin, directed=False, indices=gidx[g], unweighted=True,
                                           return_predecessors=True)
                j = main_idx[np.argmin(d[main_idx])]
                if np.isfinite(d[j]) and (best is None or d[j] < best[0]):
                    best = (d[j], g, j, pred)
            if best is None:
                continue
            _, g, j, pred = best
            path, cur = [], j
            while cur != gidx[g] and cur >= 0:
                path.append(genes[cur])
                cur = pred[cur]
            inter = [x for x in path if x not in nodes and x != genes[j]]
            if 0 < len(inter) <= max_added:
                nodes = nodes + inter
                added += inter
    return nodes, added


human_nodes, path_nodes = connect_islands(human_nodes)
print(f"[*] Added {len(path_nodes)} shortest-path proteins to connect isolated targets: {path_nodes}")

# GAS nodes
edges = []
for _, r in cur.iterrows():
    if r.Human_Gene in gidx:
        edges.append({"Source": r.GAS_Protein_ID, "Target": r.Human_Gene, "Edge_Type": "Mimicry (curated)",
                      "Weight": r.Edge_Score, "Evidence_Tier": r.Evidence_Tier, "Evidence": r.Evidence_Summary,
                      "Sources": r.Sources, "Caveat": r.Caveat})
for _, r in scr_net.iterrows():
    edges.append({"Source": r.GAS_Protein_ID, "Target": r.Human_Gene, "Edge_Type": "Mimicry (screen)",
                  "Weight": r.Edge_Score, "Evidence_Tier": f"Computational, FDR {r.FDR:.4g}",
                  "Evidence": f"{r.GAS_Segment} ({r.GAS_Start}) ~ {r.Human_Segment} ({r.Human_Start}); "
                              f"BLOSUM62 {int(r.HSP_BLOSUM62_Score)}, {r.Identity_Percent}% identity",
                  "Sources": "screen_mimicry_unbiased.py", "Caveat": "Sequence similarity only, not experimentally tested; homology of a conserved protein "
                            "family cannot be separated from mimicry. The screen did not recover the curated pairs."})
e_mim = pd.DataFrame(edges)

gas_ids = list(dict.fromkeys(e_mim.Source))
gas_meta = {}
for _, r in cur.iterrows():
    gas_meta[r.GAS_Protein_ID] = (r.GAS_Gene, r.GAS_Molecule)
for _, r in scr_net.iterrows():
    gas_meta.setdefault(r.GAS_Protein_ID, (r.GAS_Gene, r.GAS_Protein_Name))

# PPI edges among human nodes
hs = set(human_nodes)
sub = st[st.a.isin(hs) & st.b.isin(hs)]
e_ppi = pd.DataFrame({"Source": sub.a, "Target": sub.b, "Edge_Type": "PPI (STRING)",
                      "Weight": sub.Combined_Score / 1000.0, "Evidence_Tier": "STRING combined score >= 700",
                      "Evidence": "", "Sources": "STRING v12", "Caveat": ""})

# drop bridge/disease nodes that ended up with no PPI edge to the rest
G = nx.Graph()
G.add_nodes_from(human_nodes)
G.add_edges_from(zip(e_ppi.Source, e_ppi.Target))
mim_targets = set(e_mim.Target)
core = max(nx.connected_components(G), key=len) if G.number_of_edges() else set()
human_nodes = [g for g in human_nodes if g in core or g in mim_targets]
hs = set(human_nodes)
e_ppi = e_ppi[e_ppi.Source.isin(hs) & e_ppi.Target.isin(hs)]
e_mim = e_mim[e_mim.Target.isin(hs)]
gas_ids = [g for g in gas_ids if g in set(e_mim.Source)]
print(f"[+] Network: {len(human_nodes)} human + {len(gas_ids)} S. pyogenes nodes, "
      f"{len(e_ppi)} PPI + {len(e_mim)} mimicry edges")

# =================================================================================================
# 6. evidence components and scores
# =================================================================================================
rows = []
mim_best = e_mim.groupby("Target")["Weight"].max()
for g in human_nodes:
    i = gidx[g]
    role = ("Curated mimicry target" if g in set(cur.Human_Gene) else
            "Autoantigen (antibody evidence)" if g in imm.index and imm.loc[g, "Immunology_Score"] >= 0.4 else
            "Screen candidate" if g in set(scr_net.Human_Gene) else
            "Disease gene" if g in D_in else "Bridge (path)" if g in path_nodes else "Bridge")
    c = {
        "Mimicry": float(mim_best.get(g, 0.0)),
        "Immunology": float(imm.Immunology_Score.get(g, 0.0)),
        "Tissue_Expression": tissue_score(cv_tpm.get(g, np.nan)),
        "Disease_Expression": (np.nan if g in zero_in_healthy or g not in gse209.index else
                               reg_score(gse209.loc[g, "Regulation"], gse209.loc[g, "P_Value"])),
        "Trigger_Expression": (np.nan if g not in gse74.index else
                               reg_score(gse74.loc[g, "Regulation"], gse74.loc[g, "P_Value"])),
        "Genetic": float(gwas.get(g, 0.0)),
        # proximity to the OTHER side only, so a node is not rewarded for being in its own restart set
        "Network": float(pct_rank(rD)[i] if g in T_final else pct_rank(rT)[i] if g in D_nt
                         else np.sqrt(pct_rank(rT)[i] * pct_rank(rD)[i])),
    }
    rows.append({"Node_ID": g, "Label": g, "Node_Type": "Human protein", "Role": role,
                 "Disease_Gene_Score": round(float(disease.Disease_Score.get(g, 0.0)), 3),
                 "Disease_Sources": disease.Sources.get(g, ""), "STRING_Degree_Full": int(degree[i]),
                 "GTEx_Cardiovascular_Max_TPM": cv_tpm.get(g, np.nan),
                 "GSE209591_RHD_vs_Healthy_Log2FC": gse209["Log2_Fold_Change"].get(g, np.nan),
                 "GSE209591_RHD_vs_Healthy_Padj": gse209["FDR_Adj_PValue"].get(g, np.nan),
                 "GSE74235_GAS_Log2FC": gse74["Log2_Fold_Change"].get(g, np.nan),
                 "GSE74235_GAS_Padj": gse74["FDR_Adj_PValue"].get(g, np.nan), **c})

gas_rows = []
for gid in gas_ids:
    sc = {"Mimicry": float(e_mim[e_mim.Source == gid].Weight.max())}
    if gid == "GAC":
        sc["Accessibility"] = 1.0          # cell-wall polysaccharide
    else:
        sc["Accessibility"] = EXPOSURE_SCORE.get(loc.get(gid, ""), np.nan)   # unannotated -> not measured
    gene, name = gas_meta[gid]
    comps = [(0.25, sc["Mimicry"]), (0.10, sc["Accessibility"])]
    num = sum(wt_ * v for wt_, v in comps if not pd.isna(v))
    den = sum(wt_ for wt_, v in comps if not pd.isna(v))
    gas_rows.append({"Node_ID": gid, "Label": gene, "Node_Type": "S. pyogenes molecule", "Role": "Mimicry source",
                     "Description": name, "Mimicry": sc["Mimicry"], "Accessibility": sc["Accessibility"],
                     "Evidence_Score": round(num / den, 3), "Accessibility_Note": "UniProt subcellular location (secreted/surface 1, membrane 0.5, intracellular 0)"})


def score_row(c, weights):
    num = den = 0.0
    for k, wv in weights.items():
        v = c[k]
        if pd.isna(v):
            if k in POSITIVE_ONLY:
                v = 0.0
            else:
                continue
        num += wv * v
        den += wv
    return num / den if den else np.nan


nodes_h = pd.DataFrame(rows)
nodes_h["Evidence_Score"] = [round(score_row(r, WEIGHTS), 3) for _, r in nodes_h.iterrows()]
nodes_h["Components_Measured"] = nodes_h[[k for k in WEIGHTS if k not in POSITIVE_ONLY]].notna().sum(axis=1)
nodes_h["Evidence_Rank"] = nodes_h.Evidence_Score.rank(ascending=False, method="min").astype(int)

# weight sensitivity
base_rank = nodes_h.Evidence_Score.rank(ascending=False, method="average").to_numpy()
ranks, rhos = [], []
keys = list(WEIGHTS)
for _ in range(N_WEIGHT_DRAWS):
    wv = dict(zip(keys, rng.dirichlet(np.ones(len(keys)))))
    s = np.array([score_row(r, wv) for _, r in nodes_h.iterrows()])
    rk = pd.Series(s).rank(ascending=False, method="average").to_numpy()
    ranks.append(rk)
    rhos.append(spearmanr(base_rank, rk).correlation)
ranks = np.array(ranks)
sens = pd.DataFrame({"Node_ID": nodes_h.Node_ID, "Default_Rank": base_rank,
                     "Median_Rank": np.median(ranks, axis=0), "Rank_P05": np.percentile(ranks, 5, axis=0),
                     "Rank_P95": np.percentile(ranks, 95, axis=0), "Top10_Frequency": (ranks <= 10).mean(axis=0)})

# =================================================================================================
# 7. network metrics, write outputs
# =================================================================================================
Gf = nx.Graph()
Gf.add_nodes_from(human_nodes + gas_ids)
Gf.add_edges_from(zip(e_ppi.Source, e_ppi.Target))
Gf.add_edges_from(zip(e_mim.Source, e_mim.Target))
bet = nx.betweenness_centrality(Gf)
deg_f = dict(Gf.degree())
nodes_h["Degree_In_Network"] = nodes_h.Node_ID.map(deg_f)
nodes_h["Betweenness"] = nodes_h.Node_ID.map(bet).round(4)
nodes_g = pd.DataFrame(gas_rows)
nodes_g["Degree_In_Network"] = nodes_g.Node_ID.map(deg_f)
nodes_g["Betweenness"] = nodes_g.Node_ID.map(bet).round(4)
nodes = pd.concat([nodes_g, nodes_h.sort_values("Evidence_Score", ascending=False)], ignore_index=True)
edges_all = pd.concat([e_mim, e_ppi], ignore_index=True)

nodes.to_csv(os.path.join(OUT, "network_nodes.csv"), index=False)
edges_all.to_csv(os.path.join(OUT, "network_edges.csv"), index=False)
sens.sort_values("Default_Rank").to_csv(os.path.join(OUT, "weight_sensitivity.csv"), index=False)
if os.path.exists(os.path.join(SEQ, "unbiased_screen", "curated_pair_recovery.csv")):
    rec = pd.read_csv(os.path.join(SEQ, "unbiased_screen", "curated_pair_recovery.csv"))
else:
    rec = pd.DataFrame()

summary = {
    "Nodes": {"Human": len(human_nodes), "S_pyogenes": len(gas_ids)},
    "Edges": {"PPI_STRING": int(len(e_ppi)), "Mimicry_curated": int((e_mim.Edge_Type == "Mimicry (curated)").sum()),
              "Mimicry_screen": int((e_mim.Edge_Type == "Mimicry (screen)").sum())},
    "Path_Completion_Proteins": path_nodes,
    "Roles": nodes_h.Role.value_counts().to_dict(),
    "Connected_Components": nx.number_connected_components(Gf),
    "Parameters": {"STRING_min_score": 700, "SCREEN_FDR": SCREEN_FDR, "SCREEN_CAP": SCREEN_CAP, "MIN_CV_TPM": MIN_CV_TPM,
                   "MAX_DIST_TO_DISEASE": MAX_DIST_TO_DISEASE, "N_SCREEN_TARGETS": N_SCREEN_TARGETS,
                   "BRIDGE_K": BRIDGE_K, "DISEASE_IN_NETWORK": DISEASE_IN_NETWORK, "DISEASE_MIN_SCORE": DISEASE_MIN_SCORE,
                   "RWR_restart": RESTART, "Permutations": N_PERM, "Weights": WEIGHTS},
    "Disease_Gene_Set": {"Size": int(len(D_all)), "GWAS": int(disease.GWAS.notna().sum()),
                         "Literature": int(disease.Literature.notna().sum()),
                         "RHD_Blood_DEG": int(disease.RHD_Blood_DEG.notna().sum())},
    "Screen_Edge_Funnel": {"significant_no_lowcomplexity_no_motif": n0, "expressed_in_heart_or_vessel": n1, "exposed_on_both_sides_uniprot": n1b,
                           "within_2_steps_of_disease_gene": n2, "kept": int(len(scr_net))},
    "Proximity_Tests": prox,
    "Weight_Sensitivity": {"Draws": N_WEIGHT_DRAWS, "Median_Spearman_vs_default": round(float(np.median(rhos)), 3),
                           "P05_Spearman": round(float(np.percentile(rhos, 5)), 3)},
    "Curated_Pair_Recovery_By_Screen": rec.to_dict(orient="records") if len(rec) else [],
}
with open(os.path.join(OUT, "network_summary.json"), "w", encoding="utf-8") as f:
    json.dump(summary, f, indent=2, default=str)

print("\nTop 15 human nodes by evidence score")
print(nodes_h.sort_values("Evidence_Score", ascending=False)[
    ["Node_ID", "Role", "Evidence_Score", "Mimicry", "Immunology", "Tissue_Expression", "Disease_Expression",
     "Trigger_Expression", "Genetic", "Network"]].head(15).round(2).to_string(index=False))
print("\nS. pyogenes nodes")
print(nodes_g[["Node_ID", "Label", "Mimicry", "Accessibility", "Evidence_Score"]].to_string(index=False))
print("\nWeight sensitivity: median Spearman", summary["Weight_Sensitivity"])
print(json.dumps({k: summary[k] for k in ["Nodes", "Edges", "Roles", "Connected_Components"]}, indent=2))
