#!/usr/bin/env python3
"""
plot_evidence_network.py
------------------------
Draws 08_evidence_network/evidence_network.png from network_nodes.csv / network_edges.csv.
Node size = evidence score, colour = role, diamonds = S. pyogenes molecules.
Red solid edges = experimentally supported mimicry, orange dashed = sequence-screen candidates,
grey = STRING interactions (>= 700).
"""
import os
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
OUT = os.path.join(ROOT_DIR, "08_evidence_network")
nodes = pd.read_csv(os.path.join(OUT, "network_nodes.csv"))
edges = pd.read_csv(os.path.join(OUT, "network_edges.csv"))

COL = {"Mimicry source": "#c0392b", "Curated mimicry target": "#8e1b10", "Autoantigen (antibody evidence)": "#d35400",
       "Screen candidate": "#f1a340", "Disease gene": "#2c6fbb", "Bridge": "#9aa5b1", "Bridge (path)": "#c5ccd3"}
G = nx.Graph()
for _, r in nodes.iterrows():
    G.add_node(r.Node_ID, role=r.Role, score=r.Evidence_Score, label=r.Label, gas=(r.Node_Type != "Human protein"))
for _, r in edges.iterrows():
    G.add_edge(r.Source, r.Target, kind=r.Edge_Type, w=r.Weight)

pos = nx.spring_layout(G, seed=7, k=0.55, iterations=300, weight=None)
fig, ax = plt.subplots(figsize=(15, 11))
for kind, style in [("PPI (STRING)", dict(edge_color="#d9dde2", width=0.6)),
                    ("Mimicry (screen)", dict(edge_color="#f1a340", width=1.4, style="dashed")),
                    ("Mimicry (curated)", dict(edge_color="#c0392b", width=2.6))]:
    nx.draw_networkx_edges(G, pos, edgelist=[(u, v) for u, v, d in G.edges(data=True) if d["kind"] == kind],
                           ax=ax, alpha=0.9, **style)
for gas, shape in [(False, "o"), (True, "D")]:
    ns = [n for n, d in G.nodes(data=True) if d["gas"] == gas]
    nx.draw_networkx_nodes(G, pos, nodelist=ns, node_shape=shape, ax=ax, edgecolors="white", linewidths=0.8,
                           node_color=[COL[G.nodes[n]["role"]] for n in ns],
                           node_size=[120 + 1500 * float(G.nodes[n]["score"]) for n in ns])
lab = {n: d["label"] for n, d in G.nodes(data=True)
       if d["gas"] or d["score"] >= 0.33 or d["role"] in ("Curated mimicry target", "Autoantigen (antibody evidence)")}
nx.draw_networkx_labels(G, pos, labels=lab, font_size=8, ax=ax)
ax.legend(handles=[Line2D([0], [0], marker="D" if k == "Mimicry source" else "o", color="w", markerfacecolor=c,
                          markersize=11, label=k) for k, c in COL.items()] +
                  [Line2D([0], [0], color="#c0392b", lw=2.6, label="Mimicry, experimental"),
                   Line2D([0], [0], color="#f1a340", lw=1.4, ls="--", label="Mimicry, sequence screen only"),
                   Line2D([0], [0], color="#d9dde2", lw=1, label="STRING >= 700")], loc="lower left", frameon=False)
ax.set_title("Evidence-weighted host-pathogen mimicry network (node size = evidence score)", fontsize=14)
ax.axis("off")
fig.tight_layout()
fig.savefig(os.path.join(OUT, "evidence_network.png"), dpi=160)
print("[+] saved evidence_network.png")
