"""
RHD Molecular Mimicry Network - Topological & Centrality Analysis
-----------------------------------------------------------------
Calculates standard Network Biology metrics for the Rheumatic Heart Disease (RHD)
molecular mimicry network:
- Degree, In-degree, Out-degree
- Betweenness Centrality (identifies critical bottleneck bridges)
- Closeness Centrality (identifies central regulatory nodes)
- PageRank / Centrality
- Clustering Coefficient
- Shortest paths from GAS triggers to RHD pathological endpoints
"""

import os
import csv
import json
import networkx as nx
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.abspath(os.path.join(SCRIPT_DIR, ".."))
NET_DIR = os.path.join(ROOT_DIR, "01_cytoscape_network")

NODES_FILE = os.path.join(NET_DIR, "network_nodes.csv")
EDGES_FILE = os.path.join(NET_DIR, "network_edges.csv")
OUT_METRICS_FILE = os.path.join(NET_DIR, "network_node_metrics.csv")
OUT_SUMMARY_FILE = os.path.join(NET_DIR, "network_summary_metrics.json")

def main():
    nodes_df = pd.read_csv(NODES_FILE)
    edges_df = pd.read_csv(EDGES_FILE)

    # 1. Directed graph for causal/flow analysis
    G_dir = nx.DiGraph()
    # 2. Undirected graph for topological centrality & clustering
    G_undir = nx.Graph()

    for _, row in nodes_df.iterrows():
        node_id = row["Node_ID"]
        attrs = row.to_dict()
        G_dir.add_node(node_id, **attrs)
        G_undir.add_node(node_id, **attrs)

    for _, row in edges_df.iterrows():
        u = row["Source_ID"]
        v = row["Target_ID"]
        edge_attrs = row.to_dict()
        G_dir.add_edge(u, v, **edge_attrs)
        G_undir.add_edge(u, v, **edge_attrs)

    # Topological Metrics (Undirected)
    deg = dict(G_undir.degree())
    betweenness = nx.betweenness_centrality(G_undir)
    closeness = nx.closeness_centrality(G_undir)
    try:
        eigenvector = nx.eigenvector_centrality(G_undir, max_iter=1000)
    except Exception:
        eigenvector = {n: 0.0 for n in G_undir.nodes()}
    clustering = nx.clustering(G_undir)

    # Directed Metrics
    in_deg = dict(G_dir.in_degree())
    out_deg = dict(G_dir.out_degree())
    pagerank = nx.pagerank(G_dir, alpha=0.85)

    # Build metrics dataframe
    metrics = []
    for _, row in nodes_df.iterrows():
        nid = row["Node_ID"]
        metrics.append({
            "Node_ID": nid,
            "Node_Name": row["Node_Name"],
            "Node_Type": row["Node_Type"],
            "Organism": row["Organism"],
            "Degree": deg.get(nid, 0),
            "In_Degree": in_deg.get(nid, 0),
            "Out_Degree": out_deg.get(nid, 0),
            "Betweenness_Centrality": round(betweenness.get(nid, 0), 4),
            "Closeness_Centrality": round(closeness.get(nid, 0), 4),
            "Eigenvector_Centrality": round(eigenvector.get(nid, 0), 4),
            "PageRank": round(pagerank.get(nid, 0), 4),
            "Clustering_Coefficient": round(clustering.get(nid, 0), 4),
        })

    metrics_df = pd.DataFrame(metrics)
    # Sort by Degree & Betweenness
    metrics_df = metrics_df.sort_values(by=["Betweenness_Centrality", "Degree"], ascending=False)
    metrics_df.to_csv(OUT_METRICS_FILE, index=False)
    print(f"Node metrics saved to {OUT_METRICS_FILE}")

    # Summary Statistics
    num_nodes = G_undir.number_of_nodes()
    num_edges = G_undir.number_of_edges()
    density = nx.density(G_undir)
    is_connected = nx.is_connected(G_undir)
    components = list(nx.connected_components(G_undir))

    summary = {
        "Total_Nodes": num_nodes,
        "Total_Edges": num_edges,
        "Network_Density": round(density, 4),
        "Is_Fully_Connected": is_connected,
        "Number_of_Connected_Components": len(components),
        "Average_Clustering_Coefficient": round(nx.average_clustering(G_undir), 4),
        "Top_Hub_Nodes_by_Degree": metrics_df.nlargest(8, "Degree")[["Node_ID", "Node_Name", "Degree"]].to_dict(orient="records"),
        "Top_Bottleneck_Nodes_by_Betweenness": metrics_df.nlargest(8, "Betweenness_Centrality")[["Node_ID", "Node_Name", "Betweenness_Centrality"]].to_dict(orient="records"),
    }

    # Shortest paths from GAS M5 to RHD Valvulitis
    paths_m5_to_rhd = []
    if nx.has_path(G_undir, "GAS_M5", "DIS_RHD"):
        for path in nx.all_shortest_paths(G_undir, "GAS_M5", "DIS_RHD"):
            paths_m5_to_rhd.append(path)
            if len(paths_m5_to_rhd) >= 5:
                break
    summary["Sample_Shortest_Paths_GAS_to_RHD"] = paths_m5_to_rhd

    with open(OUT_SUMMARY_FILE, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"Network summary saved to {OUT_SUMMARY_FILE}")

    print("\n=== TOP 5 HUBS (by Degree) ===")
    print(metrics_df[["Node_ID", "Node_Name", "Node_Type", "Degree", "Betweenness_Centrality"]].head(5).to_string(index=False))

if __name__ == "__main__":
    main()
