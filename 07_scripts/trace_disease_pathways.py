#!/usr/bin/env python3
"""
trace_disease_pathways.py
-------------------------
Performs causal shortest-path tracing from bacterial antigens (GAS triggers)
to pathological endpoints (valvulitis, myocarditis, chorea, RHD) across the
expanded multi-scale molecular mimicry network.

Algorithm:
- Uses Dijkstra's algorithm weighted by evidence distance:
    Distance = 1.05 - Evidence_Score (higher confidence = shorter path)
- Computes canonical path traces across major RHD clinical axes:
    1. Valvulitis & Fibrotic Remodeling Axis (M5 -> Valve Fibrosis)
    2. Myocarditis & Sarcomeric Autoimmunity Axis (M5 -> Myocarditis)
    3. Endothelial Activation & Complement Cytotoxicity (GlcNAc -> Valve Fibrosis)
    4. Sydenham Chorea & Neuronal Signaling Axis (GlcNAc -> Sydenham Chorea)
    5. SpeB / Vimentin Microvascular Endothelial Axis (SpeB -> Valve Fibrosis)
- Identifies critical bottleneck interception points (druggable nodes) for each path.

Outputs (Read-only on existing files, creates new files):
- disease_pathway_traces.csv
- pathway_summary.json
- subnetwork_path_valvulitis.csv
- subnetwork_path_myocarditis.csv
- subnetwork_path_complement.csv
- subnetwork_path_chorea.csv
- subnetwork_path_speb_endothelial.csv
"""

import os
import json
import pandas as pd
import networkx as nx

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = os.path.join(ROOT_DIR, "02_pathway_subnetworks")
NODES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes_expanded.csv")
EDGES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_edges_expanded.csv")

def main():
    print("[*] Loading expanded multi-scale network tables...")
    nodes_df = pd.read_csv(NODES_CSV)
    edges_df = pd.read_csv(EDGES_CSV)
    
    node_name_map = dict(zip(nodes_df["Node_ID"], nodes_df["Node_Name"]))
    node_type_map = dict(zip(nodes_df["Node_ID"], nodes_df["Node_Type"]))
    node_betweenness = dict(zip(nodes_df["Node_ID"], nodes_df["Betweenness_Centrality"]))

    # Construct weighted graph for Dijkstra's shortest path
    G = nx.Graph()
    for _, r in nodes_df.iterrows():
        G.add_node(r["Node_ID"])

    edge_lookup = {}
    for _, r in edges_df.iterrows():
        u = r["Source_ID"]
        v = r["Target_ID"]
        score = float(r.get("Evidence_Score", 0.50))
        # Weight represents distance (higher evidence = lower distance)
        dist = max(0.01, 1.05 - score)
        
        G.add_edge(u, v, weight=dist, evidence_score=score, edge_id=r["Edge_ID"], 
                   rel=r.get("Relationship", ""), desc=r.get("Evidence_Type", ""),
                   paper=r.get("Source_Paper", ""))
        
        edge_lookup[(u, v)] = r
        edge_lookup[(v, u)] = r

    # Define Canonical Path Inquiries
    PATH_INQUIRIES = [
        {
            "Axis_Name": "Cellular T-Cell Extravasation & Valve Infiltration Axis",
            "Trigger_ID": "GAS_M5",
            "Target_ID": "DIS_VALVE_FIBROSIS",
            "Via_Node": "CELL_CD4_T",
            "File_Prefix": "subnetwork_path_tcell_vic"
        },
        {
            "Axis_Name": "Myocarditis & Sarcomeric Autoimmunity Axis",
            "Trigger_ID": "GAS_M5",
            "Target_ID": "DIS_MYOCARDITIS",
            "Via_Node": None,
            "File_Prefix": "subnetwork_path_myocarditis"
        },
        {
            "Axis_Name": "Humoral Autoantibody & Complement Cytotoxicity Axis",
            "Trigger_ID": "GAS_CARB",
            "Target_ID": "DIS_VALVE_FIBROSIS",
            "Via_Node": "HUM_C1QA",
            "File_Prefix": "subnetwork_path_complement"
        },
        {
            "Axis_Name": "Valvular Interstitial Cell (VIC) Myofibroblast Fibrosis Cascade",
            "Trigger_ID": "HUM_TGFB1",
            "Target_ID": "DIS_VALVE_FIBROSIS",
            "Via_Node": "HUM_ACTA2",
            "File_Prefix": "subnetwork_path_fibrosis_cascade"
        },
        {
            "Axis_Name": "Sydenham Chorea & Neuronal Dopaminergic Axis",
            "Trigger_ID": "GAS_CARB",
            "Target_ID": "DIS_SC",
            "Via_Node": None,
            "File_Prefix": "subnetwork_path_chorea"
        },
        {
            "Axis_Name": "SpeB Microvascular Endothelial Activation Axis",
            "Trigger_ID": "GAS_SPEB",
            "Target_ID": "HUM_VIM",
            "Via_Node": None,
            "File_Prefix": "subnetwork_path_speb_vimentin"
        }
    ]

    detailed_steps = []
    summary_results = []

    print("[*] Tracing shortest and highest-confidence causal trajectories...")

    for inq in PATH_INQUIRIES:
        axis = inq["Axis_Name"]
        src = inq["Trigger_ID"]
        tgt = inq["Target_ID"]
        via = inq.get("Via_Node")
        prefix = inq["File_Prefix"]

        # Exclude endpoint from intermediate steps if via_node is used
        if via and via != src and via != tgt:
            # Create subgraph excluding target for intermediate path
            G_sub = G.copy()
            if tgt in G_sub and src != tgt and via != tgt:
                G_sub.remove_node(tgt)
            if not nx.has_path(G_sub, src, via) or not nx.has_path(G, via, tgt):
                p1 = nx.shortest_path(G, source=src, target=via, weight="weight")
            else:
                p1 = nx.shortest_path(G_sub, source=src, target=via, weight="weight")
            p2 = nx.shortest_path(G, source=via, target=tgt, weight="weight")
            path_nodes = p1 + p2[1:]
        else:
            if not nx.has_path(G, src, tgt):
                print(f"[-] No path found between {src} and {tgt}")
                continue
            path_nodes = nx.shortest_path(G, source=src, target=tgt, weight="weight")
        hop_count = len(path_nodes) - 1

        path_edges_data = []
        scores = []
        bottlenecks = []

        for i in range(len(path_nodes) - 1):
            u = path_nodes[i]
            v = path_nodes[i + 1]
            e_data = G.get_edge_data(u, v)
            raw_edge = edge_lookup.get((u, v), {})
            
            score = e_data["evidence_score"]
            scores.append(score)
            
            u_bet = node_betweenness.get(u, 0.0)
            if u_bet >= 0.05 and u not in [src, tgt]:
                bottlenecks.append((u, node_name_map.get(u, u), u_bet))

            step_record = {
                "Pathology_Axis": axis,
                "Step_Number": i + 1,
                "Source_ID": u,
                "Source_Name": node_name_map.get(u, u),
                "Source_Type": node_type_map.get(u, ""),
                "Target_ID": v,
                "Target_Name": node_name_map.get(v, v),
                "Target_Type": node_type_map.get(v, ""),
                "Relationship": e_data.get("rel", ""),
                "Evidence_Score": score,
                "Evidence_Description": e_data.get("desc", ""),
                "Source_Paper": e_data.get("paper", "")
            }
            detailed_steps.append(step_record)
            path_edges_data.append(raw_edge)

        # Check last node bottleneck
        tgt_bet = node_betweenness.get(tgt, 0.0)
        
        # Unique bottlenecks along path
        unique_bottlenecks = []
        seen_b = set()
        for b_id, b_name, b_score in bottlenecks:
            if b_id not in seen_b:
                seen_b.add(b_id)
                unique_bottlenecks.append(f"{b_name} (BC={b_score:.3f})")

        mean_conf = sum(scores) / len(scores) if scores else 0.0
        
        summary_results.append({
            "Axis_Name": axis,
            "Trigger": f"{node_name_map.get(src, src)} ({src})",
            "Endpoint": f"{node_name_map.get(tgt, tgt)} ({tgt})",
            "Path_Length_Hops": hop_count,
            "Average_Evidence_Score": round(mean_conf, 3),
            "Trajectory_Steps": " -> ".join([node_name_map.get(n, n) for n in path_nodes]),
            "Key_Interception_Bottlenecks": unique_bottlenecks
        })

        # Export dedicated subnetwork edge file for Cytoscape figure panel
        sub_df = pd.DataFrame(path_edges_data)
        sub_csv_path = os.path.join(DIR, f"{prefix}.csv")
        sub_df.to_csv(sub_csv_path, index=False)
        print(f"    ✓ Exported {axis} subnetwork ({hop_count} edges) to: {prefix}.csv")

    # Export master step-by-step path table
    master_df = pd.DataFrame(detailed_steps)
    master_csv_path = os.path.join(ROOT_DIR, "02_pathway_subnetworks", "disease_pathway_traces.csv")
    master_df.to_csv(master_csv_path, index=False)
    print(f"\n[+] Master pathway steps table saved to: {master_csv_path}")

    # Export summary JSON
    summary_json_path = os.path.join(ROOT_DIR, "02_pathway_subnetworks", "pathway_summary.json")
    with open(summary_json_path, "w") as f:
        json.dump(summary_results, f, indent=2)
    print(f"[+] Pathway summary JSON saved to: {summary_json_path}")

    # Print pretty summary table for review
    print("\n" + "="*80)
    print("CANONICAL DISEASE PATHWAY TRACES SUMMARY (FOR THESIS)")
    print("="*80)
    for s in summary_results:
        print(f"\n▶ AXIS: {s['Axis_Name']}")
        print(f"  From: {s['Trigger']}  -->  To: {s['Endpoint']}")
        print(f"  Hops: {s['Path_Length_Hops']} steps | Mean Evidence Confidence: {s['Average_Evidence_Score']}")
        print(f"  Trajectory: {s['Trajectory_Steps']}")
        print(f"  Druggable Bottlenecks: {', '.join(s['Key_Interception_Bottlenecks']) if s['Key_Interception_Bottlenecks'] else 'None'}")
    print("\n" + "="*80)

if __name__ == "__main__":
    main()
