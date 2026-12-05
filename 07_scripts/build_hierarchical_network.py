#!/usr/bin/env python3
"""
build_hierarchical_network.py
-----------------------------
1. Assigns 4-Tier Hierarchical Layers to network_nodes.csv:
   - Tier 1: Upstream Bacterial Triggers & Epitopes (GAS_protein, GAS_peptide, GAS_carbohydrate)
   - Tier 2: Host Molecular Targets & Autoantigens (Human_protein, Human_glycolipid)
   - Tier 3: Cellular Interface, Genetic Presentation & Signaling (Human_tissue, HLA_molecule, Immune_mediator)
   - Tier 4: Clinical Phenotypes & Disease Outcomes (Disease_outcome)
2. Computes Louvain/Greedy Modularity Community Modules for all nodes.
3. Computes publication-grade 4-tier Layout Coordinates (X, Y).
4. Updates network_nodes.csv.
5. Updates rhd_network_style.xml with centrality-based node sizes and axis-colored edge widths.
6. Builds standalone interactive web application: rhd_network_explorer.html
"""

import os, csv, json
import pandas as pd
import networkx as nx
from networkx.algorithms.community import greedy_modularity_communities

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
NODES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_nodes.csv")
EDGES_CSV = os.path.join(ROOT_DIR, "01_cytoscape_network", "network_edges.csv")
STYLE_XML = os.path.join(ROOT_DIR, "01_cytoscape_network", "rhd_network_style.xml")
EXPLORER_HTML = os.path.join(ROOT_DIR, "01_cytoscape_network", "rhd_network_explorer.html")

nodes_df = pd.read_csv(NODES_CSV)
edges_df = pd.read_csv(EDGES_CSV)

# 1. GRAPH & COMMUNITY MODULES
G = nx.Graph()
for _, r in nodes_df.iterrows():
    G.add_node(r["Node_ID"])
for _, r in edges_df.iterrows():
    G.add_edge(r["Source_ID"], r["Target_ID"])

comms = list(greedy_modularity_communities(G))
node_to_module = {}
module_names = {
    1: "Sarcomeric Myocarditis Complex",
    2: "Endothelial Cytoskeleton & Membrane",
    3: "Surgical LMM & Valve Recognition",
    4: "Group A Carbohydrate & Chorea",
    5: "Surgical Valve Fractions & HLA-DR53",
    6: "Conserved C-repeat & Animal Models",
    7: "Proteome Screening & ECM Autoimmunity",
    8: "Valvular Interstitial Cell Fibrosis"
}

for i, c in enumerate(comms, 1):
    m_name = module_names.get(i, f"Module_{i}")
    for nid in c:
        node_to_module[nid] = f"M{i}: {m_name}"

# 2. TIER ASSIGNMENT
def get_tier(ntype):
    if ntype in ["GAS_protein", "GAS_peptide", "GAS_carbohydrate"]:
        return (1, "Tier 1: Bacterial Antigen / Trigger")
    elif ntype in ["Human_protein", "Human_glycolipid"]:
        return (2, "Tier 2: Host Molecular Target")
    elif ntype in ["Human_tissue", "HLA_molecule", "Immune_mediator"]:
        return (3, "Tier 3: Cellular Interface & Signaling")
    elif ntype == "Disease_outcome":
        return (4, "Tier 4: Clinical Phenotype")
    return (2, "Tier 2: Host Molecular Target")

# 3. PATHOLOGY AXIS AFFINITY (FOR X-COORDINATE PLACEMENT)
def get_node_axis(nid, ntype):
    # Find predominant axis from incident edges
    inc = edges_df[(edges_df["Source_ID"] == nid) | (edges_df["Target_ID"] == nid)]
    if not inc.empty:
        non_struct = inc[inc["Pathology_Axis"] != "Structural_Hierarchy"]
        if not non_struct.empty:
            return non_struct["Pathology_Axis"].value_counts().index[0]
    if "CHOREA" in nid or "D2R" in nid or "GANGLIO" in nid:
        return "Chorea_Neuronal"
    if "HLA" in nid:
        return "Immunogenetic_HLA"
    if "VIM" in nid or "SPEB" in nid or "HSP70" in nid:
        return "Endothelial_Vimentin"
    if "VALVE" in nid or "VIC" in nid or "LAM" in nid or "COL" in nid or "RHD" in nid:
        return "Valvulitis_ECM"
    return "Myocarditis_Sarcomere"

axis_order = {
    "Myocarditis_Sarcomere": 0,
    "Endothelial_Vimentin": 1,
    "Immunogenetic_HLA": 2,
    "Valvulitis_ECM": 3,
    "Chorea_Neuronal": 4,
}

# 4. HIERARCHICAL (X, Y) COORDINATES
tier_nodes = {1: [], 2: [], 3: [], 4: []}
for _, r in nodes_df.iterrows():
    nid = r["Node_ID"]
    ntype = r["Node_Type"]
    tier_num, tier_name = get_tier(ntype)
    axis = get_node_axis(nid, ntype)
    tier_nodes[tier_num].append({
        "Node_ID": nid,
        "Node_Type": ntype,
        "Tier": tier_num,
        "Tier_Name": tier_name,
        "Axis": axis,
        "Axis_Idx": axis_order.get(axis, 0),
        "Degree": r.get("Degree", 0)
    })

coords = {}
# Base Y levels
y_levels = {
    1: 120, # Bacterial triggers (proteins at 80, peptides at 160)
    2: 380, # Host autoantigens
    3: 580, # Cellular / HLA / Tissue
    4: 780  # Disease outcomes
}

for tier_num, nlist in tier_nodes.items():
    # Sort within tier by Axis, then Node_Type, then Degree descending
    nlist.sort(key=lambda x: (x["Axis_Idx"], x["Node_Type"], -int(x.get("Degree", 0))))
    count = len(nlist)
    total_width = 1500
    start_x = 100
    spacing = total_width / max(count - 1, 1)

    for idx, item in enumerate(nlist):
        nid = item["Node_ID"]
        x = round(start_x + idx * spacing, 1)
        base_y = y_levels[tier_num]
        # In Tier 1, give proteins a higher level and peptides lower level
        if tier_num == 1:
            y = 70 if item["Node_Type"] in ["GAS_protein", "GAS_carbohydrate"] else 180
        else:
            # Add minor alternating stagger to prevent label collision
            stagger = (idx % 2) * 25 if tier_num in [2, 3] else 0
            y = base_y + stagger
        coords[nid] = (x, y, item["Tier"], item["Tier_Name"], item["Axis"])

# Apply to nodes dataframe
nodes_df["Layer_Tier"] = [coords[nid][2] for nid in nodes_df["Node_ID"]]
nodes_df["Layer_Name"] = [coords[nid][3] for nid in nodes_df["Node_ID"]]
nodes_df["Primary_Pathology_Axis"] = [coords[nid][4] for nid in nodes_df["Node_ID"]]
nodes_df["Network_Module"] = [node_to_module.get(nid, "M1: General") for nid in nodes_df["Node_ID"]]
nodes_df["Layout_X"] = [coords[nid][0] for nid in nodes_df["Node_ID"]]
nodes_df["Layout_Y"] = [coords[nid][1] for nid in nodes_df["Node_ID"]]

nodes_df.to_csv(NODES_CSV, index=False)
print(f"Updated {NODES_CSV} with Layer_Tier, Network_Module, Primary_Pathology_Axis, Layout_X, Layout_Y.")

# 5. UPDATE rhd_network_style.xml WITH ENHANCED CONTINUOUS VISMAPS
style_content = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<vizmap id="RHD_Mimicry_Network" documentVersion="3.0">
  <visualStyle name="RHD Molecular Mimicry - Hierarchical 4-Tier">
    <network>
      <visualProperty name="NETWORK_BACKGROUND_PAINT" default="#F8F9FA"/>
    </network>

    <node>
      <visualProperty name="NODE_SIZE"            default="55"/>
      <visualProperty name="NODE_FILL_COLOR"      default="#B2BEC3"/>
      <visualProperty name="NODE_SHAPE"           default="ROUND_RECTANGLE"/>
      <visualProperty name="NODE_LABEL"           default=""/>
      <visualProperty name="NODE_LABEL_FONT_SIZE" default="11"/>
      <visualProperty name="NODE_BORDER_WIDTH"    default="2.0"/>
      <visualProperty name="NODE_BORDER_PAINT"    default="#2D3436"/>
      <visualProperty name="NODE_TRANSPARENCY"    default="235"/>

      <!-- Node label = Node_Name -->
      <visualProperty name="NODE_LABEL">
        <passthroughMapping attributeName="Node_Name" attributeType="string"/>
      </visualProperty>

      <!-- Node colour by Layer_Tier -->
      <visualProperty name="NODE_FILL_COLOR">
        <discreteMapping attributeName="Layer_Tier" attributeType="integer">
          <discreteMappingEntry attributeValue="1" value="#E74C3C"/> <!-- Red: Bacterial Triggers -->
          <discreteMappingEntry attributeValue="2" value="#2980B9"/> <!-- Blue: Host Autoantigens -->
          <discreteMappingEntry attributeValue="3" value="#8E44AD"/> <!-- Purple: Cellular / HLA / Tissue -->
          <discreteMappingEntry attributeValue="4" value="#2C3E50"/> <!-- Dark Slate: Disease Outcomes -->
        </discreteMapping>
      </visualProperty>

      <!-- Node shape by Node_Type -->
      <visualProperty name="NODE_SHAPE">
        <discreteMapping attributeName="Node_Type" attributeType="string">
          <discreteMappingEntry attributeValue="GAS_protein"      value="HEXAGON"/>
          <discreteMappingEntry attributeValue="GAS_peptide"      value="TRIANGLE"/>
          <discreteMappingEntry attributeValue="GAS_carbohydrate" value="DIAMOND"/>
          <discreteMappingEntry attributeValue="Human_protein"    value="ROUND_RECTANGLE"/>
          <discreteMappingEntry attributeValue="Human_tissue"     value="ELLIPSE"/>
          <discreteMappingEntry attributeValue="HLA_molecule"     value="PARALLELOGRAM"/>
          <discreteMappingEntry attributeValue="Immune_mediator"  value="VEE"/>
          <discreteMappingEntry attributeValue="Disease_outcome"  value="OCTAGON"/>
        </discreteMapping>
      </visualProperty>

      <!-- Continuous Node Size by Betweenness_Centrality -->
      <visualProperty name="NODE_SIZE">
        <continuousMapping attributeName="Betweenness_Centrality" attributeType="float">
          <continuousMappingPoint value="0.00" lesser="35.0" greater="35.0" equal="35.0"/>
          <continuousMappingPoint value="0.05" lesser="48.0" greater="48.0" equal="48.0"/>
          <continuousMappingPoint value="0.15" lesser="65.0" greater="65.0" equal="65.0"/>
          <continuousMappingPoint value="0.75" lesser="95.0" greater="95.0" equal="95.0"/>
        </continuousMapping>
      </visualProperty>

      <!-- Node Label Color -->
      <visualProperty name="NODE_LABEL_COLOR">
        <discreteMapping attributeName="Layer_Tier" attributeType="integer">
          <discreteMappingEntry attributeValue="1" value="#FFFFFF"/>
          <discreteMappingEntry attributeValue="2" value="#FFFFFF"/>
          <discreteMappingEntry attributeValue="3" value="#FFFFFF"/>
          <discreteMappingEntry attributeValue="4" value="#FFFFFF"/>
        </discreteMapping>
      </visualProperty>
    </node>

    <edge>
      <visualProperty name="EDGE_WIDTH"           default="2.0"/>
      <visualProperty name="EDGE_STROKE_UNSELECTED_PAINT" default="#7F8C8D"/>
      <visualProperty name="EDGE_TARGET_ARROW_SHAPE" default="DELTA"/>
      <visualProperty name="EDGE_TRANSPARENCY"    default="200"/>
      <visualProperty name="EDGE_LABEL"           default=""/>

      <!-- Edge Color by Pathology_Axis -->
      <visualProperty name="EDGE_STROKE_UNSELECTED_PAINT">
        <discreteMapping attributeName="Pathology_Axis" attributeType="string">
          <discreteMappingEntry attributeValue="Myocarditis_Sarcomere" value="#E74C3C"/> <!-- Red -->
          <discreteMappingEntry attributeValue="Valvulitis_ECM"        value="#0984E3"/> <!-- Blue -->
          <discreteMappingEntry attributeValue="Endothelial_Vimentin"  value="#9B59B6"/> <!-- Purple -->
          <discreteMappingEntry attributeValue="Chorea_Neuronal"       value="#E67E22"/> <!-- Orange -->
          <discreteMappingEntry attributeValue="Immunogenetic_HLA"     value="#27AE60"/> <!-- Green -->
          <discreteMappingEntry attributeValue="Structural_Hierarchy"  value="#BDC3C7"/> <!-- Grey -->
        </discreteMapping>
      </visualProperty>

      <!-- Continuous Edge Width by Evidence_Score -->
      <visualProperty name="EDGE_WIDTH">
        <continuousMapping attributeName="Evidence_Score" attributeType="float">
          <continuousMappingPoint value="0.35" lesser="1.2" greater="1.2" equal="1.2"/>
          <continuousMappingPoint value="0.65" lesser="2.2" greater="2.2" equal="2.2"/>
          <continuousMappingPoint value="0.85" lesser="3.2" greater="3.2" equal="3.2"/>
          <continuousMappingPoint value="1.00" lesser="4.8" greater="4.8" equal="4.8"/>
        </continuousMapping>
      </visualProperty>

      <!-- Edge Line Type by Evidence_Strength -->
      <visualProperty name="EDGE_LINE_TYPE">
        <discreteMapping attributeName="Evidence_Strength" attributeType="string">
          <discreteMappingEntry attributeValue="Direct"      value="SOLID"/>
          <discreteMappingEntry attributeValue="Indirect"    value="LONG_DASH"/>
          <discreteMappingEntry attributeValue="Inferred"    value="DOT"/>
          <discreteMappingEntry attributeValue="Established" value="SOLID"/>
        </discreteMapping>
      </visualProperty>
    </edge>
  </visualStyle>
</vizmap>
"""

with open(STYLE_XML, "w", encoding="utf-8") as f:
    f.write(style_content.strip())
print(f"Updated {STYLE_XML} with continuous centrality-based node sizes and axis-colored edge widths.")

# 6. GENERATE STANDALONE CYTOSCAPE.JS WEB APPLICATION
cy_nodes = []
for _, r in nodes_df.iterrows():
    nid = r["Node_ID"]
    cy_nodes.append({
        "data": {
            "id": nid,
            "name": str(r["Node_Name"]),
            "type": str(r["Node_Type"]),
            "tier": int(r["Layer_Tier"]),
            "tier_name": str(r["Layer_Name"]),
            "axis": str(r["Primary_Pathology_Axis"]),
            "module": str(r["Network_Module"]),
            "organism": str(r["Organism"]),
            "uniprot": str(r.get("UniProt_ID", "") if pd.notna(r.get("UniProt_ID")) else ""),
            "sequence": str(r.get("Sequence", "") if pd.notna(r.get("Sequence")) else ""),
            "residues": str(r.get("Residues", "") if pd.notna(r.get("Residues")) else ""),
            "degree": int(r.get("Degree", 0)),
            "betweenness": float(r.get("Betweenness_Centrality", 0.0)),
            "pagerank": float(r.get("PageRank", 0.0)),
        },
        "position": {
            "x": float(r["Layout_X"]),
            "y": float(r["Layout_Y"])
        }
    })

cy_edges = []
for _, r in edges_df.iterrows():
    cy_edges.append({
        "data": {
            "id": str(r["Edge_ID"]),
            "source": str(r["Source_ID"]),
            "target": str(r["Target_ID"]),
            "relationship": str(r["Relationship"]),
            "axis": str(r["Pathology_Axis"]),
            "score": float(r["Evidence_Score"]),
            "evidence_codes": str(r["Evidence_Codes"]),
            "paper": str(r["Source_Paper"]),
            "strength": str(r["Evidence_Strength"]),
            "quant": str(r["Quantitative_Detail"] if pd.notna(r["Quantitative_Detail"]) else ""),
            "model": str(r["Experimental_Model"] if pd.notna(r["Experimental_Model"]) else ""),
        }
    })

cy_data = {"nodes": cy_nodes, "edges": cy_edges}

html_content = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <title>RHD Molecular Mimicry Network — Interactive Biological Explorer</title>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/cytoscape/3.26.0/cytoscape.min.js"></script>
  <style>
    * { box-sizing: border-box; margin: 0; padding: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }
    body { display: flex; height: 100vh; background: #0f172a; color: #f8fafc; overflow: hidden; }
    #sidebar { width: 340px; background: #1e293b; border-right: 1px solid #334155; display: flex; flex-direction: column; z-index: 10; }
    #header { padding: 18px; border-bottom: 1px solid #334155; background: #0f172a; }
    #header h1 { font-size: 16px; font-weight: 700; color: #38bdf8; letter-spacing: -0.3px; }
    #header p { font-size: 12px; color: #94a3b8; margin-top: 4px; }
    #controls { padding: 16px; overflow-y: auto; flex: 1; display: flex; flex-direction: column; gap: 16px; }
    .control-group { background: #0f172a; padding: 12px; border-radius: 8px; border: 1px solid #334155; }
    .control-group label { display: block; font-size: 11px; font-weight: 700; text-transform: uppercase; color: #94a3b8; margin-bottom: 8px; }
    .control-group select, .control-group input[type="text"] { width: 100%; padding: 8px 10px; background: #1e293b; border: 1px solid #475569; border-radius: 6px; color: #f8fafc; font-size: 13px; }
    .checkbox-list { display: flex; flex-direction: column; gap: 6px; font-size: 12px; }
    .checkbox-item { display: flex; align-items: center; gap: 8px; cursor: pointer; color: #cbd5e1; }
    .color-dot { width: 10px; height: 10px; border-radius: 50%; display: inline-block; }
    .slider-container { display: flex; align-items: center; gap: 10px; }
    .slider-container input { flex: 1; }
    .slider-val { font-size: 12px; font-weight: 700; color: #38bdf8; width: 32px; }
    #info-panel { height: 260px; border-top: 1px solid #334155; background: #0f172a; padding: 16px; overflow-y: auto; font-size: 12px; }
    #info-panel h3 { font-size: 14px; font-weight: 700; color: #38bdf8; margin-bottom: 8px; }
    .info-row { display: flex; margin-bottom: 4px; line-height: 1.4; }
    .info-label { width: 100px; color: #64748b; font-weight: 600; flex-shrink: 0; }
    .info-value { color: #e2e8f0; word-break: break-word; flex: 1; }
    #cy-container { flex: 1; position: relative; background: radial-gradient(circle at 50% 50%, #1e293b 0%, #0f172a 100%); }
    #cy { width: 100%; height: 100%; }
    .legend-bar { position: absolute; bottom: 16px; right: 16px; background: rgba(15, 23, 42, 0.9); border: 1px solid #334155; padding: 12px 16px; border-radius: 8px; font-size: 11px; display: flex; gap: 16px; backdrop-filter: blur(8px); }
    .legend-item { display: flex; align-items: center; gap: 6px; color: #cbd5e1; }
    .tier-label { position: absolute; left: 16px; font-size: 11px; font-weight: 700; color: #64748b; letter-spacing: 0.5px; text-transform: uppercase; pointer-events: none; }
  </style>
</head>
<body>
  <div id="sidebar">
    <div id="header">
      <h1>RHD Molecular Mimicry Network</h1>
      <p>BTP Network Biology • 74 Nodes, 126 Edges</p>
    </div>

    <div id="controls">
      <div class="control-group">
        <label>Search Entity</label>
        <input type="text" id="search-input" placeholder="Type M5, Vimentin, Myosin..." oninput="handleSearch()">
      </div>

      <div class="control-group">
        <label>Pathology Axis Filter</label>
        <div class="checkbox-list" id="axis-filters">
          <label class="checkbox-item"><input type="checkbox" value="Myocarditis_Sarcomere" checked onchange="applyFilters()"><span class="color-dot" style="background:#ef4444;"></span> Myocarditis / Sarcomere</label>
          <label class="checkbox-item"><input type="checkbox" value="Valvulitis_ECM" checked onchange="applyFilters()"><span class="color-dot" style="background:#3b82f6;"></span> Valvulitis & Fibrosis</label>
          <label class="checkbox-item"><input type="checkbox" value="Endothelial_Vimentin" checked onchange="applyFilters()"><span class="color-dot" style="background:#a855f7;"></span> Endothelial / Vimentin</label>
          <label class="checkbox-item"><input type="checkbox" value="Chorea_Neuronal" checked onchange="applyFilters()"><span class="color-dot" style="background:#f97316;"></span> Chorea / Neuronal</label>
          <label class="checkbox-item"><input type="checkbox" value="Immunogenetic_HLA" checked onchange="applyFilters()"><span class="color-dot" style="background:#10b981;"></span> Immunogenetic (HLA)</label>
          <label class="checkbox-item"><input type="checkbox" value="Structural_Hierarchy" checked onchange="applyFilters()"><span class="color-dot" style="background:#64748b;"></span> Structural Hierarchy</label>
        </div>
      </div>

      <div class="control-group">
        <label>Min Evidence Score (0.35–1.00)</label>
        <div class="slider-container">
          <input type="range" id="score-slider" min="0.35" max="1.00" step="0.05" value="0.35" oninput="updateScoreVal(this.value); applyFilters();">
          <span class="slider-val" id="score-val">0.35</span>
        </div>
        <p style="font-size:10px; color:#64748b; margin-top:6px;">≥0.85: Human Surgical / Cohort evidence only</p>
      </div>

      <div class="control-group">
        <label>Layout Action</label>
        <button style="width:100%; padding:8px; background:#38bdf8; color:#0f172a; font-weight:700; border:none; border-radius:6px; cursor:pointer;" onclick="resetView()">Reset Hierarchical View</button>
      </div>
    </div>

    <div id="info-panel">
      <h3 id="info-title">Select Any Node or Edge</h3>
      <div id="info-body">Click an element on the canvas to inspect biophysical sequences, UniProt IDs, and experimental evidence.</div>
    </div>
  </div>

  <div id="cy-container">
    <div id="cy"></div>
    <div class="legend-bar">
      <div class="legend-item"><span class="color-dot" style="background:#ef4444;"></span> Tier 1: Bacterial Trigger</div>
      <div class="legend-item"><span class="color-dot" style="background:#3b82f6;"></span> Tier 2: Host Autoantigen</div>
      <div class="legend-item"><span class="color-dot" style="background:#a855f7;"></span> Tier 3: Tissue / Signaling</div>
      <div class="legend-item"><span class="color-dot" style="background:#f59e0b;"></span> Tier 4: Clinical Phenotype</div>
    </div>
  </div>

  <script>
    const elementsData = """ + json.dumps(cy_data) + """;

    const cy = cytoscape({
      container: document.getElementById('cy'),
      elements: elementsData,
      layout: {
        name: 'preset',
        padding: 50
      },
      style: [
        {
          selector: 'node',
          style: {
            'label': 'data(name)',
            'font-size': '11px',
            'color': '#f8fafc',
            'text-valign': 'center',
            'text-halign': 'center',
            'text-outline-color': '#0f172a',
            'text-outline-width': '2px',
            'background-color': function(ele) {
              const t = ele.data('tier');
              if (t === 1) return '#ef4444';
              if (t === 2) return '#3b82f6';
              if (t === 3) return '#a855f7';
              return '#f59e0b';
            },
            'shape': function(ele) {
              const tp = ele.data('type');
              if (tp === 'GAS_protein') return 'hexagon';
              if (tp === 'GAS_peptide') return 'triangle';
              if (tp === 'GAS_carbohydrate') return 'diamond';
              if (tp === 'HLA_molecule') return 'rhomboid';
              if (tp === 'Disease_outcome') return 'octagon';
              if (tp === 'Human_tissue') return 'ellipse';
              return 'roundrectangle';
            },
            'width': function(ele) {
              const bw = ele.data('betweenness') || 0;
              return Math.max(38, Math.min(100, 38 + bw * 80));
            },
            'height': function(ele) {
              const bw = ele.data('betweenness') || 0;
              return Math.max(38, Math.min(100, 38 + bw * 80));
            },
            'border-width': 2,
            'border-color': '#0f172a',
            'transition-property': 'background-color, line-color, target-arrow-color, opacity',
            'transition-duration': '0.2s'
          }
        },
        {
          selector: 'edge',
          style: {
            'curve-style': 'bezier',
            'target-arrow-shape': 'triangle',
            'line-color': function(ele) {
              const ax = ele.data('axis');
              if (ax === 'Myocarditis_Sarcomere') return '#ef4444';
              if (ax === 'Valvulitis_ECM') return '#3b82f6';
              if (ax === 'Endothelial_Vimentin') return '#a855f7';
              if (ax === 'Chorea_Neuronal') return '#f97316';
              if (ax === 'Immunogenetic_HLA') return '#10b981';
              return '#475569';
            },
            'target-arrow-color': function(ele) {
              const ax = ele.data('axis');
              if (ax === 'Myocarditis_Sarcomere') return '#ef4444';
              if (ax === 'Valvulitis_ECM') return '#3b82f6';
              if (ax === 'Endothelial_Vimentin') return '#a855f7';
              if (ax === 'Chorea_Neuronal') return '#f97316';
              if (ax === 'Immunogenetic_HLA') return '#10b981';
              return '#475569';
            },
            'width': function(ele) {
              const sc = ele.data('score') || 0.5;
              return 1.2 + sc * 3.5;
            },
            'opacity': 0.8
          }
        },
        {
          selector: ':selected',
          style: {
            'border-width': 4,
            'border-color': '#38bdf8',
            'line-color': '#38bdf8',
            'target-arrow-color': '#38bdf8',
            'opacity': 1.0
          }
        },
        {
          selector: '.dimmed',
          style: {
            'opacity': 0.12
          }
        },
        {
          selector: '.highlighted',
          style: {
            'opacity': 1.0,
            'border-width': 3,
            'border-color': '#38bdf8'
          }
        }
      ]
    });

    cy.fit(null, 50);

    // Node click
    cy.on('tap', 'node', function(evt){
      const n = evt.target.data();
      let html = '';
      html += `<div class="info-row"><span class="info-label">Node ID:</span><span class="info-value"><b>${n.id}</b></span></div>`;
      html += `<div class="info-row"><span class="info-label">Type:</span><span class="info-value">${n.type}</span></div>`;
      html += `<div class="info-row"><span class="info-label">Tier:</span><span class="info-value">${n.tier_name}</span></div>`;
      html += `<div class="info-row"><span class="info-label">Module:</span><span class="info-value">${n.module}</span></div>`;
      html += `<div class="info-row"><span class="info-label">Degree:</span><span class="info-value">${n.degree} connections</span></div>`;
      html += `<div class="info-row"><span class="info-label">Betweenness:</span><span class="info-value">${n.betweenness.toFixed(4)}</span></div>`;
      if (n.uniprot) {
        html += `<div class="info-row"><span class="info-label">UniProt:</span><span class="info-value"><a href="https://www.uniprot.org/uniprotkb/${n.uniprot}" target="_blank" style="color:#38bdf8;">${n.uniprot}</a></span></div>`;
      }
      if (n.sequence) {
        html += `<div class="info-row"><span class="info-label">Residues:</span><span class="info-value">${n.residues || 'N/A'}</span></div>`;
        html += `<div class="info-row"><span class="info-label">Sequence:</span><span class="info-value" style="font-family:monospace; color:#4ade80;">${n.sequence}</span></div>`;
      }

      document.getElementById('info-title').innerText = n.name;
      document.getElementById('info-body').innerHTML = html;

      // Highlight 1-hop neighborhood
      cy.elements().removeClass('highlighted dimmed');
      const neighborhood = evt.target.closedNeighborhood();
      cy.elements().not(neighborhood).addClass('dimmed');
      neighborhood.addClass('highlighted');
    });

    // Edge click
    cy.on('tap', 'edge', function(evt){
      const e = evt.target.data();
      let html = '';
      html += `<div class="info-row"><span class="info-label">Edge ID:</span><span class="info-value"><b>${e.id}</b></span></div>`;
      html += `<div class="info-row"><span class="info-label">Interaction:</span><span class="info-value">${e.relationship}</span></div>`;
      html += `<div class="info-row"><span class="info-label">Axis:</span><span class="info-value">${e.axis}</span></div>`;
      html += `<div class="info-row"><span class="info-label">Score:</span><span class="info-value"><b style="color:#38bdf8;">${e.score.toFixed(2)}</b> (${e.strength})</span></div>`;
      html += `<div class="info-row"><span class="info-label">Paper:</span><span class="info-value">${e.paper || 'N/A'}</span></div>`;
      if (e.quant) html += `<div class="info-row"><span class="info-label">Detail:</span><span class="info-value">${e.quant}</span></div>`;
      if (e.model) html += `<div class="info-row"><span class="info-label">Model:</span><span class="info-value">${e.model}</span></div>`;

      document.getElementById('info-title').innerText = `${e.source} ➔ ${e.target}`;
      document.getElementById('info-body').innerHTML = html;
    });

    // Background click resets highlight
    cy.on('tap', function(evt){
      if (evt.target === cy){
        cy.elements().removeClass('highlighted dimmed');
        document.getElementById('info-title').innerText = 'Select Any Node or Edge';
        document.getElementById('info-body').innerHTML = 'Click an element on the canvas to inspect biophysical sequences, UniProt IDs, and experimental evidence.';
      }
    });

    function updateScoreVal(val) {
      document.getElementById('score-val').innerText = parseFloat(val).toFixed(2);
    }

    function applyFilters() {
      const checkedAxes = Array.from(document.querySelectorAll('#axis-filters input:checked')).map(cb => cb.value);
      const minScore = parseFloat(document.getElementById('score-slider').value);

      cy.batch(() => {
        cy.edges().forEach(edge => {
          const ax = edge.data('axis');
          const sc = edge.data('score') || 0;
          if (checkedAxes.includes(ax) && sc >= minScore) {
            edge.show();
          } else {
            edge.hide();
          }
        });

        // Hide orphan nodes that have no visible connected edges (unless Tier 1 trigger or Tier 4 outcome)
        cy.nodes().forEach(node => {
          const visibleEdges = node.connectedEdges(':visible');
          if (visibleEdges.length > 0 || [1, 4].includes(node.data('tier'))) {
            node.show();
          } else {
            node.hide();
          }
        });
      });
    }

    function handleSearch() {
      const q = document.getElementById('search-input').value.trim().toLowerCase();
      if (!q) {
        cy.elements().removeClass('highlighted dimmed');
        return;
      }
      cy.batch(() => {
        const matches = cy.nodes().filter(n => {
          const name = n.data('name').toLowerCase();
          const id = n.data('id').toLowerCase();
          const seq = (n.data('sequence') || '').toLowerCase();
          return name.includes(q) || id.includes(q) || seq.includes(q);
        });
        cy.elements().removeClass('highlighted dimmed');
        if (matches.length > 0) {
          cy.elements().not(matches).addClass('dimmed');
          matches.addClass('highlighted');
          cy.animate({ fit: { eles: matches, padding: 100 }, duration: 400 });
        }
      });
    }

    function resetView() {
      document.getElementById('search-input').value = '';
      document.getElementById('score-slider').value = 0.35;
      updateScoreVal(0.35);
      document.querySelectorAll('#axis-filters input').forEach(cb => cb.checked = true);
      cy.elements().show().removeClass('highlighted dimmed');
      cy.animate({ fit: { eles: cy.elements(), padding: 50 }, duration: 500 });
    }
  </script>
</body>
</html>
"""

with open(EXPLORER_HTML, "w", encoding="utf-8") as f:
    f.write(html_content)

print(f"Successfully generated standalone web explorer: {EXPLORER_HTML}")
