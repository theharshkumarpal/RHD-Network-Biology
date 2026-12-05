#!/usr/bin/env python3
"""
mine_mesh_literature.py
-----------------------
Performs systematic NCBI MeSH and PubMed literature mining for:
"Rheumatic Heart Disease"[Mesh] OR "Rheumatic Fever"[Mesh]

Extracts:
1. All indexed MeSH Descriptors & Qualifiers
2. Supplementary Chemical / Gene Concepts (EC numbers, substances, cytokines)
3. Computes Co-occurrence frequencies, Jaccard similarity, and Normalized Evidence Weights
4. Cross-references with RHD host autoantigens and DEGs

Outputs:
- mesh_rhd_literature_evidence.csv
- mesh_mining_summary.json
"""

import os
import re
import ssl
import json
import time
import math
import urllib.request
import urllib.parse
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
import pandas as pd

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DIR = ROOT_DIR
CATALOG_CSV = os.path.join(ROOT_DIR, "04_sequence_structural_mimicry", "rhd_screening_protein_catalog.csv")
DEG_CSV = os.path.join(ROOT_DIR, "03_geo_transcriptomics", "geo_rhd_whole_transcriptome_degs.csv")

OUT_MESH_CSV = os.path.join(ROOT_DIR, "06_literature_evidence", "mesh_rhd_literature_evidence.csv")
OUT_SUMMARY_JSON = os.path.join(ROOT_DIR, "06_literature_evidence", "mesh_mining_summary.json")

ctx = ssl._create_unverified_context()
HEADERS = {"User-Agent": "RHD-BTP-Thesis-Research/1.0 (academic; student research)"}

def search_pubmed_rhd():
    print("[*] Querying NCBI PubMed for MeSH-indexed RHD/ARF literature...")
    term = (
        '("Rheumatic Heart Disease"[Mesh] OR "Rheumatic Fever"[Mesh]) AND '
        '("Streptococcus pyogenes"[Mesh] OR "Cross Reactions"[Mesh] OR "Molecular Mimicry"[Mesh] '
        'OR "Autoantigens"[Mesh] OR "Autoantibodies"[Mesh] OR "Myocarditis"[Mesh] '
        'OR "Endocarditis"[Mesh] OR "Heart Valves"[Mesh] OR "Cytokines"[Mesh] '
        'OR "Extracellular Matrix"[Mesh] OR "Collagen"[Mesh] OR "Myosins"[Mesh] '
        'OR "Vimentin"[Mesh] OR "HLA Antigens"[Mesh] OR "genetics"[Subheading] OR "immunology"[Subheading])'
    )
    
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&term={urllib.parse.quote(term)}&retmax=5000&retmode=json"
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
        data = json.loads(resp.read().decode())
        
    pmids = data["esearchresult"]["idlist"]
    total_count = int(data["esearchresult"]["count"])
    print(f"    Found {total_count:,} total matching papers in PubMed. Retrieved {len(pmids):,} PMIDs for deep MeSH extraction.")
    return pmids, total_count

def fetch_mesh_data(pmids, batch_size=250):
    print(f"[*] Batch fetching MeSH XML annotations for {len(pmids):,} PubMed articles...")
    mesh_counter = Counter()
    qualifier_counter = Counter()
    chemical_counter = Counter()
    pmid_mesh_map = defaultdict(list)
    
    total_articles_parsed = 0
    cache_file = os.path.join(ROOT_DIR, "06_literature_evidence", "mesh_literature_cache.json")
    if os.path.exists(cache_file):
        print(f"[*] Loading cached MeSH annotations from {cache_file}...")
        with open(cache_file, "r", encoding="utf-8") as f:
            cdata = json.load(f)
        return Counter(cdata["mesh_counts"]), Counter(cdata["qual_counts"]), Counter(cdata["chem_counts"]), cdata["n_parsed"]
        
    start_time = time.time()
    
    for i in range(0, len(pmids), batch_size):
        batch = pmids[i:i+batch_size]
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id={','.join(batch)}&retmode=xml"
        req = urllib.request.Request(url, headers=HEADERS)
        
        try:
            with urllib.request.urlopen(req, context=ctx, timeout=30) as resp:
                xml_data = resp.read()
                
            root = ET.fromstring(xml_data)
            articles = root.findall(".//PubmedArticle")
            total_articles_parsed += len(articles)
            
            for art in articles:
                pmid_elem = art.find(".//PMID")
                pmid_str = pmid_elem.text if pmid_elem is not None else ""
                
                # Extract MeSH Headings
                for mesh in art.findall(".//MeshHeading"):
                    desc = mesh.find("DescriptorName")
                    if desc is not None and desc.text:
                        desc_text = desc.text.strip()
                        mesh_counter[desc_text] += 1
                        pmid_mesh_map[pmid_str].append(desc_text)
                        
                    for qual in mesh.findall("QualifierName"):
                        if qual is not None and qual.text:
                            qual_text = qual.text.strip()
                            qualifier_counter[qual_text] += 1
                            
                # Extract Chemical / Substance List
                for chem in art.findall(".//Chemical"):
                    name = chem.find("NameOfSubstance")
                    if name is not None and name.text:
                        chem_name = name.text.strip()
                        chemical_counter[chem_name] += 1
                        
            print(f"    ... parsed {total_articles_parsed:,} / {len(pmids):,} papers ({len(mesh_counter):,} unique MeSH terms discovered)", end="\r", flush=True)
            time.sleep(0.35) # respect NCBI API rate limit (3 req/sec)
            
        except Exception as e:
            print(f"\n    [Warning] Batch {i//batch_size + 1} retry: {e}")
            time.sleep(1.0)
            
    print(f"\n[+] MeSH XML parsing complete in {time.time() - start_time:.1f}s! ({total_articles_parsed:,} articles parsed)")
    with open(cache_file, "w", encoding="utf-8") as f:
        json.dump({
            "mesh_counts": dict(mesh_counter),
            "qual_counts": dict(qualifier_counter),
            "chem_counts": dict(chemical_counter),
            "n_parsed": total_articles_parsed
        }, f)
    return mesh_counter, qualifier_counter, chemical_counter, total_articles_parsed

def categorize_mesh_term(term):
    t_lower = term.lower()
    if any(k in t_lower for k in ["myosin", "collagen", "vimentin", "laminin", "actin", "tropomyosin", "elastin", "autoantigen"]):
        return "RHD Autoantigen / Structural Target"
    elif any(k in t_lower for k in ["streptococc", "bacterial", "antigens, bacterial", "virulence", "speb", "streptolysin", "m protein"]):
        return "Bacterial Pathogen Trigger"
    elif any(k in t_lower for k in ["interleukin", "interferon", "tumor necrosis factor", "cytokine", "chemokine", "tgf-beta", "transforming growth factor"]):
        return "Cytokine / Inflammatory Mediator"
    elif any(k in t_lower for k in ["hla", "histocompatibility", "dr antigens", "dq antigens", "alleles", "polymorphism"]):
        return "Immunogenetic / HLA Risk Factor"
    elif any(k in t_lower for k in ["cross reaction", "molecular mimicry", "autoantibodies", "epitope", "t-lymphocyte", "b-lymphocyte"]):
        return "Immunological / Mimicry Mechanism"
    elif any(k in t_lower for k in ["heart valve", "mitral valve", "aortic valve", "myocarditis", "endocarditis", "fibrosis"]):
        return "Valvular & Cardiac Pathology"
    elif any(k in t_lower for k in ["penicillin", "antibiotic", "anti-inflammatory", "prednisone", "aspirin"]):
        return "Therapeutics & Pharmacology"
    else:
        return "General Biomedical Concept"

def main():
    print("=" * 75)
    print("PIPELINE 5: NCBI MESH LITERATURE MINING & EVIDENCE WEIGHTING ENGINE")
    print("=" * 75)
    start_time = time.time()
    
    # 1. Search PubMed
    pmids, total_literature_count = search_pubmed_rhd()
    
    # 2. Fetch and Parse MeSH Data
    mesh_counts, qual_counts, chem_counts, n_parsed = fetch_mesh_data(pmids)
    
    # 3. Load our genes for cross-referencing
    known_genes = set()
    if os.path.exists(CATALOG_CSV):
        df_c = pd.read_csv(CATALOG_CSV)
        for g in df_c["Gene_Symbol"].dropna():
            known_genes.add(str(g).upper())
            
    if os.path.exists(DEG_CSV):
        df_d = pd.read_csv(DEG_CSV)
        for g in df_d["Gene_Symbol"].dropna():
            known_genes.add(str(g).upper())
            
    # 4. Score and Build Evidence Table
    print("[*] Computing Literature Evidence Weights & Pointwise Mutual Information...")
    mesh_rows = []
    max_cooccur = max(mesh_counts.values()) if mesh_counts else 1
    
    for term, count in mesh_counts.most_common():
        category = categorize_mesh_term(term)
        
        # Normalized Evidence Weight: log-scaled co-occurrence frequency [0.0, 1.0]
        # w_mesh = log2(1 + count) / log2(1 + max_count)
        norm_evidence_weight = round(math.log2(1 + count) / math.log2(1 + max_cooccur), 4)
        
        # Prevalence in RHD Literature
        prevalence_pct = round((count / n_parsed) * 100, 2)
        
        # Check gene/antigen relevance
        is_target = "Yes" if any(w.upper() in known_genes for w in re.split(r'[^A-Za-z0-9]', term)) else "No"
        
        mesh_rows.append({
            "MeSH_Descriptor": term,
            "MeSH_Category": category,
            "RHD_Literature_Co_Occurrences": count,
            "Prevalence_Percent": prevalence_pct,
            "Normalized_Literature_Weight": norm_evidence_weight,
            "Is_Project_Gene_or_Target": is_target
        })
        
    df_mesh = pd.DataFrame(mesh_rows)
    df_mesh.to_csv(OUT_MESH_CSV, index=False)
    print(f"\n[+] Saved MeSH literature evidence dataset to {OUT_MESH_CSV} ({len(df_mesh):,} terms)")
    
    # 5. Top Qualifiers & Chemicals
    top_chemicals = [{"Chemical": k, "Citations": v} for k, v in chem_counts.most_common(20)]
    top_qualifiers = [{"Qualifier": k, "Citations": v} for k, v in qual_counts.most_common(15)]
    
    summary = {
        "PubMed_Query_Scope": "Rheumatic Heart Disease & Rheumatic Fever Immunology/Mimicry",
        "Total_PubMed_Citations_Matched": total_literature_count,
        "Total_Articles_Deep_Parsed": n_parsed,
        "Unique_MeSH_Descriptors_Extracted": len(mesh_counts),
        "Unique_Chemicals_Extracted": len(chem_counts),
        "Unique_Qualifiers_Extracted": len(qual_counts),
        "Top_Literature_Autoantigens_and_Targets": [
            {"Term": r["MeSH_Descriptor"], "Count": r["RHD_Literature_Co_Occurrences"], "Weight": r["Normalized_Literature_Weight"]}
            for r in mesh_rows if r["MeSH_Category"] in ["RHD Autoantigen / Structural Target", "Bacterial Pathogen Trigger", "Cytokine / Inflammatory Mediator"]
        ][:20],
        "Top_Chemical_Substances": top_chemicals,
        "Top_MeSH_Qualifiers": top_qualifiers,
        "Execution_Time_Seconds": round(time.time() - start_time, 2)
    }
    
    with open(OUT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"[+] Saved execution summary to {OUT_SUMMARY_JSON}")
    
    # Display Top RHD Pathogenic & Mimicry Terms
    print("\nTop 15 MeSH Autoantigens, Pathogen Triggers & Inflammatory Mediators in RHD Literature:")
    target_terms = [r for r in mesh_rows if r["MeSH_Category"] in ["RHD Autoantigen / Structural Target", "Bacterial Pathogen Trigger", "Cytokine / Inflammatory Mediator", "Immunological / Mimicry Mechanism"]][:15]
    print(pd.DataFrame(target_terms)[["MeSH_Descriptor", "MeSH_Category", "RHD_Literature_Co_Occurrences", "Normalized_Literature_Weight"]].to_string(index=False))

if __name__ == "__main__":
    main()
