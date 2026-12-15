"""Select a non-redundant set of high-resolution X-ray structures with waters.

RCSB search: X-ray, resolution <= 2.0 A, R-free <= 0.25, >= 100 deposited waters,
one protein entity / one chain in the asymmetric unit, 150-600 residues.
Hits are grouped at 30 % sequence identity (RCSB group_by), one representative per
group (best resolution). Groups that share a 30 % cluster with any Complex I entity
(8OM1, 7O71, 7R44, 7ZMB, 6YJ4) are dropped. A seeded random sample is written to
data/xray_candidates.csv; build_features.py later keeps those with enough internal
waters.
"""
import argparse
import csv
import json
import os
import urllib.request

import numpy as np

SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
CLUSTERS_URL = "https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-30.txt"
CI_ENTRIES = ["8OM1", "7O71", "7R44", "7ZMB", "6YJ4"]


def term(attr, op, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attr, "operator": op, "value": value}}


def search(max_res, rows=10000):
    query = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            term("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
            term("rcsb_entry_info.resolution_combined", "less_or_equal", max_res),
            term("refine.ls_R_factor_R_free", "less_or_equal", 0.25),
            term("rcsb_entry_info.deposited_solvent_atom_count", "greater_or_equal", 100),
            term("rcsb_entry_info.polymer_entity_count_protein", "equals", 1),
            term("rcsb_entry_info.polymer_entity_count_nucleic_acid", "equals", 0),
            term("rcsb_entry_info.deposited_polymer_entity_instance_count", "equals", 1),
            term("rcsb_entry_info.deposited_polymer_monomer_count", "range",
                 {"from": 150, "to": 600, "include_lower": True, "include_upper": True}),
        ]},
        "return_type": "polymer_entity",
        "request_options": {
            "group_by": {"aggregation_method": "sequence_identity", "similarity_cutoff": 30,
                         "ranking_criteria_type": {"sort_by": "rcsb_entry_info.resolution_combined",
                                                   "direction": "asc"}},
            "group_by_return_type": "representatives",
            "results_content_type": ["experimental"],
            "paginate": {"start": 0, "rows": rows},
        },
    }
    req = urllib.request.Request(SEARCH_URL, data=json.dumps(query).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        res = json.load(r)
    return [h["identifier"] for h in res["result_set"]], res.get("group_by_count", res.get("total_count"))


def load_clusters(path):
    if not os.path.exists(path):
        urllib.request.urlretrieve(CLUSTERS_URL, path)
    ent2clu = {}
    with open(path) as f:
        for i, line in enumerate(f):
            for e in line.split():
                ent2clu[e.upper()] = i
    return ent2clu


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-res", type=float, default=2.0)
    ap.add_argument("--n", type=int, default=260, help="sample size before internal-water filter")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--clusters", default="data/clusters-by-entity-30.txt")
    ap.add_argument("--out", default="data/xray_candidates.csv")
    a = ap.parse_args()

    reps, n_groups = search(a.max_res)
    print(f"{len(reps)} representative entities ({n_groups} groups at 30 % identity)")
    ent2clu = load_clusters(a.clusters)
    ci_clusters = {c for e, c in ent2clu.items() if e.split("_")[0] in CI_ENTRIES}
    print(f"{len(ci_clusters)} 30 % clusters contain Complex I entities")

    seen, keep = set(), []
    for ent in sorted(reps):
        c = ent2clu.get(ent.upper())
        if c is None or c in ci_clusters or c in seen:
            continue
        seen.add(c)
        keep.append((ent, c))
    print(f"{len(keep)} after removing Complex I homologs / unclustered entities")

    rng = np.random.default_rng(a.seed)
    idx = sorted(rng.choice(len(keep), size=min(a.n, len(keep)), replace=False))
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["pdb_id", "entity", "cluster30"])
        for i in idx:
            ent, c = keep[i]
            w.writerow([ent.split("_")[0].upper(), ent, c])
    print(f"wrote {len(idx)} candidates to {a.out}")
