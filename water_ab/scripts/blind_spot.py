#!/usr/bin/env python3
"""What sits beside the waters at sites Dowser's energy dislikes?

Dowser's energy is computed against the protein alone: the ATOM records of the residues Dowser knows
(common.write_clean_pdb, common.dowser_energy). Other waters, lipids, cofactors, ions and residues Dowser does not
know are left out. A water held by one of those gets a poorer energy than an energy that saw them would give it.
Would a better energy (one that sees them) be worth building? This script counts, for the deposited internal waters
and the map waters, by site energy (the lowest Dowser energy within 1 A, as energy_input.py):

  - how many the final list finds,
  - how many have another deposited water within 3.5 A (hydrogen-bond distance),
  - how many have a left-out atom that is not a water within 3.5 A,
  - how many protein N or O atoms the energy did see within 3.5 A.

If the waters at disliked sites, and the waters the list misses, have left-out neighbours no more often than the
others, a better energy has little to offer; if they have them much more often, it has.

  python3 scripts/blind_spot.py --out results_cionly/blind_spot      (needs DOWSER_DIR for Dowser's residue table)
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import common as C  # noqa: E402
import energy_input as EI  # noqa: E402
from train import CI_IDS  # noqa: E402

R_HB = 3.5
FINAL = "stage2:stage2_v2_rest"
KINDS = {"deposited internal waters": lambda E, p: E.cand[p]["pos"], "map waters": lambda E, p: E.S[p]["map_waters"]}


def atoms(ci_dir, dowser_dir, pid):
    """the structure's atoms in three sets: seen by the energy calculation, deposited waters, left out and not a water"""
    known = {l.split()[1] for l in open(os.path.join(dowser_dir, "atomdict.db")) if l.startswith("RESIDUE")}
    s = C.read_structure(os.path.join(ci_dir, f"{pid}.pdb"))
    seen = ~s["is_water"] & (s["record"] == "ATOM  ") & np.isin(s["res"], list(known))
    return {"seen_polar": s["xyz"][seen & np.isin(s["el"], ["N", "O"])], "water": s["xyz"][s["water_O"]], "left_out": s["xyz"][~s["is_water"] & ~seen],
            "left_out_res": s["res"][~s["is_water"] & ~seen]}


def near(pts, xyz, r=R_HB, own=False):
    """number of atoms within r of each point (own=True: the point is one of the atoms and is not counted)"""
    if not len(pts) or not len(xyz):
        return np.zeros(len(pts), int)
    return np.array([len(j) for j in cKDTree(xyz).query_ball_point(pts, r)]) - (1 if own else 0)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None)
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--ci-dir", default=os.environ.get("CI_DIR", "/home/user/wang-py/dowsernn/test_data"))
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"))
    a = ap.parse_args()
    E = CO.Evidence(a.work, a.features)
    en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
    L = CO.load_list(E, a, FINAL)
    placed = {p: E.cand[p]["xyz"][CO.cut(L[p], n=CO.N_REF[p])] for p in CI_IDS}
    A = {p: atoms(a.ci_dir, a.dowser_dir, p) for p in CI_IDS}
    for p in CI_IDS:  # the structure file read here holds the waters the pipeline was built on
        assert len(A[p]["water"]) == len(E.cand[p]["water"]) and np.allclose(np.sort(A[p]["water"], 0), np.sort(E.cand[p]["water"], 0), atol=2e-3), p
    res = {"radius": R_HB, "bins": EI.BIN_NAMES, "left_out_atoms": {p: int(len(A[p]["left_out"])) for p in CI_IDS}, "kinds": {}}
    names = {}
    for p in CI_IDS:
        for n in A[p]["left_out_res"]:
            names[n] = names.get(n, 0) + 1
    res["left_out_residues"] = dict(sorted(names.items(), key=lambda kv: -kv[1])[:12])
    for kind, pts_of in KINDS.items():
        rows = {k: [] for k in ("se", "found", "water", "other", "polar")}
        for p in CI_IDS:
            pts = pts_of(E, p)
            rows["se"].append(EI.site_energy(E.cand[p]["xyz"], en[p], pts))
            rows["found"].append(EI.found(placed[p], pts))
            rows["water"].append(near(pts, A[p]["water"], own=kind.startswith("deposited")) > 0)
            rows["other"].append(near(pts, A[p]["left_out"]) > 0)
            rows["polar"].append(near(pts, A[p]["seen_polar"]))
        r = {k: np.concatenate(v) for k, v in rows.items()}
        cell = lambda m: {"n": int(m.sum()), "found": int(r["found"][m].sum()), "water": int(r["water"][m].sum()), "other": int(r["other"][m].sum()),  # noqa: E731
                          "either": int((r["water"] | r["other"])[m].sum()), "polar_mean": float(r["polar"][m].mean()) if m.any() else float("nan"),
                          "polar_none_or_one": int((r["polar"][m] <= 1).sum())}
        res["kinds"][kind] = {"all": cell(np.ones(len(r["se"]), bool)), "bins": [cell((r["se"] > lo) & (r["se"] <= hi)) for lo, hi in EI.BINS],
                              "found": cell(r["found"]), "missed": cell(~r["found"]),
                              "missed, with a left-out neighbour": int((~r["found"] & (r["water"] | r["other"])).sum()),
                              "missed, at a disliked site": int((~r["found"] & (r["se"] > EI.FAV)).sum())}
    pc = lambda x, n: f"{100 * x / n:.0f}%" if n else "–"  # noqa: E731
    out = []
    for kind, k in res["kinds"].items():
        out += [f"**{kind}** (left-out atoms within {R_HB} Å)", "",
                "| site energy (kcal/mol) | waters | found by the final list | another deposited water beside it | a left-out atom that is not a water beside it | either | protein N or O atoms beside it (mean) |", "|---|---|---|---|---|---|---|"]
        for name, c in list(zip(EI.BIN_NAMES, k["bins"])) + [("all", k["all"]), ("found by the final list", k["found"]), ("missed by the final list", k["missed"])]:
            out.append(f"| {name} | {c['n']:,} | {pc(c['found'], c['n'])} | {pc(c['water'], c['n'])} | {pc(c['other'], c['n'])} | {pc(c['either'], c['n'])} | {c['polar_mean']:.1f} |")
        out.append("")
    print("\n".join(out))
    print("left-out atoms that are not waters:", res["left_out_atoms"], "most common residues:", res["left_out_residues"])
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        json.dump(res, open(os.path.join(a.out, "blind_spot.json"), "w"), indent=1)
        open(os.path.join(a.out, "blind_spot.md"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
