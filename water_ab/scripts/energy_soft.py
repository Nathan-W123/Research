#!/usr/bin/env python3
"""One yardstick for softened Dowser-energy inputs.

Dowser's energy as an input makes the water list better and leaves a blind spot: waters at sites the energy dislikes
(lowest Dowser energy within 1 A of the water above -6 kcal/mol) are found less often, and the list moves towards
Dowser's own list (energy_input.py, independent.py). Two softened inputs are tried against that: the energy hidden at
random in training, and the energy capped. This script scores any list the same way. It was committed before either
variant was trained.

Measures, every list cut to the same number of placed waters, structure by structure (ci_only.N_REF):
  accuracy       deposited internal waters found, map waters found, new waters on a density peak
  blind spot     deposited waters and map waters found at disliked sites (site energy above -6)
  good sites     deposited waters and map waters found at sites at or below -12 (what leaving the energy out costs)
  independence   placed waters within 1 A of a water of the energy-alone list; for a first stage also the rank
                 correlation of p with Dowser energy among the points where a water could sit (energy <= -6)

How a variant is read (written before any variant existed). The three runs of the final pipeline (three sets of
seeds) give the noise of each measure. A variant
  keeps the accuracy      if deposited and map waters found are both not below the lowest of the three runs,
  shrinks the blind spot  if it finds more deposited and more map waters at disliked sites than the highest of the three,
  regains independence    if its share of waters beside an energy-alone water is below the lowest of the three.
The no-energy list is the other end of the scale: what leaving the energy out altogether gives.

A variant trained three times (--confirm, written before its second and third run existed) is confirmed if
  the mean of its three runs keeps the accuracy (mean deposited and mean map waters found both not below the lowest final run),
  every one of its three runs shrinks the blind spot, and every one regains independence, each as read above.

  python3 scripts/energy_soft.py --lists "name=stage2:stage2_v2-<code>_rest" "name=scores:v2_<code>_h4" --out results_cionly/energy_soft
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import energy_input as EI  # noqa: E402
from followup import ens_p  # noqa: E402
from train import CI_IDS  # noqa: E402

RUNS = ["final list, run 1", "final list, run 2 (other seeds)", "final list, run 3 (other seeds)"]
NOEN = "no-energy list"
REFS = [(EI.ENERGY, "energy:"), ("final first stage (75 inputs)", "scores:v2_B_h4"), ("no-energy first stage (70 + 4 inputs)", "scores:v2_Apdab_h4"),
        (RUNS[0], "stage2:stage2_v2_rest"), (RUNS[1], "stage2:stage2_v2.h4.s2_rest_s5"), (RUNS[2], "stage2:stage2_v2.h4.s3_rest_s10"), (NOEN, "stage2:stage2_v2-Apdab_rest")]
POOR, GOOD = EI.FAV, -12.0  # site energy above POOR: a site Dowser's energy dislikes; at or below GOOD: one it likes
KINDS = {"deposited": lambda E, p: E.cand[p]["pos"], "map": lambda E, p: E.S[p]["map_waters"]}
VERDICTS = ["keeps the accuracy", "shrinks the blind spot", "regains independence"]


def measure(E, a, en, se, xe, src):
    L = CO.load_list(E, a, src)
    C = {p: CO.cut(L[p], n=CO.N_REF[p]) for p in CI_IDS}
    t = CO.total({p: CO.tally(E, p, C[p]) for p in CI_IDS})
    r = {k: t[k] for k in ("placed", "n_int", "found", "n_map", "map_found", "new", "new_density", "chance_density")}
    for kind, pts in KINDS.items():
        fd = {p: EI.found(E.cand[p]["xyz"][C[p]], pts(E, p)) for p in CI_IDS}
        for lab, m in (("poor", {p: se[kind][p] > POOR for p in CI_IDS}), ("good", {p: se[kind][p] <= GOOD for p in CI_IDS})):
            r[f"{kind}_{lab}_n"] = sum(int(m[p].sum()) for p in CI_IDS)
            r[f"{kind}_{lab}_found"] = sum(int(fd[p][m[p]].sum()) for p in CI_IDS)
            r[f"{kind}_{lab}_found_by_structure"] = {p: int(fd[p][m[p]].sum()) for p in CI_IDS}
    r["near_energy"] = 100.0 * sum(int(EI.found(xe[p], E.cand[p]["xyz"][C[p]]).sum()) for p in CI_IDS) / t["placed"]
    if src.startswith("scores:"):
        z = np.load(os.path.join(a.work, "scores", src.split(":")[1] + ".npz"))
        P = {p: ens_p(z[p]) for p in CI_IDS}
        r["rank_corr_favourable"] = float(np.mean([spearmanr(P[p][en[p] <= POOR], -en[p][en[p] <= POOR]).correlation for p in CI_IDS]))
    return r


def verdict(r, runs):
    """the three readings of the module text, against the three runs of the final pipeline"""
    return {VERDICTS[0]: bool(r["found"] >= min(x["found"] for x in runs) and r["map_found"] >= min(x["map_found"] for x in runs)),
            VERDICTS[1]: bool(r["deposited_poor_found"] > max(x["deposited_poor_found"] for x in runs) and r["map_poor_found"] > max(x["map_poor_found"] for x in runs)),
            VERDICTS[2]: bool(r["near_energy"] < min(x["near_energy"] for x in runs))}


def confirm(res, verd, names, runs):
    """the rule of the module text for a variant with three runs: its three lists against the three runs of the final pipeline"""
    assert len(names) == 3, f"three runs of the variant are needed, {len(names)} given"
    mean = lambda k, rows: float(np.mean([r[k] for r in rows]))  # noqa: E731
    V, keys = [res[n] for n in names], ("found", "map_found", "deposited_poor_found", "map_poor_found", "near_energy")
    out = {"runs": names, "mean": {k: mean(k, V) for k in keys}, "final_mean": {k: mean(k, runs) for k in keys},
           "range": {k: [min(r[k] for r in V), max(r[k] for r in V)] for k in keys}, "final_range": {k: [min(r[k] for r in runs), max(r[k] for r in runs)] for k in keys},
           VERDICTS[0]: bool(mean("found", V) >= min(r["found"] for r in runs) and mean("map_found", V) >= min(r["map_found"] for r in runs)),
           VERDICTS[1]: all(verd[n][VERDICTS[1]] for n in names), VERDICTS[2]: all(verd[n][VERDICTS[2]] for n in names)}
    out["confirmed"] = bool(all(out[v] for v in VERDICTS))
    return out


def ties(res, path):
    """the reference rows against the stored comparison of the two lists (independent.py): the same counts, or this script measures something else"""
    d = json.load(open(path))
    bad = []
    for mine, theirs, short in ((RUNS[0], "final list (75 inputs, first and second stage)", "final"), (NOEN, "no-energy list (70 + 4 inputs, first and second stage)", "no_energy")):
        r, t = res[mine], d["accuracy"][theirs]
        for k in ("found", "n_int", "map_found", "n_map", "new", "new_density"):
            if r[k] != t[k]:
                bad.append(f"{mine} {k}: {r[k]} here, {t[k]} stored")
        if r["map_poor_found"] != d["P2"][short] or r["map_poor_n"] != d["P2"]["n"]:
            bad.append(f"{mine} map waters at disliked sites: {r['map_poor_found']} of {r['map_poor_n']} here, {d['P2'][short]} of {d['P2']['n']} stored")
        if abs(r["near_energy"] - d["near_energy_list"][theirs]) > 1e-9:
            bad.append(f"{mine} beside an energy-alone water: {r['near_energy']} here, {d['near_energy_list'][theirs]} stored")
        row = d["bias"]["deposited internal waters"]["rows"][-1]
        if (r["deposited_poor_n"], r["deposited_poor_found"]) != (row["n"], row["found"][theirs]):
            bad.append(f"{mine} deposited waters at disliked sites: {r['deposited_poor_found']} of {r['deposited_poor_n']} here, {row['found'][theirs]} of {row['n']} stored")
    return bad


def table(res, verd):
    pc = lambda x, n: f"{100 * x / n:.1f}%" if n else "–"  # noqa: E731
    any_r = next(iter(res.values()))
    L = ["| list | deposited internal waters found | map waters found | new waters on a density peak (chance) | "
         f"blind spot: deposited waters found (of {any_r['deposited_poor_n']:,}) | blind spot: map waters found (of {any_r['map_poor_n']:,}) | "
         f"good sites: deposited waters found (of {any_r['deposited_good_n']:,}) | good sites: map waters found (of {any_r['map_good_n']:,}) | "
         "placed waters beside an energy-alone water | rank correlation of p with Dowser energy (energy ≤ −6) | reading |", "|" + "---|" * 11]
    for lab, r in res.items():
        v = ", ".join(k for k in VERDICTS if verd[lab][k]) or "none of the three" if lab in verd else ""
        L.append(f"| {lab} | {pc(r['found'], r['n_int'])} | {pc(r['map_found'], r['n_map'])} | {pc(r['new_density'], r['new'])} ({100 * r['chance_density']:.0f}%) | {r['deposited_poor_found']} | "
                 f"{r['map_poor_found']} | {r['deposited_good_found']:,} | {r['map_good_found']:,} | {r['near_energy']:.1f}% | "
                 f"{r['rank_corr_favourable']:.2f} | {v} |" if "rank_corr_favourable" in r else
                 f"| {lab} | {pc(r['found'], r['n_int'])} | {pc(r['map_found'], r['n_map'])} | {pc(r['new_density'], r['new'])} ({100 * r['chance_density']:.0f}%) | {r['deposited_poor_found']} | "
                 f"{r['map_poor_found']} | {r['deposited_good_found']:,} | {r['map_good_found']:,} | {r['near_energy']:.1f}% | – | {v} |")
    return L


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lists", nargs="*", default=[], help='"name=source" of each list to score beside the reference rows (sources as ci_only.load_list reads them)')
    ap.add_argument("--confirm", default=None, help="start of the names of the three runs of one variant among --lists (second-stage lists only): read by the rule for three runs")
    ap.add_argument("--out", default=None, help="folder for energy_soft.json and energy_soft.md (nothing is written without it)")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--stored", default="results_cionly/independent/independent.json")
    a = ap.parse_args()
    extra = [tuple(s.split("=", 1)) for s in a.lists]
    assert all(len(x) == 2 for x in extra) and not {n for n, _ in extra} & {n for n, _ in REFS}, "name=source, and no name of a reference row"
    E = CO.Evidence(a.work, a.features)
    en = {p: np.load(os.path.join(a.features, f"{p}_candidates.npz"))["phys"][:, 0].astype(np.float64) for p in CI_IDS}
    se = {kind: {p: EI.site_energy(E.cand[p]["xyz"], en[p], pts(E, p)) for p in CI_IDS} for kind, pts in KINDS.items()}
    xe = {p: E.cand[p]["xyz"][CO.cut(CO.load_list(E, a, "energy:")[p], n=CO.N_REF[p])] for p in CI_IDS}
    res = {}
    for lab, src in REFS + extra:
        res[lab] = measure(E, a, en, se, xe, src)
        print("scored", lab, flush=True)
    bad = ties(res, a.stored)
    verd = {lab: verdict(res[lab], [res[x] for x in RUNS]) for lab in [n for n, _ in extra] + [NOEN]}
    L = table(res, verd)
    print("\n".join(L))
    conf = None
    if a.confirm:
        conf = confirm(res, verd, [n for n, src in extra if n.startswith(a.confirm) and src.startswith("stage2:")], [res[x] for x in RUNS])
        n_int, n_map = res[RUNS[0]]["n_int"], res[RUNS[0]]["n_map"]
        m, f = conf["mean"], conf["final_mean"]
        L += ["", f"**{a.confirm}, three runs against the three runs of the final list** (means; range of the three runs in brackets)", "",
              "| | deposited internal waters found | map waters found | blind spot: deposited waters found | blind spot: map waters found | placed waters beside an energy-alone water |", "|---|---|---|---|---|---|"]
        for lab, mm, rr in (("final list", f, conf["final_range"]), (a.confirm, m, conf["range"])):
            L.append(f"| {lab} | {100 * mm['found'] / n_int:.1f}% ({rr['found'][0]:,}–{rr['found'][1]:,}) | {100 * mm['map_found'] / n_map:.1f}% ({rr['map_found'][0]:,}–{rr['map_found'][1]:,}) | "
                     f"{mm['deposited_poor_found']:.1f} ({rr['deposited_poor_found'][0]}–{rr['deposited_poor_found'][1]}) | {mm['map_poor_found']:.1f} ({rr['map_poor_found'][0]}–{rr['map_poor_found'][1]}) | "
                     f"{mm['near_energy']:.1f}% ({rr['near_energy'][0]:.1f}–{rr['near_energy'][1]:.1f}%) |")
        L += ["", "Rule for three runs: " + "; ".join(f"{v}: {'yes' if conf[v] else 'no'}" for v in VERDICTS) + f". Confirmed: {'yes' if conf['confirmed'] else 'no'}."]
        print("\n".join(L[-7:]))
    print("reference rows against the stored comparison:", "the same counts" if not bad else "DIFFERENT: " + "; ".join(bad))
    if a.out:
        os.makedirs(a.out, exist_ok=True)
        json.dump({"placed": sum(CO.N_REF.values()), "poor_above": POOR, "good_at_or_below": GOOD, "sources": dict(REFS + extra), "lists": res, "readings": verd, "ties": bad, "confirm": conf},
                  open(os.path.join(a.out, "energy_soft.json"), "w"), indent=1)
        open(os.path.join(a.out, "energy_soft.md"), "w").write("\n".join(L) + "\n")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
