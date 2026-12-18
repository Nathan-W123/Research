#!/usr/bin/env python3
"""The neighbours' names as one input per name: does the 4-node network then read its 70 inputs?

T-15 found that the 4-node network gets 47.2% of the deposited internal waters from the 70 inputs where gradient
boosting gets 63.8% from the same numbers. In the 70 inputs each of the 10 nearest atoms has its atom name and its
residue name written as the cosine and sine of a number in a vocabulary (cos a, sin a, sin r, cos r). One change is
tested here, the coding of those names (train.py, input code "O"): for each neighbour one 0 / 1 input per atom name
(the 36 heavy-atom names of the 20 amino acids, and "other") and per residue name (the 20 amino acids, and "other"),
then the same 3 distance and angle numbers: 10 x (37 + 21 + 3) = 610 inputs. Same network (one hidden layer of 4),
optimiser, early stopping, training points (final labels v2), validation blocks, seeds, candidates and placement.
The second stage is unchanged: it reads the first stage's p and its own inputs (the original 75 or 74).

Written down before any network with the new coding existed (commit e9e8a5c), all at the same number of placed waters:
  P1  diagnosis: on the name half of the 70 inputs alone the 4-node network falls further short of boosting than on
      the distance and angle half (shortfall = boosting's deposited waters found minus the network's, run 1).
  P2  first stage, run 1: the network with code O finds at least 5 points more deposited internal waters than with the
      present coding, and more in at least four of the five structures by more than the largest run-to-run difference
      seen there in T-15 (22, 4, 15, 11, 13 waters).
  P3  with code O the five physics inputs add fewer points at the first stage than with the present coding
      (Oepdab minus O against B minus A, run 1).
  P4  whole pipeline: the list from Oepdab networks + second stage finds more deposited internal waters than the final
      list, all three runs above all three, and the mean gain exceeds the largest run-to-run difference of either
      pipeline in at least four of the five structures.
  P5  for that list, map waters found and the share of new waters on a density peak are not lower in all three runs
      than in all three runs of the final list.
  Rule: P4 and P5 hold -> the list is written beside the final list and proposed (the owner decides; nothing
  downstream is switched here). P4's pooled clause only -> "higher, weak evidence", not proposed. Otherwise the
  final list stays. If P2 holds, the new coding is reported as the better first-stage network whatever P4 says.
Without a prediction: the four physics inputs without Dowser's energy (Opdab), the 64-32 network on code O, and code O
with no physics input beside the present first stage with all five. Added after the first-stage results were seen, also
without a prediction: the whole pipeline with no physics input at all (code O, and a second stage that reads the 70
inputs and the first stage's scores only).

Three runs of a pipeline: first-stage seeds 1029-1033 / 1034-1038 / 1039-1043, second-stage refits 0-4 / 5-9 / 10-14.

  run        -> <out>/names.md, names.json
  selfcheck  the new inputs against the names read back another way, the networks' training points against the old
             networks' records, scores and lists made again from the stored files, every rule on made-up numbers;
             broken copies
"""
import argparse
import glob
import json
import os
import sys
import zlib

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import boost1 as B1  # noqa: E402
import ci_only as CO  # noqa: E402
import energy_input as EI  # noqa: E402
import independent as IN  # noqa: E402
import train as T  # noqa: E402
from boost1 import pct, verdict  # noqa: E402
from followup import ens_p, margin  # noqa: E402
from train import CI_IDS  # noqa: E402

A_NET = "4-node network, 70 inputs (names as cos / sin of a number)"
O_NET = "4-node network, 610 inputs (one input per name)"
AG_NET, AN_NET = "4-node network, only the 30 distance and angle numbers", "4-node network, only the 40 name numbers"
AG_HGB, AN_HGB = "gradient boosting, only the 30 distance and angle numbers", "gradient boosting, only the 40 name numbers"
A_HGB = "gradient boosting, 70 inputs"
A_WIDE, O_WIDE = "64-32 network, 70 inputs", "64-32 network, 610 inputs (one input per name)"
B_NET = "4-node network, 70 + 5 physics inputs (first stage of the final list)"
OE_NET = "4-node network, one input per name + 5 physics inputs"
AP_NET = "4-node network, 70 + 4 physics inputs (no Dowser energy)"
OP_NET = "4-node network, one input per name + 4 physics inputs (no Dowser energy)"
B_HGB = "gradient boosting, 70 + 5 physics inputs"
FINAL = "final list: present first stage + second stage"
NEW = "new-coding list: one-input-per-name first stage + second stage"
NOEN, NOEN_O = "no-energy list: present coding + second stage", "no-energy list, new coding: one input per name + second stage"
NOPHYS = "no-physics list: one input per name and no physics input, + second stage without physics inputs"
BOOST = "boosted list of T-15: gradient boosting + second stage"
HALVES = [(AG_NET, ["scores:v2_Ag_h4"]), (AG_HGB, ["scores:v2_Ag_hgb"]), (AN_NET, ["scores:v2_An_h4"]), (AN_HGB, ["scores:v2_An_hgb"])]
FIRST = [(A_NET, ["scores:v2_A_h4"]), (O_NET, ["scores:v2_O_h4"]), (A_HGB, ["scores:v2_A_hgb"]), (A_WIDE, ["scores:v2_A_h64-32"]), (O_WIDE, ["scores:v2_O_h64-32"]),
         (AP_NET, ["scores:v2_Apdab_h4"]), (OP_NET, ["scores:v2_Opdab_h4"]),
         (B_NET, ["scores:v2_B_h4", "scores:v2_B_h4.s2", "scores:v2_B_h4.s3"]), (OE_NET, ["scores:v2_Oepdab_h4", "scores:v2_Oepdab_h4.s2", "scores:v2_Oepdab_h4.s3"]),
         (B_HGB, ["scores:v2_B_hgb", "scores:v2_B_hgb.s2"])]
WHOLE = [(FINAL, ["stage2:stage2_v2_rest", "stage2:stage2_v2.h4.s2_rest_s5", "stage2:stage2_v2.h4.s3_rest_s10"]),
         (NEW, ["stage2:stage2_v2-Oepdab_rest", "stage2:stage2_v2-Oepdab.h4.s2_rest_s5", "stage2:stage2_v2-Oepdab.h4.s3_rest_s10"]),
         (NOEN, ["stage2:stage2_v2-Apdab_rest"]), (NOEN_O, ["stage2:stage2_v2-Opdab_rest"]), (NOPHYS, ["stage2:stage2_v2-O_rest"]),
         (BOOST, ["stage2:stage2_v2.hgb_rest", "stage2:stage2_v2.hgb.s2_rest_s5"])]
METRICS = B1.METRICS
RR_FIRST = {"8OM1": 22, "7O71": 4, "7R44": 15, "7ZMB": 11, "6YJ4": 13}  # largest difference between two runs of one first stage, deposited waters found (T-15, boost.json); fixed in the brief
P2_POINTS, N_STRUCT = 5.0, 4
EPOCH_LIMIT, PATIENCE = 150, 15  # train.py's defaults: a run that reaches the limit with its best epoch among the last 15 was stopped by the limit, not by early stopping
OUTCOMES = {"proposed": "P4 and P5 hold: by the rule set beforehand the new-coding list qualifies as the new final list. It has not been switched: that is the owner's decision, and nothing downstream was changed.",
            "weak": "Only P4's pooled clause holds (all three runs above all three, but not by structure): the new-coding list is higher on weak evidence. It is not proposed; the final list stays.",
            "stays": "P4 and P5 do not both hold: the final list stays."}
NEW_INPUTS = ("Ag", "An", "O", "Opdab", "Oepdab")
OTHER_GROUP, LISTED_GROUP = "a neighbour with a name not on the lists among the 10", "listed names only"
# heavy atoms of the 20 amino acids, written out here from chemistry and not taken from train.py: the self-check holds train.py's lists against it
AA_ATOMS = {"ALA": "N CA C O CB", "ARG": "N CA C O CB CG CD NE CZ NH1 NH2", "ASN": "N CA C O CB CG OD1 ND2", "ASP": "N CA C O CB CG OD1 OD2", "CYS": "N CA C O CB SG",
            "GLN": "N CA C O CB CG CD OE1 NE2", "GLU": "N CA C O CB CG CD OE1 OE2", "GLY": "N CA C O", "HIS": "N CA C O CB CG ND1 CD2 CE1 NE2", "ILE": "N CA C O CB CG1 CG2 CD1",
            "LEU": "N CA C O CB CG CD1 CD2", "LYS": "N CA C O CB CG CD CE NZ", "MET": "N CA C O CB CG SD CE", "PHE": "N CA C O CB CG CD1 CD2 CE1 CE2 CZ", "PRO": "N CA C O CB CG CD",
            "SER": "N CA C O CB OG", "THR": "N CA C O CB OG1 CG2", "TRP": "N CA C O CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2", "TYR": "N CA C O CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "N CA C O CB CG1 CG2"}
ATOMS0, RES0 = list(T.ATOM_NAMES), list(T.RES_NAMES)  # the order of the inputs, as this script found it when it started


# ----------------------------------------------------------------------------- the rules, each applied in full by one function
def p1_eval(R):
    """shortfall of the network against boosting on each half of the 70 inputs, in deposited waters found (run 1)"""
    f = lambda lab: int(R[lab][0]["total"]["found"])  # noqa: E731
    geo, names = f(AG_HGB) - f(AG_NET), f(AN_HGB) - f(AN_NET)
    return {"found": {lab: f(lab) for lab in (AG_NET, AG_HGB, AN_NET, AN_HGB)}, "shortfall_distances_angles": geo, "shortfall_names": names, "holds": bool(names > geo)}


def p2_eval(R, rr=RR_FIRST):
    """code O against the present coding, first stage, run 1: at least P2_POINTS points more, and more by more than the run-to-run difference in at least N_STRUCT structures"""
    a, o = R[A_NET][0], R[O_NET][0]
    gain = {p: int(o["by_structure"][p]["found"] - a["by_structure"][p]["found"]) for p in CI_IDS}
    over = [p for p in CI_IDS if gain[p] > rr[p]]
    points = pct(o["total"], "found", "n_int") - pct(a["total"], "found", "n_int")
    return {"a": pct(a["total"], "found", "n_int"), "b": pct(o["total"], "found", "n_int"), "gain_points": float(points), "gain_waters": int(o["total"]["found"] - a["total"]["found"]),
            "gain_by_structure": gain, "run_to_run": dict(rr), "structures_over_run_to_run": over, "pooled_clause": bool(points >= P2_POINTS), "structure_clause": bool(len(over) >= N_STRUCT),
            "holds": bool(points >= P2_POINTS and len(over) >= N_STRUCT)}


def p3_eval(R):
    """points the five physics inputs add at the first stage (run 1), with the present coding and with code O"""
    f = lambda lab: pct(R[lab][0]["total"], "found", "n_int")  # noqa: E731
    present, new = f(B_NET) - f(A_NET), f(OE_NET) - f(O_NET)
    return {"added_present_coding": float(present), "added_new_coding": float(new), "holds": bool(new < present)}


def spread(R, lab, key, p=None):
    """largest difference between two runs of one pipeline, in waters: pooled, or in structure p"""
    v = [r["total"][key] if p is None else r["by_structure"][p][key] for r in R[lab]]
    return int(max(v) - min(v))


def judge(R, la, lb, num="found", den="n_int"):
    """pipeline lb against la, every run of each: the pooled verdict (+1 every run of lb above every run of la, -1 every run below, 0 otherwise) and, by structure,
    whether the mean difference in waters is larger than the largest run-to-run difference of either pipeline there"""
    va, vb = [pct(r["total"], num, den) for r in R[la]], [pct(r["total"], num, den) for r in R[lb]]
    mean = lambda lab, p: float(np.mean([r["by_structure"][p][num] for r in R[lab]]))  # noqa: E731
    gain = {p: mean(lb, p) - mean(la, p) for p in CI_IDS}
    rr = {p: max(spread(R, la, num, p), spread(R, lb, num, p)) for p in CI_IDS}
    v = verdict(va, vb)
    return {"a": va, "b": vb, "runs": [len(va), len(vb)], "verdict": v, "difference_of_means": float(np.mean(vb) - np.mean(va)), "nearest_runs_points": float(min(vb) - max(va) if v == 1 else max(vb) - min(va) if v == -1 else 0.0),
            "gain_waters": float(np.mean([r["total"][num] for r in R[lb]]) - np.mean([r["total"][num] for r in R[la]])), "gain_by_structure": gain, "run_to_run_by_structure": rr,
            "run_to_run_pooled": {"a": spread(R, la, num), "b": spread(R, lb, num)}, "structures_over_run_to_run": [p for p in CI_IDS if gain[p] > rr[p]],
            "structures_under_run_to_run": [p for p in CI_IDS if -gain[p] > rr[p]],
            "counts": {"a": [int(r["total"][num]) for r in R[la]], "b": [int(r["total"][num]) for r in R[lb]],
                       "by_structure": {p: {"a": [int(r["by_structure"][p][num]) for r in R[la]], "b": [int(r["by_structure"][p][num]) for r in R[lb]]} for p in CI_IDS}}}


def p4_eval(R, la=FINAL, lb=NEW):
    c = judge(R, la, lb)
    c["pooled_clause"], c["structure_clause"] = bool(c["verdict"] == 1), bool(len(c["structures_over_run_to_run"]) >= N_STRUCT)
    c["holds"] = bool(c["pooled_clause"] and c["structure_clause"])
    return c


def p5_eval(R, la=FINAL, lb=NEW):
    m = {name: judge(R, la, lb, num, den) for num, den, name in METRICS[1:]}
    return {"measures": m, "holds": bool(all(c["verdict"] != -1 for c in m.values()))}


def rule(p4, p5):
    """the rule of the module text: 'proposed', 'weak' (higher on weak evidence, not proposed) or 'stays'"""
    if p4["holds"] and p5["holds"]:
        return "proposed"
    return "weak" if p4["pooled_clause"] and not p4["structure_clause"] else "stays"


def runs_words(a, b):
    """counts of pipeline b against a, every run of each, in the page's words"""
    v = verdict(a, b)
    n = "all three runs {} all three" if len(a) == len(b) == 3 else "every run {} every run of the other"
    return "the runs overlap" if v == 0 else n.format("above" if v == 1 else "below")


def stable_placed(xyz, p, n):
    """the first n waters of a first-stage list when points with exactly the same p are taken in the order of the points
    (evaluate.nms_accept sorts with numpy's default, which does not define the order among equals)"""
    order = np.argsort(-p, kind="stable")
    order = order[p[order] >= CO.T_MIN]
    tree, sup, acc = cKDTree(xyz[order]), np.zeros(len(order), bool), []
    for i in range(len(order)):
        if not sup[i]:
            acc.append(i)
            sup[tree.query_ball_point(xyz[order[i]], CO.MIN_SEP)] = True
            if len(acc) == n:
                break
    return order[np.array(acc)]


def tie_order(E, a, src, N):
    """deposited and map waters found by a first-stage list with the stable order among equal p, and how many placed points share their p with another point"""
    z = np.load(os.path.join(a.work, "scores", src.split(":", 1)[1] + ".npz"))
    out = {"found": 0, "map_found": 0, "tied": 0}
    for p in CI_IDS:
        pp = ens_p(z[p])
        idx = stable_placed(E.cand[p]["xyz"], pp, N[p])
        t = CO.tally(E, p, idx)
        _, cnt = np.unique(pp[pp >= pp[idx[-1]]], return_counts=True)
        out = {"found": out["found"] + t["found"], "map_found": out["map_found"] + t["map_found"], "tied": out["tied"] + int(cnt[cnt > 1].sum())}
    return out


def seed_ceilings(a):
    """for every seed of the three runs and both codings (with the five physics inputs): the largest p any of its five ci_only networks gives a held-out training-set point"""
    runs, out = os.path.join(os.path.dirname(a.runs), f"runs_cionly_{a.name}"), {}
    for which in ("B", "Oepdab"):
        out[which] = {}
        for s in range(CO.SEEDS[0], CO.SEEDS[0] + 3 * len(CO.SEEDS)):
            fs = [os.path.join(runs, "ci_only", c, f"{which}_h4_s{s}.npz") for c in CI_IDS]
            if all(os.path.exists(x) for x in fs):
                out[which][str(s)] = float(max(np.load(x)["p"].max() for x in fs))
    return out


def lowest_seed(sc):
    """the seed whose networks have the lowest largest p, if it is the same seed in both codings: (seed, run, its largest p per coding, the lowest largest p of any other seed per coding)"""
    low = {w: min(v, key=v.get) for w, v in sc.items() if v}
    if len(low) < 2 or len(set(low.values())) != 1:
        return None
    s = next(iter(low.values()))
    return s, (int(s) - CO.SEEDS[0]) // len(CO.SEEDS) + 1, {w: sc[w][s] for w in sc}, {w: min(x for t, x in sc[w].items() if t != s) for w in sc}


def seed_words(res):
    """the bullet on what the pooled clause of P4 hangs on: the capped seed and the look at runs 1 and 2 alone (taken after the results)"""
    c, ls = res["p4_runs_1_2"], lowest_seed(res["seed_ceilings"])
    txt = ("- **What P4's failure hangs on (looked at after the results; no prediction):** with runs 1 and 2 alone the new-coding list is " + runs_words(c["counts"]["a"], c["counts"]["b"]).replace("the runs overlap", "level with the final list (the runs overlap)")
           .replace("every run above every run of the other", "above the final list in both runs").replace("every run below every run of the other", "below the final list in both runs")
           + f" on deposited waters ({counts(c)}), and the mean difference is larger than the run-to-run difference in {len(c['structures_over_run_to_run'])} of 5 structures (the rule asks for {N_STRUCT}). "
           + ("So the pooled clause fails through run 3 and the by-structure clause fails without it too: by the rule the most the new-coding list could have been is \"higher on weak evidence\", which is not proposed either. "
              if c["pooled_clause"] and not c["structure_clause"] and not res["P4"]["pooled_clause"] else ""))
    if ls:
        s, run, own, others = ls
        up, down = lambda x: np.ceil(x * 1e3) / 1e3, lambda x: np.floor(min(x, 0.9999) * 1e4) / 1e4  # noqa: E731  "never above" is rounded up, "or more" down
        txt += (f"Run {run} holds seed {s}, whose networks never give a p above {up(own['B']):.3f} with the present coding and {up(own['Oepdab']):.3f} with the new one "
                f"(every other seed reaches {down(others['B']):.4f} and {down(others['Oepdab']):.4f} or more): the seed sets the starting last layer in both codings, so both pipelines of run {run} carry such networks. "
                "Whether that is why run 3 differs was not tested.")
    return txt


def words(c):
    """a comparison of two pipelines in the page's words: the pooled verdict over every run, then the by-structure count"""
    if c["verdict"] == 0:
        return "the runs overlap"
    k = len(c["structures_over_run_to_run"] if c["verdict"] == 1 else c["structures_under_run_to_run"])
    way = "above" if c["verdict"] == 1 else "below"
    return (f"all three runs {way} all three" if c["runs"] == [3, 3] else f"every run {way} every run of the other") + f"; the mean difference is larger than the run-to-run difference in {k} of 5 structures"


# ----------------------------------------------------------------------------- run
def records(a, which, arch="h4", seeds=CO.SEEDS):
    """what the training runs of the ci_only networks recorded: epochs, best validation loss, training loss at that epoch"""
    runs, out = os.path.join(os.path.dirname(a.runs), f"runs_cionly_{a.name}"), []
    for c in CI_IDS:
        for s in seeds:
            f = os.path.join(runs, "ci_only", c, f"{which}_{arch}_s{s}.npz")
            if os.path.exists(f):
                d = np.load(f)
                k = int(d["val_loss"].argmin())
                out.append({"inputs": int(d["mu"].shape[0]), "epochs": int(len(d["loss"])), "at_limit": bool(len(d["loss"]) >= EPOCH_LIMIT and k + 1 > EPOCH_LIMIT - PATIENCE), "best_epoch": k + 1, "val_loss": float(d["val_loss"][k]), "train_loss": float(d["loss"][k]), "n_train": int(d["n_train"])})
    return out


def other_neighbours(a, E):
    """for each deposited internal water and each map water: does the candidate point nearest to it have a neighbour whose atom or residue name is not on the lists ("other") among its 10?"""
    out = {}
    for p in CI_IDS:
        c = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
        ia, ir = T.name_index(c["X"])
        oth = ((ia == len(T.ATOM_NAMES)) | (ir == len(T.RES_NAMES))).any(1)
        t = cKDTree(E.cand[p]["xyz"])
        out[p] = {"deposited internal waters": oth[t.query(E.cand[p]["pos"])[1]], "map waters": oth[t.query(E.S[p]["map_waters"])[1]] if len(E.S[p]["map_waters"]) else np.zeros(0, bool), "share_of_points": float(oth.mean())}
    return out


def cmd_run(a):
    E = CO.Evidence(a.work, a.features)
    rows = [(lab, [s for s in srcs if CO.there(a, s)]) for lab, srcs in HALVES + FIRST + WHOLE]
    rows = [(lab, srcs) for lab, srcs in rows if srcs]
    L = {(lab, k): CO.load_list(E, a, s) for lab, srcs in rows for k, s in enumerate(srcs)}
    N = {p: min([CO.N_REF[p]] + [len(ll[p][0]) for ll in L.values()]) for p in CI_IDS}  # a list shorter than the common number: every list is cut to its length there
    C = {key: {p: CO.cut(ll[p], n=N[p]) for p in CI_IDS} for key, ll in L.items()}
    res = {"placed": sum(N.values()), "placed_by_structure": N, "reference_placed": dict(CO.N_REF), "sources": {lab: srcs for lab, srcs in rows},
           "list_lengths": {lab: [{p: int(len(L[(lab, k)][p][0])) for p in CI_IDS} for k in range(len(srcs))] for lab, srcs in rows}}
    R = {}
    for lab, srcs in rows:
        R[lab] = []
        for k in range(len(srcs)):
            by = {p: CO.tally(E, p, C[(lab, k)][p]) for p in CI_IDS}
            R[lab].append({"total": CO.total(by), "by_structure": {p: {k_: by[p][k_] for k_ in CO.SUMS} for p in CI_IDS}})
    res["rows"] = R
    res["chance"] = B1.chance_rows(E, N)
    has = lambda *labs: all(lab in R for lab in labs)  # noqa: E731
    full = lambda lab: lab in R and len(R[lab]) == 3  # noqa: E731
    if has(AG_NET, AG_HGB, AN_NET, AN_HGB):
        res["P1"] = p1_eval(R)
    if has(A_NET, O_NET):
        res["P2"] = p2_eval(R)
        res["single_models"] = {lab: [B1.single_found(E, a, src, N, k) for k in range(len(CO.SEEDS))] for lab, src in ((A_NET, FIRST[0][1][0]), (O_NET, FIRST[1][1][0]))}
    if has(A_NET, O_NET, B_NET, OE_NET):
        res["P3"] = p3_eval(R)
    if full(B_NET) and full(OE_NET):
        res["first_stage_with_physics"] = {name: judge(R, B_NET, OE_NET, num, den) for num, den, name in METRICS}  # no prediction
    if full(FINAL) and full(NEW):
        res["P4"], res["P5"] = p4_eval(R), p5_eval(R)
        res["outcome"] = rule(res["P4"], res["P5"])
        res["paired_runs"] = {name: [int(b[num] - a_[num]) for a_, b in zip((r["total"] for r in R[FINAL]), (r["total"] for r in R[NEW]))] for num, den, name in METRICS[:2]}  # run k of both pipelines has the same seeds
        res["seed_ceilings"] = seed_ceilings(a)
        res["p4_runs_1_2"] = p4_eval({FINAL: R[FINAL][:2], NEW: R[NEW][:2]})  # a look after the results: what the pooled clause hangs on
        xyz = {p: E.cand[p]["xyz"] for p in CI_IDS}
        ap = lambda ka, kb: np.sum([IN.apart(xyz[p], C[ka][p], C[kb][p], L[kb][p][0]) for p in CI_IDS], 0).tolist()  # noqa: E731
        res["apart"] = {"the final list's waters, against the new-coding list": ap((FINAL, 0), (NEW, 0)), "the new-coding list's waters, against the final list": ap((NEW, 0), (FINAL, 0)),
                        "yardstick: the final list, against the same pipeline trained again (run 2)": ap((FINAL, 0), (FINAL, 1)),
                        "yardstick: the new-coding list, against the same pipeline trained again (run 2)": ap((NEW, 0), (NEW, 1))}
    res["run_to_run"] = {lab: {name: {"waters": spread(R, lab, num), "points": float(max(pct(r["total"], num, den) for r in R[lab]) - min(pct(r["total"], num, den) for r in R[lab]))} for num, den, name in METRICS}
                         for lab in R if len(R[lab]) > 1}
    res["run_to_run_by_structure"] = {lab: {p: spread(R, lab, "found", p) for p in CI_IDS} for lab in R if len(R[lab]) > 1}
    res["tie_order"] = []  # first-stage rows: what a defined order among equal p would give
    for lab, srcs in rows:
        for k, src in enumerate(srcs):
            if src.startswith("scores:"):
                t = tie_order(E, a, src, N)
                res["tie_order"].append({"row": lab, "run": k + 1, "found": [int(R[lab][k]["total"]["found"]), t["found"]], "map_found": [int(R[lab][k]["total"]["map_found"]), t["map_found"]], "tied": t["tied"]})
    res["records"] = {}
    for lab, which, arch in ((A_NET, "A", "h4"), (O_NET, "O", "h4"), (AG_NET, "Ag", "h4"), (AN_NET, "An", "h4"), (B_NET, "B", "h4"), (OE_NET, "Oepdab", "h4"), (A_WIDE, "A", "h64-32"), (O_WIDE, "O", "h64-32")):
        rc = records(a, which, arch)
        if rc and lab in R:
            res["records"][lab] = {"networks": len(rc), "inputs": rc[0]["inputs"], "at_limit": int(sum(r["at_limit"] for r in rc)), "epochs": float(np.mean([r["epochs"] for r in rc])), "best_epoch": float(np.mean([r["best_epoch"] for r in rc])),
                                   "val_loss": float(np.mean([r["val_loss"] for r in rc])), "train_loss": float(np.mean([r["train_loss"] for r in rc])), "n_train": [min(r["n_train"] for r in rc), max(r["n_train"] for r in rc)]}
    # waters with an atom whose name is not on the lists among the 10 neighbours of their site: the new coding merges all of those names into "other"
    labs = [lab for lab in (A_NET, O_NET, B_NET, OE_NET, FINAL, NEW) if lab in R]
    if has(A_NET, O_NET):
        on = other_neighbours(a, E)
        res["other_neighbours"] = {"share_of_candidate_points": float(np.mean([on[p]["share_of_points"] for p in CI_IDS]))}
        rl = [{p: B1.random_list(E.cand[p]["xyz"].astype(np.float64), N[p], np.random.default_rng([d, zlib.crc32(p.encode())])) for p in CI_IDS} for d in range(B1.N_DRAWS)]  # the lists of the no-model rows
        for name, pts_of in (("deposited internal waters", lambda p: E.cand[p]["pos"]), ("map waters", lambda p: E.S[p]["map_waters"])):
            fd = {lab: [{p: EI.found(E.cand[p]["xyz"][C[(lab, k)][p]], pts_of(p)) for p in CI_IDS} for k in range(len(R[lab]))] for lab in labs}
            res["other_neighbours"][name] = [{"group": g, "n": sum(int((on[p][name] == flag).sum()) for p in CI_IDS),
                                              "no_model": [sum(int(EI.found(E.cand[p]["xyz"][rl[d][p]], pts_of(p))[on[p][name] == flag].sum()) for p in CI_IDS) for d in range(B1.N_DRAWS)],
                                              "found": {lab: [sum(int(fd[lab][k][p][on[p][name] == flag].sum()) for p in CI_IDS) for k in range(len(R[lab]))] for lab in labs}}
                                             for g, flag in ((OTHER_GROUP, True), (LISTED_GROUP, False))]
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "names.json"), "w"), indent=1)
    write_md(a, res)


def table(res, labels, floor=True):
    out = ["| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |", "|---|---|---|---|---|---|---|---|---|"]
    if floor:
        out.append(B1.table(res, [])[2])
    for lab in labels:
        for k, r in enumerate(res["rows"].get(lab, [])):
            name = lab + (f", run {k + 1}" if len(res["rows"][lab]) > 1 else "")
            out.append(f"| {name} | {B1.cell(r['total'], 'found', 'n_int')} ({r['total']['found']:,}) | {B1.cell(r['total'], 'map_found', 'n_map')} | {B1.cell(r['total'], 'new_density', 'new', True)} | "
                       + " | ".join(B1.cell(r["by_structure"][p], "found", "n_int") for p in CI_IDS) + " |")
    return out


def waters_rows(R, labs, n, res):
    ch = res["chance"]
    out = ["| deposited internal waters found, in waters | " + " | ".join(f"{p} (of {n[p]:,})" for p in CI_IDS) + f" | all (of {sum(n.values()):,}) |", "|---|" + "---|" * 6,
           f"| no model (mean of {len(ch)} draws) | " + " | ".join(f"{np.mean([r['by_structure'][p]['found'] for r in ch]):.0f}" for p in CI_IDS) + f" | {np.mean([r['total']['found'] for r in ch]):.0f} |"]
    for lab in labs:
        out.append(f"| {lab} | " + " | ".join(" / ".join(f"{r['by_structure'][p]['found']:,}" for r in R[lab]) for p in CI_IDS) + " | " + " / ".join(f"{r['total']['found']:,}" for r in R[lab]) + " |")
    return out


def fm(v):
    return ", ".join(f"{x:.1f}%" for x in v)


def counts(c):
    """the runs of a comparison in waters: those of the second pipeline, then those of the first"""
    return " / ".join(f"{x:,}" for x in c["counts"]["b"]) + " against " + " / ".join(f"{x:,}" for x in c["counts"]["a"]) + " waters"


def by_structure_words(c):
    """the structures where the mean difference is beyond the run-to-run difference, either way"""
    one = lambda p: f"{p} ({c['gain_by_structure'][p]:+.1f} waters on average; runs of one pipeline differ by up to {c['run_to_run_by_structure'][p]})"  # noqa: E731
    up, down = [one(p) for p in c["structures_over_run_to_run"]], [one(p) for p in c["structures_under_run_to_run"]]
    return ("By structure the mean difference is beyond the run-to-run difference in " + (("; higher in " if down else "") + ", ".join(up) if up else "") + ((" and lower in " if up else "lower in ") + ", ".join(down) if down else "") + "."
            if up or down else "In no structure is the mean difference beyond the run-to-run difference.").replace("in ; higher in", "in: higher in")


def write_md(a, res):
    R = res["rows"]
    any_row = next(iter(R.values()))[0]["total"]
    n_int, n_map = any_row["n_int"], any_row["n_map"]
    n = {p: next(iter(R.values()))[0]["by_structure"][p]["n_int"] for p in CI_IDS}
    cut_note = "" if res["placed_by_structure"] == res["reference_placed"] else (
        " A list is shorter than the usual number in " + ", ".join(f"{p} ({res['placed_by_structure'][p]:,} against {res['reference_placed'][p]:,})" for p in CI_IDS if res["placed_by_structure"][p] != res["reference_placed"][p])
        + "; every list is cut to that length there, so the numbers of this page differ slightly from the other pages'.")
    L = ["# The neighbours' names as one input each: does the small network then read its 70 inputs?", "",
         "One change, the coding of the names. In the 70 inputs each of the 10 nearest atoms has its atom name and residue name written as the cosine and sine of a number in a list of names. "
         "Here each neighbour gets one 0 / 1 input per atom name (the 36 heavy-atom names of the 20 amino acids, and one for every other name) and one per residue name (the 20 amino acids, and one for every other), "
         "then the same 3 distance and angle numbers: 610 inputs holding what the 70 hold, less the identity of the names that are not on the two lists (lipids, cofactors, detergents, ions, modified residues, the chain-end oxygen). The network (one hidden layer of 4), its training points, validation blocks, seeds "
         "and settings are those of the present networks; the second stage is unchanged. "
         f"Every list is cut to the same number of placed waters, structure by structure ({res['placed']:,} over the five structures).{cut_note} "
         f"Deposited internal waters: {n_int:,}. Map waters (peaks of the own map with no deposited water within 2.4 Å): {n_map:,}. \"New\" waters lie more than 2.4 Å from every deposited water; "
         "chance in the peak column is the same test on random cavity points at the same distance from the protein. The first row of each table is a list made with no model at all.", "",
         "The two whole pipelines were each trained three times from scratch (other seeds for the first stage, other refits of the second). With three independent runs each, \"all three above all three\" turns up "
         "one time in twenty when there is no difference. The runs are not quite independent: run k of both pipelines has the same seeds, and with them the same starting output layer, "
         "so a chance \"all above all\" is rarer than that and a real difference is harder to show. Rows without a run number were trained once.", ""]
    L += ["## What it says", ""] + summary(res) + [""]
    L += ["## 1. Diagnosis: each half of the 70 inputs alone", "", "First stage alone. The five columns on the right are deposited internal waters found, by structure.", ""]
    L += table(res, [AG_NET, AG_HGB, AN_NET, AN_HGB, A_NET, A_HGB]) + [""]
    L += ["## 2. First stage with the new coding", ""] + table(res, [lab for lab, _ in FIRST]) + [""]
    if "single_models" in res:
        sm = res["single_models"]
        L += ["Each first-stage list is the average of five networks. One network alone, run 1, finds " + "; ".join(f"{', '.join(f'{x:,}' for x in sm[lab])} ({'new' if lab == O_NET else 'present'} coding)" for lab in (A_NET, O_NET))
              + f" of the {n_int:,} deposited waters.", ""]
    if res.get("records"):
        L += ["What the training runs recorded (mean over the 25 networks of run 1, one per fold and seed; the loss is the one training sees, on the validation blocks and on the training points at the best epoch):", "",
              "| | inputs | epochs until the best validation loss | validation loss | training loss | networks stopped by the 150-epoch limit, not by early stopping |", "|---|---|---|---|---|---|"]
        L += [f"| {lab} | {r['inputs']} | {r['best_epoch']:.0f} | {r['val_loss']:.3f} | {r['train_loss']:.3f} | {r['at_limit']} of {r['networks']} |" for lab, r in res["records"].items()] + [""]
    L += ["## 3. Whole pipeline: first and second stage", ""] + table(res, [lab for lab, _ in WHOLE]) + [""]
    if FINAL in R and NEW in R:
        ln = lambda lab: ", ".join(f"{sum(x.values()):,}" for x in res["list_lengths"][lab])  # noqa: E731
        L += [f"Whole lists before the cut (every water with a first-stage p of 0.5 or more, 2.4 Å apart): {ln(FINAL)} waters in the runs of the final list, {ln(NEW)} in the runs of the new-coding list.", ""]
    L += ["## 4. The predictions", "", "Written down before any network with the new coding existed (commit e9e8a5c).", "", "| | what was predicted | result | holds |", "|---|---|---|---|"]
    yn = lambda x: "yes" if x else "no"  # noqa: E731
    if "P1" in res:
        c = res["P1"]
        L.append(f"| P1 | on the name half alone the network falls further short of boosting than on the distance and angle half | names: {c['shortfall_names']:,} waters short; distances and angles: {c['shortfall_distances_angles']:,} | {yn(c['holds'])} |")
    if "P2" in res:
        c = res["P2"]
        L.append(f"| P2 | first stage, run 1: the new coding finds at least {P2_POINTS:.0f} points more deposited waters than the present one, and more by more than the run-to-run difference in at least {N_STRUCT} of 5 structures | "
                 f"{c['b']:.1f}% against {c['a']:.1f}%: {c['gain_points']:+.1f} points ({c['gain_waters']:+,} waters); over the run-to-run difference in {len(c['structures_over_run_to_run'])} of 5 structures | {yn(c['holds'])} |")
    if "P3" in res:
        c = res["P3"]
        L.append(f"| P3 | with the new coding the five physics inputs add fewer points at the first stage | {c['added_new_coding']:+.1f} points with the new coding, {c['added_present_coding']:+.1f} with the present one (run 1) | {yn(c['holds'])} |")
    if "P4" in res:
        c = res["P4"]
        L.append(f"| P4 | whole pipeline: the new-coding list finds more deposited waters than the final list, all three runs above all three, and by more than the run-to-run difference in at least {N_STRUCT} of 5 structures | "
                 f"{fm(c['b'])} against {fm(c['a'])} ({words(c)}); mean difference {c['gain_waters']:+.1f} waters | {yn(c['holds'])} |")
        m = res["P5"]["measures"]
        L.append("| P5 | the new-coding list is not lower in all three runs on map waters found or on new waters on a density peak | " + "; ".join(f"{name}: {fm(c_['b'])} against {fm(c_['a'])} ({counts(c_)}; {words(c_).split(';')[0]})" for name, c_ in m.items())
                 + f" | {yn(res['P5']['holds'])} |")
        L += ["", "Rule: " + OUTCOMES[res["outcome"]]]
    if "P2" in res:
        c = res["P2"]
        L += ["", "P2 in waters (run 1 of each; the run-to-run row is the largest difference between two runs of one first stage seen in T-15, fixed before this page):", ""] + waters_rows(R, [A_NET, O_NET], n, res)
        L += ["| difference | " + " | ".join(f"{c['gain_by_structure'][p]:+,}" for p in CI_IDS) + f" | {c['gain_waters']:+,} |", "| run-to-run difference | " + " | ".join(str(c["run_to_run"][p]) for p in CI_IDS) + " | |"]
    if "P4" in res:
        c = res["P4"]
        L += ["", "P4 in waters (runs 1 / 2 / 3; the run-to-run row is the largest difference between two runs of either pipeline, from these rows):", ""] + waters_rows(R, [FINAL, NEW], n, res)
        L += ["| difference of the means | " + " | ".join(f"{c['gain_by_structure'][p]:+.1f}" for p in CI_IDS) + f" | {c['gain_waters']:+.1f} |",
              "| run-to-run difference | " + " | ".join(str(c["run_to_run_by_structure"][p]) for p in CI_IDS) + f" | {c['run_to_run_pooled']['a']} (final), {c['run_to_run_pooled']['b']} (new coding) |"]
    if "first_stage_with_physics" in res:
        fs = res["first_stage_with_physics"]
        c = fs[METRICS[0][2]]
        L += ["", "First stage with the five physics inputs, three runs each (no prediction was made):", ""] + waters_rows(R, [B_NET, OE_NET], n, res)
        L += ["| difference of the means | " + " | ".join(f"{c['gain_by_structure'][p]:+.1f}" for p in CI_IDS) + f" | {c['gain_waters']:+.1f} |",
              "| run-to-run difference | " + " | ".join(str(c["run_to_run_by_structure"][p]) for p in CI_IDS) + f" | {c['run_to_run_pooled']['a']} (present), {c['run_to_run_pooled']['b']} (new coding) |"]
    if res.get("run_to_run"):
        rr = res["run_to_run"]
        L += ["", "Largest difference between two runs of the same pipeline:", "", "| | runs | " + " | ".join(name for _, _, name in METRICS) + " |", "|---|---|---|---|---|"]
        L += [f"| {lab} | {len(R[lab])} | " + " | ".join(f"{rr[lab][name]['points']:.1f} points ({rr[lab][name]['waters']:,} waters)" for _, _, name in METRICS) + " |" for lab in rr]
    if "apart" in res:
        tot = res["placed"]
        L += ["", "## 5. Where the two lists differ", "", "Run 1 of each pipeline, with the same pipeline trained again as the yardstick.", "", "| | " + " | ".join(IN.APART) + " |", "|---|" + "---|" * len(IN.APART)]
        L += [f"| {name} | " + " | ".join(f"{x:,} ({100 * x / tot:.1f}%)" for x in v) + " |" for name, v in res["apart"].items()]
    if "other_neighbours" in res:
        on = res["other_neighbours"]
        labs = list(on["deposited internal waters"][0]["found"])
        L += ["", "## 6. Waters next to atoms whose names are not on the lists", "",
              "The new coding gives every atom whose atom name or residue name is not on its lists the same input (\"other\"): lipids, cofactors, detergents and ions, and also modified residues of the protein and the chain-end oxygen. "
              f"{100 * on['share_of_candidate_points']:.1f}% of the candidate points have such a neighbour among their 10. "
              "Found, in each run of a row (and in each draw of the list made with no model), by whether the candidate point nearest to the water has one:"]
        for name in ("deposited internal waters", "map waters"):
            L += ["", f"| {name} | waters | no model | " + " | ".join(labs) + " |", "|---|---|---|" + "---|" * len(labs)]
            L += [f"| {g['group']} | {g['n']:,} | " + " / ".join(f"{x:,}" for x in g["no_model"]) + f" ({100 * np.mean(g['no_model']) / g['n']:.1f}%) | "
                  + " | ".join(" / ".join(f"{x:,}" for x in g["found"][lab]) + f" ({100 * np.mean(g['found'][lab]) / g['n']:.1f}%)" if g["n"] else "–" for lab in labs) + " |" for g in on[name]]
        pairs = [(la, lb, nm) for la, lb, nm in ((B_NET, OE_NET, "first stage with the five physics inputs"), (FINAL, NEW, "whole pipeline")) if la in labs and lb in labs and len(R[la]) == len(R[lb]) == 3]
        if pairs:
            L += ["", "New coding against present coding, three runs each: " + "; ".join(
                f"{nm}, {name}, {g['group']}: {runs_words(g['found'][la], g['found'][lb])}" for la, lb, nm in pairs for name in ("deposited internal waters", "map waters") for g in on[name]) + "."]
    if res.get("tie_order"):
        to = res["tie_order"]
        ch = [t for t in to if t["found"][0] != t["found"][1] or t["map_found"][0] != t["map_found"][1]]
        L += ["", "## 7. Points with exactly the same p", "",
              f"A first-stage list takes the points in the order of p, and numpy's default sort does not define the order among points with exactly the same p ({min(t['tied'] for t in to):,} to {max(t['tied'] for t in to):,} of the points down to the last placed water share their p with another point, by row). "
              f"With the order among equals fixed (the order of the points), {len(ch)} of the {len(to)} first-stage rows change" + (": " + "; ".join(
                  f"{t['row']}{', run ' + str(t['run']) if len(R[t['row']]) > 1 else ''}: deposited waters found {t['found'][0]:,} → {t['found'][1]:,}, map waters found {t['map_found'][0]:,} → {t['map_found'][1]:,}" for t in ch) if ch else "")
              + ". The tables above use the default order, as every earlier page does. Second-stage lists are sorted with a defined order."]
    open(os.path.join(a.out, "names.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def summary(res):
    """the opening bullets, each built from the numbers of the tables"""
    R, out = res["rows"], []
    f = lambda lab, k=0: pct(R[lab][k]["total"], "found", "n_int")  # noqa: E731
    w = lambda lab, k=0: int(R[lab][k]["total"]["found"])  # noqa: E731
    floor = B1.chance_pct(res, "found", "n_int")
    share = lambda lab, ref: 100 * (f(lab) - floor) / (f(ref) - floor)  # noqa: E731
    if "P1" in res:
        c = res["P1"]
        out.append(f"- **Diagnosis (P1 {'holds' if c['holds'] else 'does not hold'}):** from the 40 name numbers alone the 4-node network finds {f(AN_NET):.1f}% of the deposited internal waters and boosting {f(AN_HGB):.1f}% "
                   f"({c['shortfall_names']:,} waters short); from the 30 distance and angle numbers alone {f(AG_NET):.1f}% and {f(AG_HGB):.1f}% ({c['shortfall_distances_angles']:,} waters short). "
                   f"A list made with no model finds {floor:.1f}%. Above that floor the network gets {share(AN_NET, AN_HGB):.0f}% of what boosting gets from the names and {share(AG_NET, AG_HGB):.0f}% of what it gets from the distances and angles. One run each.")
    if "P2" in res:
        c = res["P2"]
        low = [p for p in CI_IDS if p not in c["structures_over_run_to_run"]]
        txt = (f"- **First stage, the 70 inputs' information (P2 {'holds' if c['holds'] else 'does not hold'}):** with one input per name the 4-node network finds {c['b']:.1f}% of the deposited internal waters, with the present coding {c['a']:.1f}%: "
               f"{c['gain_points']:+.1f} points, {c['gain_waters']:+,} waters, one run each. The gain is larger than the run-to-run difference in {len(c['structures_over_run_to_run'])} of 5 structures"
               + ("" if not low else " (not in " + ", ".join(f"{p}: {c['gain_by_structure'][p]:+,} waters against {c['run_to_run'][p]}" for p in low) + ")") + ".")
        own = {p: max(res["run_to_run_by_structure"][lab][p] for lab in (B_NET, OE_NET)) for p in CI_IDS} if all(lab in res.get("run_to_run_by_structure", {}) for lab in (B_NET, OE_NET)) else None
        if own:
            txt += (" This page's own three-run first-stage rows (with the physics inputs) differ run to run by " + ", ".join(f"{own[p]} ({p})" for p in CI_IDS)
                    + f" waters, more than the differences fixed beforehand in {sum(own[p] > c['run_to_run'][p] for p in CI_IDS)} structures; the gain is larger than those too in {sum(c['gain_by_structure'][p] > max(own[p], c['run_to_run'][p]) for p in CI_IDS)} of 5.")
        if A_HGB in R:
            txt += f" Boosting on the same 70 numbers finds {f(A_HGB):.1f}%: above the no-model floor the network now gets {share(O_NET, A_HGB):.0f}% of what boosting gets (present coding: {share(A_NET, A_HGB):.0f}%)."
        txt += f" Map waters found: {pct(R[O_NET][0]['total'], 'map_found', 'n_map'):.1f}% against {pct(R[A_NET][0]['total'], 'map_found', 'n_map'):.1f}%; new waters on a density peak: {pct(R[O_NET][0]['total'], 'new_density', 'new'):.1f}% against {pct(R[A_NET][0]['total'], 'new_density', 'new'):.1f}%."
        out.append(txt)
    if "P3" in res:
        c = res["P3"]
        txt = (f"- **What the physics inputs then add (P3 {'holds' if c['holds'] else 'does not hold'}):** the five physics inputs add {c['added_new_coding']:+.1f} points at the first stage with the new coding and {c['added_present_coding']:+.1f} with the present one (run 1).")
        if B_NET in R and O_NET in R:
            txt += (f" The new coding with no physics input at all finds {f(O_NET):.1f}%; the present first stage with all five finds " + ", ".join(f"{f(B_NET, k):.1f}%" for k in range(len(R[B_NET]))) + " in its runs.")
        if OP_NET in R and AP_NET in R:
            txt += f" Without Dowser's energy (four physics inputs, one run each): {f(OP_NET):.1f}% with the new coding, {f(AP_NET):.1f}% with the present one."
        out.append(txt)
    if "first_stage_with_physics" in res:
        c = res["first_stage_with_physics"][METRICS[0][2]]
        m = res["first_stage_with_physics"]
        out.append(f"- **First stage with the five physics inputs, three runs each (no prediction was made):** {fm(c['b'])} with the new coding against {fm(c['a'])} with the present one ({words(c)}; mean difference {c['gain_waters']:+.0f} waters). "
                   + f"{by_structure_words(c)} " + " ".join(f"{name[0].upper() + name[1:]}: {fm(m[name]['b'])} against {fm(m[name]['a'])} ({counts(m[name])}; {words(m[name]).split(';')[0]})." for _, _, name in METRICS[1:]))
    if "P4" in res:
        c, m = res["P4"], res["P5"]["measures"]
        out.append(f"- **Whole pipeline (P4 {'holds' if c['holds'] else 'does not hold'}, P5 {'holds' if res['P5']['holds'] else 'does not hold'}):** the new-coding list finds {fm(c['b'])} of the deposited internal waters in its three runs, the final list {fm(c['a'])} "
                   f"({words(c)}). Mean difference {c['gain_waters']:+.1f} waters; two runs of one pipeline differ by up to {c['run_to_run_pooled']['a']} (final) and {c['run_to_run_pooled']['b']} (new coding) waters. {by_structure_words(c)} "
                   + (f"Run k of both pipelines starts from the same seeds, so the runs can also be read as pairs: by run the new-coding list finds {', '.join(f'{x:+,}' for x in res['paired_runs'][METRICS[0][2]])} deposited waters "
                      f"and {', '.join(f'{x:+,}' for x in res['paired_runs'][METRICS[1][2]])} map waters against the final list. " if "paired_runs" in res else "")
                   + " ".join(f"{name[0].upper() + name[1:]}: {fm(m[name]['b'])} against {fm(m[name]['a'])} ({counts(m[name])}; {words(m[name]).split(';')[0]})." for name in m))
        low = [name for name in m if m[name]["verdict"] == -1]
        if low:
            near = " and ".join(f"{abs(m[name]['nearest_runs_points']):.2f} points apart" + (f" ({min(m[name]['counts']['a']) - max(m[name]['counts']['b'])} of {res['rows'][FINAL][0]['total']['n_map']:,} map waters)" if name == METRICS[1][2] else "") for name in low)
            end = "" if c["holds"] else " The rule's outcome does not hang on it, since P4 does not hold either."
            out.append("- **How P5 fails:** on " + " and ".join(low) + " every run of the new-coding list is below every run of the final list; the nearest two runs are " + near + ". As written that fails P5." + end)
        if "p4_runs_1_2" in res and "seed_ceilings" in res:
            out.append(seed_words(res))
        tail = ""
        if res.get("P2", {}).get("holds"):
            tail = " P2 holds, so for a first stage without physics inputs (the manuscript's 70-input network) the new coding is the better network."
            if "first_stage_with_physics" in res:
                fp = res["first_stage_with_physics"]
                tail += (" That does not carry over to a first stage with the five physics inputs; new coding against present there: " if all(fp[name]["verdict"] <= 0 for _, _, name in METRICS)
                         else " With the five physics inputs, new coding against present: ") + "; ".join(f"{name}, {words(fp[name]).split(';')[0]}" for _, _, name in METRICS) + "."
        out.append("- **Rule:** " + OUTCOMES[res["outcome"]] + tail)
    if NOEN in R and NOEN_O in R:
        g = lambda lab, num, den: pct(R[lab][0]["total"], num, den)  # noqa: E731
        out.append(f"- **Without Dowser's energy, whole pipeline (no prediction was made, one run each):** {f(NOEN_O):.1f}% of the deposited waters with the new coding against {f(NOEN):.1f}% with the present one ({w(NOEN_O) - w(NOEN):+,} waters; "
                   f"two runs of one pipeline differ by up to {max([res['run_to_run'][lab][METRICS[0][2]]['waters'] for lab in (FINAL, NEW, BOOST) if lab in res['run_to_run']] or [0])} waters, the largest of the whole pipelines on this page); "
                   f"map waters {g(NOEN_O, 'map_found', 'n_map'):.1f}% against {g(NOEN, 'map_found', 'n_map'):.1f}%; new waters on a density peak {g(NOEN_O, 'new_density', 'new'):.1f}% against {g(NOEN, 'new_density', 'new'):.1f}%.")
    if NOPHYS in R:
        g = lambda lab, num, den, k=0: pct(R[lab][k]["total"], num, den)  # noqa: E731
        out.append(f"- **No physics input at all (added after the first-stage results were seen; no prediction, one run):** the new coding with a second stage that reads only the 70 inputs and the first stage's scores finds {f(NOPHYS):.1f}% of the deposited waters "
                   f"({w(NOPHYS):,}), {g(NOPHYS, 'map_found', 'n_map'):.1f}% of the map waters, and {g(NOPHYS, 'new_density', 'new'):.1f}% of its new waters lie on a density peak. "
                   + (f"The final list, which reads Dowser's energy and four other physics inputs: {fm([f(FINAL, k) for k in range(len(R[FINAL]))])}; {fm([g(FINAL, 'map_found', 'n_map', k) for k in range(len(R[FINAL]))])}; "
                      f"{fm([g(FINAL, 'new_density', 'new', k) for k in range(len(R[FINAL]))])}." if FINAL in R else ""))
    if O_WIDE in R and A_WIDE in R:
        n4, n64 = 610 * 4 + 4 + 4 * 2 + 2, 70 * 64 + 64 + 64 * 32 + 32 + 32 * 2 + 2
        out.append(f"- **A wider network (no prediction was made, one run each):** the 64-32 network finds {f(O_WIDE):.1f}% with the new coding and {f(A_WIDE):.1f}% with the present one (4-node: {f(O_NET):.1f}% and {f(A_NET):.1f}%). "
                   f"So the gain is the coding and not the number of weights: the 64-32 network with the present coding has {n64:,} weights, the 4-node network with the new coding {n4:,}.")
    if "other_neighbours" in res:
        on, om = res["other_neighbours"]["deposited internal waters"], res["other_neighbours"]["map waters"]
        g, sl = on[0], lambda v: " / ".join(f"{x:,}" for x in v)  # noqa: E731
        if g["n"]:
            h, q = on[1], om[1]
            txt = (f"- **Waters next to atoms whose names are not on the lists:** the new coding gives every such atom (lipids, cofactors, detergents, ions, modified residues, the chain-end oxygen) one and the same input. "
                   f"Of the {g['n']:,} deposited internal waters whose site has such a neighbour, the first stage without physics inputs finds "
                   f"{g['found'][O_NET][0]:,} with the new coding and {g['found'][A_NET][0]:,} with the present one ({100 * g['found'][O_NET][0] / g['n']:.1f}% and {100 * g['found'][A_NET][0] / g['n']:.1f}%); of the other {h['n']:,}, "
                   f"{100 * h['found'][O_NET][0] / h['n']:.1f}% and {100 * h['found'][A_NET][0] / h['n']:.1f}%. Of the {om[0]['n']:,} map waters with such a neighbour it finds {om[0]['found'][O_NET][0]:,} and {om[0]['found'][A_NET][0]:,} "
                   f"({om[0]['found'][O_NET][0] - om[0]['found'][A_NET][0]:+,}; a list made with no model finds {np.mean(om[0]['no_model']):.0f}).")
            for la, lb, nm in ((B_NET, OE_NET, "First stage with the five physics inputs"), (FINAL, NEW, "Whole pipeline")):
                if la in g["found"] and lb in g["found"] and len(g["found"][la]) == len(g["found"][lb]) == 3:
                    txt += (f" {nm}, three runs each, new coding against present: next to such atoms {sl(g['found'][lb])} against {sl(g['found'][la])} deposited waters ({runs_words(g['found'][la], g['found'][lb])}) "
                            f"and {sl(om[0]['found'][lb])} against {sl(om[0]['found'][la])} map waters ({runs_words(om[0]['found'][la], om[0]['found'][lb])}); "
                            f"away from them {sl(h['found'][lb])} against {sl(h['found'][la])} ({runs_words(h['found'][la], h['found'][lb])}) and {sl(q['found'][lb])} against {sl(q['found'][la])} ({runs_words(q['found'][la], q['found'][lb])}).")
            if FINAL in g["found"] and NEW in g["found"] and "P4" in res:
                mg = lambda v: float(np.mean(v["found"][NEW]) - np.mean(v["found"][FINAL]))  # noqa: E731
                txt += f" So the pooled {res['P4']['gain_waters']:+.1f} deposited waters of the new-coding list is {mg(h):+.1f} away from such atoms and {mg(g):+.1f} next to them (section 6)."
            out.append(txt)
    rc = res.get("records", {})
    if A_NET in rc and O_NET in rc:
        out.append(f"- **The new networks fit their training points more closely than their validation blocks:** with 610 inputs the best validation loss comes after {rc[O_NET]['best_epoch']:.0f} epochs on average "
                   f"(training loss {rc[O_NET]['train_loss']:.3f}, validation loss {rc[O_NET]['val_loss']:.3f}); with the 70 inputs after {rc[A_NET]['best_epoch']:.0f} epochs ({rc[A_NET]['train_loss']:.3f} and {rc[A_NET]['val_loss']:.3f}). "
                   "Early stopping on the validation blocks is the only guard against that, as before; the tallies above are on structures no network saw.")
    out.append("- **Limits:** the name lists (36 atom names, 20 residue names) were fixed from chemistry beforehand and nothing about the network was tuned, so a better coding or size may exist. "
               "Rows without a run number are one training run. Run k of the two pipelines is not an independent draw: both start from the same seeds, and a seed sets the starting weights of the last layer in both codings, "
               "so three runs carry less than three independent comparisons. First-stage lists take points with exactly the same p in an order numpy does not define (section 7); no prediction rests on a row that this moves. "
               "The networks' p is overconfident in the same way as before (T-15), in old and new networks alike. "
               "The deposited waters are the only labels: a water the map shows and the model lacks counts as new, not as found.")
    return out


# ----------------------------------------------------------------------------- self-check
def decode_other_way(X, features):
    """atom and residue name of every neighbour, read back with the full vocabulary of the stored features (663 atom names, 200 residue names), not with train.py's short lists.
    Returns the names and the largest distance between a stored code and the code of the name it was read as"""
    v = json.load(open(os.path.join(features, "vocab.json")))
    ka, kr = np.array(sorted(v["atom_types"].values())), np.array(sorted(v["residue_types"].values()))
    na, nr = {i: n for n, i in v["atom_types"].items()}, {i: n for n, i in v["residue_types"].items()}
    S = X.astype(np.float64).reshape(len(X), T.N_NEIGHBOURS, T.PER_ATOM)
    da, ia = cKDTree(np.stack([np.cos(ka), np.sin(ka)], 1)).query(S[:, :, 0:2].reshape(-1, 2))
    dr, ir = cKDTree(np.stack([np.sin(kr), np.cos(kr)], 1)).query(S[:, :, 2:4].reshape(-1, 2))
    return np.array([na[i] for i in ka[ia]]), np.array([nr[i] for i in kr[ir]]), float(max(da.max(), dr.max()))


def coding_ok(X, phys, features, which="Oepdab", Z=None):
    """do the inputs Z of code `which` (default: as train.py builds them now) carry, for every neighbour, the name the 70 inputs X carry (read back the other way,
    held against the name order this script started with), and the other numbers unchanged?"""
    na, nr, resid = decode_other_way(X, features)
    Z = T.inputs(X, phys, which) if Z is None else Z
    want_a = np.array([ATOMS0.index(x) if x in ATOMS0 else len(ATOMS0) for x in na])
    want_r = np.array([RES0.index(x) if x in RES0 else len(RES0) for x in nr])
    k = len(ATOMS0) + 1
    H = Z[:, :T.N_ONEHOT].reshape(len(X) * T.N_NEIGHBOURS, -1)
    names = bool((H[:, :k].sum(1) == 1).all() and (H[:, k:].sum(1) == 1).all() and (H[:, :k].argmax(1) == want_a).all() and (H[:, k:].argmax(1) == want_r).all() and set(np.unique(H)) <= {0.0, 1.0})
    rest = bool(np.array_equal(Z[:, T.N_ONEHOT:T.N_ONEHOT + 30], T.geometry(X)) and np.array_equal(Z[:, T.N_ONEHOT + 30:], phys[:, [T.PHYS.index(ch) for ch in which[1:]]]))
    return names, rest, resid, float((want_a == len(ATOMS0)).mean()), float((want_r == len(RES0)).mean())


def own_count(E, a, src, key, N):
    """deposited (key 'found') or map waters found by a stored list, with every pair of distances written out and no function of the pipeline; a range for waters at exactly 1 Å"""
    lo = hi = 0
    ll = CO.load_list(E, a, src)
    for p in CI_IDS:
        pts = (E.cand[p]["pos"] if key == "found" else E.S[p]["map_waters"]).astype(np.float64)
        x = E.cand[p]["xyz"][ll[p][0][:N[p]]].astype(np.float64)
        d2 = np.concatenate([((pts[i:i + 500, None, :] - x[None, :, :]) ** 2).sum(-1).min(1) for i in range(0, len(pts), 500)]) if len(pts) else np.zeros(0)
        lo, hi = lo + int((d2 <= (CO.MATCH_R - 1e-6) ** 2).sum()), hi + int((d2 <= (CO.MATCH_R + 1e-6) ** 2).sum())
    return lo, hi


def made_up(found, by=None, n_int=4000, map_found=3000, new_density=600):
    """a made-up row: `found` deposited waters pooled, `by` = found by structure (default: equal shares)"""
    by = by or [found / 5] * 5
    return {"total": {"found": found, "n_int": n_int, "map_found": map_found, "n_map": 5000, "new_density": new_density, "new": 6000},
            "by_structure": {p: {"found": by[i], "n_int": n_int / 5, "map_found": map_found / 5, "n_map": 1000, "new_density": new_density / 5, "new": 1200} for i, p in enumerate(CI_IDS)}}


def cmd_selfcheck(a):
    ok = True

    def say(what, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + what + (": " + detail if detail else ""), flush=True)

    # 1. every rule on made-up numbers, one case for each clause
    rr0 = {p: 10 for p in CI_IDS}
    mk2 = lambda fo, by: {A_NET: [made_up(2000, [400] * 5)], O_NET: [made_up(fo, by)]}  # noqa: E731
    say("P2 on made-up rows: +5.5 points and over the run-to-run difference in 4 of 5 structures holds", p2_eval(mk2(2220, [460, 460, 460, 440, 400]), rr0)["holds"])
    say("broken copy caught: P2 with +4.9 points does not hold (pooled clause)", not p2_eval(mk2(2196, [450, 450, 450, 446, 400]), rr0)["holds"] and p2_eval(mk2(2196, [450, 450, 450, 446, 400]), rr0)["structure_clause"])
    c = p2_eval(mk2(2220, [520, 500, 400, 400, 400]), rr0)
    say("broken copy caught: P2 with +5.5 points but over the run-to-run difference in only 2 of 5 structures does not hold (structure clause)", not c["holds"] and c["pooled_clause"] and len(c["structures_over_run_to_run"]) == 2)
    say("broken copy caught: a gain equal to the run-to-run difference does not count as over it", len(p2_eval(mk2(2250, [410] * 5), rr0)["structures_over_run_to_run"]) == 0)
    mk1 = lambda gn, gh, nn, nh: {AG_NET: [made_up(gn)], AG_HGB: [made_up(gh)], AN_NET: [made_up(nn)], AN_HGB: [made_up(nh)]}  # noqa: E731
    say("P1 on made-up rows: holds only if the shortfall on the names is the larger one", p1_eval(mk1(1500, 1600, 600, 1500))["holds"] and not p1_eval(mk1(600, 1500, 1500, 1600))["holds"] and not p1_eval(mk1(1000, 1100, 1000, 1100))["holds"])
    mk3 = lambda a_, o_, b_, oe: {A_NET: [made_up(a_)], O_NET: [made_up(o_)], B_NET: [made_up(b_)], OE_NET: [made_up(oe)]}  # noqa: E731
    say("P3 on made-up rows: holds only if the physics inputs add less with the new coding", p3_eval(mk3(1900, 2400, 2600, 2700))["holds"] and not p3_eval(mk3(1900, 2000, 2600, 2800))["holds"])
    fin = [made_up(2880, [1000, 600, 400, 700, 180]), made_up(2876, [998, 602, 398, 699, 179]), made_up(2884, [1002, 598, 402, 701, 181])]
    up = lambda d, by: [made_up(r["total"]["found"] + d + j, [r["by_structure"][p]["found"] + x for p, x in zip(CI_IDS, by)]) for j, r in zip((0, 1, -1), fin)]  # noqa: E731
    c = p4_eval({FINAL: fin, NEW: up(60, [15, 15, 15, 15, 0])})
    say("P4 on made-up rows: all three above all three and over the run-to-run difference in 4 of 5 structures holds", c["holds"] and c["verdict"] == 1 and len(c["structures_over_run_to_run"]) == 4 and "all three runs above all three" in words(c))
    c = p4_eval({FINAL: fin, NEW: up(60, [30, 30, 2, 2, -4])})
    say("broken copy caught: P4 with all three above all three but over the run-to-run difference in only 2 of 5 structures does not hold", not c["holds"] and c["pooled_clause"] and not c["structure_clause"])
    weak = c
    c = p4_eval({FINAL: fin, NEW: [made_up(2940, [1015, 615, 415, 715, 180]), made_up(2941, [1015, 615, 415, 715, 181]), made_up(2882, [1001, 601, 400, 700, 180])]})
    say("broken copy caught: P4 with one run of the new list below a run of the final list does not hold", not c["holds"] and c["verdict"] == 0 and words(c) == "the runs overlap")
    lower = [made_up(2940, [1015, 615, 415, 715, 180], map_found=2900), made_up(2941, [1015, 615, 415, 715, 181], map_found=2890), made_up(2939, [1015, 615, 415, 715, 179], map_found=2880)]
    good4 = p4_eval({FINAL: fin, NEW: up(60, [15, 15, 15, 15, 0])})
    say("P5 on made-up rows: holds when the runs are level, fails when all three runs are lower on map waters", p5_eval({FINAL: fin, NEW: up(60, [15] * 5)})["holds"] and not p5_eval({FINAL: fin, NEW: lower})["holds"])
    p5y, p5n = p5_eval({FINAL: fin, NEW: up(60, [15] * 5)}), p5_eval({FINAL: fin, NEW: lower})
    say("rule on made-up rows: proposed only with P4 and P5; P4's pooled clause alone is 'weak' whatever P5 says; P4 with P5 failing, or overlapping runs, leave the final list",
        rule(good4, p5y) == "proposed" and rule(weak, p5y) == "weak" and rule(weak, p5n) == "weak" and rule(good4, p5n) == "stays" and rule(c, p5y) == "stays" and rule(c, p5n) == "stays" and set(OUTCOMES) == {"proposed", "weak", "stays"})
    say("run-to-run difference of three runs: largest minus smallest", spread({FINAL: fin}, FINAL, "found") == 8 and spread({FINAL: fin}, FINAL, "found", "8OM1") == 4)

    # 2. the new inputs carry the names of the old ones
    union = sorted({x for v in AA_ATOMS.values() for x in v.split()})
    say("train.py's name lists are the heavy atoms of the 20 amino acids and the 20 amino acids, each once", sorted(ATOMS0) == union and sorted(RES0) == sorted(AA_ATOMS) and len(set(ATOMS0)) == len(ATOMS0) == 36 and len(RES0) == 20,
        f"{len(union)} atom names, {len(AA_ATOMS)} residue names")
    vb = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vocab_base.json")))
    vf = json.load(open(os.path.join(a.features, "vocab.json")))
    say("the numbers of those names are the same in DowserPy's own table and in the vocabulary of the stored features", all(vb["atom_types"][x] == vf["atom_types"][x] for x in ATOMS0) and all(vb["residue_types"][x] == vf["residue_types"][x] for x in RES0))
    for p in CI_IDS:
        c_ = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
        names, rest, resid, oa, orr = coding_ok(c_["X"], c_["phys"], a.features)
        say(f"{p}: every neighbour of every candidate point ({len(c_['X']):,} x 10) has the atom and residue input of the name read back with the full vocabulary; distances, angles and physics inputs unchanged",
            names and rest and resid < 1e-6, f"largest distance between a stored code and its name's code {resid:.1e}; 'other' atom names {100 * oa:.2f}%, 'other' residue names {100 * orr:.2f}% of the places")
    pid, X, phys, y = T.load_points(os.path.join(a.work, a.labels, "6YJ4"))
    names, rest, resid, _, _ = coding_ok(X, phys, a.features)
    say(f"training points of fold 6YJ4 ({len(X):,}): the same", names and rest and resid < 1e-6)
    try:  # broken copy: two atom names swapped in train.py's list
        i, j = ATOMS0.index("CA"), ATOMS0.index("CB")
        T.ATOM_NAMES[i], T.ATOM_NAMES[j] = T.ATOM_NAMES[j], T.ATOM_NAMES[i]
        T._CODES.clear()
        swapped = coding_ok(X, phys, a.features)
        Zb = T.inputs(X, phys, "O")
    finally:
        T.ATOM_NAMES[:] = ATOMS0
        T._CODES.clear()
    Zg = T.inputs(X, phys, "O")
    say("broken copy caught: with two atom names swapped in train.py's list the inputs no longer carry the names", not swapped[0] and swapped[1] and coding_ok(X, phys, a.features)[0], f"{int((Zb != Zg).any(1).sum()):,} of {len(X):,} points get other inputs")
    Xs = X.copy()
    Xs[:, 0:2], Xs[:, 7:9] = X[:, 7:9], X[:, 0:2]  # broken copy: inputs built from points whose first two neighbours' atom names are exchanged
    ex = coding_ok(X, phys, a.features, "O", Z=T.inputs(Xs, phys, "O"))
    say("broken copy caught: inputs built with the first two neighbours' atom names exchanged do not pass for the stored points", not ex[0] and ex[1])
    say("the two halves together are the 70 inputs", np.array_equal(np.sort(np.concatenate([T.inputs(X, phys, "Ag"), T.inputs(X, phys, "An")], 1), 1), np.sort(X, 1)) and T.inputs(X, phys, "Ag").shape[1] == 30 and T.inputs(X, phys, "An").shape[1] == 40)
    mu, sd = T.scaling(T.inputs(X, phys, "Oepdab"), "Oepdab")
    say("scaling leaves the 580 name inputs as they are and scales the others", bool((mu[:T.N_ONEHOT] == 0).all() and (sd[:T.N_ONEHOT] == 1).all() and (mu[T.N_ONEHOT + 30:] != 0).all()))

    # 3. every new network: its record follows from its fold's stored training set, and it saw the points the old network of the same fold and seed saw
    runs = {split: os.path.join(os.path.dirname(a.runs), f"runs_cionly_{a.name}" + ("pair" if split == "ci_pair" else "")) for split in ("ci_only", "ci_pair")}
    cache, geo = {}, (np.arange(70) % T.PER_ATOM) >= T.N_NAME
    for split in ("ci_only", "ci_pair"):
        files = [f for f in sorted(glob.glob(os.path.join(runs[split], split, "*", "*.npz"))) if os.path.basename(f).split("_")[0] in NEW_INPUTS or (os.path.basename(f).startswith("B_h4_s") and int(os.path.basename(f)[6:-4]) >= 1039)]
        bad, n_old, worst, wrong = [], 0, 0.0, None
        for f in files:
            fold = os.path.basename(os.path.dirname(f))
            which, arch, seed = os.path.basename(f)[:-4].split("_")
            held = fold.split("_")
            train_ids = [c for c in CI_IDS if c not in held]
            d = np.load(f)
            if set(d["train_pids"]) & set(held) or not set(d["train_pids"]) <= set(train_ids):
                bad.append(f"{fold} {which} {seed}: training structures")
            pb = CO.provenance(d, f, split, fold, train_ids, os.path.join(a.work, a.labels, fold), cache)
            if pb:
                bad.append(f"{fold} {which} {seed}: {pb[0]}")
            old = os.path.join(os.path.dirname(f), f"{'B' if which in ('Oepdab', 'B') else 'A' if os.path.exists(os.path.join(os.path.dirname(f), f'A_h4_{seed}.npz')) else 'B'}_h4_{seed}.npz")
            if which != "B" and os.path.exists(old):  # the very same training points: the mean of the distance and angle inputs over them, which both runs stored
                o = np.load(old)
                n_old += 1
                mine, theirs = (d["mu"], o["mu"][:70][~geo]) if which == "An" else (d["mu"] if which == "Ag" else d["mu"][T.N_ONEHOT:T.N_ONEHOT + 30], o["mu"][:70][geo])
                gap = float(np.abs(mine - theirs).max())
                worst = max(worst, gap)
                if (int(d["n_train"]), int(d["n_val"])) != (int(o["n_train"]), int(o["n_val"])) or gap > 1e-5:
                    bad.append(f"{fold} {which} {seed}: not the training points of the old network")
                nxt = os.path.join(os.path.dirname(f), os.path.basename(old).replace(seed, f"s{int(seed[1:]) + 1}"))
                if wrong is None and which != "An" and os.path.exists(nxt):
                    wrong = float(np.abs(mine - np.load(nxt)["mu"][:70][geo]).max())
        say(f"{split}: {len(files)} new networks, none trained or validated on a held-out structure; each record (training and validation points, input means and spreads) recomputed from its fold's stored set; "
            f"{n_old} held against the old network of the same fold and seed (same numbers of points; largest difference in the input means {worst:.1e})", bool(files) and not bad and n_old > 0, "; ".join(bad[:3]))
        if wrong is not None:
            say(f"broken copy caught: {split}, the old network of the next seed does not pass for the same training points", wrong > 1e-3, f"input means differ by up to {wrong:.2g}")

    # 4. new score files: one seed of every fold computed again from the weight files; a network of another fold must not pass
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    for sf in sorted(glob.glob(os.path.join(a.work, "scores", "*.npz"))):
        name, which, tag = os.path.basename(sf)[:-4].split("_")
        if not (which in NEW_INPUTS or (which == "B" and tag == "h4.s3")) or tag.split(".")[0] not in T.ARCHS or name not in (a.name, a.name + "pair"):
            continue
        split = "ci_pair" if name.endswith("pair") else "ci_only"
        arch, seeds = CO.arch_seeds(tag)
        S, worst, n_sets, wrong = np.load(sf), 0.0, 0, None
        folds = [h for h in CO.HELD if len(h) == (2 if split == "ci_pair" else 1)]
        for i, h in enumerate(folds):
            k = i % len(seeds)
            d, W = CO.model(runs[split], split, CO.fold_name(h), which, arch, seeds[k])
            for p in h:
                c_ = np.load(os.path.join(a.features, f"{p}_candidates.npz"))
                m = margin(T.inputs(c_["X"], c_["phys"], which), d["mu"], d["sd"], W)
                worst = max(worst, float(np.abs(m - S[p if len(h) == 1 else f"{p}@{CO.fold_name(h)}"][k]).max()))
                n_sets += 1
                if wrong is None and i > 0 and which == "O" and split == "ci_only":
                    d0, W0 = CO.model(runs[split], split, CO.fold_name(folds[0]), which, arch, seeds[k])
                    wrong = float(np.abs(margin(T.inputs(c_["X"], c_["phys"], which), d0["mu"], d0["sd"], W0) - S[p if len(h) == 1 else f"{p}@{CO.fold_name(h)}"][k]).max())
        say(f"scores {os.path.basename(sf)[:-4]}: one seed of each of the {len(folds)} folds computed again from the stored network ({n_sets} structure x fold sets)", worst < 1e-3, f"largest difference in log-odds {worst:.1e}")
        if wrong is not None and which == "O" and split == "ci_only":
            say("broken copy caught: the network of another fold does not reproduce a stored score row", wrong > 1.0, f"log-odds differ by up to {wrong:.1f}")

    # 5. second-stage lists: fitted again with made-up waters in place of the structure's own; a leak must show
    import position as PO
    E = CO.Evidence(a.work, a.features)
    same = lambda z, T_, pool, q, acc: bool(np.array_equal(pool, z[f"{T_}|pool"]) and np.abs(q - z[f"{T_}|q"]).max() < 1e-5 and np.array_equal(acc, z[f"{T_}|i"]))  # noqa: E731
    for f, s0, structs in (("stage2_v2-Oepdab_rest.npz", 0, ("7R44", "6YJ4")), ("stage2_v2-Oepdab.h4.s2_rest_s5.npz", 5, ("7O71",)), ("stage2_v2-Oepdab.h4.s3_rest_s10.npz", 10, ("7ZMB",)),
                           ("stage2_v2.h4.s3_rest_s10.npz", 10, ("8OM1",)), ("stage2_v2-Opdab_rest.npz", 0, ("7R44",)), ("stage2_v2-O_rest.npz", 0, ("7O71",))):
        if not os.path.exists(os.path.join(a.work, f)):
            say(f"{f} is there", False)
            continue
        z = np.load(os.path.join(a.work, f))
        nm, which, tag = CO.stage2_first(f[len("stage2_"):-4])
        outer, nested = np.load(os.path.join(a.work, "scores", f"{nm}_{which}_{tag}.npz")), np.load(os.path.join(a.work, "scores", f"{nm}pair_{which}_{tag}.npz"))
        for T_ in structs:
            xyz = E.cand[T_]["xyz"]
            fake = xyz[np.random.default_rng(0).choice(len(xyz), len(E.cand[T_]["water"]), replace=False)]
            X_, lab, pool, XT, p_ = CO.stage2_data(a, PO, E, outer, nested, T_, wat_T=fake, which=which)
            q, acc = CO.stage2_fit(xyz, X_, lab, pool, XT, p_, "rest", range(s0, s0 + a.refits))[:2]
            say(f"{f} fitted again for {T_} with made-up waters in place of its own: the stored q and the stored list", same(z, T_, pool, q, acc), f"largest difference in q {np.abs(q - z[f'{T_}|q']).max():.1e}; second-stage inputs {X_.shape[1]}")
            if f == "stage2_v2-Oepdab_rest.npz" and T_ == "6YJ4":
                X_, lab, pool, XT, p_ = CO.stage2_data(a, PO, E, outer, nested, T_, leak=True, which=which)
                q, acc = CO.stage2_fit(xyz, X_, lab, pool, XT, p_, "rest", range(a.refits))[:2]
                n_ = min(CO.N_REF[T_], len(acc), len(z[f"{T_}|i"]))
                say(f"broken copy caught: a second stage trained with {T_}'s own points and waters among its rows", not same(z, T_, pool, q, acc),
                    f"q differs by up to {np.abs(q - z[f'{T_}|q']).max():.2f}; deposited waters found at the cut {CO.tally(E, T_, acc[:n_])['found']} against {CO.tally(E, T_, z[f'{T_}|i'][:n_])['found']} stored")

    # 6. the page against the stored files and the other pages
    jf = os.path.join(a.out, "names.json")
    if not os.path.exists(jf):
        say("names.json is there", False)
    else:
        res = json.load(open(jf))
        R, N = res["rows"], res["placed_by_structure"]
        cj = json.load(open(os.path.join(os.path.dirname(a.out.rstrip("/")), "cionly.json")))
        bj = json.load(open(os.path.join(os.path.dirname(a.out.rstrip("/")), "boost", "boost.json")))
        if N == res["reference_placed"]:
            ref = cj["groups"][CO.FINAL2[0]]["models"][CO.FINAL2[1]][CO.MODE]["total"]
            say("final list, run 1: the row of cionly.json (the final list is what it was)", all(R[FINAL][0]["total"][k] == ref[k] for k in CO.SUMS), f"deposited found {R[FINAL][0]['total']['found']} of {R[FINAL][0]['total']['n_int']}")
            same_rows = [(lab, bl) for lab, bl in ((A_NET, B1.A70[0]), (A_HGB, B1.A70[1]), (AG_HGB, B1.GEO), (AN_HGB, B1.NAMES), (B_NET, B1.NET1), (FINAL, B1.FINAL), (BOOST, B1.BOOST)) if lab in R and bl in bj["rows"]]
            say(f"rows shared with the boosting page are the same there ({len(same_rows)} rows, every run both pages have)",
                bool(same_rows) and all(R[lab][k]["total"][k_] == bj["rows"][bl][k]["total"][k_] for lab, bl in same_rows for k in range(min(len(R[lab]), len(bj["rows"][bl]))) for k_ in CO.SUMS))
        else:
            say("the lists are cut shorter than the usual number, so the rows are not held against the other pages", True, str({p: N[p] for p in CI_IDS if N[p] != res["reference_placed"][p]}))
        rr_b = {p: max(bj["run_to_run_by_structure"][B1.NET1][p], bj["run_to_run_by_structure"][B1.BOOST1][p]) for p in CI_IDS}
        say("the run-to-run differences P2 is held against are those of the boosting page (the larger of the network's and boosting's, by structure)", rr_b == RR_FIRST, str(rr_b))
        bad = []
        for lab, runs_ in R.items():
            for k, r in enumerate(runs_):
                ll = CO.load_list(E, a, res["sources"][lab][k])
                by = {p: CO.tally(E, p, CO.cut(ll[p], n=N[p])) for p in CI_IDS}
                t = CO.total(by)
                if any(t[k_] != r["total"][k_] for k_ in CO.SUMS) or t["placed"] != sum(N.values()) or any(by[p][k_] != r["by_structure"][p][k_] for p in CI_IDS for k_ in CO.SUMS):
                    bad.append(f"{lab} run {k + 1}")
        say(f"every row of the tables tallied again from its stored list ({sum(len(v) for v in R.values())} rows), each with {sum(N.values()):,} waters", not bad, "; ".join(bad))
        bad, n_own = [], 0
        for lab, runs_ in R.items():
            for k, r in enumerate(runs_):
                for key in ("found", "map_found"):
                    lo, hi = own_count(E, a, res["sources"][lab][k], key, N)
                    n_own += 1
                    if not lo <= r["total"][key] <= hi:
                        bad.append(f"{lab} run {k + 1} {key}: {r['total'][key]} against {lo}")
        say(f"deposited and map waters found, counted again with plain distances and no function of the pipeline ({n_own} numbers)", not bad, "; ".join(bad[:3]))
        if A_NET in R and O_NET in R:
            lo, hi = own_count(E, a, res["sources"][O_NET][0], "found", N)
            say("broken copy caught: the new coding's own count does not pass for the present coding's row", not lo <= R[A_NET][0]["total"]["found"] <= hi, f"{lo} against {R[A_NET][0]['total']['found']}")
        ch = B1.chance_rows(E, N)
        say(f"the list with no model: {B1.N_DRAWS} draws made again give the stored rows", all(c_["total"][k_] == r["total"][k_] for c_, r in zip(ch, res["chance"]) for k_ in CO.SUMS), "deposited found " + ", ".join(str(r["total"]["found"]) for r in res["chance"]))
        for key, fn in (("P1", p1_eval), ("P2", p2_eval), ("P3", p3_eval), ("P4", p4_eval), ("P5", p5_eval)):
            if key in res:
                say(f"{key}: follows from the rows", json.loads(json.dumps(fn(R))) == res[key], f"holds: {res[key]['holds']}")
            else:
                say(f"{key} is on the page", False)
        if "outcome" in res:
            say("rule: the outcome follows from P4 and P5", res["outcome"] == rule(res["P4"], res["P5"]), res["outcome"])
            md = open(os.path.join(a.out, "names.md")).read()
            say("the page prints the outcome's sentence and no other", OUTCOMES[res["outcome"]] in md and not any(OUTCOMES[k] in md for k in OUTCOMES if k != res["outcome"]))
        if "apart" in res:
            say("distance classes: every row sums to the number of placed waters", all(sum(v) == res["placed"] for v in res["apart"].values()))
        if "other_neighbours" in res:
            on = res["other_neighbours"]
            say("waters by kind of neighbour: the two groups sum to the rows of the tables",
                all(sum(g["found"][lab][k] for g in on[name]) == R[lab][k]["total"][k_] and sum(g["n"] for g in on[name]) == R[lab][k]["total"][n_] and len(on[name][0]["found"][lab]) == len(R[lab])
                    for name, k_, n_ in (("deposited internal waters", "found", "n_int"), ("map waters", "map_found", "n_map")) for lab in on[name][0]["found"] for k in range(len(R[lab]))))
            say("waters by kind of neighbour: the no-model counts of the two groups sum to the no-model rows",
                all(sum(g["no_model"][d] for g in on[name]) == res["chance"][d]["total"][k_] for name, k_ in (("deposited internal waters", "found"), ("map waters", "map_found")) for d in range(B1.N_DRAWS)))
        if "paired_runs" in res:
            say("differences by run: follow from the rows", all(res["paired_runs"][name] == [int(b["total"][num] - a_["total"][num]) for a_, b in zip(R[FINAL], R[NEW])] for num, den, name in METRICS[:2]),
                "; ".join(f"{name}: {v}" for name, v in res["paired_runs"].items()))
            say("runs 1 and 2 alone: follows from the rows", json.loads(json.dumps(p4_eval({FINAL: R[FINAL][:2], NEW: R[NEW][:2]}))) == res["p4_runs_1_2"], f"pooled clause {res['p4_runs_1_2']['pooled_clause']}, by structure {res['p4_runs_1_2']['structure_clause']}")
            sc = seed_ceilings(a)
            say("largest p by seed: read again from the networks' files", sc == res["seed_ceilings"] and all(len(v) == 3 * len(CO.SEEDS) for v in sc.values()), str(lowest_seed(sc)))
            say("the page prints the seed bullet built from those numbers", seed_words(res) in open(os.path.join(a.out, "names.md")).read())
        if res.get("tie_order"):
            t0 = res["tie_order"][0]
            t1 = tie_order(E, a, res["sources"][t0["row"]][t0["run"] - 1], N)
            lo, hi = own_count(E, a, res["sources"][t0["row"]][t0["run"] - 1], "found", N)
            say(f"order among equal p: {t0['row']} counted again; its default-order count is the row of the table", [t1["found"], t1["map_found"], t1["tied"]] == [t0["found"][1], t0["map_found"][1], t0["tied"]]
                and t0["found"][0] == R[t0["row"]][t0["run"] - 1]["total"]["found"] and len(res["tie_order"]) == sum(1 for lab in R for src in res["sources"][lab] if src.startswith("scores:")), f"{len(res['tie_order'])} first-stage rows")
            xyz_, p_ = np.random.default_rng(0).random((300, 3)) * 30, np.repeat(np.linspace(0.9, 0.5, 30), 10)
            st = stable_placed(xyz_, p_, 20)
            say("order among equal p: on made-up points the stable list takes the first point of every group of equals that is free, and a reversed order of the points gives another list",
                st[0] == 0 and (np.diff(p_[st]) <= 0).all() and not np.array_equal(xyz_[st], xyz_[::-1][stable_placed(xyz_[::-1], p_[::-1], 20)]))
        if "single_models" in res:
            sm = res["single_models"]
            say("one network alone: seed number 3 of each coding counted again", all(B1.single_found(E, a, src, N, 3) == sm[lab][3] for lab, src in ((A_NET, FIRST[0][1][0]), (O_NET, FIRST[1][1][0]))), "; ".join(f"{sm[lab][3]:,}" for lab in sm))
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["run", "selfcheck"])
    ap.add_argument("--out", default="results_cionly/names")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--runs", default="data/runs_cionly_v0")
    ap.add_argument("--name", default="v2", help="label variant of the training sets, and the name of the score files")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--refits", type=int, default=5)
    a = ap.parse_args()
    {"run": cmd_run, "selfcheck": cmd_selfcheck}[a.cmd](a)
