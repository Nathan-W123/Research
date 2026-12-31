#!/usr/bin/env python3
"""Waters for a Complex I structure from the mix of five pipelines (a candidate list, not the published one).

  DOWSER_DIR=/path/to/DowserPy/bin/dowser python scripts/predict_mix.py NEW.pdb --out out_dir

predict.py runs the published pipeline (five networks, one second stage). This script runs five pipelines on the same cavity grid and places the
waters on the mean of their scores, as mix.py does with each of the five structures held out in turn (results_cionly/mix/mix.md). The members
(model_mix/, made by mix_model.py with nothing held out; mix.json lists what each was trained on):

  networks                    the published pipeline (the files of model/)
  boosting                    gradient boosting in place of the networks
  networks, more structures   networks trained with 29 more Complex I structures
  boosting, more structures   gradient boosting trained with them
  trees, more structures      randomised trees trained with them

Three members were trained with structures outside the group's five; whether such a list may be used is the group's decision.

  <out>/<name>_mix_waters.csv    one row per placed water, best first: rank, tier, score (mean over the members of q x p, 0 for a member whose
                                 p is below 0.5 there), members (how many have p >= 0.5 there), p_mean, position, nearest residue, unknown_names,
                                 and, where the file has waters of its own, the distance to the nearest one
  <out>/<name>_mix_waters.pdb    the same waters as HOH records (residue number = rank, occupancy = score, B-factor = tier: 10 A, 20 B, 30 C, 40 D)
  <out>/<name>_mix_summary.json  counts, settings, names the model never saw
  <out>/work/                    the cavity grid with its inputs (the same file predict.py makes: either script reads the other's)

  --recentre                     also the position step of recentre.py, weighted by the mean score: columns x_moved, y_moved, z_moved, moved
                                 and <name>_mix_waters_recentred.pdb

A tier is a part of the order with the score cut-offs that give the published list's tier sizes on the five structures; it is not a probability.
Waters of the input file are never used for placing. Needs what predict.py needs (DowserPy's bin/dowser, pdb2pqr); no TensorFlow, no scikit-learn.
"""
import argparse
import csv
import json
import os
import sys
import textwrap
import time
from types import SimpleNamespace

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import predict as PR  # noqa: E402
from followup import MIN_SEP, ens_p, greedy  # noqa: E402

MODEL = os.path.join(os.path.dirname(HERE), "model_mix")
LEAF = 255        # feature number of a leaf in a stored forest
CLIP = 1e-4       # mix.Trees: the forest's share of water votes is clipped before the log-odds
TOL_FIRST = 1e-4  # stored first-stage scores are float32 log-odds
SETTINGS = ("members", "mix", "labels", "inputs", "grid", "min_sep", "p_min", "tier_cutoffs", "training_names", "vocab_sha256")
FILES = ("first_stage.npz", "second_stage.npz", "selftest.npz")


def settings_sha(meta):
    import hashlib
    return hashlib.sha256(json.dumps({k: meta[k] for k in SETTINGS}, sort_keys=True).encode()).hexdigest()


# ----------------------------------------------------------------------------- the stored members
def forest_share(F, s, Z):
    """seed s of a stored forest of randomised trees: the mean over its trees of the leaf's share of waters (scikit-learn's predict_proba).
    A row goes to the left child (the next node) when its input is <= the threshold."""
    X = np.asarray(Z, np.float32)
    t0, t1 = int(F["seed_tree"][s]), int(F["seed_tree"][s + 1])
    out = np.zeros(len(X))
    for t in range(t0, t1):
        lo, hi = int(F["tree_start"][t]), int(F["tree_start"][t + 1])
        feat, thr, right, val = F["feature"][lo:hi], F["threshold"][lo:hi], F["right"][lo:hi].astype(np.int64), F["value"][lo:hi]
        leaf = feat == LEAF
        node = np.zeros(len(X), np.int64)
        live = np.flatnonzero(~leaf[node])
        while len(live):
            n = node[live]
            node[live] = np.where(X[live, feat[n]] <= thr[n], n + 1, right[n])
            live = live[~leaf[node[live]]]
        out += val[node]
    return out / (t1 - t0)


def forest_margin(F, s, Z):
    p = np.clip(forest_share(F, s, Z), CLIP, 1 - CLIP)
    return np.log(p / (1 - p))


def margins(mem, Z):
    """a member's first-stage score of every row, one row of the result per seed (log-odds of water, float32, as the training scripts store them)"""
    if mem["kind"] == "networks":
        return PR.margins(mem["first"], Z)
    f = mem["first"]
    if mem["kind"] == "boosting":
        return np.stack([PR.trees_raw(f, r, Z) for r in range(len(f["baseline"]))]).astype(np.float32)
    return np.stack([forest_margin(f, s, Z) for s in range(len(f["seed_tree"]) - 1)]).astype(np.float32)


def selftest(M):
    """every member's stored arrays must give the outputs stored with them, and the files must be the ones mix.json lists"""
    meta, bad, worst = M["meta"], [], {}
    for f, h in meta["files_sha256"].items():
        if PR.sha(os.path.join(M["dir"], f)) != h:
            bad.append(f"{f} is not the file mix.json lists")
    for mem in M["members"]:
        t = np.load(os.path.join(mem["dir"], "selftest.npz"))
        d1 = float(np.abs(margins(mem, t["Z"]) - t["margin"]).max())
        d2 = float(np.abs(np.stack([PR.trees_raw(mem["second"], r, t["X2"]) for r in range(len(mem["second"]["baseline"]))]) - t["raw"]).max())
        d3 = float(np.abs(PR.trees_q(mem["second"], t["X2"]) - t["q"]).max())
        if not d1 <= TOL_FIRST:
            bad.append(f"{mem['name']}: the first stage's scores differ from the stored ones by {d1:.1e}")
        if not max(d2, d3) <= PR.TOL_TREE:
            bad.append(f"{mem['name']}: the second stage's scores differ from the stored ones by {max(d2, d3):.1e}")
        if mem["name"] != "networks" and str(t["settings_sha256"]) != settings_sha(meta):
            bad.append(f"{mem['name']}: the settings of mix.json are not the ones the member was stored with")
        worst[mem["name"]] = {"first stage": d1, "second stage": max(d2, d3)}
    if PR.sha(PR.VOCAB) != meta["vocab_sha256"]:
        bad.append("scripts/vocab.json is not the vocabulary the members were trained with")
    return bad, worst


def load_model(folder=MODEL, test=True):
    meta = json.load(open(os.path.join(folder, "mix.json")))
    members = []
    for mm in meta["members"]:
        d = os.path.normpath(os.path.join(folder, mm["folder"]))
        first = np.load(os.path.join(d, "first_stage.npz"))
        members.append({**mm, "dir": d, "first": PR.first_list(first) if mm["kind"] == "networks" else dict(first), "second": dict(np.load(os.path.join(d, "second_stage.npz")))})
    M = {"dir": folder, "meta": meta, "members": members}
    if test:
        bad, M["selftest"] = selftest(M)
        if bad:
            raise SystemExit("the model files in " + folder + " failed their self-test: " + "; ".join(bad))
    return M


# ----------------------------------------------------------------------------- scoring and placing
def member_scores(mem, P, p_min, inputs="B"):
    """a member's score q x p at every candidate point (0 where its p is below p_min), and its p"""
    import ci_only as CO
    import position as PO
    m = margins(mem, P["Z"])
    p = ens_p(m)
    pool, v = np.flatnonzero(p >= p_min), np.zeros(len(p))
    if len(pool):
        v[pool] = PR.trees_q(mem["second"], CO.stage2_inputs(PO, P, m, pool, inputs)) * p[pool].astype(np.float64)
    return v, p


def mixed_list(xyz, VS, min_sep=MIN_SEP):
    """the list placed on the mean of the members' scores (mix.mixed): placed points best first, the scored points, the mean score of every point"""
    v = np.mean(VS, 0)
    pool = np.flatnonzero(v > 0)
    return greedy(xyz, pool[np.argsort(-v[pool], kind="stable")], min_sep), pool, v


def place(M, work, name, say=print):
    """the placed waters of a structure whose candidates file is in `work`"""
    import position as PO
    PO._P.pop(name, None)  # position.py keeps structures by name
    P = PO.protein(SimpleNamespace(features=work), name)
    VS, PS = [], []
    for mem in M["members"]:
        t0 = time.time()
        v, p = member_scores(mem, P, M["meta"]["p_min"], M["meta"]["inputs"])
        VS.append(v), PS.append(p)
        say(f"{mem['name']}: {int((v > 0).sum()):,} points with p >= {M['meta']['p_min']} ({time.time() - t0:.0f} s)")
    lst, pool, v = mixed_list(P["xyz"], VS, M["meta"]["min_sep"])
    n_mem, p_mean = np.sum([x > 0 for x in VS], 0), np.mean(PS, 0)
    # q_pool and p_all: what predict.rows_of hands to the position step, which then weights every scored point by the mean score (as mix.mixed does)
    return {"idx": lst, "xyz": P["xyz"], "score": v[lst], "p": p_mean[lst], "q": np.ones(len(lst)), "members": n_mem[lst], "pool": pool, "q_pool": np.ones(len(pool)), "p_all": v,
            "by_member": {mem["name"]: int((x > 0).sum()) for mem, x in zip(M["members"], VS)}}


def rows_of(M, L, pdb, cand_file, chains=None, recentre=False):
    rows, st, unseen = PR.rows_of(M, L, pdb, cand_file, chains, recentre)
    out = []
    for r, k in zip(rows, L["members"]):
        r = dict(r)
        r.pop("q")
        out.append({"rank": r.pop("rank"), "tier": r.pop("tier"), "score": r.pop("order_score"), "members": int(k), "p_mean": r.pop("p"), **r})
    return out, st, unseen


def write(M, rows, st, out, name, source):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f"{name}_mix_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["rank"])
        w.writeheader()
        w.writerows(rows)
    used = {ln[21] for ln in st["lines"]}
    chain = next(c for c in "wxyzWXYZ0123456789abcdefghijklmnopqrstuvABCDEFGHIJKLMNOPQRSTUV" if c not in used)
    cut, T = M["meta"]["tier_cutoffs"], PR.TIERS
    notes = [f"Waters placed in {source} by the mix of {len(M['members'])} pipelines (model_mix; a candidate list, not the published one). Same coordinate frame as the input file.",
             "Positions are points of the 0.5 A search grid, not refined coordinates.",
             "Residue number = rank (order of placement, by the mean of the members' scores). Occupancy = that score (not a probability).",
             "B-factor = tier, a part of the order (not a probability): " + "; ".join(
                 f"{PR.TIER_B[t]:.0f} tier {t} (score " + (f"{cut[t]:.4f} or more" if t == "A" else f"below {cut[T[k - 1]]:.4f}") + ")" for k, t in enumerate(T)) + "."]
    for suffix, cols in (("", "xyz"),) + ((("_recentred", ("x_moved", "y_moved", "z_moved")),) if rows and "x_moved" in rows[0] else ()):
        nn = list(notes)
        if suffix:
            nn[1] = "Positions after the position step (recentre.py): each water moved to the centre of the scored points around it; they are off the search grid."
        lines = ["REMARK   " + t for note in nn for t in textwrap.wrap(note, 70)]
        lines += ["HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (r["rank"] % 100000, chain, r["rank"] % 10000, float(r[cols[0]]), float(r[cols[1]]), float(r[cols[2]]),
                                                                                        min(float(r["score"]), 1.0), PR.TIER_B[r["tier"]]) for r in rows]
        open(os.path.join(out, f"{name}_mix_waters{suffix}.pdb"), "w").write("\n".join(lines + ["END"]) + "\n")
    return chain


def summary(M, rows, L, cand_file, chain, source, unseen, chains=None):
    meta, C = json.loads(str(np.load(cand_file)["meta"])), PR.CLASSES
    S = {"input": source, "model": {"what": M["meta"]["what"], "members": {m["name"]: m["trained_on"] for m in M["members"]}, "tier_cutoffs": M["meta"]["tier_cutoffs"]},
         "model_selftest": M.get("selftest"), "atoms": meta["n_atoms_env"], "cavity_points": meta["n_candidates"], "points_scored": int(len(L["pool"])),
         "points_p_0.5_or_more_by_member": L["by_member"], "placed": len(rows), "by_tier": {t: sum(r["tier"] == t for r in rows) for t in PR.TIERS},
         "placed_by_members": {str(k): sum(r["members"] == k for r in rows) for k in range(1, len(M["members"]) + 1)}, "water_chain_in_pdb_file": chain,
         "names_the_five_structures_do_not_have": unseen["names"], "atoms_with_such_a_name": unseen["atoms"], "chains_renamed_in_the_pdb_copy": chains or {},
         "placed_waters_with_such_an_atom_among_the_10_nearest": sum(r["unknown_names"] > 0 for r in rows),
         "waters_in_the_file": meta["n_waters"], "of_them_in_a_cavity": meta["n_pos"], "seconds_for_the_cavity_grid_and_inputs": meta["seconds"]}
    if rows and "class" in rows[0]:
        S["placed_by_class"] = {c: sum(r["class"] == c for r in rows) for c in C}
        S["placed_by_tier_and_class"] = {t: {c: sum(r["tier"] == t and r["class"] == c for r in rows) for c in C} for t in PR.TIERS}
    return S


def run(M, path, out, name=None, dowser_dir=None, workers=4, say=print, recentre=False):
    """file -> list. Returns the summary, the rows and the placed list."""
    name = name or os.path.basename(path).split(".")[0]
    work = os.path.join(out, "work")
    os.makedirs(work, exist_ok=True)
    pdb, chains = PR.as_pdb(path, work, name)
    cand_file = PR.candidates(pdb, name, work, dowser_dir, workers, say, M["meta"].get("grid"))
    L = place(M, work, name, say)
    rows, st, unseen = rows_of(M, L, pdb, cand_file, chains, recentre)
    chain = write(M, rows, st, out, name, os.path.basename(path))
    S = summary(M, rows, L, cand_file, chain, os.path.basename(path), unseen, chains)
    if "moved" in L:
        import recentre as RE
        S["position_step"] = {"radius": RE.NEW[0], "weight": "the mean score", "moves": L["moves"], "mean_move": float(np.mean([float(r["moved"]) for r in rows]))}
        if L["moved_dw"] is not None:
            dm = L["moved_dw"]
            S["position_step"]["placed_by_class"] = dict(zip(PR.CLASSES, (int((dm <= PR.MATCH_R).sum()), int(((dm > PR.MATCH_R) & (dm <= MIN_SEP)).sum()), int((dm > MIN_SEP).sum()))))
    json.dump(S, open(os.path.join(out, f"{name}_mix_summary.json"), "w"), indent=1)
    return S, rows, L


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="PDB or mmCIF file of the structure")
    ap.add_argument("--out", default=None, help="output folder (default: <name>_waters_out beside the current folder)")
    ap.add_argument("--name", default=None, help="name used in the file names (default: the file's name)")
    ap.add_argument("--model", default=MODEL)
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"), help="DowserPy's bin/dowser (reform, placeWat, atomdict.db, atomparms.db)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--recentre", action="store_true", help="also write each water's position after the position step (recentre.py)")
    a = ap.parse_args()
    name = a.name or os.path.basename(a.structure).split(".")[0]
    out = a.out or f"{name}_waters_out"
    M = load_model(a.model)
    print(f"model: {M['meta']['what']}; self-test of the files passed")
    S, rows, _ = run(M, a.structure, out, name, a.dowser_dir, a.workers, recentre=a.recentre)
    print(f"placed {S['placed']:,} waters ({S['points_scored']:,} of {S['cavity_points']:,} cavity points have p >= 0.5 for a member): " + ", ".join(f"tier {t} {n:,}" for t, n in S["by_tier"].items()))
    if "placed_by_class" in S:
        c, C = S["placed_by_class"], PR.CLASSES
        print(f"the file has {S['waters_in_the_file']:,} waters of its own ({S['of_them_in_a_cavity']:,} in a cavity): {c[C[0]]:,} placed waters lie within 1 A of one, "
              f"{c[C[1]]:,} are 1-2.4 A from one, {c[C[2]]:,} are further away (new)")
    if S["atoms_with_such_a_name"]:
        print(f"names that none of the five structures has: {PR.names_text(S['names_the_five_structures_do_not_have'])}; "
              f"{S['placed_waters_with_such_an_atom_among_the_10_nearest']:,} placed waters have such an atom among their 10 nearest (column unknown_names): treat them with care")
    if "position_step" in S:
        ps = S["position_step"]
        print(f"position step: mean move {ps['mean_move']:.2f} A" + (f"; after it {ps['placed_by_class'][PR.CLASSES[0]]:,} placed waters lie within 1 A of a water of the file" if "placed_by_class" in ps else ""))
    print(f"wrote {out}/{name}_mix_waters.csv, {name}_mix_waters.pdb, {name}_mix_summary.json" + (f", {name}_mix_waters_recentred.pdb" if "position_step" in S else ""))


if __name__ == "__main__":
    main()
