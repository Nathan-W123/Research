"""Mined near-miss negatives: Model B retrained on its own held-out mistakes.

The reference training set (near-miss + hard negatives) draws its near-miss negatives at random
from the cavity points 1.2-2.4 A from a crystal water. Here the model chooses them: a model that
never saw the protein scores its cavity points, and the near-miss points it takes for water
become the negatives.

  blk   the placed blockers: waters the held-out model places (p >= 0.5, 2.4 A apart) 1.2-2.4 A
        from a crystal water. They replace random near-miss negatives (then original random
        negatives, if a protein has more blockers than near-miss negatives).
  hi    every near-miss negative is redrawn from the near-miss points the held-out model scores p >= 0.5
  both  the placed blockers, and the remaining near-miss negatives redrawn from the p >= 0.5 points
  blkx  as blk, but Complex I structures in the training set keep their random near-miss negatives
        (X-ray folds only: separates the effect of mining from that of Complex I labels)

Set size and the water : non-water ratio are those of the reference set; test points are untouched.

Leak rule: the model that mines protein P for the training set of test fold F was trained on
neither P nor F's test proteins.

  test fold           protein mined       miner
  X-ray fold k        X-ray, fold j       X-ray minus folds j and k         (s2x:   data/runs_s2x, xray_pair)
  X-ray fold k        Complex I           X-ray minus fold k, no Complex I  (s1xci: data/runs_s1x, xray_only; `score-ci`)
  Complex I held out  X-ray, fold j       X-ray minus fold j, no Complex I  (s1x:   data/runs_s1x, xray_only)
  Complex I LOSO c    X-ray, fold j       the same
  Complex I LOSO c    Complex I, not c    all X-ray, no Complex I           (shellhn: data/runs_shellhn, ci_out)

  python3 scripts/mine.py oracle       # what perfectly learned blockers could give (existing scores, no training)
  python3 scripts/mine.py score-ci     # Complex I scored by the X-ray-only fold models
  python3 scripts/mine.py build        # mined training sets, one per test fold -> data/mine/<arm>/<split>_<fold>/
  python3 scripts/mine.py train        # Model B (4-2, 5 seeds) on each -> data/runs_mine_<arm>/
  python3 scripts/mine.py fit          # do the retrained models fit the mined points on their own training proteins?
  python3 scripts/mine.py capacity     # the same test with the 64-32 network (Complex I held out)
  python3 scripts/mine.py probe        # is the position in the inputs at all? on-site vs beside classifier (X-ray folds)
  python3 scripts/mine.py selfcheck    # sets re-read: size, ratio, distances, leak rule, mined points recomputed
  python3 scripts/mine.py report       # -> results_mine/   (needs followup.py score for each arm's runs; see README)
"""
import argparse
import glob
import json
import os
import sys
import zlib
from multiprocessing import get_context
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import MATCH_R, load_cands  # noqa: E402
from followup import MIN_SEP, ens_p, load_part, load_weights, margin, place, sig, tally, total  # noqa: E402
from train import CI_IDS, SEEDS, inputs, load_points  # noqa: E402

REF = "shellhn"  # the reference pipeline's training set and score tag
SHELL = (1.2, 2.4)  # near-miss range, as in build_hardneg.py
ARMS = ["blk", "hi", "both"]
EXTRA = ["blkx"]  # run for the X-ray folds only (build / train --arms blkx --splits xray_cv)
TAG = {"blk": "mblk", "hi": "mhi", "both": "mboth", "blkx": "mblkx"}
ARM_LABEL = {"blk": "placed blockers", "hi": "high-score near misses", "both": "blockers + high-score near misses",
             "blkx": "placed blockers, mined on X-ray proteins only"}
MINER_RUNS = {"s1x": "data/runs_s1x", "s1xci": "data/runs_s1x", "s2x": "data/runs_s2x", REF: "data/runs_shellhn"}
K_BLK, K_HI = 4, 5  # `hard` codes of mined points (0 water / original, 1 hard, 2 near miss, 3 gap)
SPLITS = [("xray_cv", "X-ray, 5-fold by protein"), ("ci_out", "Complex I, trained on X-ray only"),
          ("ci_loso", "Complex I, leave-one-structure-out")]


# ----------------------------------------------------------------------------- miners
def outer_folds(a):
    return [f for f in json.load(open(os.path.join(a.ref_runs, "folds.json"))) if f["split"] in dict(SPLITS)]


def fold_index(folds):
    return {p: int(f["fold"][1:]) for f in folds if f["split"] == "xray_cv" for p in f["test"]}


def miner_for(split, fold, pid, fo):
    """(score tag, split, fold) of the model whose held-out scores are mined for `pid` in the training set of (split, fold)"""
    if split == "xray_cv":
        if pid in CI_IDS:
            return ("s1xci", "xray_only", fold)
        j, k = sorted((fo[pid], int(fold[1:])))
        return ("s2x", "xray_pair", f"f{j}{k}")
    return (REF, "ci_out", "all") if pid in CI_IDS else ("s1x", "xray_only", f"f{fo[pid]}")


_FOLDS, _SCORES = {}, {}


def miner_train(tag, split, fold):
    """the proteins the miner was trained on (from the folds file written beside its models)"""
    if tag not in _FOLDS:
        _FOLDS[tag] = {(f["split"], f["fold"]): f["train"] for f in json.load(open(os.path.join(MINER_RUNS[tag], "folds.json")))}
    return _FOLDS[tag][(split, fold)]


def check_leak(f, pid, key):
    tr = set(miner_train(*key))
    assert pid not in tr, f"{key} was trained on {pid}"
    assert not tr & set(f["test"]), f"{key} was trained on test proteins of {f['split']}/{f['fold']}"


def scores(a, key):
    """held-out scores of one miner: protein -> (5 seeds, candidate points)"""
    if key not in _SCORES:
        tag, split, fold = key
        d = np.load(os.path.join(a.cache, f"{tag}_{a.arch}_{split}_{fold}.npz"))
        off, m = np.concatenate([[0], np.cumsum(d["n"])]), d["m"]  # read once: every d["m"] decompresses the whole array again
        _SCORES[key] = {str(p): m[:, off[i]:off[i + 1]] for i, p in enumerate(d["pid"])}
    return _SCORES[key]


def cmd_score_ci(a):
    """Complex I candidate points scored by the X-ray-only fold models (miners of Complex I for the X-ray folds)"""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    todo = [k for k in range(5) if not os.path.exists(os.path.join(a.cache, f"s1xci_{a.arch}_xray_only_f{k}.npz"))]
    if not todo:
        return print("already scored")
    PID, X, PHYS, _ = load_points(a.features)
    Zp = inputs(X, PHYS, "B")
    cands = load_cands(a.features, CI_IDS, "B")
    worst = 0.0
    for k in todo:
        te = np.isin(PID, [p for p in set(PID) if p not in set(miner_train("s1x", "xray_only", f"f{k}")) and p not in CI_IDS])
        M = []
        for seed in SEEDS:
            mu, sd, W, p_saved = load_weights(MINER_RUNS["s1x"], "xray_only", f"f{k}", a.arch, seed)
            worst = max(worst, float(np.abs(sig(margin(Zp[te], mu, sd, W)) - p_saved).max()))
            M.append(np.concatenate([margin(c["Z"], mu, sd, W) for c in cands]))
        np.savez(os.path.join(a.cache, f"s1xci_{a.arch}_xray_only_f{k}.npz"), m=np.stack(M).astype(np.float32),
                 pid=np.array(CI_IDS), n=np.array([len(c["xyz"]) for c in cands]))
        print(f"fold f{k}: Complex I scored", flush=True)
    print(f"max |numpy forward pass - saved Keras test prediction| = {worst:.2e}")
    assert worst < 1e-4


# ----------------------------------------------------------------------------- mined sets
def mine_points(xyz, water, m):
    """held-out ensemble probability, the placed blockers (highest p first) and all near-miss points scoring p >= 0.5"""
    p = ens_p(m)
    dw = cKDTree(water).query(xyz)[0]
    sh = (dw >= SHELL[0]) & (dw <= SHELL[1])
    acc = place({"xyz": xyz}, p, nms=MIN_SEP)
    blk = acc[sh[acc]]
    return p, blk[np.argsort(-p[blk], kind="stable")], np.flatnonzero(sh & (p >= 0.5))


def assemble(d, cxyz, blk, hi, arm, rng):
    """which points of the reference set to drop and which candidate points to add (same count)"""
    y, hard, pxyz = d["y"], d["hard"].copy(), d["xyz"].astype(np.float64)
    keep = np.ones(len(y), bool)
    neg = y == 0

    def present(idx, mask):  # which of the candidate points `idx` already are a point of the set (under mask), and which point
        ex = np.flatnonzero(mask)
        if len(idx) == 0 or len(ex) == 0:
            return np.zeros(len(idx), bool), np.zeros(0, int)
        dd, jj = cKDTree(pxyz[ex]).query(cxyz[idx])
        return dd <= 1e-3, ex[jj[dd <= 1e-3]]

    add, kind = [], []
    if arm in ("blk", "both"):
        dup, ex = present(blk, neg)
        hard[ex] = K_BLK  # a blocker that already is a negative of the set stays where it is
        new = blk[~dup]
        slots = np.concatenate([rng.permutation(np.flatnonzero(hard == 2)), rng.permutation(np.flatnonzero(neg & (hard == 0)))])
        new = new[:len(slots)]
        keep[slots[:len(new)]] = False
        add.append(new)
        kind.append(np.full(len(new), K_BLK, np.int8))
    if arm in ("hi", "both"):
        sh = np.flatnonzero((hard == 2) & keep)  # random near-miss negatives still in the set
        pool = np.setdiff1d(hi, np.concatenate(add) if add else np.zeros(0, int))
        pool = pool[~present(pool, neg & keep & (hard != 2))[0]]
        k = min(len(pool), len(sh))
        pick = rng.choice(pool, k, replace=False)
        same = present(pick, (hard == 2) & keep)[1]  # a pick that already is a near-miss negative: relabelled, not doubled
        keep[same] = False
        keep[rng.choice(np.setdiff1d(sh, same), k - len(same), replace=False)] = False
        add.append(pick)
        kind.append(np.full(k, K_HI, np.int8))
    add = np.concatenate(add).astype(int)
    assert len(add) == (~keep).sum() and len(np.unique(add)) == len(add)
    return keep, hard, add, np.concatenate(kind)


def cmd_build(a):
    fo = fold_index(outer_folds(a))
    folds = [f for f in outer_folds(a) if f["split"] in a.splits]
    uses = {}  # protein -> [(fold record, miner)]
    for f in folds:
        for pid in f["train"]:
            key = miner_for(f["split"], f["fold"], pid, fo)
            check_leak(f, pid, key)
            uses.setdefault(pid, []).append((f, key))
    man = {"shell": SHELL, "miners": {}, "counts": {}}
    if os.path.exists(os.path.join(a.sets, "manifest.json")):  # built in parts (--splits / --arms): keep the other parts
        man = json.load(open(os.path.join(a.sets, "manifest.json")))
    for arm in a.arms:
        man["counts"].setdefault(arm, {})
        for f in folds:
            man["counts"][arm].pop(f"{f['split']}_{f['fold']}", None)
    for n, pid in enumerate(sorted(uses)):
        d = np.load(os.path.join(a.ref_features, f"{pid}_points.npz"))
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        cxyz, cX, cphys = c["xyz"].astype(np.float64), c["X"], c["phys"]
        mined = {}
        for f, key in uses[pid]:
            if key not in mined:
                mined[key] = mine_points(cxyz, c["water_xyz"], scores(a, key)[pid])
            _, blk, hi = mined[key]
            name = f"{f['split']}_{f['fold']}"
            man["miners"].setdefault(name, {})[pid] = list(key)
            for arm in a.arms:
                rng = np.random.default_rng([zlib.crc32(pid.encode()), zlib.crc32(f"{arm}{name}".encode())])
                if arm == "blkx":
                    keep, hard, add, kind = assemble(d, cxyz, blk[:0] if pid in CI_IDS else blk, hi, "blk", rng)
                else:
                    keep, hard, add, kind = assemble(d, cxyz, blk, hi, arm, rng)
                meta = json.loads(str(d["meta"]))
                meta.update({"miner": list(key), "n_blockers": int(len(blk)), "n_high": int(len(hi)), "n_mined": int(len(add))})
                out = os.path.join(a.sets, arm, name)
                os.makedirs(out, exist_ok=True)
                np.savez_compressed(os.path.join(out, f"{pid}_points.npz"),
                                    X=np.concatenate([d["X"][keep], cX[add]]), phys=np.concatenate([d["phys"][keep], cphys[add]]),
                                    y=np.concatenate([d["y"][keep], np.zeros(len(add), d["y"].dtype)]),
                                    xyz=np.concatenate([d["xyz"][keep], c["xyz"][add]]),
                                    hard=np.concatenate([hard[keep], kind]), meta=json.dumps(meta))
                t = man["counts"][arm].setdefault(name, {"points": 0, "water": 0, "near_miss_random": 0, "blockers": 0, "high": 0,
                                                         "blockers_found": 0, "near_miss_ref": 0})
                h = np.concatenate([hard[keep], kind])
                t["points"] += len(h)
                t["water"] += int(d["y"].sum())
                t["near_miss_random"] += int((h == 2).sum())
                t["blockers"] += int((h == K_BLK).sum())
                t["high"] += int((h == K_HI).sum())
                t["blockers_found"] += len(blk)
                t["near_miss_ref"] += int((d["hard"] == 2).sum())
        if (n + 1) % 50 == 0:
            print(f"{n + 1}/{len(uses)} proteins", flush=True)
    json.dump(man, open(os.path.join(a.sets, "manifest.json"), "w"), indent=1)
    for arm in a.arms:
        print(f"\n{arm}: {ARM_LABEL[arm]}")
        for name, t in man["counts"][arm].items():
            print(f"  {name:14s} points {t['points']}  water {t['water']}  near-miss negatives: random {t['near_miss_random']}, "
                  f"placed blockers {t['blockers']} (found {t['blockers_found']}), high-score {t['high']}  [reference {t['near_miss_ref']}]")


# ----------------------------------------------------------------------------- training
def cmd_train(a):
    import train as T
    folds = [f for f in outer_folds(a) if f["split"] in a.splits]
    for arm in a.arms:
        runs = f"{a.runs_root}_{arm}"
        os.makedirs(runs, exist_ok=True)
        jobs = []
        for f in folds:
            ns = SimpleNamespace(runs=runs, features=a.features, train_features=os.path.join(a.sets, arm, f"{f['split']}_{f['fold']}"),
                                 epochs=150, patience=15)
            assert len(glob.glob(os.path.join(ns.train_features, "*_points.npz"))) == len(f["train"])
            jobs += [(f["split"], f["fold"], f["train"], f["test"], "B", a.arch, seed, ns) for seed in SEEDS]
        with get_context("spawn").Pool(a.workers) as pool:
            for i, (out, msg) in enumerate(pool.imap_unordered(T.run_job, jobs)):
                print(f"[{arm} {i + 1}/{len(jobs)}] {out}: {msg}", flush=True)
        done = [f for f in outer_folds(a)
                if all(os.path.exists(os.path.join(runs, f["split"], f["fold"], f"B_{a.arch}_s{s}.npz")) for s in SEEDS)]
        json.dump(done, open(os.path.join(runs, "folds.json"), "w"), indent=1)  # followup.py score reads the folds from here


# ----------------------------------------------------------------------------- oracle
def cmd_oracle(a):
    """An oracle on the reference model's own scores, all other scores held fixed (not a method, and not a bound
    on what retraining can do): placed waters beside a crystal water removed with crystal-water knowledge.
    `one round` removes only the points placed now; `repeated` does that until no placed water sits beside a
    crystal water; `all` removes every near-miss point. Also the chance level of "a placed water within 2 A":
    the same count for random cavity points."""
    os.makedirs(a.out, exist_ok=True)
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    res = {}
    for split, label in SPLITS:
        rows = {k: [] for k in ("reference", "one round", "repeated", "all")}
        st = {"placed": 0, "on": 0, "beside": 0, "beside_15": 0, "isolated": 0, "near_miss_points": 0, "near_miss_high": 0, "rounds": [],
              "rnd": 0, "rnd_15": 0, "rnd_20": 0, "far": 0, "far_15": 0, "far_20": 0}
        rng = np.random.default_rng(0)
        for c in load_part(ns, REF, a.arch, split):
            p = ens_p(c["m"])
            dw = cKDTree(c["water"]).query(c["xyz"])[0]
            sh = (dw > MATCH_R) & (dw <= MIN_SEP)
            acc = place(c, p, nms=MIN_SEP)
            rows["reference"].append(tally(c, acc))
            st["placed"] += len(acc)
            st["on"] += int((dw[acc] <= MATCH_R).sum())
            st["beside"] += int(sh[acc].sum())
            st["isolated"] += int((dw[acc] > MIN_SEP).sum())
            st["beside_15"] += int(((dw[acc] > MATCH_R) & (dw[acc] <= 1.5)).sum())
            st["near_miss_points"] += int(sh.sum())
            st["near_miss_high"] += int((sh & (p >= 0.5)).sum())
            idx = rng.choice(len(p), min(len(p), 5000), replace=False)  # chance: random cavity points near a placed water
            dr = cKDTree(c["xyz"][acc]).query(c["xyz"][idx])[0] if len(acc) else np.full(len(idx), np.inf)
            far = dw[idx] > 3.0
            for k, m in (("rnd", np.ones(len(idx), bool)), ("far", far)):
                st[k] += int(m.sum())
                st[k + "_15"] += int((dr[m] <= 1.5).sum())
                st[k + "_20"] += int((dr[m] <= 2.0).sum())
            q, cur, n = p.copy(), acc, 0
            while sh[cur].any():
                q[cur[sh[cur]]] = 0
                cur = place(c, q, nms=MIN_SEP)
                n += 1
                if n == 1:
                    rows["one round"].append(tally(c, cur))
            if n == 0:
                rows["one round"].append(tally(c, cur))
            st["rounds"].append(n)
            q = p.copy()
            q[sh] = 0
            rows["all"].append(tally(c, place(c, q, nms=MIN_SEP)))
            rows["repeated"].append(tally(c, cur))
        rounds = st.pop("rounds")
        st["rounds_median"], st["rounds_max"] = float(np.median(rounds)), int(max(rounds))
        res[split] = {"label": label, "stats": st, **{k: total(v) for k, v in rows.items()}}
    json.dump(res, open(os.path.join(a.out, "oracle.json"), "w"), indent=1)
    L = ["### What removing the blockers would give (oracle, not a method)\n",
         "Reference model's own scores, all other scores unchanged; placed waters 1-2.4 Å from a crystal water are removed using the crystal waters.",
         "Recovered % of internal crystal waters within 1 Å; false waters per 100 internal crystal waters.\n",
         "| | " + " | ".join(r["label"] for r in res.values()) + " |", "|---|" + "---|" * len(res)]
    for k, lab in (("reference", "reference pipeline"), ("one round", "placed blockers removed once"),
                   ("repeated", "placed blockers removed until none is left"), ("all", "every near-miss point removed")):
        L.append(f"| {lab} | " + " | ".join(f"{r[k]['recovered_pct']:.1f}%; {r[k]['false_per_100']:.0f}" for r in res.values()) + " |")
    L.append("| placed waters beside a crystal water | " + " | ".join(
        f"{r['stats']['beside']} of {r['stats']['placed']} ({100 * r['stats']['beside'] / r['stats']['placed']:.1f}%)" for r in res.values()) + " |")
    L.append("| … of them within 1.5 Å of it | " + " | ".join(
        f"{100 * r['stats']['beside_15'] / r['stats']['beside']:.0f}%" for r in res.values()) + " |")
    L.append("| reference pipeline, recovered within 1.0 / 1.5 / 2.0 Å | " + " | ".join(
        " / ".join(f"{100 * r['reference'][k] / r['reference']['n_pos']:.1f}%" for k in ("rec", "rec15", "rec20")) for r in res.values()) + " |")
    L.append("| chance: random cavity points with a placed water within 1.5 / 2.0 Å | " + " | ".join(
        f"{100 * r['stats']['rnd_15'] / r['stats']['rnd']:.0f}% / {100 * r['stats']['rnd_20'] / r['stats']['rnd']:.0f}%" for r in res.values()) + " |")
    L.append("| … random points more than 3 Å from any crystal water | " + " | ".join(
        f"{100 * r['stats']['far_15'] / r['stats']['far']:.0f}% / {100 * r['stats']['far_20'] / r['stats']['far']:.0f}%" for r in res.values()) + " |")
    L.append("| rounds until none is left, median (max) per protein | " + " | ".join(
        f"{r['stats']['rounds_median']:.0f} ({r['stats']['rounds_max']})" for r in res.values()) + " |")
    L.append("| near-miss points scoring p ≥ 0.5 | " + " | ".join(
        f"{100 * r['stats']['near_miss_high'] / r['stats']['near_miss_points']:.1f}%" for r in res.values()) + " |")
    open(os.path.join(a.out, "oracle.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))

# ----------------------------------------------------------------------------- can the model fit the mined points?
def cmd_fit(a):
    """Training-set fit of the Complex I held-out models (trained on all X-ray proteins), on those X-ray proteins:
    how the mined blockers and the water sites they block are scored once the blockers are training negatives."""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    os.makedirs(a.out, exist_ok=True)
    models = dict(x.split("=") for x in a.fit_runs)
    Wt = {k: [load_weights(r, "ci_out", "all", a.arch, s)[:3] for s in SEEDS] for k, r in models.items()}
    st = {k: {"blk_hi": 0, "outranks": 0, "site_hi": 0, "rows": [], "beside": 0, "placed": 0, "site_p": [],
              "lost": 0, "lost_neighbour": 0, "lost_site_low": 0, "lost_mined": 0, "lost_other": 0} for k in models}
    first = list(models)[0]  # the model the others are compared with
    n_blk = n_site = n_wat = 0
    for f in sorted(glob.glob(os.path.join(a.sets, "blk", "ci_out_all", "*_points.npz"))):
        d = np.load(f)
        pid = os.path.basename(f).split("_")[0]
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        xyz, Z, wat, pos = c["xyz"].astype(np.float64), inputs(c["X"], c["phys"], "B"), c["water_xyz"], c["pos_xyz"]
        tree = cKDTree(xyz)
        b = tree.query(d["xyz"][d["hard"] == K_BLK].astype(np.float64))[1]  # the mined blockers of this protein
        site = [np.array(x, int) for x in tree.query_ball_point(wat[cKDTree(wat).query(xyz[b])[1]], MATCH_R)] if len(b) else []
        own = [np.array(x, int) for x in tree.query_ball_point(pos, MATCH_R)]
        n_blk += len(b)
        n_site += sum(len(x) > 0 for x in site)
        n_wat += sum(len(x) > 0 for x in own)
        cc = {"xyz": xyz, "water": wat, "pos": pos}
        dw_c = cKDTree(wat).query(xyz)[0]
        mined = np.zeros(len(xyz), bool)
        mined[b] = True
        rec0 = None
        for k in models:
            p = ens_p(np.stack([margin(Z, *w) for w in Wt[k]]))
            s_ = st[k]
            s_["site_p"] += [float(p[x].max()) for x in own if len(x)]
            s_["blk_hi"] += int((p[b] >= 0.5).sum())
            s_["outranks"] += sum(int(p[b[i]] > p[x].max()) for i, x in enumerate(site) if len(x))
            s_["site_hi"] += sum(int(p[x].max() >= 0.5) for x in own if len(x))
            acc = place(cc, p, nms=MIN_SEP)
            s_["rows"].append(tally(cc, acc))
            dw = cKDTree(wat).query(xyz[acc])[0]
            s_["beside"] += int(((dw > MATCH_R) & (dw <= MIN_SEP)).sum())
            s_["placed"] += len(acc)
            rec = cKDTree(xyz[acc]).query(pos)[0] <= MATCH_R if len(acc) and len(pos) else np.zeros(len(pos), bool)
            if k == first:
                rec0 = rec
                continue
            ta = cKDTree(xyz[acc]) if len(acc) else None
            for i in np.flatnonzero(rec0 & ~rec):  # waters the first model recovers and this one loses: what took the site?
                s_["lost"] += 1
                good = own[i][p[own[i]] >= 0.5]
                if len(good) == 0:
                    s_["lost_site_low"] += 1
                    continue
                dd, jj = ta.query(xyz[good[np.argmax(p[good])]])
                j = acc[jj]
                s_["lost_mined" if dd <= MIN_SEP and mined[j] else "lost_neighbour" if dd <= MIN_SEP and MATCH_R < dw_c[j] <= MIN_SEP
                   else "lost_other"] += 1
    res = {"arch": a.arch, "blockers": n_blk, "blockers_with_a_site": n_site, "water_sites": n_wat, "models": {}}
    for k, s_ in st.items():
        t = total(s_["rows"])
        res["models"][k] = {"blockers_scored_water_pct": 100 * s_["blk_hi"] / n_blk, "blocker_outranks_site_pct": 100 * s_["outranks"] / n_site,
                            "water_sites_scored_water_pct": 100 * s_["site_hi"] / n_wat, "recovered_pct": t["recovered_pct"],
                            "false_per_100": t["false_per_100"], "placed_beside_pct": 100 * s_["beside"] / s_["placed"],
                            "site_score_mean": float(np.mean(s_["site_p"])),
                            "lost": {x[5:] if x != "lost" else "n": s_[x] for x in s_ if x.startswith("lost")}}
    json.dump(res, open(os.path.join(a.out, f"fit_{a.arch}.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


# ----------------------------------------------------------------------------- is the position in the inputs at all?
def cmd_probe(a):
    """A separate classifier (gradient boosting, untuned) on the same 75 inputs, told to separate on-site points
    (within 1 A of a crystal water) from beside points (1.2-2.4 A), among the points a held-out model scores
    p >= 0.5. X-ray folds only. Leak rule as for the mined sets: the points of fold j that train the probe of test
    fold k are chosen by the model trained on neither fold. Placement: the reference model's p >= 0.5 points,
    ordered by probe x p instead of p; same spacing, same tally."""
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.metrics import roc_auc_score
    import wctx as W
    from followup import greedy
    os.makedirs(a.out, exist_ok=True)
    folds = {f["fold"]: f for f in outer_folds(a) if f["split"] == "xray_cv"}
    fo = fold_index(list(folds.values()))
    P = {c["pid"]: c for c in load_part(SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features), REF, a.arch, "xray_cv")}
    Z, dw = {}, {}
    for pid, c in P.items():
        d = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        Z[pid] = inputs(d["X"], d["phys"], "B")
        dw[pid] = cKDTree(c["water"]).query(c["xyz"])[0]
    R, A, auc, n_train = [], [], [], []
    for name, f in folds.items():
        Xt, yt = [], []
        for pid in f["train"]:
            if pid in CI_IDS:
                continue
            key = miner_for("xray_cv", name, pid, fo)
            check_leak(f, pid, key)
            hi = ens_p(scores(a, key)[pid]) >= 0.5
            on, be = hi & (dw[pid] <= MATCH_R), hi & (dw[pid] >= SHELL[0]) & (dw[pid] <= SHELL[1])
            Xt += [Z[pid][on], Z[pid][be]]
            yt += [np.ones(on.sum()), np.zeros(be.sum())]
        yt = np.concatenate(yt)
        n_train.append([int(yt.sum()), int((1 - yt).sum())])
        m = HistGradientBoostingClassifier(max_iter=300, learning_rate=0.08, random_state=0).fit(np.concatenate(Xt), yt)
        ys, qs = [], []
        for pid in f["test"]:
            c = P[pid]
            p = ens_p(c["m"])
            pool = np.flatnonzero(p >= 0.5)
            s = np.zeros(len(p))
            if len(pool):
                q = m.predict_proba(Z[pid][pool])[:, 1]
                s[pool] = q * p[pool]
                lab = np.where(dw[pid][pool] <= MATCH_R, 1, np.where((dw[pid][pool] >= SHELL[0]) & (dw[pid][pool] <= SHELL[1]), 0, -1))
                ys.append(lab[lab >= 0])
                qs.append(q[lab >= 0])
            acc = greedy(c["xyz"], pool[np.argsort(-s[pool], kind="stable")], MIN_SEP) if len(pool) else pool
            A.append((c, acc, s[acc]))
            a0 = place(c, p, nms=MIN_SEP)
            R.append((c, a0, p[a0]))
        auc.append(float(roc_auc_score(np.concatenate(ys), np.concatenate(qs))))
        print(f"{name}: probe trained on {n_train[-1][0]} on-site and {n_train[-1][1]} beside points; held-out AUC {auc[-1]:.3f}", flush=True)
    res = {"auc_by_fold": auc, "train_points_by_fold": n_train, "parts": {}}
    for label, fs in (("X-ray folds f0-f1", ("f0", "f1")), ("X-ray folds f2-f4", ("f2", "f3", "f4")), ("X-ray, all five folds", None)):
        r0, r = W.at(R, 0.5, fs), W.at(A, 0.0, fs)
        t = W.t_at_false(W.curve(A, fs), r0["false_per_100"])
        rm = W.at(A, t, fs)
        res["parts"][label] = {"reference": {"recovered_pct": r0["recovered_pct"], "false_per_100": r0["false_per_100"]},
                               "probe": {"recovered_pct": r["recovered_pct"], "false_per_100": r["false_per_100"], "unmatched": W.paired(A, 0.0, R, fs),
                                         "matched": {"recovered_pct": rm["recovered_pct"], "false_per_100": rm["false_per_100"], **W.paired(A, t, R, fs)}}}
    json.dump(res, open(os.path.join(a.out, "probe.json"), "w"), indent=1)
    print(json.dumps(res["parts"], indent=1))


# ----------------------------------------------------------------------------- self-check
def cmd_selfcheck(a):
    from followup import greedy
    man = json.load(open(os.path.join(a.sets, "manifest.json")))
    fo = fold_index(outer_folds(a))
    folds = [f for f in outer_folds(a) if f["split"] in a.splits]
    n_use = n_set = n_mined = n_re = n_diff = 0
    # 1. leak rule, from the folds files written beside the miners and from what each miner's run files hold
    for tag, runs in MINER_RUNS.items():
        if tag == "s1xci":
            continue
        for f in json.load(open(os.path.join(runs, "folds.json"))):
            if (tag, f["split"]) not in (("s1x", "xray_only"), ("s2x", "xray_pair"), (REF, "ci_out")):
                continue
            for s in SEEDS:  # the saved run: validation proteins come from the training list, test points from the test list
                r = np.load(os.path.join(runs, f["split"], f["fold"], f"B_{a.arch}_s{s}.npz"))
                assert set(r["val_ids"]) <= set(f["train"]) and set(r["pid"]) <= set(f["test"]) and not set(f["train"]) & set(f["test"])
    for f in folds:
        name = f"{f['split']}_{f['fold']}"
        assert set(man["miners"][name]) == set(f["train"])
        for pid in f["train"]:
            key = tuple(man["miners"][name][pid])
            assert key == miner_for(f["split"], f["fold"], pid, fo)
            tr = set(miner_train(*key))
            assert pid not in tr and not tr & set(f["test"]) and pid in scores(a, key)
            n_use += 1
    print(f"leak rule: {n_use} (test fold, protein) pairs; no miner was trained on the protein it mines or on the fold's test proteins")
    # 2. the sets, re-read
    rng = np.random.default_rng(0)
    for arm in a.arms:
        for f in folds:
            name = f"{f['split']}_{f['fold']}"
            files = sorted(glob.glob(os.path.join(a.sets, arm, name, "*_points.npz")))
            assert [os.path.basename(x).split("_")[0] for x in files] == sorted(f["train"]), (arm, name)
            sample = set(rng.choice(len(files), 4, replace=False)) | {i for i, x in enumerate(files) if os.path.basename(x)[:4] in CI_IDS}
            for i, x in enumerate(files):
                pid = os.path.basename(x).split("_")[0]
                d, r = np.load(x), np.load(os.path.join(a.ref_features, f"{pid}_points.npz"))
                assert len(d["y"]) == len(r["y"]) and d["y"].sum() == r["y"].sum() and d["X"].shape == r["X"].shape
                assert np.array_equal(d["xyz"][d["y"] == 1], r["xyz"][r["y"] == 1])
                pts = d["xyz"].astype(np.float64)
                assert len(cKDTree(pts).query_pairs(1e-3)) == 0, f"duplicate point in {x}"
                m = d["hard"] >= K_BLK
                old = cKDTree(r["xyz"].astype(np.float64)).query(pts[~m])[0]
                assert (old < 1e-6).all()  # everything not mined is a point of the reference set
                n_set += 1
                n_mined += int(m.sum())
                if not m.any() or i not in sample:
                    continue
                c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
                cxyz = c["xyz"].astype(np.float64)
                dg, ig = cKDTree(cxyz).query(pts[m])
                dw = cKDTree(c["water_xyz"]).query(pts[m])[0]
                assert (dg < 1e-6).all() and (dw >= SHELL[0] - 1e-6).all() and (dw <= SHELL[1] + 1e-6).all()
                assert np.allclose(d["X"][m], c["X"][ig]) and np.allclose(d["phys"][m], c["phys"][ig])
                # mined points recomputed from the miner's scores, with a second greedy placement
                p = sig(scores(a, tuple(man["miners"][name][pid]))[pid].astype(np.float32)).astype(np.float32).mean(0)
                assert (p[ig] >= 0.5).all()
                pool = np.flatnonzero(p >= 0.5)
                acc = greedy(cxyz, pool[np.argsort(-p[pool], kind="stable")], MIN_SEP)
                kb = d["hard"][m] == K_BLK
                n_re += int(kb.sum())
                n_diff += int((~np.isin(ig[kb], acc)).sum())
    print(f"sets: {n_set} protein files in {len(a.arms)} arms x {len(folds)} folds; size, water count and waters equal the reference set; "
          f"no duplicate points; {n_mined} mined points")
    print(f"mined points recomputed on a sample: all are grid points 1.2-2.4 A from a crystal water scoring p >= 0.5 under their miner; "
          f"{n_re - n_diff} of {n_re} placed blockers are placed again by a second greedy routine")
    assert n_diff <= 0.01 * max(n_re, 1)
    # 3. the trained models: test points are the fold's test proteins, validation proteins come from its training list
    n_m = 0
    for arm in a.arms:
        runs = f"{a.runs_root}_{arm}"
        for f in folds:
            for s in SEEDS:
                fn = os.path.join(runs, f["split"], f["fold"], f"B_{a.arch}_s{s}.npz")
                if not os.path.exists(fn):
                    continue
                r = np.load(fn)
                assert set(r["pid"]) <= set(f["test"]) and set(r["val_ids"]) <= set(f["train"])
                n_m += 1
    print(f"models: {n_m} run files hold test predictions for their fold's test proteins only")
    print("PASS")


# ----------------------------------------------------------------------------- report
PARTS = [("xray_cv", ("f0", "f1"), "X-ray folds f0-f1 (used to choose)"), ("xray_cv", ("f2", "f3", "f4"), "X-ray folds f2-f4"),
         ("xray_cv", None, "X-ray, all five folds"), ("ci_out", None, "Complex I, trained on X-ray only"),
         ("ci_loso", None, "Complex I, leave-one-structure-out")]
COL = {"blk": "#DD8452", "hi": "#6a4ce2", "both": "#00b894", "blkx": "#DD8452"}
INK, GREY = "#191919", "#8a8a8a"


def shares(A, t, folds):
    """% of placed waters 1-2.4 A from a crystal water; % of all near-miss candidate points scoring p >= t"""
    b = n = hi = sh = 0
    for c, acc, s in A:
        if folds is not None and c["fold"] not in folds:
            continue
        dw = cKDTree(c["water"]).query(c["xyz"])[0]
        m = (dw > MATCH_R) & (dw <= MIN_SEP)
        acc = acc[s >= t]
        b += int(m[acc].sum())
        n += len(acc)
        hi += int((m & (ens_p(c["m"]) >= t)).sum())
        sh += int(m.sum())
    return 100 * b / max(n, 1), 100 * hi / max(sh, 1)


def cmd_report(a):
    import wctx as W
    os.makedirs(a.out, exist_ok=True)
    ns = SimpleNamespace(base_runs=a.base_runs, cache=a.cache, features=a.features, arch=a.arch, ref=REF, work="data/wctx")
    have = lambda tag, split: all(os.path.exists(os.path.join(a.cache, f"{tag}_{a.arch}_{split}_{f['fold']}.npz"))  # noqa: E731
                                  for f in outer_folds(a) if f["split"] == split)
    grid = np.linspace(0, 1, 201)
    res = {"parts": []}
    for split, folds, label in PARTS:
        R = W.accepted(ns, "nms", REF, split)
        r0 = W.at(R, 0.5, folds)
        cv0 = W.curve(R, folds)
        b0, h0 = shares(R, 0.5, folds)
        row = {"split": split, "folds": folds, "label": label, "n_internal": r0["n_pos"],
               "reference": {"recovered_pct": r0["recovered_pct"], "false_per_100": r0["false_per_100"], "placed": r0["placed"],
                             "beside_pct": b0, "near_miss_high_pct": h0, "by_neighbours": W.by_neighbours(R, 0.5, folds),
                             "curve": {"false_per_100": cv0["false_per_100"][::max(1, len(cv0["t"]) // 400)].tolist(),
                                       "recovered_pct": cv0["recovered_pct"][::max(1, len(cv0["t"]) // 400)].tolist()}},
               "arms": {}}
        for arm in a.arms + (EXTRA if a.arms == ARMS else []):
            if not have(TAG[arm], split):
                continue
            A = W.accepted(ns, "nms", TAG[arm], split)
            r, cv = W.at(A, 0.5, folds), W.curve(A, folds)
            t = W.t_at_false(cv, r0["false_per_100"])
            rm, pm, p5 = W.at(A, t, folds), W.paired(A, t, R, folds), W.paired(A, 0.5, R, folds)
            b, h = shares(A, 0.5, folds)
            k = max(1, len(cv["t"]) // 400)
            row["arms"][arm] = {"recovered_pct": r["recovered_pct"], "false_per_100": r["false_per_100"], "placed": r["placed"],
                                "beside_pct": b, "near_miss_high_pct": h, "by_neighbours": W.by_neighbours(A, 0.5, folds),
                                "delta_at_0.5": p5, "matched": {"t": t, "recovered_pct": rm["recovered_pct"],
                                                               "false_per_100": rm["false_per_100"], **pm},
                                "curve": {"false_per_100": cv["false_per_100"][::k].tolist(), "recovered_pct": cv["recovered_pct"][::k].tolist()}}
        res["parts"].append(row)
    tune = {k: v for k, v in res["parts"][0]["arms"].items() if k in ARMS}
    if tune:
        best = max(tune, key=lambda k: tune[k]["matched"]["delta"])
        res["chosen"] = {"arm": best, "delta_on_tune_folds": tune[best]["matched"]["delta"], "adopted": bool(tune[best]["matched"]["delta"] > 0)}
    for name in ("oracle.json", f"fit_{a.arch}.json", "fit_h64-32.json", "capacity.json", "probe.json"):
        if os.path.exists(os.path.join(a.out, name)):
            res[name.split(".")[0]] = json.load(open(os.path.join(a.out, name)))
    man = os.path.join(a.sets, "manifest.json")
    if os.path.exists(man):
        res["sets"] = json.load(open(man))["counts"]
    json.dump(res, open(os.path.join(a.out, "mine.json"), "w"), indent=1)
    write_md(a, res)
    plot(a, res)


def cmd_capacity(a):
    """the same comparison with the 64-32 network, Complex I held out: is the 4-unit network the limit?"""
    import wctx as W
    ns = SimpleNamespace(base_runs=a.base_runs, cache=a.cache, features=a.features, arch="h64-32", ref="s64", work="data/wctx")
    R = W.accepted(ns, "nms", "s64", "ci_out")
    r0 = W.at(R, 0.5)
    res = {"s64": {"label": "reference (random near misses)", "recovered_pct": r0["recovered_pct"], "false_per_100": r0["false_per_100"]}}
    for arm in a.arms:
        tag = f"m64{arm}"
        if not os.path.exists(os.path.join(a.cache, f"{tag}_h64-32_ci_out_all.npz")):
            continue
        A = W.accepted(ns, "nms", tag, "ci_out")
        r = W.at(A, 0.5)
        t = W.t_at_false(W.curve(A), r0["false_per_100"])
        res[tag] = {"label": ARM_LABEL[arm], "recovered_pct": r["recovered_pct"], "false_per_100": r["false_per_100"],
                    "matched": {"t": t, "recovered_pct": W.at(A, t)["recovered_pct"], **W.paired(A, t, R)}}
    json.dump(res, open(os.path.join(a.out, "capacity.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


def write_md(a, res):
    L = ["### Mined near-miss negatives: Model B retrained on its own held-out mistakes\n",
         "Recovered = % of internal crystal waters with a placed water within 1 Å; false = placed waters with no crystal water within 1 Å, "
         "per 100 internal crystal waters. 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing. Reference = Model B, near-miss + hard negatives.",
         "\"Same false count\" moves the threshold of the retrained model until it places as many false waters as the reference; "
         "the difference is paired by protein (95% interval from resampling proteins).\n",
         "| Test set | Training negatives | Recovered | False per 100 | Placed beside a crystal water | Recovered at the same false count | "
         "Difference (95% interval) |", "|---|---|---|---|---|---|---|"]
    for row in res["parts"]:
        r = row["reference"]
        L.append(f"| {row['label']} | reference (random near misses) | {r['recovered_pct']:.1f}% | {r['false_per_100']:.0f} | {r['beside_pct']:.1f}% | "
                 f"{r['recovered_pct']:.1f}% | |")
        for arm, v in row["arms"].items():
            m = v["matched"]
            L.append(f"| | {ARM_LABEL[arm]} | {v['recovered_pct']:.1f}% | {v['false_per_100']:.0f} | {v['beside_pct']:.1f}% | "
                     f"{m['recovered_pct']:.1f}% | {m['delta']:+.1f} ({m['delta_ci95'][0]:+.1f} to {m['delta_ci95'][1]:+.1f}) |")
    if "chosen" in res:
        c = res["chosen"]
        L.append(f"\nArm chosen on X-ray folds f0-f1: {ARM_LABEL[c['arm']]} ({c['delta_on_tune_folds']:+.1f} points there). "
                 + ("Adopted." if c["adopted"] else "No arm beats the reference on the folds used to choose, so none is adopted."))
    if "oracle" in res:
        L += ["", open(os.path.join(a.out, "oracle.md")).read().rstrip()]
    for key, title in ((f"fit_{a.arch}", "4-2 network"), ("fit_h64-32", "64-32 network")):
        if key not in res:
            continue
        f = res[key]
        L += [f"\n### Can the model fit the mined blockers? ({title})\n",
              f"The Complex I held-out models, scored on the X-ray proteins they were trained on. {f['blockers']} mined blockers; "
              f"{f['blockers_with_a_site']} of them have a cavity point within 1 Å of the water they sit beside.\n",
              "| Trained on | Blockers still scored as water | Blocker outranks the site it blocks | Water sites scored as water | "
              "Recovered (training proteins) | False per 100 | Placed beside a crystal water |", "|---|---|---|---|---|---|---|"]
        for k, v in f["models"].items():
            L.append(f"| {ARM_LABEL.get(k, k)} | {v['blockers_scored_water_pct']:.0f}% | {v['blocker_outranks_site_pct']:.0f}% | "
                     f"{v['water_sites_scored_water_pct']:.0f}% | {v['recovered_pct']:.1f}% | {v['false_per_100']:.0f} | {v['placed_beside_pct']:.1f}% |")
        L += ["\nWaters the reference recovers on these proteins and the retrained model loses, by what took the site:\n",
              "| Trained on | Lost | Another near-miss point, not mined | Site fell below p 0.5 | A mined blocker still wins | Other |", "|---|---|---|---|---|---|"]
        for k, v in f["models"].items():
            if v["lost"]["n"]:
                o = v["lost"]
                L.append(f"| {ARM_LABEL.get(k, k)} | {o['n']} | {o['neighbour']} ({100 * o['neighbour'] / o['n']:.0f}%) | {o['site_low']} ({100 * o['site_low'] / o['n']:.0f}%) | "
                         f"{o['mined']} ({100 * o['mined'] / o['n']:.0f}%) | {o['other']} ({100 * o['other'] / o['n']:.0f}%) |")
    if "capacity" in res:
        L += ["\n### Larger network (64-32), Complex I held out\n",
              "| Training negatives | Recovered | False per 100 | Recovered at the reference's false count | Difference (95% interval) |", "|---|---|---|---|---|"]
        for k, v in res["capacity"].items():
            L.append(f"| {v['label']} | {v['recovered_pct']:.1f}% | {v['false_per_100']:.0f} | "
                     + (f"{v['matched']['recovered_pct']:.1f}% | {v['matched']['delta']:+.1f} ({v['matched']['delta_ci95'][0]:+.1f} to "
                        f"{v['matched']['delta_ci95'][1]:+.1f}) |" if "matched" in v else "| |"))
    if "probe" in res:
        pr = res["probe"]
        L += ["\n### Is the position in the inputs at all? (probe, X-ray folds only)\n",
              f"A separate gradient-boosting classifier on the same 75 inputs, on-site (≤ 1 Å) against beside (1.2-2.4 Å) points among those a held-out "
              f"model scores p ≥ 0.5. Held-out AUC {min(pr['auc_by_fold']):.2f}-{max(pr['auc_by_fold']):.2f} (chance 0.5). "
              "Placement ordered by probe × p instead of p; one untuned setting.\n",
              "| Test set | Reference: recovered; false per 100 | Probe order | Recovered at the reference's false count | Difference (95% interval) |",
              "|---|---|---|---|---|"]
        for label, v in pr["parts"].items():
            m = v["probe"]["matched"]
            L.append(f"| {label} | {v['reference']['recovered_pct']:.1f}%; {v['reference']['false_per_100']:.0f} | "
                     f"{v['probe']['recovered_pct']:.1f}%; {v['probe']['false_per_100']:.0f} | {m['recovered_pct']:.1f}% | "
                     f"{m['delta']:+.1f} ({m['delta_ci95'][0]:+.1f} to {m['delta_ci95'][1]:+.1f}) |")
    open(os.path.join(a.out, "mine.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def plot(a, res):
    """recovery against false waters as the threshold moves: reference and the three mined sets"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = [r for r in res["parts"] if r["label"] in ("X-ray folds f2-f4", "Complex I, trained on X-ray only", "Complex I, leave-one-structure-out")]
    fig, axs = plt.subplots(1, len(rows), figsize=(4.4 * len(rows), 4.0))
    for ax, row in zip(np.atleast_1d(axs), rows):
        r = row["reference"]
        xmax = 1.6 * r["false_per_100"]
        for name, v, col, lw in [("reference", r, INK, 2.2)] + [(ARM_LABEL[k], v, COL[k], 1.8) for k, v in row["arms"].items() if k in ARMS]:
            x, y = np.array(v["curve"]["false_per_100"]), np.array(v["curve"]["recovered_pct"])
            ax.plot(x[x <= xmax], y[x <= xmax], color=col, lw=lw, label=name, solid_capstyle="round")
            ax.plot(v["false_per_100"], v["recovered_pct"], "o", ms=7, color=col, mec="white", mew=1.5, zorder=5)
        ax.axvline(r["false_per_100"], color=GREY, lw=0.8, ls=(0, (3, 3)))
        ax.set_title(row["label"], fontsize=9.5, loc="left")
        ax.set_xlim(0, xmax)
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.set_xlabel("false waters per 100 crystal waters")
    np.atleast_1d(axs)[0].set_ylabel("crystal waters recovered within 1 Å (%)")
    np.atleast_1d(axs)[0].legend(frameon=False, fontsize=8.5, loc="lower right")
    fig.suptitle("Mined near-miss negatives do not beat random ones (dot: p ≥ 0.5; dashed: the reference's false count)", fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "mine_curves.png"), dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["oracle", "score-ci", "build", "train", "fit", "capacity", "probe", "selfcheck", "report"])
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ref-features", default="data/features_shellhn")
    ap.add_argument("--ref-runs", default="data/runs_shellhn")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--sets", default="data/mine")
    ap.add_argument("--runs-root", default="data/runs_mine")
    ap.add_argument("--arms", nargs="*", default=ARMS)
    ap.add_argument("--splits", nargs="*", default=[s for s, _ in SPLITS])
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data")
    ap.add_argument("--fit-runs", nargs="*", default=["reference=data/runs_shellhn"] + [f"{k}=data/runs_mine_{k}" for k in ARMS],
                    help="fit: name=runs dir of Complex I held-out models to compare on their training proteins")
    ap.add_argument("--out", default="results_mine")
    a = ap.parse_args()
    {"oracle": cmd_oracle, "score-ci": cmd_score_ci, "build": cmd_build, "train": cmd_train, "fit": cmd_fit, "capacity": cmd_capacity, "probe": cmd_probe,
     "selfcheck": cmd_selfcheck, "report": cmd_report}[a.cmd](a)
