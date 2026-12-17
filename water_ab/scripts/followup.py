"""Follow-ups on Model B's false waters: hard negatives, position refinement, B-factor flag.

  score    cache the pre-softmax score (logit margin, water minus non-water) of every candidate
           point for every Model B run (numpy forward pass, checked against the saved test
           predictions)
  refine   compare ways of choosing the exact position inside a high-score region
           (existing models, no retraining); choose on X-ray folds f0-f1, report on the rest
  report   baseline B vs hard-negative B, with and without refinement, plus the B-factor flag
  compare  baseline B vs Model B retrained on each harder-negative set (hard, near-miss, both)
  neighbours  position error split by how many crystal waters sit next to each water

  python3 scripts/followup.py score --runs data/runs    --tag base
  python3 scripts/followup.py score --runs data/runs_hn --tag hn
  python3 scripts/followup.py refine
  python3 scripts/followup.py report --out results_followup
  python3 scripts/followup.py compare        # all training sets side by side (needs `score` for each tag)
  python3 scripts/followup.py neighbours     # position error for waters with / without water neighbours
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import MATCH_R, NMS_R, load_cands, load_split, mean_std, nms_accept, point_metrics  # noqa: E402
from train import ARCHS, SEEDS, inputs, load_points  # noqa: E402

TUNE = ("f0", "f1")  # X-ray folds used to choose the refinement; never reported as a result
MIN_SEP = 2.4  # two waters cannot sit closer than this (same limit as water-to-protein)
PARTS = [("xray_tune", "xray_cv", TUNE), ("xray_test", "xray_cv", ("f2", "f3", "f4")),
         ("ci_out", "ci_out", None), ("ci_loso", "ci_loso", None)]
PART_LABEL = {"xray_tune": "X-ray folds f0-f1 (used to choose)", "xray_test": "X-ray folds f2-f4",
              "ci_out": "Complex I, trained on X-ray only", "ci_loso": "Complex I, leave-one-structure-out"}


# ----------------------------------------------------------------------------- scores
def load_weights(runs, split, fold, arch, seed):
    import keras
    base = os.path.join(runs, split, fold, f"B_{arch}_s{seed}")
    m = keras.models.load_model(base + ".keras")
    d = np.load(base + ".npz")
    return d["mu"], d["sd"], [l.get_weights() for l in m.layers], d["p"]


def margin(Z, mu, sd, W):
    h = ((Z - mu) / sd).astype(np.float32)
    for w, b in W[:-1]:
        h = np.maximum(h @ w + b, 0)
    z = h @ W[-1][0] + W[-1][1]
    return z[:, 0] - z[:, 1]


def sig(m):
    return 1.0 / (1.0 + np.exp(-np.clip(m, -80, 80)))


def cmd_score(a):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    os.makedirs(a.cache, exist_ok=True)
    PID, X, PHYS, _ = load_points(a.features)
    Zp = inputs(X, PHYS, "B")
    worst = 0.0
    for f in folds:
        todo = [ar for ar in a.archs
                if not os.path.exists(os.path.join(a.cache, f"{a.tag}_{ar}_{f['split']}_{f['fold']}.npz"))]
        if not todo:
            continue
        cands = load_cands(a.features, f["test"], "B")
        te = np.isin(PID, f["test"])
        for arch in todo:
            M = []
            for seed in SEEDS:
                mu, sd, W, p_saved = load_weights(a.runs, f["split"], f["fold"], arch, seed)
                worst = max(worst, float(np.abs(sig(margin(Zp[te], mu, sd, W)) - p_saved).max()))
                M.append(np.concatenate([margin(c["Z"], mu, sd, W) for c in cands]))
            np.savez(os.path.join(a.cache, f"{a.tag}_{arch}_{f['split']}_{f['fold']}.npz"),
                     m=np.stack(M).astype(np.float32), pid=np.array([c["pid"] for c in cands]),
                     n=np.array([len(c["xyz"]) for c in cands]))
        print(f"{a.tag} {f['split']}/{f['fold']}: {sum(len(c['xyz']) for c in cands)} points", flush=True)
    print(f"max |numpy forward pass - saved Keras test prediction| = {worst:.2e}")
    assert worst < 1e-4
    # held-out X-ray points of the hard-negative set (same waters; ~half the negatives are
    # favourable-energy empty sites). Test proteins were never trained on by either model.
    hp, hZ, hy, hh = load_hard(a.hard_features)
    for f in folds:
        if f["split"] != "xray_cv":
            continue
        te = np.isin(hp, f["test"])
        for arch in a.archs:
            out = os.path.join(a.cache, f"{a.tag}_{arch}_hardpts_{f['fold']}.npz")
            if os.path.exists(out):
                continue
            M = [margin(hZ[te], *load_weights(a.runs, "xray_cv", f["fold"], arch, sd)[:3]) for sd in SEEDS]
            np.savez(out, m=np.stack(M).astype(np.float32), y=hy[te], hard=hh[te])
    print("hard-negative test points scored")
    # same idea for every split, on the set that holds all three kinds of negative
    if a.kind_features and os.path.isdir(a.kind_features):
        kp, kZ, ky, kk = load_hard(a.kind_features)
        for f in folds:
            te = np.isin(kp, f["test"])
            for arch in a.archs:
                out = os.path.join(a.cache, f"{a.tag}_{arch}_kindpts_{f['split']}_{f['fold']}.npz")
                if os.path.exists(out):
                    continue
                M = [margin(kZ[te], *load_weights(a.runs, f["split"], f["fold"], arch, sd)[:3]) for sd in SEEDS]
                np.savez(out, m=np.stack(M).astype(np.float32), y=ky[te], kind=kk[te])
        print("points by kind scored")


def load_hard(feat_hn):
    P = []
    for f in sorted(glob.glob(os.path.join(feat_hn, "*_points.npz"))):
        d = np.load(f)
        if "hard" in d.files:
            P.append((json.loads(str(d["meta"]))["pdb_id"], inputs(d["X"], d["phys"], "B"), d["y"], d["hard"]))
    return (np.concatenate([[p[0]] * len(p[2]) for p in P]), np.concatenate([p[1] for p in P]).astype(np.float32),
            np.concatenate([p[2] for p in P]), np.concatenate([p[3] for p in P]))


def load_part(a, tag, arch, split, fold_names=None):
    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    out = []
    for f in folds:
        if f["split"] != split or (fold_names and f["fold"] not in fold_names):
            continue
        d = np.load(os.path.join(a.cache, f"{tag}_{arch}_{split}_{f['fold']}.npz"))
        off, m = np.concatenate([[0], np.cumsum(d["n"])]), d["m"]  # read once: every d["m"] decompresses the whole array again
        for i, pid in enumerate(d["pid"]):
            c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
            out.append({"pid": str(pid), "fold": f["fold"], "xyz": c["xyz"].astype(np.float64),
                        "E": c["phys"][:, 0].astype(np.float64), "water": c["water_xyz"], "pos": c["pos_xyz"],
                        "m": m[:, off[i]:off[i + 1]]})
    return out


# ----------------------------------------------------------------------------- placement
def greedy(xyz, order, r):
    """walk `order` (indices into xyz), keep a point unless a kept one lies within r"""
    if len(order) == 0:
        return order
    tree = cKDTree(xyz[order])
    sup = np.zeros(len(order), bool)
    keep = []
    for i in range(len(order)):
        if sup[i]:
            continue
        keep.append(i)
        sup[tree.query_ball_point(xyz[order[i]], r)] = True
    return order[np.array(keep)]


def smooth(xyz, v, r=1.0):
    """mean of v over the candidate points within r (including the point itself)"""
    pr = cKDTree(xyz).query_pairs(r, output_type="ndarray")
    n = len(v)
    s = v + np.bincount(pr[:, 0], v[pr[:, 1]], n) + np.bincount(pr[:, 1], v[pr[:, 0]], n)
    return s / (1 + np.bincount(pr[:, 0], minlength=n) + np.bincount(pr[:, 1], minlength=n))


def ens_p(m):
    """5-seed ensemble exactly as evaluate.py forms it: mean of float32 probabilities"""
    return sig(m.astype(np.float32)).astype(np.float32).mean(0)


def place(c, p, t=0.5, order="p", move=None, r=1.0, iters=1, nms=NMS_R):
    """Indices of the candidate points where waters are placed.

    order : which point of a high-score region wins the 2.8 A competition
            p       highest probability (the published pipeline)
            margin  highest pre-softmax score (never saturates)
            smooth  highest mean probability within 1 A (centre of the region)
            E       lowest Dowser energy among points with p >= t
    move  : optional shift of each placed water, within r, among points with p >= t
            emin      to the lowest Dowser energy
            centroid  to the probability-weighted centre
            oracle    to the point nearest a crystal water (upper bound, not a method)
    nms   : minimum spacing between placed waters (published: 2.8 A)
    """
    xyz = c["xyz"]
    if order == "p":
        acc = nms_accept(xyz, p, r=nms)
        acc = acc[p[acc] >= t]
        pool = np.flatnonzero(p >= t)
    else:
        pool = np.flatnonzero(p >= t)
        key = {"margin": lambda: -c["m"].mean(0, dtype=np.float64)[pool],
               "smooth": lambda: -smooth(xyz, p.astype(np.float64))[pool],
               "E": lambda: c["E"][pool]}[order]()
        acc = greedy(xyz, pool[np.argsort(key, kind="stable")], nms)
    if move is None or len(acc) == 0:
        return acc
    tree = cKDTree(xyz[pool])
    dw = cKDTree(c["water"]).query(xyz[pool])[0] if move == "oracle" else None
    w = p.astype(np.float64)
    new = []
    for i in acc:
        loc = np.array(tree.query_ball_point(xyz[i], r))
        if move == "emin":
            new.append(pool[loc][np.argmin(c["E"][pool[loc]])])
        elif move == "oracle":
            new.append(pool[loc][np.argmin(dw[loc])])
        else:  # centroid; iters > 1 = mean shift
            x = xyz[i]
            for _ in range(iters):
                nb = pool[tree.query_ball_point(x, r)]
                if len(nb) == 0:
                    break
                x = np.average(xyz[nb], axis=0, weights=w[nb])
            new.append(pool[tree.query(x)[1]])  # back onto the grid: stays >= 2.4 A from protein atoms
    return greedy(xyz, _uniq(np.array(new)), MIN_SEP)


def _uniq(x):
    """unique, keeping first occurrences in order"""
    return x[np.sort(np.unique(x, return_index=True)[1])]


def tally(c, acc):
    """hit = within 1 A of an internal crystal water; false = no crystal water of any kind within 1 A"""
    n_pos = len(c["pos"])
    if len(acc) == 0:
        return {"placed": 0, "false": 0, "rec": 0, "n_pos": n_pos, "near": 0, "rec15": 0, "rec20": 0}
    xa = c["xyz"][acc]
    dw = cKDTree(c["water"]).query(xa)[0]
    dp = cKDTree(xa).query(c["pos"])[0] if n_pos else np.zeros(0)
    return {"placed": len(acc), "false": int((dw > MATCH_R).sum()), "rec": int((dp <= MATCH_R).sum()), "n_pos": n_pos,
            "near": int(((dw > MATCH_R) & (dw <= 2.0)).sum()), "rec15": int((dp <= 1.5).sum()), "rec20": int((dp <= 2.0).sum())}


def total(rows):
    s = {k: sum(r[k] for r in rows) for k in rows[0]}
    s["recovered_pct"] = 100 * s["rec"] / max(s["n_pos"], 1)
    s["false_per_100"] = 100 * s["false"] / max(s["n_pos"], 1)
    return s


VARIANTS = [("published (highest p)", dict(order="p")),
            ("highest pre-softmax score", dict(order="margin")),
            ("centre of region (mean p within 1 A)", dict(order="smooth")),
            ("lowest energy in region", dict(order="E")),
            ("published + shift to weighted centre, 1.0 A", dict(order="p", move="centroid", r=1.0)),
            ("published + shift to weighted centre, 1.5 A", dict(order="p", move="centroid", r=1.5)),
            ("published + mean shift (3 steps), 1.0 A", dict(order="p", move="centroid", r=1.0, iters=3)),
            ("published + shift to energy minimum, 1.0 A", dict(order="p", move="emin", r=1.0)),
            ("published + shift to energy minimum, 1.5 A", dict(order="p", move="emin", r=1.5)),
            ("centre of region + shift to energy minimum, 1.0 A", dict(order="smooth", move="emin", r=1.0)),
            ("upper bound: best point within 1.0 A", dict(order="p", move="oracle", r=1.0))]


def cmd_refine(a):
    res = {}
    for part, split, fl in PARTS:
        prots = load_part(a, a.tag, a.arch, split, fl)
        ps = [ens_p(c["m"]) for c in prots]
        sat = np.concatenate([p[nms_accept(c["xyz"], p)] for c, p in zip(prots, ps)])
        sat = sat[sat >= 0.5]
        res[part] = {"placed_with_p_exactly_1": float((sat == 1.0).mean())}
        for name, kw in VARIANTS:
            res[part][name] = total([tally(c, place(c, p, **kw)) for c, p in zip(prots, ps)])
            s = res[part][name]
            print(f"{part:10s} {name:52s} rec {s['recovered_pct']:5.1f}%  false/100 {s['false_per_100']:6.1f}  "
                  f"placed {s['placed']:6d}  false 1-2 A {s['near']:5d}", flush=True)
        print(f"{part}: share of placed waters with p == 1.0 exactly: {res[part]['placed_with_p_exactly_1']:.2f}")
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, f"refine_{a.tag}_{a.arch}.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- report
TAG_LABEL = {"base": "baseline B", "hn": "hard-negative B"}
TAG_COL = {"base": "#DD8452", "hn": "#6a4ce2"}  # baseline keeps Model B's colour from the A/B plots
SPLIT_LABEL = {"xray_cv": "X-ray, 5-fold by protein", "ci_out": "Complex I, trained on X-ray only",
               "ci_loso": "Complex I, leave-one-structure-out"}
CENTRE = dict(order="p", move="centroid", r=1.0)  # the refinement kept (see `refine`)


def per_seed_placement(prots):
    rows = []
    for k in range(len(SEEDS)):
        t = total([tally(c, place(c, sig(c["m"][k].astype(np.float32)).astype(np.float32))) for c in prots])
        rows.append({"recovered_pct": t["recovered_pct"], "false_per_100": t["false_per_100"], "placed": t["placed"]})
    return mean_std(rows, ["recovered_pct", "false_per_100", "placed"])


def sweep(prots, ps, nms=NMS_R):
    """recovery and false waters at every threshold (published placement: NMS in order of p)"""
    sc, fl, rs, n_pos = [], [], [], 0
    for c, p in zip(prots, ps):
        acc = nms_accept(c["xyz"], p, r=nms)
        n_pos += len(c["pos"])
        if len(acc) == 0:
            continue
        xa = c["xyz"][acc]
        sc.append(p[acc])
        fl.append(cKDTree(c["water"]).query(xa)[0] > MATCH_R)
        if len(c["pos"]):
            d, i = cKDTree(xa).query(c["pos"])
            rs.append(p[acc][i[d <= MATCH_R]])
    sc, fl, rs = np.concatenate(sc), np.concatenate(fl), np.sort(np.concatenate(rs))
    o = np.argsort(-sc, kind="stable")
    t = sc[o]
    return {"t": t, "recovered_pct": 100 * (len(rs) - np.searchsorted(rs, t, side="left")) / n_pos,
            "false_per_100": 100 * np.cumsum(fl[o]) / n_pos}


_ENV = {}


def local_b(a, pid, xa):
    """mean B-factor of protein atoms within 6 A, as a z-score within the structure"""
    if pid not in _ENV:
        import common as C
        st = C.read_structure(os.path.join(a.features, "tmp", f"{pid}_clean.pdb"))
        b = np.array([float(line[60:66]) for line in st["lines"]])
        _ENV[pid] = (cKDTree(st["xyz"]), (b - b.mean()) / (b.std() if b.std() > 0 else 1.0))
    tree, bz = _ENV[pid]
    return np.array([bz[i].mean() if len(i) else 0.0 for i in tree.query_ball_point(xa, 6.0)])


def bfactor_tiers(a, prots, accs):
    T = {k: {"placed": 0, "hit": 0, "edge": 0, "false": 0} for k in ("ordered", "poorly_ordered")}
    for c, acc in zip(prots, accs):
        if len(acc) == 0:
            continue
        xa = c["xyz"][acc]
        d_any = cKDTree(c["water"]).query(xa)[0]
        d_int = cKDTree(c["pos"]).query(xa)[0] if len(c["pos"]) else np.full(len(xa), np.inf)
        kind = np.where(d_int <= MATCH_R, "hit", np.where(d_any <= MATCH_R, "edge", "false"))
        lb = local_b(a, c["pid"], xa)
        for name, sel in (("ordered", lb <= 0), ("poorly_ordered", lb > 0)):
            T[name]["placed"] += int(sel.sum())
            for k in ("hit", "edge", "false"):
                T[name][k] += int((sel & (kind == k)).sum())
    n_pos = sum(len(c["pos"]) for c in prots)
    for v in T.values():
        v["false_share_pct"] = 100 * v["false"] / max(v["placed"], 1)
        v["recovered_pct"] = 100 * v["hit"] / max(n_pos, 1)
        v["false_per_100"] = 100 * v["false"] / max(n_pos, 1)
    return T


def cmd_report(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    runs = {"base": a.runs, "hn": a.runs_hn}
    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    KEYS = ["precision", "recall", "PR_AUC", "TP", "FP", "FN", "TN"]
    res, curves = {}, {}
    for split in SPLIT_LABEL:
        fl = [f["fold"] for f in folds if f["split"] == split]
        r = res[split] = {"points": {}, "placement_per_seed": {}, "ensemble": {}, "bfactor": {}, "matched": {}}
        for tag in runs:
            for arch in ARCHS:
                ps = load_split(runs[tag], split, "B", arch, fl)
                r["points"][f"{tag}_{arch}"] = mean_std([point_metrics(*ps[sd][:2]) for sd in SEEDS], KEYS)
                prots = load_part(a, tag, arch, split)
                cf = os.path.join(a.cache, f"perseed_{tag}_{arch}_{split}.json")
                if not os.path.exists(cf):
                    json.dump(per_seed_placement(prots), open(cf, "w"))
                r["placement_per_seed"][f"{tag}_{arch}"] = json.load(open(cf))
                if arch != a.arch:
                    continue
                r["n_internal_crystal_waters"] = sum(len(c["pos"]) for c in prots)
                pe = [ens_p(c["m"]) for c in prots]
                acc_pub = [place(c, p) for c, p in zip(prots, pe)]
                acc_cen = [place(c, p, **CENTRE) for c, p in zip(prots, pe)]
                r["ensemble"][tag] = {"published": total([tally(c, x) for c, x in zip(prots, acc_pub)]),
                                      "centre": total([tally(c, x) for c, x in zip(prots, acc_cen)])}
                r["bfactor"][tag] = {"published": bfactor_tiers(a, prots, acc_pub),
                                     "centre": bfactor_tiers(a, prots, acc_cen)}
                curves[(split, tag)] = sweep(prots, pe)
            print(f"{split} {tag} done", flush=True)
        b, h = curves[(split, "base")], curves[(split, "hn")]
        for name, src, ref in (("hn_vs_base", r["ensemble"]["hn"]["published"], b),
                               ("base_vs_hn", r["ensemble"]["base"]["published"], h)):
            r["matched"][name] = {
                "at": {"recovered_pct": src["recovered_pct"], "false_per_100": src["false_per_100"]},
                "other_false_per_100_at_same_recovery": float(np.interp(src["recovered_pct"], ref["recovered_pct"], ref["false_per_100"])),
                "other_recovered_pct_at_same_false": float(np.interp(src["false_per_100"], ref["false_per_100"], ref["recovered_pct"]))}
        for name, tag, tgt in (("hn_false_at_60pct", "hn", 60.0), ("base_false_at_60pct", "base", 60.0),
                               ("hn_false_at_50pct", "hn", 50.0), ("base_false_at_50pct", "base", 50.0)):
            cv = curves[(split, tag)]
            r["matched"][name] = float(np.interp(tgt, cv["recovered_pct"], cv["false_per_100"])) \
                if cv["recovered_pct"].max() >= tgt else None

    for split in SPLIT_LABEL:
        r, b = res[split], curves[(split, "base")]
        e, bf = r["ensemble"], r["bfactor"]
        P = [("baseline B", e["base"]["published"]), ("baseline B + centre shift", e["base"]["centre"]),
             ("hard-negative B", e["hn"]["published"]), ("hard-negative B + centre shift", e["hn"]["centre"]),
             ("baseline B, ordered regions only", bf["base"]["published"]["ordered"]),
             ("hard-negative B + centre shift, ordered regions only", bf["hn"]["centre"]["ordered"])]
        # reference: baseline B with only its threshold changed, at the same number of false waters
        ref = lambda f: float(np.interp(f, b["false_per_100"], b["recovered_pct"])) if f <= b["false_per_100"][-1] else None  # noqa: E731
        r["pipelines"] = [{"pipeline": name, "recovered_pct": t["recovered_pct"], "false_per_100": t["false_per_100"],
                           "placed": t["placed"], "baseline_recovered_pct_at_same_false": ref(t["false_per_100"])}
                          for name, t in P]
        for tag in runs:
            cv = curves[(split, tag)]
            k = np.unique(np.linspace(0, len(cv["t"]) - 1, 400).astype(int))
            r.setdefault("curve", {})[tag] = {q: cv[q][k].tolist() for q in ("t", "recovered_pct", "false_per_100")}

    # held-out hard-negative points (X-ray CV)
    hard = {}
    for tag in runs:
        for arch in ARCHS:
            rows = []
            D = [np.load(os.path.join(a.cache, f"{tag}_{arch}_hardpts_f{k}.npz")) for k in range(5)]
            y, hd = np.concatenate([d["y"] for d in D]), np.concatenate([d["hard"] for d in D])
            for k in range(len(SEEDS)):
                p = sig(np.concatenate([d["m"][k] for d in D]).astype(np.float64))
                m = point_metrics(p, y)
                m["hard_neg_called_water_pct"] = 100 * float((p[hd == 1] >= 0.5).mean())
                m["easy_neg_called_water_pct"] = 100 * float((p[(hd == 0) & (y == 0)] >= 0.5).mean())
                rows.append(m)
            hard[f"{tag}_{arch}"] = mean_std(rows, ["PR_AUC", "precision", "recall", "hard_neg_called_water_pct",
                                                    "easy_neg_called_water_pct"])
            hard["n"] = {"water": int(y.sum()), "hard_neg": int(hd.sum()), "easy_neg": int(((hd == 0) & (y == 0)).sum())}
    res["hard_points_xray_cv"] = hard
    json.dump(res, open(os.path.join(a.out, "followup.json"), "w"), indent=1, default=float)

    # figure: recovery against false waters, both models, one panel per split
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    for ax, split in zip(axs, SPLIT_LABEL):
        xmax = 1.25 * res[split]["ensemble"]["base"]["published"]["false_per_100"]
        for tag in runs:
            cv = curves[(split, tag)]
            on = cv["false_per_100"] <= xmax
            ax.plot(cv["false_per_100"][on], cv["recovered_pct"][on], color=TAG_COL[tag], lw=2, label=TAG_LABEL[tag])
            op = res[split]["ensemble"][tag]["published"]
            ax.plot(op["false_per_100"], op["recovered_pct"], "o", ms=9, color=TAG_COL[tag], mec="white", mew=2, zorder=5)
            ax.annotate(f"{TAG_LABEL[tag]}\np ≥ 0.5: {op['recovered_pct']:.0f}%, {op['false_per_100']:.0f} false",
                        (op["false_per_100"], op["recovered_pct"]), fontsize=8, color="#191919",
                        xytext=(-8, 10) if tag == "hn" else (-8, -30), textcoords="offset points", ha="right")
        ax.set_title(SPLIT_LABEL[split], fontsize=10, loc="left")
        ax.set_xlabel("false waters per 100 crystal waters")
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 100)
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("% internal crystal waters recovered (≤ 1 Å)")
    axs[0].legend(fontsize=8, frameon=False, loc="lower right")
    fig.suptitle("Hard negatives: recovery against false waters at every threshold (4-2 network, 5-seed ensemble)",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "hardneg_curves.png"), dpi=150)

    # tables
    L = []
    L.append("### Held-out points (original test set), Model B, mean ± std over 5 seeds\n")
    L.append("| split | network | training negatives | PR-AUC | precision | recall |\n|---|---|---|---|---|---|")
    f3 = lambda ms: f"{ms[0]:.3f} ± {ms[1]:.3f}"  # noqa: E731
    f1 = lambda ms: f"{ms[0]:.1f} ± {ms[1]:.1f}"  # noqa: E731
    for split in SPLIT_LABEL:
        for arch in ARCHS:
            for tag in runs:
                ms = res[split]["points"][f"{tag}_{arch}"]
                L.append(f"| {SPLIT_LABEL[split]} | 75-{'4-2' if arch == 'h4' else '64-32-2'} | "
                         f"{'original' if tag == 'base' else 'hard'} | {f3(ms['PR_AUC'])} | {f3(ms['precision'])} | {f3(ms['recall'])} |")
    L.append("\n### Held-out X-ray points with hard negatives (5 folds), mean ± std over 5 seeds\n")
    n = hard["n"]
    L.append(f"{n['water']} waters, {n['hard_neg']} favourable-energy empty sites, {n['easy_neg']} original negatives.\n")
    L.append("| network | training negatives | PR-AUC | empty favourable sites called water | original negatives called water | recall |\n|---|---|---|---|---|---|")
    for arch in ARCHS:
        for tag in runs:
            ms = hard[f"{tag}_{arch}"]
            L.append(f"| 75-{'4-2' if arch == 'h4' else '64-32-2'} | {'original' if tag == 'base' else 'hard'} | {f3(ms['PR_AUC'])} | "
                     f"{f1(ms['hard_neg_called_water_pct'])}% | {f1(ms['easy_neg_called_water_pct'])}% | {f3(ms['recall'])} |")
    L.append("\n### Placement at p ≥ 0.5, mean ± std over 5 seeds\n")
    L.append("| split | network | training negatives | % recovered ≤ 1 Å | false per 100 crystal waters | placed |\n|---|---|---|---|---|---|")
    for split in SPLIT_LABEL:
        for arch in ARCHS:
            for tag in runs:
                ms = res[split]["placement_per_seed"][f"{tag}_{arch}"]
                L.append(f"| {SPLIT_LABEL[split]} | 75-{'4-2' if arch == 'h4' else '64-32-2'} | {'original' if tag == 'base' else 'hard'} | "
                         f"{f1(ms['recovered_pct'])} | {f1(ms['false_per_100'])} | {ms['placed'][0]:.0f} |")
    L.append("\n### Pipelines, 4-2 network, 5-seed ensemble, p ≥ 0.5\n")
    L.append("Reference: baseline B with only its threshold raised until it makes the same number of false waters. "
             "Gain = recovery above that reference; anything else is what a stricter threshold already gives.\n")
    L.append("| split | pipeline | % recovered ≤ 1 Å | false per 100 | placed | baseline B at the same false count | gain (points) |\n|---|---|---|---|---|---|---|")
    for split in SPLIT_LABEL:
        for q in res[split]["pipelines"]:
            rf = q["baseline_recovered_pct_at_same_false"]
            L.append(f"| {SPLIT_LABEL[split]} | {q['pipeline']} | {q['recovered_pct']:.1f} | {q['false_per_100']:.0f} | {q['placed']} | "
                     + ("n/a | n/a |" if rf is None else f"{rf:.1f} | {q['recovered_pct'] - rf:+.1f} |"))
    L.append("\n### B-factor flag (local B-factor at or below the structure mean = ordered), 4-2 ensemble\n")
    L.append("| split | pipeline | tier | placed | false share | recovered (of all internal crystal waters) | false per 100 |\n|---|---|---|---|---|---|---|")
    for split in SPLIT_LABEL:
        for tag, pipe, lab in (("base", "published", "baseline B"), ("hn", "centre", "hard-negative B + centre shift")):
            T = res[split]["bfactor"][tag][pipe]
            for tier, tl in (("ordered", "ordered"), ("poorly_ordered", "poorly ordered (flagged)")):
                v = T[tier]
                L.append(f"| {SPLIT_LABEL[split]} | {lab} | {tl} | {v['placed']} | {v['false_share_pct']:.0f}% | "
                         f"{v['recovered_pct']:.1f}% | {v['false_per_100']:.0f} |")
    open(os.path.join(a.out, "followup.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


# ----------------------------------------------------------------------------- compare training sets
TRAIN_LABEL = {"base": "original", "hn": "hard", "shell": "near-miss", "shellhn": "near-miss + hard"}
CMP_COL = {"base": "#DD8452", "hn": "#6a4ce2", "shell": "#00b894"}  # three series: all pairs pass the palette check


def runs_dir(a, tag):
    return a.runs if tag == "base" else f"{a.runs}_{tag}"


def kind_points(a, tag, arch, split, fl):
    """share of held-out points called water, by kind (mean, std over seeds)"""
    D = [np.load(os.path.join(a.cache, f"{tag}_{arch}_kindpts_{split}_{f}.npz")) for f in fl]
    y, kind = np.concatenate([d["y"] for d in D]), np.concatenate([d["kind"] for d in D])
    sel = {"water": y == 1, "original": (y == 0) & (kind == 0), "hard": kind == 1, "near_miss": kind == 2}
    rows = []
    for k in range(len(SEEDS)):
        p = sig(np.concatenate([d["m"][k] for d in D]).astype(np.float64))
        rows.append({n: (100 * float((p[m] >= 0.5).mean()) if m.any() else np.nan) for n, m in sel.items()})
    out = mean_std(rows, list(sel))
    out["n"] = {n: int(m.sum()) for n, m in sel.items()}
    return out


def cmd_compare(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs(a.out, exist_ok=True)
    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    KEYS = ["precision", "recall", "PR_AUC"]
    res, curves, curves24 = {}, {}, {}
    for split in SPLIT_LABEL:
        fl = [f["fold"] for f in folds if f["split"] == split]
        r = res[split] = {}
        for tag in a.tags:
            rt = r[tag] = {"points": {}, "placement_per_seed": {}, "kind_points": {}}
            for arch in ARCHS:
                ps = load_split(runs_dir(a, tag), split, "B", arch, fl)
                rt["points"][arch] = mean_std([point_metrics(*ps[sd][:2]) for sd in SEEDS], KEYS)
                rt["kind_points"][arch] = kind_points(a, tag, arch, split, fl)
                cf = os.path.join(a.cache, f"perseed_{tag}_{arch}_{split}.json")
                prots = None
                if not os.path.exists(cf):
                    prots = load_part(a, tag, arch, split)
                    json.dump(per_seed_placement(prots), open(cf, "w"))
                rt["placement_per_seed"][arch] = json.load(open(cf))
                if arch != a.arch:
                    continue
                prots = prots or load_part(a, tag, arch, split)
                pe = [ens_p(c["m"]) for c in prots]
                rt["published"] = total([tally(c, place(c, p)) for c, p in zip(prots, pe)])
                rt["centre"] = total([tally(c, place(c, p, **CENTRE)) for c, p in zip(prots, pe)])
                rt["nms24"] = total([tally(c, place(c, p, nms=MIN_SEP)) for c, p in zip(prots, pe)])
                curves[(split, tag)] = sweep(prots, pe)
                curves24[(split, tag)] = sweep(prots, pe, nms=MIN_SEP)
            print(f"{split} {tag} done", flush=True)
        b = curves[(split, "base")]
        for tag in a.tags:
            for pipe in ("published", "centre", "nms24"):
                t = r[tag][pipe]
                for k in ("rec15", "rec20"):
                    t[k + "_pct"] = 100 * t[k] / t["n_pos"]
                ok = t["false_per_100"] <= b["false_per_100"][-1]
                t["baseline_recovered_pct_at_same_false"] = float(np.interp(t["false_per_100"], b["false_per_100"],
                                                                            b["recovered_pct"])) if ok else None
                t["gain"] = t["recovered_pct"] - t["baseline_recovered_pct_at_same_false"] if ok else None
            # 2.4 A spacing with the threshold raised until it places as many false waters as baseline B at p >= 0.5
            c24 = curves24[(split, tag)]
            r[tag]["nms24"]["recovered_pct_at_baseline_false"] = float(np.interp(
                r["base"]["published"]["false_per_100"], c24["false_per_100"], c24["recovered_pct"]))
            for name, cv in (("curve", curves[(split, tag)]), ("curve_spacing24", c24)):
                k = np.unique(np.linspace(0, len(cv["t"]) - 1, 400).astype(int))
                r[tag][name] = {q: cv[q][k].tolist() for q in ("t", "recovered_pct", "false_per_100")}
    json.dump(res, open(os.path.join(a.out, "nearmiss.json"), "w"), indent=1, default=float)

    # figure: the spacing rule, baseline B
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    for ax, split in zip(axs, SPLIT_LABEL):
        xmax = 1.3 * res[split]["base"]["nms24"]["false_per_100"]
        for cv, pipe, ls, name in ((curves[(split, "base")], "published", "-", "2.8 Å spacing"),
                                   (curves24[(split, "base")], "nms24", (0, (4, 2)), "2.4 Å spacing")):
            on = cv["false_per_100"] <= xmax
            ax.plot(cv["false_per_100"][on], cv["recovered_pct"][on], color=CMP_COL["base"], lw=2, ls=ls, label=name)
            op = res[split]["base"][pipe]
            ax.plot(op["false_per_100"], op["recovered_pct"], "o", ms=9, color=CMP_COL["base"], mec="white", mew=2, zorder=5)
            ax.annotate(f"{name}\np ≥ 0.5: {op['recovered_pct']:.0f}%, {op['false_per_100']:.0f} false",
                        (op["false_per_100"], op["recovered_pct"]), fontsize=8, color="#191919", textcoords="offset points",
                        xytext=(-8, 10) if pipe == "nms24" else (8, -26), ha="right" if pipe == "nms24" else "left")
        ax.set_title(SPLIT_LABEL[split], fontsize=10, loc="left")
        ax.set_xlabel("false waters per 100 crystal waters")
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 100)
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("% internal crystal waters recovered (≤ 1 Å)")
    axs[0].legend(fontsize=8, frameon=False, loc="lower right", title="Minimum distance between placed waters", title_fontsize=8)
    fig.suptitle("Spacing between placed waters: recovery against false waters at every threshold (baseline B, 4-2 network, 5-seed ensemble)",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "spacing_curves.png"), dpi=150)
    plt.close(fig)

    shown = [t for t in a.tags if t in CMP_COL]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.4))
    for ax, split in zip(axs, SPLIT_LABEL):
        xmax = 1.25 * res[split]["base"]["published"]["false_per_100"]
        for tag in shown:
            cv = curves[(split, tag)]
            on = cv["false_per_100"] <= xmax
            ax.plot(cv["false_per_100"][on], cv["recovered_pct"][on], color=CMP_COL[tag], lw=2,
                    label=f"{TRAIN_LABEL[tag]} negatives")
            op = res[split][tag]["published"]
            ax.plot(op["false_per_100"], op["recovered_pct"], "o", ms=9, color=CMP_COL[tag], mec="white", mew=2, zorder=5)
        ax.set_title(SPLIT_LABEL[split], fontsize=10, loc="left")
        ax.set_xlabel("false waters per 100 crystal waters")
        ax.set_xlim(0, xmax)
        ax.set_ylim(0, 100)
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("% internal crystal waters recovered (≤ 1 Å)")
    axs[0].legend(fontsize=8, frameon=False, loc="lower right", title="Model B trained with (● = p ≥ 0.5)", title_fontsize=8)
    fig.suptitle("Near-miss negatives: recovery against false waters at every threshold (4-2 network, 5-seed ensemble)",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "nearmiss_curves.png"), dpi=150)

    f1 = lambda ms: "n/a" if np.isnan(ms[0]) else f"{ms[0]:.1f} ± {ms[1]:.1f}"  # noqa: E731
    f3 = lambda ms: f"{ms[0]:.3f} ± {ms[1]:.3f}"  # noqa: E731
    net = lambda arch: f"75-{'4-2' if arch == 'h4' else '64-32-2'}"  # noqa: E731
    L = ["### Pipelines, 4-2 network, 5-seed ensemble, p ≥ 0.5\n",
         "Gain = recovery above baseline B with only its threshold raised to the same number of false waters. "
         "'Near-miss false' = placed waters 1-2 Å from a crystal water, per 100 crystal waters.\n",
         "Last column, 2.4 Å rows only: recovery when the threshold is raised until the false count equals baseline B's at p ≥ 0.5.\n",
         "| split | training negatives | placement | % recovered ≤ 1 Å | ≤ 1.5 Å | ≤ 2 Å | false per 100 | near-miss false per 100 | placed | gain (points) | % recovered at baseline's false count |",
         "|---|---|---|---|---|---|---|---|---|---|---|"]
    for split in SPLIT_LABEL:
        for tag in a.tags:
            for pipe, pl in (("published", "published"), ("centre", "+ centre shift"), ("nms24", "spacing 2.4 Å instead of 2.8")):
                t = res[split][tag][pipe]
                L.append(f"| {SPLIT_LABEL[split]} | {TRAIN_LABEL[tag]} | {pl} | {t['recovered_pct']:.1f} | {t['rec15_pct']:.1f} | "
                         f"{t['rec20_pct']:.1f} | {t['false_per_100']:.0f} | {100 * t['near'] / t['n_pos']:.0f} | {t['placed']} | "
                         + ("n/a |" if t["gain"] is None else f"{t['gain']:+.1f} |")
                         + (f" {t['recovered_pct_at_baseline_false']:.1f} |" if pipe == "nms24" else " |"))
    L += ["\n### Placement at p ≥ 0.5, mean ± std over 5 seeds\n",
          "| split | network | training negatives | % recovered ≤ 1 Å | false per 100 crystal waters | placed |", "|---|---|---|---|---|---|"]
    for split in SPLIT_LABEL:
        for arch in ARCHS:
            for tag in a.tags:
                ms = res[split][tag]["placement_per_seed"][arch]
                L.append(f"| {SPLIT_LABEL[split]} | {net(arch)} | {TRAIN_LABEL[tag]} | {f1(ms['recovered_pct'])} | "
                         f"{f1(ms['false_per_100'])} | {ms['placed'][0]:.0f} |")
    L += ["\n### Held-out points called water at p ≥ 0.5, by kind (%; mean ± std over 5 seeds)\n",
          "Test proteins were not trained on by any model. Near-miss = 1.2-2.4 Å from a crystal water; "
          "favourable empty = Dowser energy < 0, no crystal water within 3 Å (X-ray only).\n",
          "| split | network | training negatives | waters (recall) | original negatives | favourable empty sites | near-miss points |",
          "|---|---|---|---|---|---|---|"]
    for split in SPLIT_LABEL:
        for arch in ARCHS:
            for tag in a.tags:
                k = res[split][tag]["kind_points"][arch]
                L.append(f"| {SPLIT_LABEL[split]} | {net(arch)} | {TRAIN_LABEL[tag]} | {f1(k['water'])} | {f1(k['original'])} | "
                         f"{f1(k['hard'])} | {f1(k['near_miss'])} |")
    L += ["\n### Original held-out points, mean ± std over 5 seeds\n",
          "| split | network | training negatives | PR-AUC | precision | recall |", "|---|---|---|---|---|---|"]
    for split in SPLIT_LABEL:
        for arch in ARCHS:
            for tag in a.tags:
                ms = res[split][tag]["points"][arch]
                L.append(f"| {SPLIT_LABEL[split]} | {net(arch)} | {TRAIN_LABEL[tag]} | {f3(ms['PR_AUC'])} | {f3(ms['precision'])} | {f3(ms['recall'])} |")
    open(os.path.join(a.out, "nearmiss.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


# ----------------------------------------------------------------------------- water neighbours
NB_LABEL = ["no water neighbour", "1 water neighbour", "2+ water neighbours"]


def cmd_neighbours(a):
    """Where the position error sits: internal crystal waters with and without water neighbours.

    site outranks surroundings: the best-scoring candidate within 1 A of the water beats every
    candidate 1-2.4 A from it that is not itself within 1.2 A of another crystal water.
    """
    res = {}
    for split in SPLIT_LABEL:
        res[split] = {}
        for tag in a.tags:
            R = []
            for c in load_part(a, tag, a.arch, split):
                if len(c["pos"]) == 0:
                    continue
                p, s = ens_p(c["m"]), c["m"].mean(0, dtype=np.float64)
                tree, wt = cKDTree(c["xyz"]), cKDTree(c["water"])
                away = wt.query(c["xyz"])[0] >= 1.2  # not on, or right beside, any crystal water
                nb = np.array([len(x) - 1 for x in wt.query_ball_point(c["pos"], 3.5)])
                dist = {}
                for name, r in (("d28", NMS_R), ("d24", MIN_SEP)):
                    acc = place(c, p, nms=r)
                    dist[name] = cKDTree(c["xyz"][acc]).query(c["pos"])[0] if len(acc) else np.full(len(c["pos"]), np.inf)
                inner = tree.query_ball_point(c["pos"], MATCH_R)
                outer = tree.query_ball_point(c["pos"], 2.4)
                for i in range(len(c["pos"])):
                    A = np.array(inner[i], int)
                    S = np.array([j for j in outer[i] if away[j]], int)
                    wins = len(A) > 0 and (len(S) == 0 or s[A].max() > s[S].max())
                    wins_e = len(A) > 0 and (len(S) == 0 or c["E"][A].min() < c["E"][S].min())
                    R.append((min(nb[i], 2), wins, wins_e, dist["d28"][i] <= MATCH_R, dist["d24"][i] <= MATCH_R,
                              dist["d28"][i] <= 2.0))
            R = np.array(R, float)
            out = []
            for k in range(3):
                m = R[:, 0] == k
                out.append({"n": int(m.sum()), "share_pct": 100 * float(m.mean()),
                            "site_outranks_model_pct": 100 * float(R[m, 1].mean()),
                            "site_outranks_energy_pct": 100 * float(R[m, 2].mean()),
                            "recovered_pct": 100 * float(R[m, 3].mean()),
                            "recovered_pct_spacing24": 100 * float(R[m, 4].mean()),
                            "recovered_within_2A_pct": 100 * float(R[m, 5].mean())})
            res[split][tag] = out
            print(f"{split} {tag} done", flush=True)
    os.makedirs(a.out, exist_ok=True)
    json.dump(res, open(os.path.join(a.out, "neighbours.json"), "w"), indent=1)
    L = ["### Position error by number of crystal waters within 3.5 Å (4-2 network, 5-seed ensemble, p ≥ 0.5)\n",
         "| split | training negatives | internal crystal waters | share | site outranks its surroundings: model | Dowser energy | "
         "% recovered ≤ 1 Å | ≤ 2 Å | ≤ 1 Å at 2.4 Å spacing |", "|---|---|---|---|---|---|---|---|---|"]
    for split in SPLIT_LABEL:
        for tag in a.tags:
            for k, v in enumerate(res[split][tag]):
                L.append(f"| {SPLIT_LABEL[split]} | {TRAIN_LABEL[tag]} | {NB_LABEL[k]} | {v['share_pct']:.0f}% | "
                         f"{v['site_outranks_model_pct']:.0f}% | {v['site_outranks_energy_pct']:.0f}% | {v['recovered_pct']:.0f} | "
                         f"{v['recovered_within_2A_pct']:.0f} | {v['recovered_pct_spacing24']:.0f} |")
    open(os.path.join(a.out, "neighbours.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["score", "refine", "report", "compare", "neighbours"])
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--runs-hn", default="data/runs_hn")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--hard-features", default="data/features_hn")
    ap.add_argument("--kind-features", default="data/features_shellhn",
                    help="point set holding original, hard and near-miss negatives, for the by-kind check")
    ap.add_argument("--tags", nargs="*", default=["base", "hn", "shell", "shellhn"])
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="base")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--archs", nargs="*", default=list(ARCHS))
    ap.add_argument("--out", default="results_followup")
    a = ap.parse_args()
    {"score": cmd_score, "refine": cmd_refine, "report": cmd_report, "compare": cmd_compare, "neighbours": cmd_neighbours}[a.cmd](a)
