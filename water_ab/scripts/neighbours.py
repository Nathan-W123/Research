#!/usr/bin/env python3
"""Does the second stage place better when it sees the waters a first pass placed around each point? (not kept)

The page of misses (misses.py) shows that waters with no N or O atom of the model within 3.5 A are found far less often than the rest, and that most of
them have another water within 3.5 A. The second stage's inputs describe the scores within 2.4 A of a point and nothing farther; a hydrogen-bonded
water is 2.6 to 3.2 A away. Here the second stage gets eleven more inputs per point:

  a first pass of the structure = its p >= 0.5 points placed by p alone, 2.4 A apart. The scores are the ones the stored second stage is trained and run
  on: for the held-out structure those of networks that did not see it, for a training structure those of networks that saw neither it nor the held-out
  one. From the first pass and the model's atoms: the distance to the nearest and the second nearest first-pass water and their p; the first-pass waters
  2.4 to 3.5 A away (number, highest p, number of those with an N or O atom within 3.5 A); number and highest p for 3.5 to 5.0 A; the point's distance to
  the nearest N or O atom and the number within 3.5 A. No water of any structure is read.

  fit    for each stored run and each held-out structure, three fits of the stored second stage (ci_only.stage2_fit, same seeds, target and settings):
         "stored"   on the stored inputs alone: it must give the stored q and list back, and the fit stops if not;
         "context"  on the stored inputs and the eleven new ones;
         "shuffled" the same with the rows of the new inputs permuted within each structure: what more columns and another fit do with no information.
         -> <work>/neighbours_run<k>.npz (about 17 minutes a run)
  run    the lists counted at the stored list's number of waters per structure, as placed and after the position step with its one setting
         -> results_cionly/neighbours/neighbours.json, neighbours.md
  check  self-check
"""
import argparse
import json
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import misses as MS  # noqa: E402
import recentre as RC  # noqa: E402
from followup import MIN_SEP, ens_p, greedy  # noqa: E402
from train import CI_IDS  # noqa: E402

N_REF = CO.N_REF
NESTED = ("v2pair_B_h4.npz", "v2pair_B_h4.s2.npz", "v2pair_B_h4.s3.npz")  # the nested scores of RC.RUNS, in its order
SEED0 = (0, 5, 10)  # and the first refit seed of each run's stored second stage
SHELLS = ((2.4, 3.5), (3.5, 5.0))
CTX = ["distance to the nearest first-pass water", "distance to the second nearest", "p of the nearest", "p of the second nearest", "first-pass waters 2.4 to 3.5 Å away",
       "highest p among them", "those with an N or O atom within 3.5 Å", "first-pass waters 3.5 to 5.0 Å away", "highest p among them (3.5 to 5.0 Å)",
       "distance to the nearest N or O atom", "N and O atoms within 3.5 Å"]
VARIANTS = ("stored", "context", "shuffled")
OVERLAP_R = (0.5, 1.0, 2.4)
LEAK_MARK = 0.95  # the planted leak of the self-check has to find at least this share of the target's deposited internal waters
GATE = 30  # the first stage is retrained with first-pass waters among its atoms only if "context" raises the class's found count by this much


def first_pass(xyz, p):
    """the p >= 0.5 points placed by p alone, 2.4 A apart: indices into xyz, best first"""
    pool = np.flatnonzero(p >= 0.5)
    return greedy(xyz, pool[np.argsort(-p[pool], kind="stable")], MIN_SEP)


def context(polar, xyz, p, pool, fp=None):
    """the eleven new inputs (CTX) of the points `pool`, and the first pass they are computed from. `polar`: search tree of the model's N and O atoms"""
    fp = first_pass(xyz, p) if fp is None else fp
    wx, wp, x, n = xyz[fp], p[fp].astype(np.float64), xyz[pool], len(pool)
    wt = cKDTree(wx)
    w_pol = polar.query(wx)[0] <= MS.PARTNER_R
    d, j = wt.query(x, k=2)
    cols = [d[:, 0], d[:, 1], wp[j[:, 0]], wp[j[:, 1]]]
    sd = cKDTree(x).sparse_distance_matrix(wt, SHELLS[-1][1], output_type="coo_matrix")
    for k, (lo, hi) in enumerate(SHELLS):
        s = (sd.data > lo) & (sd.data <= hi)
        mx = np.zeros(n)
        np.maximum.at(mx, sd.row[s], wp[sd.col[s]])
        cols += [np.bincount(sd.row[s], minlength=n), mx] + ([np.bincount(sd.row[s & w_pol[sd.col]], minlength=n)] if k == 0 else [])
    cols += [polar.query(x)[0], polar.query_ball_point(x, MS.PARTNER_R, return_length=True)]
    out = np.column_stack(cols).astype(np.float32)
    assert out.shape == (n, len(CTX)) and np.isfinite(out).all()
    return out, fp


def fold(a, PO, E, polar, outer, nested, T, leak=False):
    """the stored second stage's rows for held-out structure T (ci_only.stage2_data) and the new inputs of the same rows, in the same order.
    leak=True (the self-check's broken copy): the first pass of every structure is replaced by its waters"""
    X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T, which="B")
    lk = (lambda s: cKDTree(E.cand[s]["xyz"]).query(CO.fold_waters(a, (T,), s) if s != T else E.cand[T]["water"])[1]) if leak else (lambda s: None)
    ctx, sizes = [], []
    for s in CI_IDS:
        if s != T:
            ps = ens_p(nested[f"{s}@{CO.fold_name(tuple(c for c in CI_IDS if c in (T, s)))}"])
            pool_s = np.flatnonzero(ps >= 0.5)
            ctx.append(context(polar[s], E.cand[s]["xyz"], ps, pool_s, lk(s))[0])
            sizes.append(len(pool_s))
    CT, fp = context(polar[T], E.cand[T]["xyz"], p, pool, lk(T))
    assert sum(sizes) == len(X) and len(CT) == len(XT)
    return X, lab, pool, XT, p, np.vstack(ctx), CT, sizes, fp


def shuffled(ctx, sizes, CT, key):
    """the new inputs with their rows permuted within each structure"""
    rng, out, s0 = np.random.default_rng(key), [], 0
    for n in sizes:
        out.append(ctx[s0:s0 + n][rng.permutation(n)])
        s0 += n
    return np.vstack(out), CT[rng.permutation(len(CT))]


def inputs_of(v, X, XT, ctx, CT, sizes, key):
    if v == "stored":
        return X, XT
    if v == "shuffled":
        ctx, CT = shuffled(ctx, sizes, CT, key)
    return np.hstack([X, ctx]), np.hstack([XT, CT])


def loaded(a, k):
    name, stage2, scores = RC.RUNS[k]
    return (np.load(os.path.join(a.work, "scores", scores)), np.load(os.path.join(a.work, "scores", NESTED[k])), np.load(os.path.join(a.work, stage2)))


def polar_trees(a):
    return {T: cKDTree(MS.atoms(a, T)[2]) for T in CI_IDS}


def fit_one(a, PO, E, polar, k, T, v, leak=False):
    """q and the placed list of held-out structure T in run k under variant v"""
    outer, nested, _ = loaded(a, k)
    X, lab, pool, XT, p, ctx, CT, sizes, fp = fold(a, PO, E, polar, outer, nested, T, leak)
    Xa, XTa = inputs_of(v, X, XT, ctx, CT, sizes, [k, CI_IDS.index(T)])
    q, acc, _, _, _ = CO.stage2_fit(E.cand[T]["xyz"], Xa, lab, pool, XTa, p, "rest", range(SEED0[k], SEED0[k] + 5))
    return q.astype(np.float32), acc, pool, fp


def cmd_fit(a):
    import position as PO
    E, polar = CO.Evidence(a.work, a.features), polar_trees(a)
    for k in a.runs:
        outer, nested, S2 = loaded(a, k)
        store = {}
        for T in CI_IDS:
            t0 = time.time()
            X, lab, pool, XT, p, ctx, CT, sizes, fp = fold(a, PO, E, polar, outer, nested, T)
            assert np.array_equal(pool, S2[f"{T}|pool"])
            store[f"{T}|fp"] = fp
            for v in VARIANTS:
                Xa, XTa = inputs_of(v, X, XT, ctx, CT, sizes, [k, CI_IDS.index(T)])
                q, acc, _, _, _ = CO.stage2_fit(E.cand[T]["xyz"], Xa, lab, pool, XTa, p, "rest", range(SEED0[k], SEED0[k] + 5))
                if v == "stored":
                    assert np.array_equal(q.astype(np.float32), S2[f"{T}|q"]) and np.array_equal(acc, S2[f"{T}|i"]), "the refit does not give the stored second stage back"
                store.update({f"{T}|{v}|q": q.astype(np.float32), f"{T}|{v}|i": acc})
            print(RC.RUNS[k][0], T, "rows", X.shape, "new inputs", ctx.shape[1], "first-pass waters", len(fp), "stored list given back",
                  {v: len(store[f"{T}|{v}|i"]) for v in VARIANTS}, f"{time.time() - t0:.0f}s", flush=True)
            np.savez_compressed(os.path.join(a.work, f"neighbours_run{k}.npz"), **store)


# ----------------------------------------------------------------------------- counts
WAYS = ("as placed", "after the step")
WITH, WITHOUT = MS.PARTNERS[0], MS.PARTNERS[1]


def lists(a, E, k):
    """the stored run as the position step reads it, and the same with each variant's q and list"""
    name, stage2, scores = RC.RUNS[k]
    D0, Z, SC = RC.load_lists(a, E, stage2, scores), np.load(os.path.join(a.work, f"neighbours_run{k}.npz")), np.load(os.path.join(a.work, "scores", scores))
    D = {v: {} for v in VARIANTS}
    for v in VARIANTS:
        for T in CI_IDS:
            lst, q = Z[f"{T}|{v}|i"], Z[f"{T}|{v}|q"]
            assert len(lst) >= N_REF[T], "a list is shorter than the number of waters it is counted at"
            D[v][T] = RC.site_inputs(E.cand[T]["xyz"], lst, D0[T]["pool"], q, ens_p(SC[T]), E.S[T]["heavy_tree"])
            D[v][T].update(lst=lst, pool=D0[T]["pool"], q=q)
    return D0, D, Z


def positions(D):
    return {"as placed": {T: D[T]["orig"] for T in CI_IDS}, "after the step": {T: RC.step(D[T], *RC.NEW)[0] for T in CI_IDS}}


def one_run(a, E, k):
    D0, D, Z = lists(a, E, k)
    pos0 = positions(D0)
    base = {w: RC.tallied(E, pos0[w]) for w in WAYS}
    fp = {T: E.cand[T]["xyz"][Z[f"{T}|fp"]] for T in CI_IDS}
    out = {"stored list": {w: dict(RC.total(base[w]), radii=MS.radii(E, pos0[w]), found_by_structure={T: [base[w][T]["found"], base[w][T]["n_int"]] for T in CI_IDS}) for w in WAYS},
           "variants": {},
           "first pass": dict(RC.total(RC.tallied(E, fp)), waters=int(sum(len(fp[T]) for T in CI_IDS)), shorter=[T for T in CI_IDS if len(fp[T]) < N_REF[T]])}
    for v in VARIANTS:
        pos, r = positions(D[v]), {}
        for w in WAYS:
            by = RC.tallied(E, pos[w])
            r[w] = {"tally": RC.total(by), "verdict": RC.verdict(by, base[w]), "class": MS.partners(a, E, D0, pos0[w], pos[w])[0],
                    "per structure": {T: [by[T]["found"] - base[w][T]["found"], by[T]["map_found"] - base[w][T]["map_found"]] for T in CI_IDS},
                    "gained and lost": MS.gained_lost(E, pos0[w], pos[w]), "radii": MS.radii(E, pos[w])}
            if k == 0 and v != "stored":
                r[w]["reference"] = [MS.new_on_reference(a, E, pos0[w][a.target]), MS.new_on_reference(a, E, pos[w][a.target])]
        r["waters of the stored list"] = int(sum(len(np.intersect1d(D[v][T]["lst"][:N_REF[T]], D0[T]["lst"][:N_REF[T]])) for T in CI_IDS))
        dd = np.concatenate([cKDTree(D[v][T]["orig"][:N_REF[T]]).query(D0[T]["orig"][:N_REF[T]])[0] for T in CI_IDS])  # each water of the stored list to the nearest of this list
        r["waters of the stored list within"] = {str(x): int((dd <= x).sum()) for x in OVERLAP_R}
        r["q equal to the stored q"] = bool(all(np.array_equal(D[v][T]["q"], np.load(os.path.join(a.work, RC.RUNS[k][1]))[f"{T}|q"]) for T in CI_IDS))
        out["variants"][v] = r
    polar, n_cls, n_near = polar_trees(a), 0, 0
    for T in CI_IDS:  # the class's deposited waters: was there a first-pass water where a hydrogen-bonded neighbour would be?
        w = E.cand[T]["pos"].astype(np.float64)
        w = w[MS.partner_class(w, D0[T]["heavy"], polar[T]) == 1]
        d = cKDTree(w).sparse_distance_matrix(cKDTree(fp[T]), SHELLS[0][1], output_type="coo_matrix")
        n_cls, n_near = n_cls + len(w), n_near + len(np.unique(d.row[d.data > SHELLS[0][0]]))
    out["class, deposited"] = {"waters": int(n_cls), "a first-pass water 2.4 to 3.5 Å away": int(n_near)}
    return out


def input_facts(a, E, k, T):
    """what the eleven inputs look like in one fold (run k, T held out): the training rows"""
    import position as PO
    outer, nested, _ = loaded(a, k)
    X, lab, pool, XT, p, ctx, CT, sizes, fp = fold(a, PO, E, polar_trees(a), outer, nested, T)
    use = lab >= 0  # the rows a fit with the target "rest" uses
    y = (lab[use] == 1).astype(np.float64)
    cs, _ = shuffled(ctx, sizes, CT, [k, CI_IDS.index(T)])
    d1, d2 = ctx[:, 0], ctx[:, 1]
    return {"run": RC.RUNS[k][0], "held out": T, "rows": int(len(ctx)), "largest distance to the nearest first-pass water": float(d1.max()),
            "rows that are a first-pass water": int((d1 == 0).sum()), "second nearest within 2.4 Å": int((d2 <= SHELLS[0][0]).sum()),
            "second nearest 2.4 to 3.5 Å": int(((d2 > SHELLS[0][0]) & (d2 <= SHELLS[0][1])).sum()), "second nearest farther": int((d2 > SHELLS[0][1]).sum()),
            "nearest two equally far": int((np.abs(d2 - d1) < 1e-4).sum()),
            "correlation with the target": [float(np.corrcoef(ctx[use][:, c], y)[0, 1]) for c in range(len(CTX))],
            "largest correlation, shuffled": float(max(abs(np.corrcoef(cs[use][:, c], y)[0, 1]) for c in range(len(CTX))))}


def compute(a):
    E = CO.Evidence(a.work, a.features)
    J = {"n_ref": N_REF, "inputs": CTX, "gate": GATE, "runs": {}}
    if 0 in a.runs:
        J["input facts"] = input_facts(a, E, 0, a.target)
    for k in a.runs:
        J["runs"][RC.RUNS[k][0]] = one_run(a, E, k)
        r = J["runs"][RC.RUNS[k][0]]["variants"]
        print(RC.RUNS[k][0], {v: [r[v][w]["verdict"]["gain"] for w in WAYS] for v in VARIANTS}, flush=True)
    return J


def cls(r, v, w, s, c=WITHOUT, col=2):
    """a class's count in run r: col 0 its size, 1 found by the stored list, 2 found by variant v"""
    return r["variants"][v][w]["class"][s][c][col]


def klass_gain(r, v, w):
    """deposited + map waters of the class without an N or O atom found by variant v, less those found by the stored list"""
    return sum(cls(r, v, w, s) - cls(r, v, w, s, col=1) for s in ("deposited", "map"))


def cmd_run(a):
    J = compute(a)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "neighbours.json"), "w"), indent=1)
    open(os.path.join(a.out, "neighbours.md"), "w").write(render(J))
    print("wrote", a.out)


# ----------------------------------------------------------------------------- self-check
def brute_first_pass(xyz, p):
    """the first pass with no search tree"""
    pool = np.flatnonzero(p >= 0.5)
    kept, n, acc = np.empty((len(pool), 3)), 0, []
    for i in pool[np.argsort(-p[pool], kind="stable")]:
        if n == 0 or ((kept[:n] - xyz[i]) ** 2).sum(1).min() > MIN_SEP ** 2:
            kept[n], n = xyz[i], n + 1
            acc.append(i)
    return np.array(acc)


def brute_context(polar_xyz, xyz, p, fp, idx, got, tol=1e-4):
    """the eleven inputs of the points idx from their definition. Where two first-pass waters are equally near, the definition allows the p of either: the one in `got`
    is taken if it is one of them. Also returned: the points with a distance within tol of a limit, which rounding can put on either side (left out of the comparison)"""
    wx, wp, out, edge = xyz[fp], p[fp].astype(np.float64), [], []
    lim = np.array([SHELLS[0][0], SHELLS[0][1], SHELLS[1][1]])
    for i, g in zip(idx, got):
        d, dp = np.sqrt(((wx - xyz[i]) ** 2).sum(1)), np.sqrt(((polar_xyz - xyz[i]) ** 2).sum(1))
        ds = np.sort(d)
        near = [wp[np.abs(d - ds[n]) < tol] for n in (0, 1)]  # the p of every water as near as the nearest, and as the second nearest
        pn = [float(c[np.argmin(np.abs(c - g[2 + n]))]) for n, c in enumerate(near)]
        s1, s2 = (d > SHELLS[0][0]) & (d <= SHELLS[0][1]), (d > SHELLS[1][0]) & (d <= SHELLS[1][1])
        dw = np.array([np.sqrt(((polar_xyz - w) ** 2).sum(1)).min() for w in wx[s1]])
        out.append([ds[0], ds[1], pn[0], pn[1], s1.sum(), wp[s1].max() if s1.any() else 0.0, (dw <= MS.PARTNER_R).sum(), s2.sum(), wp[s2].max() if s2.any() else 0.0,
                    dp.min(), (dp <= MS.PARTNER_R).sum()])
        edge.append(bool(np.abs(d[:, None] - lim).min() < tol or np.abs(dp - MS.PARTNER_R).min() < tol or (len(dw) and np.abs(dw - MS.PARTNER_R).min() < tol)))
    return np.array(out, np.float32), np.array(edge, bool)


def cmd_check(a, T="7R44", k=0, n_sample=300):
    import position as PO
    ok_all = True

    def line(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("ok   " if ok else "FAIL ") + text, flush=True)

    stored = json.load(open(os.path.join(a.out, "neighbours.json")))
    a.runs = [0, 1, 2]
    J = json.loads(json.dumps(compute(a)))
    line(J == stored, "the numbers again from the stored fits = the stored numbers")
    line(render(stored) == open(os.path.join(a.out, "neighbours.md")).read(), "the page = the stored numbers")
    R = [stored["runs"][n] for n, _, _ in RC.RUNS]
    n_all = sum(N_REF.values())
    line(all(r["variants"]["stored"]["q equal to the stored q"] and r["variants"]["stored"]["waters of the stored list"] == n_all and
             all(r["variants"]["stored"][w]["verdict"]["gain"] == 0 and r["variants"]["stored"][w]["gained and lost"] == {"deposited": [0, 0], "map": [0, 0]} for w in WAYS) for r in R),
         f"the fit on the stored inputs alone, as `fit` stored it, is the stored q and the stored list: {n_all} of {n_all} waters in each of the three runs (`fit` asserts the same "
         f"when it makes the fit; it is not made again here)")

    E, polar = CO.Evidence(a.work, a.features), polar_trees(a)
    outer, nested, S2 = loaded(a, k)
    Z = np.load(os.path.join(a.work, f"neighbours_run{k}.npz"))
    xyz, pT = E.cand[T]["xyz"], ens_p(outer[T])
    pool = np.flatnonzero(pT >= 0.5)
    bf = brute_first_pass(xyz, pT)
    line(np.array_equal(bf, Z[f"{T}|fp"]), f"the first pass with no search tree = the stored first pass ({T}: {len(bf)} waters)")
    txt, pol = MS.text_atoms(os.path.join(a.ci_dir, f"{T}.pdb"))
    idx = np.random.default_rng(0).choice(len(pool), n_sample, replace=False)
    got = context(polar[T], xyz, pT, pool)[0][idx]
    want, edge = brute_context(txt[pol], xyz, pT, bf, pool[idx], got)
    bad = int((np.abs(got - want).max(1) > 1e-3)[~edge].sum())
    line(bad == 0 and (~edge).sum() >= 0.8 * n_sample, f"the eleven inputs from their definition, the N and O atoms read from the file's text: {int((~edge).sum())} points of {T}, {bad} differ "
         f"({int(edge.sum())} more left out: a distance within 0.0001 Å of a limit. 3.5 and 5.0 Å are distances between points of the 0.5 Å grid, so rounding decides the side)")
    global SHELLS
    keep, SHELLS = SHELLS, ((SHELLS[0][0], SHELLS[0][1] + 0.1), (SHELLS[0][1] + 0.1, SHELLS[1][1]))
    want2, edge2 = brute_context(txt[pol], xyz, pT, bf, pool[idx], got)
    SHELLS = keep
    bad2 = int((np.abs(got - want2).max(1) > 1e-3)[~edge & ~edge2].sum())
    line(bad2 > 0, f"broken copy: the definition with the first shell ending at {keep[0][1] + 0.1:.1f} Å, not {keep[0][1]} Å: {bad2} points differ (caught if not 0)")
    dmin = float(polar[T].query(E.cand[T]["water"])[0].min())
    line(dmin > 1.0 and len(polar[T].data) == int(pol.sum()), f"the N and O atoms the inputs read are the model's without its waters: {int(pol.sum())} atoms as in the file's text, "
         f"the nearest to a deposited water {dmin:.2f} Å away")

    X, lab, pool2, XT, p, ctx, CT, sizes, fp = fold(a, PO, E, polar, outer, nested, T)
    cs, cts = shuffled(ctx, sizes, CT, [k, CI_IDS.index(T)])
    same_values = np.array_equal(np.sort(cts, 0), np.sort(CT, 0)) and all(np.array_equal(np.sort(cs[s0:s0 + n], 0), np.sort(ctx[s0:s0 + n], 0)) for s0, n in zip(np.cumsum([0] + sizes[:-1]), sizes))
    moved, moved_tr = float((cts != CT).any(1).mean()), float((cs != ctx).any(1).mean())
    line(same_values and moved > 0.99 and moved_tr > 0.99, f"the shuffled inputs hold each structure's values in other rows: the same values in every column, {100 * moved:.1f}% of {T}'s rows "
         f"and {100 * moved_tr:.1f}% of the training rows changed")
    q, acc, _, _ = fit_one(a, PO, E, polar, k, T, "context")
    line(np.array_equal(q, Z[f"{T}|context|q"]) and np.array_equal(acc, Z[f"{T}|context|i"]), f"a fit made now gives the stored fit with the new inputs back ({T}, {RC.RUNS[k][0]}: q and the list of {len(acc)} waters)")

    def found(lst):
        t = RC.tally_xyz(E, T, xyz[lst[:N_REF[T]]])
        return t["found"], t["map_found"]
    f0, f1 = found(S2[f"{T}|i"]), found(Z[f"{T}|context|i"])
    ql, accl, _, _ = fit_one(a, PO, E, polar, k, T, "context", leak=True)
    fl = found(accl)
    n_int = int(len(E.cand[T]["pos"]))
    line(fl[0] >= LEAK_MARK * n_int, f"broken copy: the first pass of every structure replaced by its waters: {fl[0]} of {T}'s {n_int} deposited internal waters found "
         f"({MS.pct(fl[0], n_int)}), not {f1[0]} (stored list {f0[0]}; caught if at least {100 * LEAK_MARK:.0f}% are found. This pass mark was set after the line's first run: "
         f"see the page's Limits)")
    print("ALL OK" if ok_all else "SOMETHING FAILED")
    sys.exit(0 if ok_all else 1)


# ----------------------------------------------------------------------------- page
def num(x):
    return f"{x:,}"


def both_of(t):
    return t["found"] + t["map_found"]


def up(r, v, w):
    return sum(d + m > 0 for d, m in r["variants"][v][w]["per structure"].values())


def render(J):
    names = [n for n, _, _ in RC.RUNS if n in J["runs"]]
    R = [J["runs"][n] for n in names]
    r0, n_all = R[0], sum(J["n_ref"].values())
    size = {s: cls(r0, "context", "as placed", s, col=0) for s in ("deposited", "map")}
    other = {s: cls(r0, "context", "as placed", s, WITH, 0) for s in ("deposited", "map")}
    assert all(cls(r, v, w, s, col=0) == size[s] for r in R for v in VARIANTS for w in WAYS for s in size), "the class is not the same in every run"
    gain = {v: {w: [r["variants"][v][w]["verdict"]["gain"] for r in R] for w in WAYS} for v in VARIANTS}
    kept = {w: [r["variants"]["context"][w]["verdict"]["kept"] for r in R] for w in WAYS}
    kg = {v: {w: [klass_gain(r, v, w) for r in R] for w in WAYS} for v in VARIANTS}
    need = [int(np.ceil((r["stored list"]["as placed"]["n_int"] + r["stored list"]["as placed"]["n_map"]) / 100)) for r in R]
    assert len(set(need)) == 1 and all(g == 0 for w in WAYS for g in gain["stored"][w])
    need = need[0]
    # every sentence below that makes a claim is guarded by the numbers it is made from
    assert not any(kept[w][0] for w in WAYS), "the variant is kept in the reported run: this page says it is not"
    assert not any(any(kept[w]) for w in WAYS), "the variant passes the rule in some run: the page's first sentence is wrong"
    assert all(g < need for w in WAYS for g in gain["context"][w])
    assert kg["context"]["as placed"][0] < J["gate"], "the gate for the first stage is met: the page says it is not"
    L = []
    A = L.append
    A("# Neighbouring waters as inputs of the second stage (not kept)\n")
    A(f"Giving the second stage the waters a first pass placed around each point does not find more waters. Deposited and map waters found change by "
      f"{MS.signed(gain['context']['as placed'])} as placed and {MS.signed(gain['context']['after the step'])} after the position step in the {['', 'one run', 'two runs', 'three runs'][len(R)]}; the rule fixed before the count "
      f"needs +{need}. The same inputs with their rows shuffled, which carry no information, change it by {MS.signed(gain['shuffled']['as placed'])} and "
      f"{MS.signed(gain['shuffled']['after the step'])}. The final list and the stored model are unchanged.\n")
    A("`python scripts/neighbours.py fit`, then `run`, writes this page; `check` is its self-check. The rule, the inputs and the controls were committed before any list was counted "
      "(commit 807793d, `.claude/goatedbackendloop/current.md`).\n")
    A("## The waters it was built for\n")
    A(f"The page of misses (`../misses/misses.md`) shows that waters with no N or O atom of the model within {MS.PARTNER_R} Å are found far less often than the rest, and that most of them "
      f"have another water within {MS.PARTNER_R} Å. There are {num(size['deposited'])} such deposited internal waters and {num(size['map'])} such map waters. The table counts how many of them "
      f"each list finds (a placed water within 1 Å), at the stored list's number of waters per structure ({num(n_all)} in all).\n")
    A("| Run | Counted | Deposited: stored list | new inputs | shuffled | Map: stored list | new inputs | shuffled |")
    A("|---|---|---|---|---|---|---|---|")
    for n, r in zip(names, R):
        for w in WAYS:
            A(f"| {n} | {w} | {cls(r, 'context', w, 'deposited', col=1)} | {cls(r, 'context', w, 'deposited')} | {cls(r, 'shuffled', w, 'deposited')} | "
              f"{cls(r, 'context', w, 'map', col=1)} | {cls(r, 'context', w, 'map')} | {cls(r, 'shuffled', w, 'map')} |")
    A("")
    A(f"Deposited and map waters of the class together: {MS.signed(kg['context']['as placed'])} as placed and {MS.signed(kg['context']['after the step'])} after the step with the new inputs; "
      f"{MS.signed(kg['shuffled']['as placed'])} and {MS.signed(kg['shuffled']['after the step'])} with the shuffled ones.\n")
    A("## The rule\n")
    A(f"A list is kept if, at the stored list's number of waters and against the stored list of the same run, deposited plus map waters found rise by at least {need} (1 point of both "
      f"sets together), at least four of the five structures rise, deposited waters found fall by no more than 1 point, map waters found do not fall, and the share of new waters on a "
      f"density peak falls by no more than 1 point. It has to pass twice in the reported run: with the lists as placed, and with both lists after the position step "
      f"(`recentre.py`, its one setting: R {RC.NEW[0]} Å, weights {RC.W_NAME[RC.NEW[1]]}).\n")
    A("| Run | Counted | Stored list: deposited + map found | New inputs | Structures up | Shuffled inputs | Structures up |")
    A("|---|---|---|---|---|---|---|")
    for n, r in zip(names, R):
        for w in WAYS:
            c, sh = r["variants"]["context"][w], r["variants"]["shuffled"][w]
            A(f"| {n} | {w} | {num(both_of(r['stored list'][w]))} | {num(both_of(c['tally']))} ({c['verdict']['gain']:+d}) | {up(r, 'context', w)} of 5 | "
              f"{num(both_of(sh['tally']))} ({sh['verdict']['gain']:+d}) | {up(r, 'shuffled', w)} of 5 |")
    A("")
    cg, sg = [g for w in WAYS for g in gain["context"][w]], [g for w in WAYS for g in gain["shuffled"][w]]
    diff = {w: [c - h for c, h in zip(gain["context"][w], gain["shuffled"][w])] for w in WAYS}
    assert all(g < 0 for g in cg) and max(abs(x) for w in WAYS for x in diff[w]) < need, "the next sentences are wrong"
    A(f"Not kept: no run passes, counted either way, and with the new inputs the count falls in every run ({min(cg):+d} to {max(cg):+d}). With the shuffled inputs, which hold no "
      f"information, it moves by {min(sg):+d} to {max(sg):+d}: eleven more columns and another fit shift the count that far on their own. Against the shuffled control of the same run the "
      f"new inputs change the count by {MS.signed(diff['as placed'])} as placed and {MS.signed(diff['after the step'])} after the step.\n")
    A("## Also counted\n")
    A("These were named before the count and are outside the rule.\n")
    THIRD = MS.PARTNERS[2]

    def cd(v, w, s, c):
        return [cls(r, v, w, s, c) - cls(r, v, w, s, c, 1) for r in R]
    third_n = cls(r0, "context", "as placed", "map", THIRD, 0)
    t0 = r0["stored list"]["as placed"]
    assert size["map"] + other["map"] + third_n == t0["n_map"] and size["deposited"] + other["deposited"] == t0["n_int"], "the classes do not add up to the sets"
    pays = sum(o + c < 0 for o, c in zip(cd("context", "as placed", "deposited", WITH), cd("context", "as placed", "deposited", WITHOUT)))
    A(f"- **The waters outside the class.** Deposited waters with an N or O atom within {MS.PARTNER_R} Å ({num(other['deposited'])}), found by the new inputs' list less by the stored list: "
      f"{MS.signed(cd('context', 'as placed', 'deposited', WITH))} as placed and {MS.signed(cd('context', 'after the step', 'deposited', WITH))} after the step, against "
      f"{MS.signed(cd('context', 'as placed', 'deposited', WITHOUT))} and {MS.signed(cd('context', 'after the step', 'deposited', WITHOUT))} for the class. As placed, the deposited waters lost "
      f"outside the class outnumber those gained in it in {pays} of the {len(R)} runs. Map waters with an N or O atom near ({num(other['map'])}): "
      f"{MS.signed(cd('context', 'as placed', 'map', WITH))} and {MS.signed(cd('context', 'after the step', 'map', WITH))}. Map waters with an atom of the model within 2.4 Å "
      f"({num(third_n)}; they are in neither class): {MS.signed(cd('context', 'as placed', 'map', THIRD))} and {MS.signed(cd('context', 'after the step', 'map', THIRD))}. With the shuffled "
      f"inputs, as placed: deposited {MS.signed(cd('shuffled', 'as placed', 'deposited', WITH))}, map {MS.signed(cd('shuffled', 'as placed', 'map', WITH))} and "
      f"{MS.signed(cd('shuffled', 'as placed', 'map', THIRD))}.")
    gl = {v: r0["variants"][v]["as placed"]["gained and lost"] for v in ("context", "shuffled")}
    same = {v: [r["variants"][v]["waters of the stored list"] for r in R] for v in ("context", "shuffled")}
    near = {v: [r["variants"][v]["waters of the stored list within"]["1.0"] for r in R] for v in ("context", "shuffled")}
    assert all(c < s_ for c, s_ in zip(same["context"], same["shuffled"])) and all(c < s_ for c, s_ in zip(near["context"], near["shuffled"]))
    A(f"- **The list moves and the count does not.** Of the {num(n_all)} waters of the stored list, {', '.join(num(x) for x in same['context'])} sit at the same grid point in the new inputs' "
      f"list ({MS.pct(same['context'][0], n_all)} in the reported run) and {', '.join(num(x) for x in near['context'])} have one of its waters within 1 Å ({MS.pct(near['context'][0], n_all)}). "
      f"For the shuffled inputs' list: {', '.join(num(x) for x in same['shuffled'])} ({MS.pct(same['shuffled'][0], n_all)}) and {', '.join(num(x) for x in near['shuffled'])} "
      f"({MS.pct(near['shuffled'][0], n_all)}). Reported run, as placed, waters found by one list and not the other (within 1 Å): new inputs, deposited {gl['context']['deposited'][0]} "
      f"gained and {gl['context']['deposited'][1]} lost, map {gl['context']['map'][0]} and {gl['context']['map'][1]}; shuffled inputs, deposited {gl['shuffled']['deposited'][0]} and "
      f"{gl['shuffled']['deposited'][1]}, map {gl['shuffled']['map'][0]} and {gl['shuffled']['map'][1]}.")
    ref = {w: r0["variants"]["context"][w].get("reference") for w in WAYS}
    if ref["as placed"] and ref["as placed"][0]:
        (b0, n0), (b1, n1) = ref["as placed"]
        (c0, m0), (c1, m1) = ref["after the step"]
        assert b1 / n1 <= b0 / n0 + 0.01 and c1 / m1 <= c0 / m0 + 0.01
        A(f"- **Against 9SMI, no gain.** 7R44's new waters with a water of 9SMI within 1 Å, reported run: {b0} of {num(n0)} comparable ({MS.pct(b0, n0)}) for the stored list and "
          f"{b1} of {num(n1)} ({MS.pct(b1, n1)}) with the new inputs as placed; {c0} of {num(m0)} ({MS.pct(c0, m0)}) and {c1} of {num(m1)} ({MS.pct(c1, m1)}) after the step.")
    f0 = r0["first pass"]
    cw = [r["class, deposited"] for r in R]
    assert not f0["shorter"] and all(c["waters"] == size["deposited"] for c in cw)
    A(f"- **The first pass.** Placed by p alone it finds {num(f0['found'])} of the {num(f0['n_int'])} deposited internal waters ({MS.pct(f0['found'], f0['n_int'])}) and "
      f"{num(f0['map_found'])} of the {num(f0['n_map'])} map waters at the same number of waters (reported run); the stored list finds "
      f"{num(r0['stored list']['as placed']['found'])} and {num(r0['stored list']['as placed']['map_found'])}. It does put waters next to the class's waters: of the "
      f"{size['deposited']} deposited ones, {', '.join(str(c['a first-pass water 2.4 to 3.5 Å away']) for c in cw)} have a first-pass water 2.4 to 3.5 Å away in the {len(R)} runs. "
      f"So the new inputs were not empty where those waters are.")
    A("")
    A("### By match radius\n")
    xs = list(r0["stored list"]["as placed"]["radii"]["found"])

    def sg(x):
        return f"{x:+d}" if x else "0"

    def rd(r, v, w):
        return [sum(r["variants"][v][w]["radii"]["found"][x]) - sum(r["stored list"][w]["radii"]["found"][x]) for x in xs]
    A("Deposited plus map waters with a placed water within each radius, the new inputs' list less the stored list (the shuffled inputs' list in brackets). The rule counts at 1.0 Å.\n")
    A("| Run | Counted | " + " | ".join(f"{x} Å" for x in xs) + " |")
    A("|---|---|" + "---|" * len(xs))
    for n, r in zip(names, R):
        for w in WAYS:
            A(f"| {n} | {w} | " + " | ".join(f"{sg(c)} ({sg(h)})" for c, h in zip(rd(r, "context", w), rd(r, "shuffled", w))) + " |")
    A("")
    allr = [x for r in R for w in WAYS for x in rd(r, "context", w)]
    half = [rd(r, "context", w)[xs.index("0.5")] for r in R for w in WAYS]
    far = [rd(r, "context", "after the step")[xs.index("1.5")] for r in R]
    assert all(x < 0 for x in half) and max(allr) < need, "the next sentence is wrong"
    assert all(rd(r, "context", w)[xs.index("1.0")] == r["variants"]["context"][w]["verdict"]["gain"] for r in R for w in WAYS)
    A(f"The change turns with the radius. Within 0.5 Å the new inputs' list finds fewer waters in every run, counted either way ({min(half):+d} to {max(half):+d}): it is less exact. "
      f"Within 1.5 Å after the step it finds {MS.signed(far)}. The largest gain at any radius, in any run, is {max(allr):+d}; the rule needs +{need}.\n")
    A("## What the second stage was given\n")
    A("A first pass of each structure: its p ≥ 0.5 points placed by p alone, 2.4 Å apart. The scores are the ones the stored second stage is trained and run on: for the held-out structure "
      "those of networks that did not see it, for a training structure those of networks that saw neither it nor the held-out one. So no first pass comes from a network that saw "
      "the structure it is made for, and nothing new had to be nested. Eleven inputs per p ≥ 0.5 point, from the first pass and the model's atoms without its waters:\n")
    for n, c in enumerate(J["inputs"], 1):
        A(f"{n}. {c}")
    A("")
    A("The fit is the stored second stage's (`ci_only.stage2_fit`: gradient boosting, five refits, the same seeds, target and settings) on the stored inputs plus these. No water of any "
      "structure is read for the inputs. The shuffled control permutes the rows of the eleven inputs within each structure, in training and in the held-out structure.\n")
    F = J["input facts"]
    cc, rows = F["correlation with the target"], F["rows"]
    shell, own = [cc[i] for i in (4, 5, 6, 7, 8)], [cc[i] for i in (0, 2, 9, 10)]
    assert F["largest distance to the nearest first-pass water"] < SHELLS[0][0] and max(abs(x) for x in shell) < min(abs(x) for x in own), "the next paragraph is wrong"
    A(f"Not all eleven are about a neighbour. Every p ≥ 0.5 point has a first-pass water within 2.4 Å (the largest distance is "
      f"{F['largest distance to the nearest first-pass water']:.2f} Å): the point is that water ({num(F['rows that are a first-pass water'])} of {num(rows)} rows) or is covered by it. "
      f"So inputs 1 and 3 describe the point's own first-pass water. The second nearest (inputs 2 and 4) is within 2.4 Å in {MS.pct(F['second nearest within 2.4 Å'], rows)} of rows, "
      f"2.4 to 3.5 Å away in {MS.pct(F['second nearest 2.4 to 3.5 Å'], rows)} and farther in {MS.pct(F['second nearest farther'], rows)}. Correlation with the fit's target: inputs 1 and 3 "
      f"{cc[0]:+.2f} and {cc[2]:+.2f}, the two protein inputs (10 and 11) {cc[9]:+.2f} and {cc[10]:+.2f}, the five inputs about the shells (5 to 9) no further from 0 than "
      f"{max(abs(x) for x in shell):.2f}; no shuffled column is above {F['largest correlation, shuffled']:.3f} ({F['run']}, {F['held out']} held out, the training rows). The eleven were tested "
      f"together: the result is about the bundle, and which of them the fit uses was not taken apart.\n")
    A("## Not run\n")
    A(f"- **The first stage retrained with first-pass waters among the atoms of its descriptor.** It was to run only if the new inputs raised the class's count as placed by {J['gate']} or "
      f"more in the reported run. They raise it by {kg['context']['as placed'][0]:+d}. It is a different test (the networks' inputs, not the order of their points) and stays open.")
    st = [sum(cls(r, "context", "as placed", s, col=1) for s in ("deposited", "map")) for r in R]
    assert max(abs(x) for x in kg["context"]["as placed"]) <= max(st) - min(st), "the class moved by more than the stored lists differ: the next bullet is wrong"
    A(f"- **The second stage with the point's two protein inputs alone** (the last two of the list). It was to run only if the list was kept or the class moved. The brief set no number for "
      f"\"moved\". The class's count changes by {MS.signed(kg['context']['as placed'])} as placed, and the stored lists of the {len(R)} runs themselves differ by {max(st) - min(st)} on it "
      f"({', '.join(str(x) for x in st)}): read here as not moved.")
    A("- An earlier test gave the first stage neighbouring waters as inputs and also gained nothing on Complex I (commit eb70401; it was counted on all waters, not on this class).\n")
    A("## Limits\n")
    A(f"- The first pass is placed by p alone and is weaker than the final list ({MS.pct(f0['found'], f0['n_int'])} of deposited internal waters against "
      f"{MS.pct(r0['stored list']['as placed']['found'], f0['n_int'])}). A first pass from the final list needs a second stage nested inside a second stage; that was not built.")
    A("- The eleven inputs were tested as one bundle. No input or group of inputs was tested alone.")
    A(f"- The shuffled control is one permutation per fit, so its range rests on {len(R)} fits; counted as placed and after the step they are the same fits, not twice as many. It also stays "
      f"nearer the stored list than the new inputs' list does ({MS.pct(same['shuffled'][0], n_all)} against {MS.pct(same['context'][0], n_all)} at the same grid point, reported run): "
      f"it shows what columns the fit hardly uses do to the count, not what a fit that leans on new columns does.")
    A("- The limits of the inputs (2.4, 3.5, 5.0 Å) are set by hand from hydrogen-bond distances and were not tuned. 3.5 and 5.0 Å are distances between points of the 0.5 Å grid, "
      "so for a first-pass water exactly at a limit rounding decides the side.")
    A(f"- Where the two nearest first-pass waters are equally far ({MS.pct(F['nearest two equally far'], rows)} of rows), the search tree decides whose p is given. A shell with no first-pass "
      f"water is coded as a highest p of 0.")
    A("- The class (no N or O atom within 3.5 Å) was defined on these five structures, on the page of misses, after that page's results were seen.")
    A("- The second stage's settings were not tuned again for the wider input.")
    A("- A training structure's first pass comes from networks trained on three structures, the held-out structure's from networks trained on four, as the stored second stage's own "
      "inputs do.")
    A("- \"After the step\" moves the whole placed list and then counts its first waters, as the page of the step does (`../recentre/recentre.md`).")
    A("- The brief said twelve inputs and listed eleven; the eleven listed were built.")
    A("- The rule compares each run with its own stored list; the three runs' stored lists differ by up to 26 deposited and 29 map waters.")
    tb = r0["stored list"]["as placed"]["found_by_structure"]["7R44"]
    assert 200 > tb[1] - tb[0]
    A(f"- The self-check's last line plants a leak (every first pass replaced by the structure's own waters) and asks that the count of 7R44 jumps. Its first pass mark, a rise of more than "
      f"200 waters, was a guess and could not be met: the stored list misses only {tb[1] - tb[0]} of 7R44's {tb[1]} deposited internal waters. The mark in use, at least "
      f"{100 * LEAK_MARK:.0f}% of the {tb[1]} found, was set after that first run, with the leak's size known. No number of this page depends on that line.")
    A("- One independent review recounted every count of the first version (commit cc33248) with its own code and refitted two fits; none differed. The counts added for it (the table by "
      "match radius, the waters outside the class, the lists compared within 1 Å, the facts about the inputs) and the reworded sentences were not reviewed again; where the review "
      "gave the same count itself (the new inputs' row of the table, the lists within 1 Å, the map waters in neither class, the class's first-pass neighbours) the two agree. The "
      "counts against 9SMI were not recounted by the review.")
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["fit", "run", "check"])
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--runs", type=int, nargs="*", default=[0, 1, 2])
    ap.add_argument("--target", default="7R44")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside")
    ap.add_argument("--out", default="results_cionly/neighbours")
    a = ap.parse_args()
    {"fit": cmd_fit, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
