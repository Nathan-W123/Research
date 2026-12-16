"""Neighbouring waters as an input: Model C = Model B's 75 inputs + 5 numbers about waters already placed.

Model B scores every point against the protein alone, so a water held in place by other waters
looks no better than the points around it. Here a point also sees the waters placed so far that
are at least 2.4 A away (anything closer would be the same water):

  n_hb      placed waters 2.4-3.2 A away (hydrogen-bond distance)
  n_far     placed waters 3.2-4.5 A away
  hb_fit    sum over placed waters of exp(-((d - 2.8) / 0.3)^2): how well the distances fit a hydrogen bond
  hb_fit_p  the same sum, each water weighted by the probability it was placed with
  d_near    distance to the nearest placed water, capped at 6 A

Where the placed waters come from (the "context"):

  P  two-pass     every water placed by a first-pass model (Model B, near-miss + hard negatives,
                  5-seed ensemble, p >= 0.5, 2.4 A apart). The first-pass model never trained on the
                  protein it places waters in: X-ray proteins use their held-out fold, Complex I the
                  leave-one-structure-out models (or the X-ray-only models in the ci_out test).
  S  sequential   only first-pass waters with a higher first-pass probability than the point itself,
                  i.e. the ones a one-at-a-time procedure would have placed before reaching it.
                  At test time waters are placed one at a time by Model C itself, starting from none.
  X  crystal      the protein's internal crystal waters. Training with these is "teacher forcing";
                  using them at test time is an oracle for this model, not a method.

Placement of the scored points (pipelines in the report):

  nms    the published rule on Model C's scores: highest point first, 2.4 A spacing
  seq    one water at a time, each placed water updating the inputs of the points around it
  swap   the published rule, then the swap step of joint.py (one placed water replaced by two)
  pswap  the same swap step with each of the two new waters scored by Model C with the other present

  python3 scripts/wctx.py build                          # point sets with the 5 extra inputs -> data/wctx/
  python3 scripts/wctx.py score --runs data/runs_wP --tag wP --ctx P     # two-pass scores of every candidate
  python3 scripts/wctx.py seq   --runs data/runs_wS --tag wS             # one-at-a-time placement
  python3 scripts/wctx.py missed                         # why crystal waters are missed -> results_wctx/why_missed.md
  python3 scripts/wctx.py swaptune                       # choose the swap step's setting on X-ray folds f0-f1
  python3 scripts/wctx.py bound                          # what separates the oracle (true neighbours) from the method
  python3 scripts/wctx.py report                         # -> results_wctx/
"""
import argparse
import glob
import json
import os
import pickle
import shutil
import sys
from multiprocessing import Pool
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import MATCH_R, mean_std  # noqa: E402
from followup import MIN_SEP, SPLIT_LABEL, ens_p, load_part, load_weights, margin, place, sig, tally, total  # noqa: E402
from joint import joint_place  # noqa: E402
from train import CI_IDS, SEEDS, inputs, load_points  # noqa: E402

CTX_NAMES = ["n_hb", "n_far", "hb_fit", "hb_fit_p", "d_near"]
HB_MAX, FAR_MAX, D_CAP = 3.2, 4.5, 6.0
HB_R0, HB_SD = 2.8, 0.3
N_BASE = 75  # Model B's inputs


# ----------------------------------------------------------------------------- the 5 inputs
def ctx_features(points, ctx_xyz, ctx_p, own_p=None):
    """own_p: when given, a context water counts only if its probability is above the point's own"""
    n = len(points)
    out = np.zeros((n, len(CTX_NAMES)), np.float32)
    out[:, 4] = D_CAP
    if n == 0 or len(ctx_xyz) == 0:
        return out
    sp = cKDTree(np.asarray(points, np.float64)).sparse_distance_matrix(
        cKDTree(np.asarray(ctx_xyz, np.float64)), D_CAP, output_type="coo_matrix")
    r, i, j = sp.data, sp.row, sp.col
    ok = r > MIN_SEP
    if own_p is not None:
        ok &= ctx_p[j] > own_p[i]
    r, i, j = r[ok], i[ok], j[ok]
    out[:, 0] = np.bincount(i[r < HB_MAX], minlength=n)
    out[:, 1] = np.bincount(i[(r >= HB_MAX) & (r < FAR_MAX)], minlength=n)
    g = np.exp(-((r - HB_R0) / HB_SD) ** 2)
    out[:, 2] = np.bincount(i, g, n)
    out[:, 3] = np.bincount(i, g * ctx_p[j], n)
    np.minimum.at(out[:, 4], i, r.astype(np.float32))
    return out


def base_ns(a):
    """what followup.load_part needs: the folds of the original runs, the score cache, the candidate files"""
    return SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)


def first_pass(a, tag, splits=tuple(SPLIT_LABEL), runs=None):
    """waters placed from the cached scores of `tag` (5-seed ensemble, p >= 0.5, 2.4 A apart), per split and protein"""
    f = os.path.join(a.work, f"placed_{tag}_{a.arch}.pkl")
    if os.path.exists(f):
        return pickle.load(open(f, "rb"))
    out = {}
    ns = base_ns(a)
    ns.runs = runs or ns.runs
    for split in splits:
        if not glob.glob(os.path.join(a.cache, f"{tag}_{a.arch}_{split}_*.npz")):
            continue  # a tag scored on some splits only (the strict check)
        out[split] = {}
        for c in load_part(ns, tag, a.arch, split):
            p = ens_p(c["m"])
            acc = place(c, p, nms=MIN_SEP)
            out[split][c["pid"]] = {"xyz": c["xyz"][acc], "p": p[acc].astype(np.float64)}
    os.makedirs(a.work, exist_ok=True)
    pickle.dump(out, open(f, "wb"))
    return out


def ctx_split(pid, ci_split):
    return ci_split if pid in CI_IDS else "xray_cv"


# ----------------------------------------------------------------------------- point sets
def cmd_build(a):
    S1 = first_pass(a, a.stage1)
    if a.xray_ctx:  # strict check: X-ray context from first-pass models that never saw Complex I
        tag, split, runs = a.xray_ctx.split(":")
        S1 = dict(S1, xray_cv=first_pass(a, tag, (split,), runs)[split])
    folds = json.load(open(os.path.join(a.base_runs, "folds.json")))
    held = {}  # protein -> fold of the first-pass model that never saw it
    for f in folds:
        for p in f["test"]:
            held[(f["split"], p)] = f["fold"]
    W = {}

    def own_p(pid, ci_split, Zb):
        key = (ctx_split(pid, ci_split), held[(ctx_split(pid, ci_split), pid)])
        if key not in W:
            W[key] = [load_weights(f"{a.base_runs}_{a.stage1}", key[0], key[1], a.arch, sd)[:3] for sd in SEEDS]
        return ens_p(np.stack([margin(Zb, *w) for w in W[key]]))

    for src, name in ((a.features, "orig"), (a.train_features, "gap")):
        if a.suffix and name == "orig":
            continue  # a variant of the training context only; test points stay as built
        for kind in a.kinds:
            for ci_split in (["ci_loso", "ci_out"] if name == "orig" and kind != "X" else ["ci_loso"]):
                dst = os.path.join(a.work, f"pts_{name}_{kind}{a.suffix}" + ("_ciout" if ci_split == "ci_out" else ""))
                os.makedirs(dst, exist_ok=True)
                n = 0
                for f in sorted(glob.glob(os.path.join(src, "*_points.npz"))):
                    d = np.load(f)
                    out = os.path.join(dst, os.path.basename(f))
                    if "X" not in d.files:
                        shutil.copy(f, out)
                        continue
                    pid = json.loads(str(d["meta"]))["pdb_id"]
                    phys = d["phys"][:, :5]
                    if kind == "X":
                        cx = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))["pos_xyz"]
                        ctx = ctx_features(d["xyz"], cx, np.ones(len(cx)))
                    else:
                        s = S1[ctx_split(pid, ci_split)][pid]
                        own = own_p(pid, ci_split, inputs(d["X"], phys, "B")) if kind == "S" else None
                        ctx = ctx_features(d["xyz"], s["xyz"], s["p"], own)
                    arrs = {k: d[k] for k in d.files}
                    arrs["phys"] = np.concatenate([phys, ctx], 1).astype(np.float32)
                    np.savez_compressed(out, **arrs)
                    n += len(ctx)
                print(f"{dst}: {n} points", flush=True)


# ----------------------------------------------------------------------------- two-pass scores
def cmd_score(a):
    """score every candidate of the held-out proteins with Model C; context = waters placed by --ctx-tag"""
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    folds = json.load(open(os.path.join(a.base_runs, "folds.json")))
    S1 = first_pass(a, a.ctx_tag) if a.ctx != "X" else None
    worst = 0.0
    for f in folds:
        out = os.path.join(a.cache, f"{a.tag}_{a.arch}_{f['split']}_{f['fold']}.npz")
        if os.path.exists(out) or f["split"] not in a.splits:
            continue
        Wt = [load_weights(a.runs, f["split"], f["fold"], a.arch, sd) for sd in SEEDS]
        if a.check_points:  # numpy forward pass against the saved Keras predictions on the model's own test points
            cp = a.check_points + ("_ciout" if f["split"] == "ci_out" and os.path.isdir(a.check_points + "_ciout") else "")
            pid, X, phys, _ = load_points(cp)
            te = np.isin(pid, f["test"])
            for mu, sd, W, p_saved in Wt:
                worst = max(worst, float(np.abs(sig(margin(inputs(X, phys, "B")[te], mu, sd, W)) - p_saved).max()))
        M, ns = [], []
        for pid in f["test"]:
            c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
            if a.ctx == "X":
                ctx = ctx_features(c["xyz"], c["pos_xyz"], np.ones(len(c["pos_xyz"])))
            else:
                s = S1[f["split"]][pid]
                ctx = ctx_features(c["xyz"], s["xyz"], s["p"])
            Z = np.concatenate([c["X"], c["phys"], ctx], 1)
            M.append(np.stack([margin(Z, mu, sd, W) for mu, sd, W, _ in Wt]))
            ns.append(len(Z))
        np.savez(out, m=np.concatenate(M, 1).astype(np.float32), pid=np.array(f["test"]), n=np.array(ns))
        print(f"{a.tag} {f['split']}/{f['fold']}: {sum(ns)} points", flush=True)
    if a.check_points:
        print(f"max |numpy forward pass - saved Keras test prediction| = {worst:.2e}")
        assert worst < 1e-4


# ----------------------------------------------------------------------------- one-at-a-time placement
def seq_place(xyz, Zb, models, t_min=0.05):
    """Place the best-scoring point, hide everything within 2.4 A of it, update the 5 inputs of the points
    within 6 A, re-score them, repeat. Returns the placed indices in order and each one's probability when placed."""
    n = len(xyz)
    ctx = np.zeros((n, len(CTX_NAMES)), np.float32)
    ctx[:, 4] = D_CAP

    def prob(idx):
        Z = np.concatenate([Zb[idx], ctx[idx]], 1)
        return np.mean([sig(margin(Z, *m).astype(np.float32)) for m in models], 0).astype(np.float32)

    q = np.concatenate([prob(slice(s, s + 200000)) for s in range(0, n, 200000)]) if n else np.zeros(0, np.float32)
    tree = cKDTree(xyz)
    order, score = [], []
    while n:
        i = int(np.argmax(q))
        pw = float(q[i])
        if pw < t_min:
            break
        order.append(i)
        score.append(pw)
        nb = np.array(tree.query_ball_point(xyz[i], D_CAP))
        d = np.linalg.norm(xyz[nb] - xyz[i], axis=1)
        q[nb[d <= MIN_SEP]] = -1.0
        on = (d > MIN_SEP) & (q[nb] >= 0)
        u, du = nb[on], d[on]
        if len(u):
            g = np.exp(-((du - HB_R0) / HB_SD) ** 2)
            ctx[u, 0] += du < HB_MAX
            ctx[u, 1] += (du >= HB_MAX) & (du < FAR_MAX)
            ctx[u, 2] += g
            ctx[u, 3] += g * pw
            ctx[u, 4] = np.minimum(ctx[u, 4], du)
            q[u] = prob(u)
    return np.array(order, int), np.array(score, np.float32)


def cmd_seq(a):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    folds = json.load(open(os.path.join(a.base_runs, "folds.json")))
    for split in a.splits:
        out = os.path.join(a.work, f"seq_{a.tag}_{a.arch}_{split}.pkl")
        if os.path.exists(out):
            continue
        res = {}
        for f in folds:
            if f["split"] != split:
                continue
            Wt = [load_weights(a.runs, split, f["fold"], a.arch, sd)[:3] for sd in SEEDS]
            for pid in f["test"]:
                c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
                xyz, Zb = c["xyz"].astype(np.float64), np.concatenate([c["X"], c["phys"]], 1)
                runs = [("ens", Wt)] + ([(f"s{sd}", [w]) for sd, w in zip(SEEDS, Wt)] if a.per_seed else [])
                res[pid] = {"fold": f["fold"]}
                for name, models in runs:
                    o, s = seq_place(xyz, Zb, models)
                    res[pid][name] = (o, s)
            print(f"{a.tag} seq {split}/{f['fold']} done", flush=True)
        pickle.dump(res, open(out, "wb"))


# ----------------------------------------------------------------------------- swap step scored by Model C
def ctx_local(pts, wat, wat_p):
    """the 5 inputs of a few points given a few waters (dense version of ctx_features)"""
    out = np.zeros((len(pts), len(CTX_NAMES)), np.float32)
    out[:, 4] = D_CAP
    if len(pts) == 0 or len(wat) == 0:
        return out
    d = np.linalg.norm(pts[:, None, :] - wat[None, :, :], axis=2)
    ok = (d > MIN_SEP) & (d <= D_CAP)
    g = np.where(ok, np.exp(-((d - HB_R0) / HB_SD) ** 2), 0.0)
    out[:, 0] = (ok & (d < HB_MAX)).sum(1)
    out[:, 1] = (ok & (d >= HB_MAX) & (d < FAR_MAX)).sum(1)
    out[:, 2] = g.sum(1)
    out[:, 3] = (g * wat_p[None, :]).sum(1)
    out[:, 4] = np.where(ok, d, D_CAP).min(1)
    return out


def pair_place(xyz, Zb, models, q, t=0.5, t_swap=0.9, t_low=0.2, k_max=120, stats=None):
    """Greedy placement on Model C's scores q, then swaps of one placed water for two, each of the two scored by
    Model C with the other one present (so two waters at hydrogen-bond distance can support each other, which no
    single-point score can show while a placed water sits between them).

    A placed water v is replaced by the pair (a, b) it alone was blocking when
        p(a | waters, b) + p(b | waters, a) - p(v | waters) > t_swap     and both are >= t.
    Returns the placed indices and the score each was placed with."""
    V = np.flatnonzero(q >= t_low)
    if len(V) == 0:
        return V, np.zeros(0, np.float32)
    X, ZV = np.asarray(xyz[V], np.float64), Zb[V]
    sc = q[V].astype(np.float64)  # the score a point is (or would be) placed with
    tree = cKDTree(X)
    inS = np.zeros(len(V), bool)
    cnt = np.zeros(len(V), np.int32)

    def nb(v):
        return np.array(tree.query_ball_point(X[v], MIN_SEP))

    def add(v):
        inS[v] = True
        cnt[nb(v)] += 1

    def prob(idx, ctx):
        Z = np.concatenate([ZV[idx], ctx], 1)
        return np.mean([sig(margin(Z, *m).astype(np.float32)) for m in models], 0).astype(np.float64)

    for v in np.argsort(-sc, kind="stable"):
        if sc[v] < t:
            break
        if cnt[v] == 0:
            add(v)
    n_swap = 0
    queue = list(np.flatnonzero(inS)[np.argsort(sc[inS])])
    while queue:
        v = queue.pop()
        if not inS[v]:
            continue
        N = nb(v)
        U = N[(cnt[N] == 1) & ~inS[N]]
        if len(U) < 2:
            continue
        U = U[np.argsort(-sc[U], kind="stable")[:k_max]]
        D = np.linalg.norm(X[U][:, None, :] - X[U][None, :, :], axis=2)
        ii, jj = np.nonzero(np.triu(D > MIN_SEP, 1))
        if len(ii) == 0:
            continue
        near = np.array(tree.query_ball_point(X[v], D_CAP + MIN_SEP))
        P = near[inS[near] & (near != v)]
        base = ctx_local(X[U], X[P], sc[P])
        d = D[ii, jj]
        g = np.exp(-((d - HB_R0) / HB_SD) ** 2)
        extra = np.stack([d < HB_MAX, (d >= HB_MAX) & (d < FAR_MAX), g, g], 1).astype(np.float32)  # the partner counts as a sure water

        def with_partner(idx):
            c = base[idx].copy()
            c[:, :4] += extra
            c[:, 4] = np.minimum(c[:, 4], d)
            return prob(U[idx], c)

        qa, qb = with_partner(ii), with_partner(jj)
        qv = float(prob(np.array([v]), ctx_local(X[[v]], X[P], sc[P]))[0])
        tot = np.where((qa >= t) & (qb >= t), qa + qb, -np.inf)
        k = int(np.argmax(tot))
        if not tot[k] - qv > t_swap:
            continue
        inS[v] = False
        cnt[N] -= 1
        for u, s_new in ((U[ii[k]], qa[k]), (U[jj[k]], qb[k])):
            sc[u] = s_new
            add(u)
        n_swap += 1
        for u in N[np.argsort(-sc[N], kind="stable")]:  # anything v was blocking that is now free
            if cnt[u] == 0 and sc[u] >= t:
                add(u)
        nr = np.array(tree.query_ball_point(X[v], 2 * MIN_SEP + 1e-6))
        queue.extend(nr[inS[nr]].tolist())
    if stats is not None:
        stats["swaps"] = stats.get("swaps", 0) + n_swap
    return V[inS], sc[inS].astype(np.float32)


def cmd_selfcheck(a):
    """the 5 inputs against a brute-force loop, one-at-a-time placement replayed from scratch, the swap step's invariants"""
    rng = np.random.default_rng(0)
    c = np.load(os.path.join(a.features, f"{a.pid}_candidates.npz"))
    xyz = c["xyz"].astype(np.float64)
    ctx_xyz, ctx_p = xyz[rng.choice(len(xyz), 60, replace=False)], rng.uniform(0.5, 1, 60)
    pts = xyz[rng.choice(len(xyz), 300, replace=False)]
    own = rng.uniform(0.3, 1, 300)
    for o in (None, own):
        fast = ctx_features(pts, ctx_xyz, ctx_p, o)
        slow = np.zeros_like(fast)
        for k, x in enumerate(pts):
            d = np.linalg.norm(ctx_xyz - x, axis=1)
            m = (d > MIN_SEP) & (d <= D_CAP) & (True if o is None else ctx_p > o[k])
            g = np.exp(-((d[m] - HB_R0) / HB_SD) ** 2)
            slow[k] = [(d[m] < HB_MAX).sum(), ((d[m] >= HB_MAX) & (d[m] < FAR_MAX)).sum(), g.sum(), (g * ctx_p[m]).sum(),
                       d[m].min() if m.any() else D_CAP]
        assert np.abs(fast - slow).max() < 1e-4, np.abs(fast - slow).max()
    assert np.abs(ctx_local(pts, ctx_xyz, ctx_p) - ctx_features(pts, ctx_xyz, ctx_p)).max() < 1e-4
    print("5 inputs: vectorised = brute force = dense version")
    Zb = np.concatenate([c["X"], c["phys"]], 1)
    mu, sd = np.concatenate([Zb.mean(0), [0.5, 1, 0.4, 0.4, 4]]), np.concatenate([Zb.std(0) + 1e-6, [1, 1, 1, 1, 1]])
    W = [(rng.normal(0, 0.3, (N_BASE + 5, 4)), np.zeros(4)), (rng.normal(0, 1.5, (4, 2)), np.zeros(2))]
    order, score = seq_place(xyz, Zb, [(mu, sd, W)])
    assert len(order) > 5 and len(set(order)) == len(order)
    worst = 0.0
    for k, i in enumerate(order):  # what each water saw when it was placed, recomputed from the waters before it
        f = ctx_features(xyz[[i]], xyz[order[:k]], score[:k].astype(np.float64))
        worst = max(worst, abs(float(sig(margin(np.concatenate([Zb[[i]], f], 1), mu, sd, W))[0]) - float(score[k])))
        if k:
            assert np.linalg.norm(xyz[order[:k]] - xyz[i], axis=1).min() > MIN_SEP
    assert worst < 1e-4, worst
    print(f"one-at-a-time placement: {len(order)} waters, every score reproduced from the waters placed before it "
          f"(max difference {worst:.1e}); none within {MIN_SEP} A of another")
    # swap step: spacing kept, nothing placeable left out, summed value never below the usual placement
    q = sig(margin(np.concatenate([Zb, np.zeros((len(Zb), 5))], 1), mu, sd, W).astype(np.float32)).astype(np.float32)
    for t, ts in ((0.5, None), (0.5, 0.98), (0.8, 0.9)):
        st = {}
        g = place({"xyz": xyz}, q, t=t, nms=MIN_SEP)
        j = joint_place(xyz, q, t, t_swap=ts, stats=st)
        assert (q[j] >= t).all() and len(set(j.tolist())) == len(j)
        assert len(j) < 2 or cKDTree(xyz[j]).query(xyz[j], k=2)[0][:, 1].min() > MIN_SEP
        free = np.flatnonzero(q >= t)
        assert (cKDTree(xyz[j]).query(xyz[free])[0] <= MIN_SEP).all()
        assert (q[j] - t).sum() >= (q[g] - t).sum() - 1e-6
        print(f"swap step t={t} setting={ts}: {len(g)} -> {len(j)} waters, {st}; spacing kept, nothing placeable left out, "
              f"value {float((q[g] - t).sum()):.2f} -> {float((q[j] - t).sum()):.2f}")
    st = {}
    j, sj = pair_place(xyz, Zb, [(mu, sd, W)], q, t=0.5, t_swap=0.9, stats=st)
    assert len(set(j.tolist())) == len(j) and (sj >= 0.5).all() and cKDTree(xyz[j]).query(xyz[j], k=2)[0][:, 1].min() > MIN_SEP
    assert (cKDTree(xyz[j]).query(xyz[np.flatnonzero(q >= 0.5)])[0] <= MIN_SEP).all()
    print(f"swap step scored by the model: {len(j)} waters, {st}; spacing kept, every placed score >= 0.5, nothing placeable left out")


# ----------------------------------------------------------------------------- report
_PARTS, _PIPES = {}, {}


def part(a, tag, split):
    """candidates and cached scores of one split (kept in memory: the report asks for them many times)"""
    if (tag, split) not in _PARTS:
        _PARTS[(tag, split)] = load_part(base_ns(a), tag, a.arch, split)
    return _PARTS[(tag, split)]


def seed_p(c, which):
    return ens_p(c["m"]) if which == "ens" else sig(c["m"][SEEDS.index(int(which[1:]))].astype(np.float32)).astype(np.float32)


def accepted(a, kind, tag, split, which="ens"):
    """per protein: candidate dict, accepted indices, the score each is accepted with.
    kind 'nms': greedy 2.4 A placement from cached scores; kind 'seq': one-at-a-time result."""
    prots = part(a, a.ref if kind == "seq" else tag, split)
    if kind == "seq":
        R = pickle.load(open(os.path.join(a.work, f"seq_{tag}_{a.arch}_{split}.pkl"), "rb"))
    out = []
    for c in prots:
        if kind == "seq":
            o, s = R[c["pid"]][which]
            out.append((c, o, np.minimum.accumulate(s) if len(s) else s))  # placed only while every earlier score >= t
        else:
            p = seed_p(c, which)
            acc = place(c, p, t=0.05, nms=MIN_SEP)
            out.append((c, acc, p[acc]))
    return out


def _swap(job):
    xyz, p, t, t_swap = job
    return joint_place(xyz, p, t, t_swap=t_swap)


def _pswap(job):
    f, models, q, t, t_swap = job
    c = np.load(f)
    return pair_place(c["xyz"].astype(np.float64), np.concatenate([c["X"], c["phys"]], 1), models, q, t, t_swap)


C_RUNS = {"wP": "data/runs_wP", "wP2": "data/runs_wP", "wXp": "data/runs_wX", "wXp2": "data/runs_wX", "wPx": "data/runs_wPx"}  # models behind each score tag
_W = {}


def c_models(a, tag, split, fold, which):
    key = (tag, split, fold)
    if key not in _W:
        os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
        _W[key] = [load_weights(C_RUNS[tag], split, fold, a.arch, sd)[:3] for sd in SEEDS]
    return _W[key] if which == "ens" else [_W[key][SEEDS.index(int(which[1:]))]]


def pipe(a, kind, tag, split, which="ens"):
    """a pipeline as a function: threshold -> [(candidates, placed indices, their scores)].
    'nms' and 'seq' place the same waters at every threshold and only cut the list, so one list serves all thresholds.
    'swap' (greedy placement, then the swap step of joint.py) has to be placed again at each threshold."""
    key = (kind, tag, split, which, {"swap": a.t_swap, "pswap": a.t_pswap}.get(kind))
    if key in _PIPES:
        return _PIPES[key]
    if kind == "pswap":
        prots = part(a, tag, split)
        ps = [seed_p(c, which) for c in prots]
        cache, t_swap = {}, a.t_pswap

        def f(t):
            t = round(float(t), 4)
            if t not in cache:
                jobs = [(os.path.join(a.features, f"{c['pid']}_candidates.npz"), c_models(a, tag, split, c["fold"], which), p, t, t_swap)
                        for c, p in zip(prots, ps)]
                with Pool(a.workers) as pool:
                    R = pool.map(_pswap, jobs, chunksize=1)
                cache[t] = [(c, acc, s) for c, (acc, s) in zip(prots, R)]
            return cache[t]
    elif kind != "swap":
        A = accepted(a, kind, tag, split, which)
        f = lambda t: A  # noqa: E731
    else:
        prots = part(a, tag, split)
        ps = [seed_p(c, which) for c in prots]
        cache, t_swap = {}, a.t_swap

        def f(t):
            t = round(float(t), 4)
            if t not in cache:
                with Pool(a.workers) as pool:
                    accs = pool.map(_swap, [(c["xyz"], p, t, t_swap) for c, p in zip(prots, ps)], chunksize=4)
                cache[t] = [(c, acc, p[acc]) for c, p, acc in zip(prots, ps, accs)]
            return cache[t]
    _PIPES[key] = f
    return f


def at(A, t, folds=None):
    return total([tally(c, acc[s >= t]) for c, acc, s in A if folds is None or c["fold"] in folds])


def curve(A, folds=None):
    """recovery and false waters per 100 crystal waters at every threshold"""
    sc, fl, rs, n_pos = [], [], [], 0
    for c, acc, s in A:
        if folds is not None and c["fold"] not in folds:
            continue
        n_pos += len(c["pos"])
        if len(acc) == 0:
            continue
        xa = c["xyz"][acc]
        sc.append(s)
        fl.append(cKDTree(c["water"]).query(xa)[0] > MATCH_R)
        if len(c["pos"]):
            d, i = cKDTree(xa).query(c["pos"])
            rs.append(s[i[d <= MATCH_R]])
    sc, fl, rs = np.concatenate(sc), np.concatenate(fl), np.sort(np.concatenate(rs))
    o = np.argsort(-sc, kind="stable")
    t = sc[o]
    return {"t": t, "recovered_pct": 100 * (len(rs) - np.searchsorted(rs, t, side="left")) / n_pos,
            "false_per_100": 100 * np.cumsum(fl[o]) / n_pos}


def t_at_false(cv, false_per_100):
    """threshold at which the pipeline has placed this many false waters (lowest threshold if it never does)"""
    k = np.searchsorted(cv["false_per_100"], false_per_100, side="right") - 1
    return float(cv["t"][max(k, 0)])


def by_neighbours(A, t, folds=None):
    """% of internal crystal waters recovered within 1 A, by number of other crystal waters within 3.5 A (0, 1, 2+)"""
    hit, grp = [], []
    for c, acc, s in A:
        if len(c["pos"]) == 0 or (folds is not None and c["fold"] not in folds):
            continue
        acc = acc[s >= t]
        d = cKDTree(c["xyz"][acc]).query(c["pos"])[0] if len(acc) else np.full(len(c["pos"]), np.inf)
        nb = np.array([len(x) - 1 for x in cKDTree(c["water"]).query_ball_point(c["pos"], 3.5)])
        hit.append(d <= MATCH_R)
        grp.append(np.minimum(nb, 2))
    hit, grp = np.concatenate(hit), np.concatenate(grp)
    return [100 * float(hit[grp == k].mean()) for k in range(3)]


def paired(A, t, R, folds=None, n_boot=2000):
    """recovery minus the reference's (R, at p >= 0.5), protein by protein: the difference in points, a 95% interval
    from resampling proteins, and how many proteins gain / lose a water"""
    rows = [(c["pid"], tally(c, acc[s >= t]), tally(cr, ar[sr >= 0.5]))
            for (c, acc, s), (cr, ar, sr) in zip(A, R) if folds is None or c["fold"] in folds]
    assert all(c["pid"] == cr["pid"] for (c, _, _), (cr, _, _) in zip(A, R))
    d = np.array([x["rec"] - y["rec"] for _, x, y in rows], float)
    n = np.array([x["n_pos"] for _, x, _ in rows], float)
    rng = np.random.default_rng(0)
    k = rng.integers(0, len(d), (n_boot, len(d)))
    b = 100 * d[k].sum(1) / np.maximum(n[k].sum(1), 1)
    out = {"delta": 100 * d.sum() / n.sum(), "delta_ci95": [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))],
           "proteins_up_down": [int((d > 0).sum()), int((d < 0).sum())]}
    if len(rows) <= 6:
        out["delta_by_protein"] = {pid: 100 * (x["rec"] - y["rec"]) / max(x["n_pos"], 1) for pid, x, y in rows}
    return out


def grid_curve(P, grid, folds=None):
    """the same curve for a pipeline that is placed again at each threshold"""
    grid = sorted(grid, reverse=True)
    rows = [at(P(t), t, folds) for t in grid]
    return {"t": np.array(grid), "recovered_pct": np.array([r["recovered_pct"] for r in rows]),
            "false_per_100": np.array([r["false_per_100"] for r in rows])}


def t_match(P, false_per_100, folds=None, steps=8):
    """threshold (by bisection) at which such a pipeline places at most this many false waters"""
    f = lambda t: at(P(t), t, folds)["false_per_100"]  # noqa: E731
    lo, hi = (0.5, 0.995) if f(0.5) > false_per_100 else (0.2, 0.5)
    for _ in range(steps):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > false_per_100 else (lo, mid)
    return hi


# ----------------------------------------------------------------------------- diagnostics
MISSED = [("rec", "recovered (placed water within 1 Å)"),
          ("site_low", "missed: no point within 1 Å scores p ≥ 0.5"),
          ("blocked", "missed: a point within 1 Å scores p ≥ 0.5, but a placed water within 2.4 Å blocks it"),
          ("by_true", "… the blocking water sits on another crystal water"),
          ("by_between", "… the blocking water has two crystal waters within 2 Å and none within 1 Å (it sits between two)"),
          ("by_other", "… the blocking water is displaced from this one, or false")]


def cmd_missed(a):
    """every internal crystal water: recovered, never scored as a water, or scored as one and then blocked"""
    os.makedirs(a.out, exist_ok=True)
    res = {}
    for split in ("xray_cv", "ci_out", "ci_loso"):
        C = {k: np.zeros(3, int) for k in ["n"] + [k for k, _ in MISSED]}
        for c in part(a, a.ref, split):
            if len(c["pos"]) == 0:
                continue
            p, xyz = ens_p(c["m"]), c["xyz"]
            acc = place(c, p, nms=MIN_SEP)
            ta, tw = cKDTree(xyz[acc]), cKDTree(c["water"])
            grp = np.minimum(np.array([len(x) - 1 for x in tw.query_ball_point(c["pos"], 3.5)]), 2)
            d_acc = ta.query(c["pos"])[0]
            n1 = np.array([len(x) for x in tw.query_ball_point(xyz[acc], MATCH_R)])
            n2 = np.array([len(x) for x in tw.query_ball_point(xyz[acc], 2.0)])
            near = cKDTree(xyz).query_ball_point(c["pos"], MATCH_R)
            for i in range(len(c["pos"])):
                g = grp[i]
                C["n"][g] += 1
                if d_acc[i] <= MATCH_R:
                    C["rec"][g] += 1
                    continue
                idx = np.array(near[i], int)
                good = idx[p[idx] >= 0.5] if len(idx) else idx
                if len(good) == 0:
                    C["site_low"][g] += 1
                    continue
                dd, jj = ta.query(xyz[good])
                assert (dd <= MIN_SEP).all()  # a point scoring >= 0.5 with no placed water within 2.4 A would itself be placed
                C["blocked"][g] += 1
                j = jj[np.argmax(p[good])]  # the placed water that blocks the site's best point
                C["by_true" if n1[j] >= 1 else "by_between" if n2[j] >= 2 else "by_other"][g] += 1
        res[split] = {k: v.tolist() for k, v in C.items()}
    json.dump(res, open(os.path.join(a.out, "why_missed.json"), "w"), indent=1)
    L = ["### Why internal crystal waters are missed (Model B, near-miss + hard negatives, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing)\n",
         "% of internal crystal waters, by the number of other crystal waters within 3.5 Å (0 / 1 / 2+).\n",
         "| | " + " | ".join(SPLIT_LABEL[s] for s in res) + " |", "|---|" + "---|" * len(res),
         "| internal crystal waters | " + " | ".join(" / ".join(str(x) for x in r["n"]) for r in res.values()) + " |"]
    for k, label in MISSED:
        L.append(f"| {label} | " + " | ".join(" / ".join(f"{100 * x / max(n, 1):.1f}" for x, n in zip(r[k], r["n"]))
                                              for r in res.values()) + " |")
    open(os.path.join(a.out, "why_missed.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


BOUND = [("crystal", "all internal crystal waters, exact positions (the oracle)"),
         ("found_exact", "only the crystal waters the first pass found, exact positions"),
         ("found_placed", "the same waters, at the positions the first pass placed them"),
         ("crystal_false", "all internal crystal waters + the first pass's false waters"),
         ("placed", "everything the first pass placed (the two-pass method)")]


def cmd_bound(a):
    """What separates the oracle from the method: the model trained on crystal-water context is given
    crystal waters with one fault of the first-pass placement at a time (missing waters, position error, false waters)."""
    os.makedirs(a.out, exist_ok=True)
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    S1 = first_pass(a, a.stage1)
    res = {}
    for split in SPLIT_LABEL:
        prots = part(a, a.ref, split)
        G = pipe(a, "nms", a.ref, split)
        cv, W, A = curve(G(0.5)), {}, {k: [] for k, _ in BOUND}
        for c in prots:
            if c["fold"] not in W:
                W[c["fold"]] = [load_weights(a.bound_runs, split, c["fold"], a.arch, sd)[:3] for sd in SEEDS]
            f = np.load(os.path.join(a.features, f"{c['pid']}_candidates.npz"))
            Zb, pl = np.concatenate([f["X"], f["phys"]], 1), S1[split][c["pid"]]
            one = lambda x: np.ones(len(x))  # noqa: E731
            if len(pl["xyz"]) and len(c["pos"]):
                d, k = cKDTree(pl["xyz"]).query(c["pos"])
                found, at_placed = c["pos"][d <= MATCH_R], pl["xyz"][np.unique(k[d <= MATCH_R])]
            else:
                found = at_placed = np.zeros((0, 3))
            false = pl["xyz"][cKDTree(c["water"]).query(pl["xyz"])[0] > MATCH_R] if len(pl["xyz"]) else np.zeros((0, 3))
            ctxs = {"crystal": (c["pos"], one(c["pos"])), "found_exact": (found, one(found)), "found_placed": (at_placed, one(at_placed)),
                    "crystal_false": (np.concatenate([c["pos"], false]), one(c["pos"]) if not len(false) else np.ones(len(c["pos"]) + len(false))),
                    "placed": (pl["xyz"], pl["p"])}
            for k_, (cx, cp) in ctxs.items():
                Z = np.concatenate([Zb, ctx_features(c["xyz"], cx, cp)], 1)
                q = ens_p(np.stack([margin(Z, *w) for w in W[c["fold"]]]))
                acc = place(c, q, t=0.05, nms=MIN_SEP)
                A[k_].append((c, acc, q[acc]))
        res[split] = {}
        rt = at(G(0.5), 0.5)
        for k_, _ in BOUND:
            m = at(A[k_], 0.5)
            ts = t_at_false(curve(A[k_]), rt["false_per_100"])  # as in the report: same false count as the reference at p >= 0.5
            mm = at(A[k_], ts)
            res[split][k_] = {"recovered_pct": m["recovered_pct"], "false_per_100": m["false_per_100"],
                              "gain": m["recovered_pct"] - float(np.interp(m["false_per_100"], cv["false_per_100"], cv["recovered_pct"])),
                              "rec_by_neighbours": by_neighbours(A[k_], 0.5),
                              "at_ref_false": {"t": ts, "recovered_pct": mm["recovered_pct"], "false_per_100": mm["false_per_100"],
                                               "delta": mm["recovered_pct"] - rt["recovered_pct"],
                                               "rec_by_neighbours": by_neighbours(A[k_], ts)}}
        print(split, {k_: round(v["at_ref_false"]["delta"], 1) for k_, v in res[split].items()}, flush=True)
    json.dump(res, open(os.path.join(a.out, "upper_bound.json"), "w"), indent=1)
    L = ["### What separates the oracle from the method\n",
         "Model C trained on crystal-water context, scored with different sets of neighbouring waters as input "
         "(5-seed ensemble, 2.4 Å spacing). Each cell: points of recovery gained over the reference at the same number of "
         "false waters (the measure of wctx.md); % recovered there; of waters with 2+ water neighbours. "
         "This model never saw a wrong neighbour in training, so part of its loss with faulty neighbours is that mismatch.\n",
         "| neighbouring waters given to the model | " + " | ".join(SPLIT_LABEL[s_] for s_ in res) + " |", "|---|" + "---|" * len(res)]
    for k_, label in BOUND:
        L.append(f"| {label} | " + " | ".join(f"{r[k_]['at_ref_false']['delta']:+.1f}; {r[k_]['at_ref_false']['recovered_pct']:.1f}%; "
                                              f"{r[k_]['at_ref_false']['rec_by_neighbours'][2]:.0f}%" for r in res.values()) + " |")
    open(os.path.join(a.out, "upper_bound.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


SWAP_TRY = [0.9, 0.95, 0.98, 0.99, 0.995]
PSWAP_TRY = [0.8, 0.9, 0.95, 0.98]


def cmd_swaptune(a):
    """the swap step's one setting, tried on X-ray folds f0-f1 only (the other folds and Complex I are not looked at)"""
    os.makedirs(a.out, exist_ok=True)
    fl = ("f0", "f1")
    G = pipe(a, "nms", a.ref, "xray_cv")
    cv = curve(G(0.5), fl)

    def row(P, t, **kw):
        m = at(P(t), t, fl)
        return dict(kw, t=t, rec=m["recovered_pct"], false=m["false_per_100"], nb=by_neighbours(P(t), t, fl),
                    gain=m["recovered_pct"] - float(np.interp(m["false_per_100"], cv["false_per_100"], cv["recovered_pct"])))

    rows = []
    for t in (0.5, 0.7):
        rows.append(row(G, t, scores=a.ref, step="none", setting=None))
        a.t_swap = None  # no setting: the placed set with the largest summed p - t that the local search finds
        rows.append(row(pipe(a, "swap", a.ref, "xray_cv"), t, scores=a.ref, step="swap, no setting (largest summed p − t)", setting=None))
        for ts in SWAP_TRY:
            a.t_swap = ts
            rows.append(row(pipe(a, "swap", a.ref, "xray_cv"), t, scores=a.ref, step="swap", setting=ts))
    for tag in a.pswap_tags:  # the swap step scored by Model C, on Model C's two-pass scores
        if not have(a, "nms", tag, "xray_cv"):
            continue
        for t in (0.5, 0.7):
            rows.append(row(pipe(a, "nms", tag, "xray_cv"), t, scores=tag, step="none", setting=None))
            for ts in PSWAP_TRY:
                a.t_pswap = ts
                rows.append(row(pipe(a, "pswap", tag, "xray_cv"), t, scores=tag, step="swap scored by Model C", setting=ts))
    mean_gain = {}
    for r in rows:
        if r["setting"] is not None:
            mean_gain.setdefault((r["scores"], r["step"], r["setting"]), []).append(r["gain"])
    mean_gain = {k: float(np.mean(v)) for k, v in mean_gain.items()}
    best = {}
    for (sc, st, ts), g in mean_gain.items():
        if (sc, st) not in best or g > mean_gain[(sc, st, best[(sc, st)])]:
            best[(sc, st)] = ts
    json.dump({"rows": rows, "chosen": [{"scores": k[0], "step": k[1], "setting": v, "mean_gain": mean_gain[(k[0], k[1], v)]}
                                        for k, v in best.items()]}, open(os.path.join(a.out, "swap_tune.json"), "w"), indent=1)
    name = {a.ref: "Model B (near-miss + hard)", "wP": "Model C, two-pass", "wXp": "Model C trained on crystal-water context, two-pass"}
    L = ["### Choosing the swap step's setting (X-ray folds f0-f1 only)\n",
         "A placed water is replaced by two points it alone was blocking when p_a + p_b − p_placed is above the setting. "
         "\"Scored by Model C\": each of the two new waters is scored with the other one present. "
         "Gain is against Model B without a swap step at the same false count.\n",
         "| scores | swap step | setting | threshold | % recovered | false per 100 | gain (points) | recovered with 0 / 1 / 2+ water neighbours |",
         "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {name.get(r['scores'], r['scores'])} | {r['step']} | {'' if r['setting'] is None else r['setting']} | p ≥ {r['t']} | "
                 f"{r['rec']:.1f} | {r['false']:.1f} | {r['gain']:+.1f} | " + " / ".join(f"{x:.0f}" for x in r["nb"]) + " |")
    L.append("")
    for (sc, st), ts in best.items():
        L.append(f"- {name.get(sc, sc)}, {st}: best setting {ts} (mean gain over the two thresholds {mean_gain[(sc, st, ts)]:+.2f} points)")
    open(os.path.join(a.out, "swap_tune.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


PIPES = [  # name, kind, tag, label
    ("ref", "nms", None, "Model B, near-miss + hard negatives (best so far)"),
    ("ctl", "nms", "gap", "Model B, same training points as C (control)"),
    ("wP", "nms", "wP", "Model C, two-pass"),
    ("wP2", "nms", "wP2", "Model C, two-pass, repeated once"),
    ("wS", "seq", "wS", "Model C, one water at a time"),
    ("wXp", "nms", "wXp", "Model C trained on crystal-water context, two-pass"),
    ("wXp2", "nms", "wXp2", "Model C trained on crystal-water context, repeated once"),
    ("wXp3", "nms", "wXp3", "Model C trained on crystal-water context, repeated twice"),
    ("wXs", "seq", "wXs", "Model C trained on crystal-water context, one water at a time"),
    ("wXo", "nms", "wXo", "Oracle: crystal waters as context at test time"),
    ("wPx", "nms", "wPx", "Strict check: Model C, two-pass, training context from X-ray-only first-pass models"),
    ("wPx2", "nms", "wPx2", "Strict check: the same, repeated once"),
    ("jref", "swap", None, "Model B + swap step"),
    ("jctl", "swap", "gap", "Model B (control) + swap step"),
    ("jwP", "swap", "wP", "Model C, two-pass + swap step"),
    ("jwP2", "swap", "wP2", "Model C, two-pass, repeated once + swap step"),
    ("kwP", "pswap", "wP", "Model C, two-pass + swap step scored by Model C"),
]
SWAP_GRID = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98]
PARTS = [("xray_cv", None, "X-ray, 5-fold by protein"), ("xray_cv", ("f0", "f1"), "X-ray folds f0-f1 (used to choose)"),
         ("xray_cv", ("f2", "f3", "f4"), "X-ray folds f2-f4"), ("ci_out", None, "Complex I, trained on X-ray only"),
         ("ci_loso", None, "Complex I, leave-one-structure-out")]


def have(a, kind, tag, split):
    if kind == "swap" and tag not in a.swap_on:
        return False
    if kind == "pswap" and not os.path.isdir(C_RUNS.get(tag, "")):
        return False
    if kind == "seq":
        return os.path.exists(os.path.join(a.work, f"seq_{tag}_{a.arch}_{split}.pkl"))
    return len(glob.glob(os.path.join(a.cache, f"{tag}_{a.arch}_{split}_*.npz"))) > 0


def cmd_report(a):
    os.makedirs(a.out, exist_ok=True)
    res, curves = {}, {}
    last = None
    for split, fl, label in PARTS:
        if split != last:  # scores and placements of the previous split are no longer needed: free the memory
            _PARTS.clear()
            _PIPES.clear()
            last = split
        key = split if fl is None else f"{split}:{'-'.join(fl)}"
        r = res[key] = {"label": label}
        ref = None
        for name, kind, tag, plabel in PIPES:
            tag = tag or a.ref
            if not have(a, kind, tag, split):
                continue
            P = pipe(a, kind, tag, split)
            A = P(0.5)
            cv = grid_curve(P, SWAP_GRID, fl) if kind in ("swap", "pswap") else curve(A, fl)
            t = at(A, 0.5, fl)
            row = {"label": plabel, "recovered_pct": t["recovered_pct"], "false_per_100": t["false_per_100"], "placed": t["placed"],
                   "rec_by_neighbours": by_neighbours(A, 0.5, fl)}
            if name == "ref":
                ref = (cv, t, A)
            rc, rt = ref[:2]
            ok = t["false_per_100"] <= rc["false_per_100"][-1]
            row["gain"] = t["recovered_pct"] - float(np.interp(t["false_per_100"], rc["false_per_100"], rc["recovered_pct"])) if ok else None
            # same number of false waters as the reference places at p >= 0.5
            ts = t_match(P, rt["false_per_100"], fl) if kind in ("swap", "pswap") else t_at_false(cv, rt["false_per_100"])
            m = at(P(ts), ts, fl)
            row["at_ref_false"] = {"t": ts, "recovered_pct": m["recovered_pct"], "false_per_100": m["false_per_100"],
                                   "rec_by_neighbours": by_neighbours(P(ts), ts, fl)}
            row["at_ref_false"].update(paired(P(ts), ts, ref[2], fl))
            if fl is None and kind != "seq" or (fl is None and a.per_seed and kind == "seq"):
                rows = []
                for sd in SEEDS:
                    ts_ = at(pipe(a, kind, tag, split, f"s{sd}")(0.5), 0.5)
                    rows.append({k: ts_[k] for k in ("recovered_pct", "false_per_100")})
                row["per_seed"] = mean_std(rows, ["recovered_pct", "false_per_100"])
            r[name] = row
            if fl is None:
                k = np.unique(np.linspace(0, len(cv["t"]) - 1, 400).astype(int))
                curves[(split, name)] = cv
                row["curve"] = {q: cv[q][k].tolist() for q in ("t", "recovered_pct", "false_per_100")}
            print(f"{label:38s} {plabel:52s} rec {t['recovered_pct']:5.1f}%  false/100 {t['false_per_100']:6.1f}  "
                  f"gain {row['gain'] if row['gain'] is None else round(row['gain'], 1)}  at ref false: "
                  f"{m['recovered_pct']:5.1f}%  0/1/2+ nb: " + " / ".join(f"{x:.0f}" for x in row["at_ref_false"]["rec_by_neighbours"]),
                  flush=True)
    json.dump(res, open(os.path.join(a.out, "wctx.json"), "w"), indent=1, default=float)
    write_md(a, res)
    plot(a, res)


def write_md(a, res):
    L = ["### Neighbouring waters as an input (4-2 network, 5-seed ensemble, waters at least 2.4 Å apart)\n",
         "Recovered = internal crystal water with a placed water within 1 Å. False = placed water with no crystal water "
         "within 1 Å, per 100 internal crystal waters. Gain = recovery above the reference with only its threshold changed "
         "to give the same false count. The last three columns are at the threshold where the pipeline places as many "
         "false waters as the reference does at p ≥ 0.5.\n",
         "| split | pipeline | % recovered at p ≥ 0.5 | false per 100 | gain (points) | % recovered at the reference's false count | "
         "difference from the reference (X-ray: 95% interval from resampling proteins; proteins better / worse) | "
         "of which waters with 0 / 1 / 2+ water neighbours | per seed: % recovered; false per 100 |",
         "|---|---|---|---|---|---|---|---|---|"]
    for key, r in res.items():
        for name, row in r.items():
            if name == "label":
                continue
            ps, af = row.get("per_seed"), row["at_ref_false"]
            L.append(f"| {r['label']} | {row['label']} | {row['recovered_pct']:.1f} | {row['false_per_100']:.0f} | "
                     + ("" if row["gain"] is None else f"{row['gain']:+.1f}") + f" | {row['at_ref_false']['recovered_pct']:.1f} | "
                     + ("" if name == "ref" else f"{af['delta']:+.1f} (per structure: "
                        + ", ".join(f"{x:+.1f}" for x in af["delta_by_protein"].values()) + ") " if "delta_by_protein" in af else
                        f"{af['delta']:+.1f} ({af['delta_ci95'][0]:+.1f} to {af['delta_ci95'][1]:+.1f}; "
                        f"{af['proteins_up_down'][0]} / {af['proteins_up_down'][1]}) ") + "| "
                     + " / ".join(f"{x:.0f}" for x in row["at_ref_false"]["rec_by_neighbours"]) + " | "
                     + ("" if not ps else f"{ps['recovered_pct'][0]:.1f} ± {ps['recovered_pct'][1]:.1f}; "
                        f"{ps['false_per_100'][0]:.0f} ± {ps['false_per_100'][1]:.0f}") + " |")
    open(os.path.join(a.out, "wctx.md"), "w").write("\n".join(L) + "\n")


def cmd_plot(a):
    """table and figure again from the saved numbers"""
    res = json.load(open(os.path.join(a.out, "wctx.json")))
    write_md(a, res)
    plot(a, res)


PLOT = [("ctl", "Model B retrained (control)"), ("wP", "Model C, two-pass"), ("wP2", "Model C, two-pass, repeated once"),
        ("wS", "Model C, one water at a time"), ("wXp", "Model C trained on crystal-water context"),
        ("jref", "Model B + swap step"), ("jwP2", "Model C (repeated once) + swap step"),
        ("kwP", "Model C + swap step scored by Model C"), ("wXo", "Oracle: true neighbouring waters as input")]
BLUE, GREY, INK = "#257de0", "#8a8a8a", "#191919"


def plot(a, res):
    """difference in recovery from the reference at the same number of false waters, one row per pipeline"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rows = [(n, lab) for n, lab in PLOT if all(n in res[sp] for sp in SPLIT_LABEL)]
    fig, axs = plt.subplots(1, 3, figsize=(13, 0.44 * len(rows) + 2.1), sharey=True, sharex=True)
    short = {"xray_cv": "X-ray (line: 95% interval)", "ci_out": "Complex I, held out (ticks: 5 structures)",
             "ci_loso": "Complex I, leave-one-out (ticks: 5 structures)"}
    for ax, split in zip(axs, SPLIT_LABEL):
        r = res[split]
        for y, (name, lab) in enumerate(rows):
            af = r[name]["at_ref_false"]
            col = GREY if name in ("ctl", "wXo") else BLUE
            if "delta_by_protein" in af:  # five structures: show each one instead of an interval
                ax.plot(list(af["delta_by_protein"].values()), [y] * len(af["delta_by_protein"]), "|", ms=9, mew=1.5, color=col, alpha=0.7)
            else:
                ax.plot(af["delta_ci95"], [y, y], color=col, lw=2, solid_capstyle="round")
            ax.plot(af["delta"], y, "o", ms=7, color=col, mec="white", mew=1.5, zorder=5)
            ax.annotate(f"{af['delta']:+.1f}", (af["delta"], y), xytext=(0, 9), textcoords="offset points", ha="center", fontsize=8, color=INK)
        ax.axvline(0, color=INK, lw=1)
        ax.set_title(short[split], fontsize=9.5, loc="left")
        ax.set_ylim(len(rows) - 0.5, -0.7)
        ax.grid(axis="x", color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
    axs[0].set_yticks(range(len(rows)))
    axs[0].set_yticklabels([lab for _, lab in rows], fontsize=9)
    axs[1].set_xlabel("points of recovery gained over the best pipeline so far, at the same number of false waters")
    fig.suptitle("Neighbouring waters as an input, and a swap step in placement: change in recovery", fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "wctx_gain.png"), dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["build", "score", "seq", "report", "selfcheck", "missed", "swaptune", "bound", "plot"])
    ap.add_argument("--pid", default="9WQW", help="selfcheck: protein to use")
    ap.add_argument("--base-runs", default="data/runs", help="original runs: folds.json; first-pass models are <base-runs>_<stage1>")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--train-features", default="data/features_gap")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--work", default="data/wctx")
    ap.add_argument("--stage1", default="shellhn", help="tag of the first-pass model")
    ap.add_argument("--ref", default="shellhn", help="tag of the pipeline to beat")
    ap.add_argument("--kinds", nargs="*", default=["P", "S", "X"])
    ap.add_argument("--runs", help="Model C runs (train.py output)")
    ap.add_argument("--tag")
    ap.add_argument("--ctx", choices=["P", "X"], default="P")
    ap.add_argument("--ctx-tag", default="shellhn", help="tag whose placed waters are the context (two-pass)")
    ap.add_argument("--check-points", help="the model's own test point set, to check the numpy forward pass")
    ap.add_argument("--per-seed", action="store_true")
    ap.add_argument("--splits", nargs="*", default=list(SPLIT_LABEL))
    ap.add_argument("--xray-ctx", help="build: TAG:SPLIT:RUNS of another first-pass model for the X-ray proteins")
    ap.add_argument("--suffix", default="", help="build: name suffix for a variant of the training point set")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--out", default="results_wctx")
    ap.add_argument("--t-swap", type=float, default=0.98, help="swap step: replace one water by two only if p_a + p_b - p_placed > this")
    ap.add_argument("--t-pswap", type=float, default=0.98, help="the same setting for the swap step scored by Model C")
    ap.add_argument("--pswap-tags", nargs="*", default=["wP", "wXp"], help="swaptune: Model C score tags to try that swap step on")
    ap.add_argument("--swap-on", nargs="*", default=["shellhn", "gap", "wP", "wP2"], help="report: tags to also place with the swap step")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--bound-runs", default="data/runs_wX", help="bound: Model C trained on crystal-water context")
    a = ap.parse_args()
    {"build": cmd_build, "score": cmd_score, "seq": cmd_seq, "report": cmd_report, "selfcheck": cmd_selfcheck,
     "missed": cmd_missed, "swaptune": cmd_swaptune, "bound": cmd_bound, "plot": cmd_plot}[a.cmd](a)
