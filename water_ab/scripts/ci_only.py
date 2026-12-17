#!/usr/bin/env python3
"""Complex I only: the water network trained on four Complex I structures and tested on the fifth.

No X-ray protein enters training (train.py, split ci_only). A placed water is not called "false" when the
deposited model has no water there: the 2.4 A cryo-EM models are incomplete. Each placed water is put in one class:

  deposited     within 1 A of a water of the structure's own deposited model
  beside        1 - 2.4 A from a deposited water (too close to be a second water: a position miss)
  new, density  further away, and on a peak of the structure's own cryo-EM map that no deposited water explains.
                The map of the held-out structure is never used in training, so this is independent evidence.
  new, other    further away, no peak, but another Complex I structure models a water there (carried over by local
                superposition). NOT independent for a Complex-I-only model: those structures are its training set.
  new, none     further away, neither

and two recall numbers are given: deposited internal waters found, and "map waters" found (peaks of the own map
with no deposited water within 2.4 A, internal, 2.4 A apart: waters the map shows and the model lacks).

  evidence   everything that does not depend on a network -> <work>/evidence.npz
  build      training sets with labels cleaned by evidence, one per held-out structure -> <work>/<variant>/<held-out>/
  score      candidate points of each held-out structure scored by a runs folder -> <work>/scores/<name>.npz
  tally      the classes above for scored models and stored lists -> <work>/tally_<tag>.json and a table
  selfcheck  leak rule, label builder and tally on made-up and broken inputs
"""
import argparse
import json
import os
import sys
import zlib

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mapcheck as MC  # noqa: E402
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R, nms_accept  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, margin, sig  # noqa: E402
from train import CI_IDS, SEEDS, inputs  # noqa: E402

N_POOL = 60000   # isolated cavity points per structure behind the chance levels (as mapcheck.py)
T_MIN = 0.05     # placed lists are kept down to this probability, so that two lists can be cut to the same length
R_CLEAN = 1.2    # an "empty" training point this close to evidence of a water is not kept as empty (lower end of the near-miss range)
NEG_EXCL = 3.0   # random empty points lie at least this far from every water (build_features.py --neg-excl)
SHELL = (1.2, 2.4)  # near-miss range (build_hardneg.py --shell)
VARIANTS = {"v1": "empty points replaced where another training structure models a water or the own map has a free peak",
            "v2": "v1, and the waters of the other training structures added as waters",
            "v3": "v2, and the map waters of the own map added as waters"}
K_WATER, K_CARRIED, K_MAP, K_RANDOM, K_NEAR = 0, 1, 2, 10, 12  # `kind` of a training point


# ----------------------------------------------------------------------------- evidence that needs no network
def load_cand(features, pid):
    c = np.load(os.path.join(features, f"{pid}_candidates.npz"))
    xyz, water = c["xyz"].astype(np.float64), c["water_xyz"].astype(np.float64)
    return {"pid": pid, "xyz": xyz, "water": water, "pos": c["pos_xyz"].astype(np.float64), "dw": cKDTree(water).query(xyz)[0]}


def cmd_evidence(a):
    X = XS.Complexes(a.ci_dir)
    out, own_h, rnd_h = {}, {}, {}
    for pid in CI_IDS:
        cd = load_cand(a.features, pid)
        d = MC.Density(pid, X.S[pid], cd["xyz"], cd["water"], a.maps)
        iso = np.flatnonzero(cd["dw"] > MIN_SEP)
        pool = np.sort(np.random.default_rng(zlib.crc32((pid + "pool").encode())).choice(iso, min(N_POOL, len(iso)), replace=False))
        out[f"{pid}|peak_pos"], out[f"{pid}|peak_h"], out[f"{pid}|peak_own"] = d.pos, d.height, d.own
        out[f"{pid}|heavy"], out[f"{pid}|pool"] = d.heavy, pool
        own_h[pid], rnd_h[pid] = d.best(cd["pos"], False), d.best(cd["xyz"][pool], True)
        for b in CI_IDS:
            if b != pid:
                ok, _, _, xb, _ = XS.carry(X.S[b], X.S[pid], X.map[(b, pid)], X.S[b]["water"], X.tree[b])
                out[f"{pid}|from_{b}"] = xb[ok]
        print(pid, len(d.pos), "peaks,", int((~d.own).sum()), "free;", {b: len(out[f"{pid}|from_{b}"]) for b in CI_IDS if b != pid}, flush=True)
    # peak height that best separates own waters from random isolated cavity points, pooled over the maps (as mapcheck.py)
    sep = {t: 100 * (np.mean(np.concatenate(list(own_h.values())) >= t) - np.mean(np.concatenate(list(rnd_h.values())) >= t)) for t in MC.H_GRID}
    h_min = max(MC.H_GRID, key=lambda t: sep[t])
    print("own waters minus random points on a peak, by height:", {f"{k:g}": round(v, 1) for k, v in sep.items()}, "-> height", h_min)
    out["h_min"] = np.array(h_min)
    os.makedirs(a.work, exist_ok=True)
    np.savez_compressed(os.path.join(a.work, "evidence.npz"), **out)
    print("wrote", os.path.join(a.work, "evidence.npz"))


class Evidence:
    def __init__(self, work, features):
        z = np.load(os.path.join(work, "evidence.npz"))
        self.h_min = float(z["h_min"])
        self.cand = {p: load_cand(features, p) for p in CI_IDS}
        self.S = {}
        for p in CI_IDS:
            free = ~z[f"{p}|peak_own"]
            pos, h = z[f"{p}|peak_pos"][free], z[f"{p}|peak_h"][free]
            cd = self.cand[p]
            s = {"peak_pos": pos, "peak_h": h, "peak_tree": cKDTree(pos), "heavy_tree": cKDTree(z[f"{p}|heavy"]), "pool": z[f"{p}|pool"],
                 "carried": {b: z[f"{p}|from_{b}"] for b in CI_IDS if b != p}}
            # map waters: free peaks >= h_min with no deposited water within 2.4 A, highest first, 2.4 A apart, internal
            idx = np.flatnonzero(h >= self.h_min)
            idx = idx[cKDTree(cd["water"]).query(pos[idx])[0] > MIN_SEP]
            idx = idx[np.argsort(-h[idx], kind="stable")]
            mw = pos[idx][greedy(pos[idx], np.arange(len(idx)), MIN_SEP)] if len(idx) else np.zeros((0, 3))
            s["map_waters"] = mw[cKDTree(cd["xyz"]).query(mw)[0] <= XS.G_INT] if len(mw) else mw
            self.S[p] = s

    def peak(self, pid, pts, r=MATCH_R):
        """height of the highest free peak within r of each point (-1 if none)"""
        s = self.S[pid]
        return np.array([s["peak_h"][j].max() if len(j) else -1.0 for j in s["peak_tree"].query_ball_point(pts, r)]) if len(pts) else np.zeros(0)

    def other(self, pid, pts, sources=None, r=MATCH_R):
        """does one of `sources` (default: all four other structures) model a water within r of the point, once carried over?"""
        hit = np.zeros(len(pts), bool)
        for b, x in self.S[pid]["carried"].items():
            if (sources is None or b in sources) and len(x) and len(pts):
                hit |= cKDTree(x).query(pts)[0] <= r
        return hit

    def sites(self, pid, sources):
        """evidence of a water in `pid` beyond its deposited model, from `sources` and the own map only:
        carried waters of the sources and free peaks >= h_min (may lie near deposited waters or each other)"""
        s = self.S[pid]
        car = [s["carried"][b] for b in sources if b != pid]
        return np.vstack(car + [s["peak_pos"][s["peak_h"] >= self.h_min]])


# ----------------------------------------------------------------------------- label variants
def added_sites(E, s, src, with_map):
    """evidence sites of structure s that become waters: waters of the training structures `src` carried into s (and,
    with_map, the map waters of s), internal, more than 2.4 A from every deposited water of s and from each other.
    Returns the candidate-point index of each site and its kind."""
    cd, S = E.cand[s], E.S[s]
    xs = [S["carried"][b] for b in XS.SOURCES[s] if b in src] + ([S["map_waters"]] if with_map else [])
    kinds = np.concatenate([np.full(len(x), K_MAP if (with_map and i == len(xs) - 1) else K_CARRIED) for i, x in enumerate(xs)]) if xs else np.zeros(0, int)
    x = np.vstack(xs) if xs else np.zeros((0, 3))
    if not len(x):
        return np.zeros(0, int), np.zeros(0, int)
    dg, ig = cKDTree(cd["xyz"]).query(x)
    ok = (dg <= XS.G_INT) & (cKDTree(cd["water"]).query(x)[0] > MIN_SEP)
    x, kinds, ig = x[ok], kinds[ok], ig[ok]
    keep = greedy(x, np.arange(len(x)), MIN_SEP) if len(x) else np.zeros(0, int)
    ig, kinds = ig[keep], kinds[keep]
    _, first = np.unique(ig, return_index=True)  # two sites on one grid point: keep the first
    first = np.sort(first)
    return ig[first], kinds[first]


def build_one(E, base, cand, s, src, variant, rng):
    """the training points of structure s for a fold whose training structures are src + [s]"""
    cd = E.cand[s]
    xyz = cd["xyz"]
    y, hard = base["y"], base["hard"]
    di, ci = cKDTree(xyz).query(base["xyz"].astype(np.float64))
    neg = np.flatnonzero(y == 0)
    assert di[neg].max() < 1e-3  # every empty point is a candidate grid point
    ev = E.sites(s, src)
    d_ev = cKDTree(ev).query(xyz)[0] if len(ev) else np.full(len(xyz), np.inf)
    add_i, add_k = added_sites(E, s, src, variant == "v3") if variant in ("v2", "v3") else (np.zeros(0, int), np.zeros(0, int))
    d_add = cKDTree(xyz[add_i]).query(xyz)[0] if len(add_i) else np.full(len(xyz), np.inf)
    free = np.ones(len(xyz), bool)
    free[ci[neg]] = False
    free[add_i] = False
    clean = (d_ev >= R_CLEAN) & (d_add >= R_CLEAN)
    pools = {K_RANDOM: (cd["dw"] >= NEG_EXCL) & (d_add >= NEG_EXCL) & clean,
             K_NEAR: (((cd["dw"] >= SHELL[0]) & (cd["dw"] <= SHELL[1])) | ((d_add >= SHELL[0]) & (d_add <= SHELL[1]))) & (cd["dw"] >= SHELL[0]) & clean}
    kind = np.where(y == 1, K_WATER, np.where(hard == 2, K_NEAR, K_RANDOM))
    idx = np.where(y == 1, -1, ci)  # candidate index of each empty point (-1: a deposited water, features kept as stored)
    # an empty point is replaced when it lies on evidence of a water, or (random ones) within 3 A of an added water
    bad = neg[~clean[ci[neg]] | ((kind[neg] == K_RANDOM) & (d_add[ci[neg]] < NEG_EXCL))]
    n_pos, n_neg = int((y == 1).sum()), len(neg)
    extra = int(round(len(add_i) * n_neg / n_pos))
    n_near = int(round(extra * (hard == 2).sum() / n_neg))
    want = {K_RANDOM: int((kind[bad] == K_RANDOM).sum()) + extra - n_near, K_NEAR: int((kind[bad] == K_NEAR).sum()) + n_near}
    drawn = {}
    for k in (K_NEAR, K_RANDOM):
        pool = np.flatnonzero(pools[k] & free)
        drawn[k] = rng.choice(pool, min(want[k], len(pool)), replace=False)
        free[drawn[k]] = False
    keep = np.ones(len(y), bool)
    keep[bad] = False
    new_i = np.concatenate([add_i, drawn[K_NEAR], drawn[K_RANDOM]])
    new_k = np.concatenate([add_k, np.full(len(drawn[K_NEAR]), K_NEAR), np.full(len(drawn[K_RANDOM]), K_RANDOM)])
    out = {"X": np.vstack([base["X"][keep], cand["X"][new_i]]), "phys": np.vstack([base["phys"][keep], cand["phys"][new_i]]),
           "xyz": np.vstack([base["xyz"][keep], cand["xyz"][new_i]]).astype(np.float32),
           "y": np.concatenate([y[keep], (new_k < K_RANDOM).astype(np.int8)]).astype(np.int8),
           "kind": np.concatenate([kind[keep], new_k]), "cand": np.concatenate([idx[keep], new_i])}
    out["hard"] = np.where(out["kind"] == K_NEAR, 2, 0).astype(np.int8)
    stat = {"waters": n_pos, "empty": n_neg, "empty_replaced": int(len(bad)), "waters_added_carried": int((add_k == K_CARRIED).sum()),
            "waters_added_map": int((add_k == K_MAP).sum()), "empty_added": extra, "short": int(sum(want.values()) - len(drawn[K_NEAR]) - len(drawn[K_RANDOM]))}
    return out, stat


def cmd_build(a, E=None, variants=None, out_root=None, quiet=False):
    E = E or Evidence(a.work, a.features)
    stats = {}
    for variant in variants or a.variants:
        for T in CI_IDS:
            train = [s for s in CI_IDS if s != T]
            dst = os.path.join(out_root or a.work, variant, T)
            os.makedirs(dst, exist_ok=True)
            for s in train:
                src = [b for b in train if b != s]
                assert T not in src and T != s
                base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
                cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
                rng = np.random.default_rng(zlib.crc32(f"{variant}{T}{s}".encode()))
                out, stat = build_one(E, base, {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}, s, src, variant, rng)
                meta = {**json.loads(str(base["meta"])), "variant": variant, "held_out": T, "sources": src, **stat}
                np.savez_compressed(os.path.join(dst, f"{s}_points.npz"), meta=json.dumps(meta), **out)
                stats[f"{variant}|{T}|{s}"] = stat
        if not quiet:
            tot = {k: sum(v[k] for n, v in stats.items() if n.startswith(variant + "|")) for k in next(iter(stats.values()))}
            print(variant, "(20 structure x fold sets):", tot, flush=True)
    return stats


# ----------------------------------------------------------------------------- scores and placement
def model(runs, split, fold, which, arch, seed):
    import keras
    base = os.path.join(runs, split, fold, f"{which}_{arch}_s{seed}")
    d = np.load(base + ".npz")
    return d, [l.get_weights() for l in keras.models.load_model(base + ".keras").layers]


def cmd_score(a):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    os.makedirs(os.path.join(a.work, "scores"), exist_ok=True)
    folds = [f for f in json.load(open(os.path.join(a.runs, "folds.json"))) if f["split"] == a.split]
    for which in a.inputs:
        for arch in a.archs:
            out, worst = {}, 0.0
            for f in folds:
                (pid,) = f["test"]
                assert pid not in f["train"]
                c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
                Z, M = inputs(c["X"], c["phys"], which), []
                tp = np.load(os.path.join(a.features, f"{pid}_points.npz"))
                Zp = inputs(tp["X"], tp["phys"], which)
                for seed in SEEDS:
                    d, W = model(a.runs, a.split, f["fold"], which, arch, seed)
                    if "train_pids" in d.files:  # leak rule, from what the training run itself recorded
                        assert pid not in set(d["train_pids"]) and set(d["train_pids"]) <= set(f["train"])
                    worst = max(worst, float(np.abs(sig(margin(Zp, d["mu"], d["sd"], W)) - d["p"]).max()))  # this forward pass against the saved Keras one
                    M.append(margin(Z, d["mu"], d["sd"], W))
                out[pid] = np.stack(M).astype(np.float32)
            assert worst < 1e-4, worst
            np.savez(os.path.join(a.work, "scores", f"{a.name}_{which}_{arch}.npz"), **out)
            print(f"{a.name} {which} {arch}: scored", {p: m.shape[1] for p, m in out.items()}, f"(forward pass within {worst:.1e} of the saved predictions)", flush=True)


def placed_list(xyz, p):
    """reference placement: highest probability first, 2.4 A apart, kept down to T_MIN. Returns indices and scores, best first."""
    acc = nms_accept(xyz, p, t_min=T_MIN, r=MIN_SEP)
    return acc, p[acc]


def cut(L, t=None, n=None):
    idx, s = L
    return idx[s >= t] if n is None else idx[:n]


# ----------------------------------------------------------------------------- tally
def tally(E, pid, idx, sources=None):
    """the classes of the module text for the placed waters `idx` (indices of candidate points) of structure pid"""
    cd, s = E.cand[pid], E.S[pid]
    xa = cd["xyz"][idx]
    k = XS.klass(cd["dw"][idx])
    pk, ot = E.peak(pid, xa) >= E.h_min, E.other(pid, xa, sources)
    new = k == 2
    t = cKDTree(xa) if len(xa) else None
    near = lambda x: int((t.query(x)[0] <= MATCH_R).sum()) if t is not None and len(x) else 0  # noqa: E731
    px = cd["xyz"][s["pool"]]
    pool_d, pool_pk, pool_ot = s["heavy_tree"].query(px)[0], E.peak(pid, px) >= E.h_min, E.other(pid, px, sources)
    da = s["heavy_tree"].query(xa[new])[0] if new.any() else np.zeros(0)
    chance = lambda hit, pool_hit: MC.matched_rate(MC.cells(da, hit), MC.cells(pool_d, pool_hit)) if new.any() else float("nan")  # noqa: E731
    return {"placed": int(len(idx)), "n_int": int(len(cd["pos"])), "found": near(cd["pos"]), "n_map": int(len(s["map_waters"])), "map_found": near(s["map_waters"]),
            "deposited": int((k == 0).sum()), "beside": int((k == 1).sum()), "new": int(new.sum()),
            "new_density": int((new & pk).sum()), "new_other": int((new & ~pk & ot).sum()), "new_none": int((new & ~pk & ~ot).sum()),
            "new_other_any": int((new & ot).sum()), "chance_density": chance(pk[new], pool_pk), "chance_other": chance(ot[new], pool_ot)}


SUMS = ("placed", "n_int", "found", "n_map", "map_found", "deposited", "beside", "new", "new_density", "new_other", "new_none", "new_other_any")


def total(by):
    out = {k: int(sum(r[k] for r in by.values())) for k in SUMS}
    w = np.array([r["new"] for r in by.values()], float)
    for k in ("chance_density", "chance_other"):
        v = np.array([r[k] for r in by.values()])
        ok = ~np.isnan(v) & (w > 0)
        out[k] = float((v[ok] * w[ok]).sum() / w[ok].sum()) if ok.any() else float("nan")
    return out


def line(name, r):
    pc = lambda x, n: f"{100 * x / n:5.1f}%" if n else "    –"  # noqa: E731
    return (f"| {name} | {r['placed']:,} | {pc(r['found'], r['n_int'])} | {pc(r['map_found'], r['n_map'])} | {pc(r['deposited'], r['placed'])} | {pc(r['beside'], r['placed'])} | "
            f"{r['new']:,} | {pc(r['new_density'], r['new'])} ({100 * r['chance_density']:.1f}%) | {pc(r['new_other_any'], r['new'])} ({100 * r['chance_other']:.1f}%) | {pc(r['new_none'], r['new'])} |")


HEAD = ("| model | placed | deposited internal waters found | map waters found | on a deposited water | beside one | new | new: on a density peak (chance) | "
        "new: other structure models a water (chance) | new: neither |\n|---|---|---|---|---|---|---|---|---|---|")


def lists_from_scores(E, path):
    z = np.load(path)
    return {p: placed_list(E.cand[p]["xyz"], ens_p(z[p])) for p in z.files}


def lists_from_followup(E, cache, tag, arch, split):
    """the X-ray-trained reference models' stored scores (followup.py score)"""
    out = {}
    for fold in (["all"] if split == "ci_out" else CI_IDS):
        d = np.load(os.path.join(cache, f"{tag}_{arch}_{split}_{fold}.npz"))
        off, m = np.concatenate([[0], np.cumsum(d["n"])]), d["m"]
        for i, p in enumerate(d["pid"]):
            out[str(p)] = placed_list(E.cand[str(p)]["xyz"], ens_p(m[:, off[i]:off[i + 1]]))
    return out


def lists_from_place(path, key):
    """a stored placed list (rescore.py): every water of it was placed at p >= 0.5; its own score orders it"""
    z, out = np.load(path), {}
    for p in CI_IDS:
        i, s = z[f"{key}|ens|{p}|i"], z[f"{key}|ens|{p}|s"]
        o = np.argsort(-s, kind="stable")
        out[p] = (i[o], np.ones(len(o)))
    return out


def cmd_tally(a):
    E = Evidence(a.work, a.features)
    L = {}
    for spec in a.models:  # label=kind:args
        label, src = spec.split("=", 1)
        kind, arg = src.split(":", 1)
        if kind == "scores":
            L[label] = lists_from_scores(E, os.path.join(a.work, "scores", arg + ".npz"))
        elif kind == "followup":
            L[label] = lists_from_followup(E, a.cache, *arg.split(","))
        else:
            L[label] = lists_from_place(*arg.split(","))
    ref = L[a.match] if a.match else None
    res = {"h_min": E.h_min, "models": {}}
    for label, ll in L.items():
        r = {}
        for mode in ("p>=0.5",) + (("same number placed",) if ref else ()):
            by = {p: tally(E, p, cut(ll[p], t=0.5) if mode == "p>=0.5" else cut(ll[p], n=int((ref[p][1] >= 0.5).sum()))) for p in CI_IDS}
            r[mode] = {"total": total(by), "by_structure": by}
        res["models"][label] = r
    json.dump(res, open(os.path.join(a.work, f"tally_{a.tag}.json"), "w"), indent=1)
    md = []
    for mode in ("p>=0.5", "same number placed"):
        if mode == "same number placed" and not ref:
            continue
        md += [f"\n### {mode}" + (f" as {a.match}" if mode != "p>=0.5" else "") + ", five structures pooled\n", HEAD]
        md += [line(label, r[mode]["total"]) for label, r in res["models"].items()]
        for p in CI_IDS:
            md += [f"\n{p}\n", HEAD] + [line(label, r[mode]["by_structure"][p]) for label, r in res["models"].items()]
    open(os.path.join(a.work, f"tally_{a.tag}.md"), "w").write("\n".join(md) + "\n")
    print("\n".join(md))


# ----------------------------------------------------------------------------- self-check
def blind(E, T):
    """the evidence with everything of structure T taken out: its waters carried elsewhere, its map, the waters carried into it"""
    import copy
    B = copy.copy(E)
    B.S = {p: dict(v) for p, v in E.S.items()}
    for p in CI_IDS:
        if p != T:
            B.S[p]["carried"] = {b: (np.zeros((0, 3)) if b == T else x) for b, x in E.S[p]["carried"].items()}
    B.S[T].update({"carried": {b: np.zeros((0, 3)) for b in E.S[T]["carried"]}, "peak_pos": np.zeros((0, 3)), "peak_h": np.zeros(0), "map_waters": np.zeros((0, 3))})
    return B


def check_set(E, a, variant, T, folder):
    """problems found in the stored training sets of one fold (empty list: none)"""
    bad, train = [], [s for s in CI_IDS if s != T]
    if sorted(f[:4] for f in os.listdir(folder) if f.endswith("_points.npz")) != sorted(train):
        return [f"{variant}/{T}: the folder does not hold exactly the four training structures"]
    Eb = blind(E, T)
    for s in train:
        src = [b for b in train if b != s]
        d = np.load(os.path.join(folder, f"{s}_points.npz"))
        base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
        cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
        cx = {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}
        ref, _ = build_one(Eb, base, cx, s, src, variant, np.random.default_rng(zlib.crc32(f"{variant}{T}{s}".encode())))
        if any(not np.array_equal(ref[k], d[k]) for k in ref):
            bad.append(f"{variant}/{T}/{s}: differs from the set rebuilt without any data of {T}")
        xyz, y, kind, ci = d["xyz"].astype(np.float64), d["y"], d["kind"], d["cand"]
        cd = E.cand[s]
        ev = Eb.sites(s, src)
        wat = np.vstack([cd["water"], xyz[(kind == K_CARRIED) | (kind == K_MAP)]])
        dwat = cKDTree(wat).query(xyz)[0]
        emp = y == 0
        if (cKDTree(ev).query(xyz[emp])[0] < R_CLEAN - 1e-3).any():  # coordinates are stored in single precision
            bad.append(f"{variant}/{T}/{s}: an empty point lies within {R_CLEAN} A of evidence of a water")
        if (dwat[kind == K_RANDOM] < NEG_EXCL - 1e-3).any() or (dwat[kind == K_NEAR] < SHELL[0] - 1e-3).any() or (dwat[kind == K_NEAR] > SHELL[1] + 1e-3).any():
            bad.append(f"{variant}/{T}/{s}: an empty point is at the wrong distance from the waters")
        add = xyz[(kind == K_CARRIED) | (kind == K_MAP)]
        if len(add):
            src_x = np.vstack([Eb.S[s]["carried"][b] for b in src] + [Eb.S[s]["map_waters"]])
            if (cKDTree(cd["water"]).query(add)[0] <= MIN_SEP - XS.G_INT - 1e-3).any() or (cKDTree(src_x).query(add)[0] > XS.G_INT + 1e-3).any() or len(cKDTree(add).query_pairs(MIN_SEP - 0.9)):
                bad.append(f"{variant}/{T}/{s}: an added water is not on an evidence site, or too close to another water")
            if variant != "v3" and (kind == K_MAP).any():
                bad.append(f"{variant}/{T}/{s}: map waters in a variant that has none")
        on = ci >= 0
        if not (np.array_equal(d["X"][on], cand["X"][ci[on]]) and np.array_equal(d["phys"][on], cand["phys"][ci[on]]) and len(np.unique(ci[on])) == on.sum()):
            bad.append(f"{variant}/{T}/{s}: inputs do not match the candidate points, or a point is used twice")
        r0, r1 = (base["y"] == 1).sum() / (base["y"] == 0).sum(), (y == 1).sum() / (y == 0).sum()
        if abs(r1 - r0) > 0.01 or not np.array_equal(y == 1, kind < K_RANDOM):
            bad.append(f"{variant}/{T}/{s}: waters : empty points is {r1:.3f}, deposited labels have {r0:.3f}")
    return bad


def fake_evidence():
    """one made-up structure: four deposited waters (three internal), five free peaks (three high enough), two carried waters"""
    E = object.__new__(Evidence)
    E.h_min = 0.4
    g = np.array([[x, y, 0.0] for x in np.arange(0, 60.5, 0.5) for y in (0.0, 0.5)])
    water = np.array([[5.0, 0, 0], [10.0, 0, 0], [15.0, 0, 0], [55.0, 30, 0]])
    peaks, heights = np.array([[20.0, 0, 0], [25.0, 0.2, 0], [30.0, 0, 0], [35.0, 0, 0], [11.5, 0, 0]]), np.array([0.9, 0.5, 0.1, 0.45, 0.8])
    E.cand = {"FAKE": {"pid": "FAKE", "xyz": g, "water": water, "pos": water[:3], "dw": cKDTree(water).query(g)[0]}}
    mw = peaks[[0, 1, 3]]  # >= 0.4 and more than 2.4 A from a deposited water
    E.S = {"FAKE": {"peak_pos": peaks, "peak_h": heights, "peak_tree": cKDTree(peaks), "heavy_tree": cKDTree(g + [0, 3.0, 0]), "pool": np.arange(100, 240),
                    "carried": {"S1": np.array([[40.0, 0, 0]]), "S2": np.array([[20.3, 0, 0]])}, "map_waters": mw}}
    return E


def cmd_selfcheck(a):
    ok = True

    def say(name, good, detail=""):
        nonlocal ok
        ok &= bool(good)
        print(("PASS  " if good else "FAIL  ") + name + (f": {detail}" if detail else ""), flush=True)

    # 1. the tally on a made-up structure with known classes
    E = fake_evidence()
    g = E.cand["FAKE"]["xyz"]
    at = lambda x, y=0.0: int(np.flatnonzero((np.abs(g[:, 0] - x) < 1e-6) & (np.abs(g[:, 1] - y) < 1e-6))[0])  # noqa: E731
    # on a water (5), 0.5 A from one (10.5), beside one (16.5), on a high peak (20), on a peak + other structure (20.5 is 0.2 from S2 but 2.4 from the first placed: use 25),
    # low peak only (30), other structure only (40), nothing (48)
    idx = np.array([at(5.0), at(10.5), at(16.5), at(20.0), at(25.0), at(30.0), at(40.0), at(48.0)])
    t = tally(E, "FAKE", idx)
    want = {"placed": 8, "n_int": 3, "found": 2, "n_map": 3, "map_found": 2, "deposited": 2, "beside": 1, "new": 5, "new_density": 2, "new_other": 1, "new_none": 2, "new_other_any": 2}
    say("tally on a made-up structure", all(t[k] == v for k, v in want.items()), str({k: t[k] for k in want if t[k] != want[k]}) or "")
    moved = np.array([at(5.0, 0.5), at(11.0), at(16.5), at(21.0), at(26.0), at(30.0), at(41.5), at(48.0)])  # broken copy: waters moved by 0.5 - 1.5 A
    t2 = tally(E, "FAKE", moved)
    say("a moved list changes the tally", sum(t2[k] != want[k] for k in want) >= 4, f"{sum(t2[k] != want[k] for k in want)} of {len(want)} counts differ")
    t3 = tally(E, "FAKE", idx, sources=["S1"])
    say("sources restrict the other-structure class", t3["new_other_any"] == 1 and t3["new_density"] == 2)
    # 2. lists: cut by probability and by length
    xyz = np.array([[0.0, 0, 0], [1.0, 0, 0], [3.0, 0, 0], [6.0, 0, 0], [6.5, 0, 0]])
    L = placed_list(xyz, np.array([0.9, 0.95, 0.6, 0.3, 0.04], np.float32))
    say("placement: highest first, 2.4 A apart, kept down to 0.05", list(L[0]) == [1, 3] and list(cut(L, t=0.5)) == [1] and list(cut(L, n=2)) == [1, 3], str(L))
    # 3. stored training sets: leak rule and label rules; then broken copies must be caught
    if os.path.exists(os.path.join(a.work, "evidence.npz")):
        E = Evidence(a.work, a.features)
        for variant in a.variants:
            bad = [b for T in CI_IDS for b in check_set(E, a, variant, T, os.path.join(a.work, variant, T))]
            say(f"{variant}: 20 stored sets rebuilt without the held-out structure, label rules", not bad, "; ".join(bad[:3]))
        import shutil
        import tempfile
        T, s = "8OM1", "7R44"
        tmp = tempfile.mkdtemp(prefix="cionly_check_")
        try:
            def broken(name, variant, change):
                dst = os.path.join(tmp, name, T)
                shutil.copytree(os.path.join(a.work, variant, T), dst)
                f = os.path.join(dst, f"{s}_points.npz")
                d = dict(np.load(f))
                change(d)
                np.savez_compressed(f, **d)
                bad = check_set(E, a, variant, T, dst)
                say(f"broken copy caught: {name}", bool(bad), bad[0] if bad else "not caught")

            def onto_evidence(d):
                i = np.flatnonzero(d["y"] == 0)[0]
                d["xyz"][i] = E.sites(s, [b for b in CI_IDS if b not in (T, s)])[0]

            def leak(d):  # the set as it would be if the held-out structure's waters had been used
                train = [x for x in CI_IDS if x != T]
                base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
                cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
                out, _ = build_one(E, base, {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}, s, [b for b in train if b != s] + [T], "v2",
                                   np.random.default_rng(zlib.crc32(f"v2{T}{s}".encode())))
                d.update(out)

            def flip(d):
                d["y"][np.flatnonzero(d["y"] == 0)[:40]] = 1

            broken("an empty point moved onto evidence of a water", "v1", onto_evidence)
            broken("the held-out structure's waters used as a source", "v2", leak)
            broken("forty empty points relabelled as waters", "v1", flip)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    # 4. trained models: the held-out structure is in no training or validation set
    import glob
    for runs in sorted(glob.glob(a.runs_glob)):
        folds = {f["fold"]: f for f in json.load(open(os.path.join(runs, "folds.json"))) if f["split"] == "ci_only"}
        n = 0
        for f in glob.glob(os.path.join(runs, "ci_only", "*", "*.npz")):
            d = np.load(f)
            fold = os.path.basename(os.path.dirname(f))
            good = fold not in set(d["train_pids"]) and set(d["train_pids"]) == set(folds[fold]["train"]) and set(d["pid"]) == {fold} and int(d["n_val"]) > 0
            n += 1
            if not good:
                say(f"{f}: training structures", False)
        say(f"{runs}: {n} models, none trained or validated on its held-out structure", n > 0)
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["evidence", "build", "score", "tally", "selfcheck"])
    ap.add_argument("--runs-glob", default="data/runs_cionly_*")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--maps", default="data/maps")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--base-features", default="data/features_shellhn", help="training points with labels as deposited (v0)")
    ap.add_argument("--variants", nargs="*", default=list(VARIANTS))
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--runs", default="data/runs_cionly_v0")
    ap.add_argument("--split", default="ci_only")
    ap.add_argument("--name", default="v0")
    ap.add_argument("--inputs", nargs="*", default=["A", "B"])
    ap.add_argument("--archs", nargs="*", default=["h4"])
    ap.add_argument("--models", nargs="*", default=[])
    ap.add_argument("--match", default=None, help="label of the model whose number of placed waters (p >= 0.5) every list is also cut to")
    ap.add_argument("--tag", default="pilot")
    a = ap.parse_args()
    {"evidence": cmd_evidence, "build": cmd_build, "score": cmd_score, "tally": cmd_tally, "selfcheck": cmd_selfcheck}[a.cmd](a)
