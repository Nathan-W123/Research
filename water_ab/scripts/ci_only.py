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
  stage2     second stage on Complex I only: for a held-out structure T, gradient boosting on the p >= 0.5 points of the
             four training structures, each scored by networks that saw neither it nor T (train.py, split ci_pair);
             T's p >= 0.5 points are then placed in the order q x p, 2.4 A apart -> <work>/stage2_<name>_<target>.npz
  tally      the classes above for scored models and stored lists -> <work>/tally_<tag>.json and a table
  report     every table and the figure -> <out>/cionly.json, cionly.md, cionly_curves.png
  readme     the tables of README.md, written from cionly.json
  waters     the placed waters of a list as files -> <out>/waters/<ID>_waters.pdb, complex1_waters.csv
  selfcheck  leak rule (training sets, networks, scores, second stage), label builder, tally and stored second-stage
             lists, on made-up and broken inputs

Lists are compared at the same number of placed waters, structure by structure (N_REF), so two lists differ in where
their waters are, not in how many there are. run_all.sh has the order of the commands.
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
from train import ARCHS, CI_IDS, PHYS, SEEDS, block_validation, capped, energy_cap, hide_rate, inputs, load_points, load_xyz, scaling  # noqa: E402

N_POOL = 60000   # isolated cavity points per structure behind the chance levels (as mapcheck.py)
T_MIN = 0.05     # placed lists are kept down to this probability, so that two lists can be cut to the same length
R_CLEAN = 1.2    # an "empty" training point this close to evidence of a water is not kept as empty (lower end of the near-miss range)
NEG_EXCL = 3.0   # random empty points lie at least this far from every water (build_features.py --neg-excl)
SHELL = (1.2, 2.4)  # near-miss range (build_hardneg.py --shell)
VARIANTS = {"v1": "empty points replaced where another training structure models a water or the own map has a free peak",
            "v2": "v1, and the waters of the other training structures added as waters",
            "v3": "v2, and the map waters of the own map added as waters"}
K_WATER, K_CARRIED, K_MAP, K_RANDOM, K_NEAR = 0, 1, 2, 10, 12  # `kind` of a training point
SEEDS2 = [s + len(SEEDS) for s in SEEDS]  # a second, disjoint set of seeds: the whole pipeline trained again, for the noise level (boost1.py)
HELD = [(c,) for c in CI_IDS] + [(c, c2) for i, c in enumerate(CI_IDS) for c2 in CI_IDS[i + 1:]]  # folds of train.py: ci_only, then ci_pair
fold_name = "_".join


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


def set_seed(variant, held, s):
    return np.random.default_rng(zlib.crc32(f"{variant}{fold_name(held)}{s}".encode()))


def cmd_build(a):
    """one folder per fold: the training structures' points, built without any data of the held-out structure(s)"""
    E = Evidence(a.work, a.features)
    for variant in a.variants:
        tot = {}
        for held in HELD:
            train = [s for s in CI_IDS if s not in held]
            dst = os.path.join(a.work, variant, fold_name(held))
            os.makedirs(dst, exist_ok=True)
            for s in train:
                src = [b for b in train if b != s]
                base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
                cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
                out, stat = build_one(E, base, {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}, s, src, variant, set_seed(variant, held, s))
                meta = {**json.loads(str(base["meta"])), "variant": variant, "held_out": list(held), "sources": src, **stat}
                np.savez_compressed(os.path.join(dst, f"{s}_points.npz"), meta=json.dumps(meta), **out)
                if len(held) == 1:
                    tot = {k: tot.get(k, 0) + v for k, v in stat.items()}
        print(variant, "(one structure held out, 20 structure x fold sets):", tot, flush=True)


# ----------------------------------------------------------------------------- scores and placement
def arch_seeds(tag):
    """the model tag of a score file -> (model, its seeds): h4, h64-32 (networks of train.py), hgb (gradient boosting, boost1.py);
    <model>.s2, .s3 = the same model trained with the second or third set of seeds (seeds moved on by 5 or 10)"""
    arch, _, s = tag.partition(".s")
    assert s in ("", "2", "3"), tag
    return arch, [x + len(SEEDS) * (int(s or 1) - 1) for x in SEEDS]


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
        for tag in a.archs:
            arch, seeds = arch_seeds(tag)
            out, worst = {}, 0.0
            assert not a.hide_energy or hide_rate(which) is not None, "--hide-energy is for the networks trained with the energy hidden at random (Bx codes)"
            for f in folds:
                mods = [model(a.runs, a.split, f["fold"], which, arch, seed) for seed in seeds]
                for pid in f["test"]:
                    assert pid not in f["train"]
                    c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
                    Z, M = inputs(c["X"], c["phys"], which), []
                    Zh = Z.copy() if a.hide_energy else Z
                    tp = np.load(os.path.join(a.features, f"{pid}_points.npz"))
                    Zp = inputs(tp["X"], tp["phys"], which)
                    for d, W in mods:
                        assert not set(d["train_pids"]) & set(f["test"]) and set(d["train_pids"]) <= set(f["train"])  # leak rule, from what the training run recorded
                        worst = max(worst, float(np.abs(sig(margin(Zp, d["mu"], d["sd"], W)) - d["p"][d["pid"] == pid]).max()))  # this forward pass against the saved Keras one
                        if a.hide_energy:  # the energy input at the network's own stored mean: 0 after scaling, as in the hidden rows of its training
                            Zh[:, c["X"].shape[1] + PHYS.index("e")] = d["mu"][c["X"].shape[1] + PHYS.index("e")]
                        M.append(margin(Zh, d["mu"], d["sd"], W))
                    out[pid if len(f["test"]) == 1 else f"{pid}@{f['fold']}"] = np.stack(M).astype(np.float32)
            assert worst < 1e-4, worst
            code = which + ("h" if a.hide_energy else "")
            np.savez(os.path.join(a.work, "scores", f"{a.name}_{code}_{tag}.npz"), **out)
            print(f"{a.name} {code} {tag}: {len(out)} structure x fold sets scored (forward pass within {worst:.1e} of the saved predictions)", flush=True)


def placed_list(xyz, p):
    """reference placement: highest probability first, 2.4 A apart, kept down to T_MIN. Returns indices and scores, best first."""
    acc = nms_accept(xyz, p, t_min=T_MIN, r=MIN_SEP)
    return acc, p[acc]


def cut(L, t=None, n=None):
    idx, s = L
    if n is not None and len(idx) < n:
        raise ValueError(f"the list holds {len(idx)} waters, {n} are asked for")
    return idx[s >= t] if n is None else idx[:n]


# ----------------------------------------------------------------------------- second stage (position.py), on Complex I only
def fold_waters(a, held, s):
    """the waters of training structure s as the labels of fold `held` have them: deposited, plus those carried from the other training structures"""
    d = np.load(os.path.join(a.work, a.labels, fold_name(held), f"{s}_points.npz"))
    return np.vstack([np.load(os.path.join(a.features, f"{s}_candidates.npz"))["water_xyz"].astype(np.float64), d["xyz"][d["kind"] == K_CARRIED].astype(np.float64)])


def stage2_keep(PO, which):
    """columns of the second stage's inputs that a first stage with the input code `which` may use: its own inputs, the field of its scores,
    and the Dowser-energy columns of the field only if Dowser energy is among its inputs"""
    phys = list(range(len(PHYS))) if which == "B" or hide_rate(which) is not None or energy_cap(which) is not None else [PHYS.index(ch) for ch in which[1:]]
    has_e = PHYS.index("e") in phys
    n_x = PO.N_X - len(PHYS)
    assert len(PO.FIELD_NAMES) == PO.N_OWN + PO.N_FIELD
    return np.array(list(range(n_x)) + [n_x + k for k in phys] + [n_x + len(PHYS) + k for k, name in enumerate(PO.FIELD_NAMES) if has_e or not name.startswith(("E_", "share_lower_E"))])


def stage2_hide(PO, X, XT, which, T, seed0=0):
    """second stage of a "Bx" first stage, in place: every Dowser-energy column (the point's own energy input and the energy columns of the field) set to
    missing in a random share (the share of the code) of the training rows, by a generator fixed by the held-out structure T and, for a run with
    other refit seeds (seed0 > 0), by seed0; gradient boosting takes missing values as they are. The rows of T keep the energy, unless the code
    ends in "h" (energy hidden at test time): then all of them lose it. Returns the mask of the training rows changed and the columns"""
    keep, e_in = stage2_keep(PO, which), PO.N_X - len(PHYS) + PHYS.index("e")
    cols = np.flatnonzero((keep == e_in) | np.isin(keep, [PO.N_X + k for k, name in enumerate(PO.FIELD_NAMES) if name.startswith(("E_", "share_lower_E"))]))
    assert len(cols) == 4 and not np.isnan(X).any() and not np.isnan(XT).any()
    hid = np.zeros(len(X), bool)
    key = f"stage2 hide {T}" + (f" {seed0}" if seed0 else "")  # seed0 = 0: the generator of the first run, unchanged
    hid[np.random.default_rng(zlib.crc32(key.encode())).choice(len(X), int(round(hide_rate(which) * len(X))), replace=False)] = True
    X[np.ix_(np.flatnonzero(hid), cols)] = np.nan
    if which.endswith("h"):
        XT[:, cols] = np.nan
    return hid, cols


def stage2_inputs(PO, P, m, pool, which="B"):
    """the second stage's inputs of the points `pool`. With a capped-energy code (train.energy_cap) the Dowser energy is capped the same way
    here: the energy among the 75 inputs, and the energies of all the protein's points that the field's energy columns are computed from"""
    Zp, cap = P["Z"][pool], energy_cap(which)
    if cap is not None:
        Zp, e = Zp.copy(), PO.N_X - len(PHYS) + PHYS.index("e")  # copies: P["Z"] and P["E"] keep the stored energies
        Zp[:, e] = capped(Zp[:, e], cap)
        P = dict(P, E=capped(P["E"], cap))
    return np.column_stack([Zp, PO.field(P, m, pool)]).astype(np.float32)[:, stage2_keep(PO, which)]


def stage2_rows(a, PO, pid, m, wat, which="B"):
    """the p >= 0.5 points of a structure under the scores m: second-stage inputs, and labels against the waters `wat`
    (1 on a water, 0 beside one, 2 further than 2.4 A from all of them, -1 in the 1.0-1.2 A gap)"""
    P = PO.protein(a, pid)
    pool = np.flatnonzero(ens_p(m) >= 0.5)
    dw = cKDTree(wat).query(P["xyz"][pool])[0]
    lab = np.where(dw <= MATCH_R, 1, np.where(dw < SHELL[0], -1, np.where(dw <= SHELL[1], 0, 2)))
    return pool, stage2_inputs(PO, P, m, pool, which), lab


def stage2_file(name, target, first="B", shuffle=False, seed0=0, arch="h4"):
    """stage2_<labels>[-<first stage's inputs, if not B>][.<first stage's model tag, if not h4>]_<target>[_shuffled][_s<first refit seed>].npz"""
    return f"stage2_{name}{'' if first == 'B' else '-' + first}{'' if arch == 'h4' else '.' + arch}_{target}{'_shuffled' if shuffle else ''}{f'_s{seed0}' if seed0 else ''}.npz"


def stage2_first(tag):
    """(labels, first stage's input code, first stage's model tag) of a stage2 file's tag"""
    head, _, arch = tag.split("_")[0].partition(".")
    nm, _, inp = head.partition("-")
    return nm, inp or "B", arch or "h4"


def stage2_data(a, PO, E, outer, nested, T, wat_T=None, leak=False, which="B"):
    """rows of the second stage for held-out structure T: inputs and labels of the training structures' p >= 0.5 points, and T's own p >= 0.5 points.
    wat_T stands in for T's deposited waters where the code handles them (they are not used: the self-check passes made-up ones).
    leak=True adds T's own points, labelled with its own waters, to the training rows (the self-check's broken copy)"""
    rows = []
    for s in CI_IDS:
        if s != T:
            held = tuple(c for c in CI_IDS if c in (T, s))
            rows.append(stage2_rows(a, PO, s, nested[f"{s}@{fold_name(held)}"], fold_waters(a, (T,), s), which))
    m = outer[T]
    pool, XT, _ = stage2_rows(a, PO, T, m, E.cand[T]["water"] if wat_T is None else wat_T, which)  # labels of T are not used
    if leak:
        rows.append(stage2_rows(a, PO, T, m, E.cand[T]["water"], which))
    return np.vstack([r[1] for r in rows]), np.concatenate([r[2] for r in rows]), pool, XT, ens_p(m)


def stage2_fit(xyz, X, lab, pool, XT, p, target, seeds, shuffle=False):
    """q of T's points (mean of one refit per seed), the placed list in the order q x p, 2.4 A apart, and its scores"""
    from sklearn.ensemble import HistGradientBoostingClassifier
    import position as PO
    use = (lab == 1) | (lab == 0) | ((lab == 2) & (target == "rest"))
    y = (lab[use] == 1).astype(int)
    if shuffle:
        y = np.random.default_rng(0).permutation(y)
    q = np.mean([HistGradientBoostingClassifier(random_state=k, **PO.HGB).fit(X[use], y).predict_proba(XT)[:, 1] for k in seeds], 0)
    sc = q * p[pool].astype(np.float64)
    acc = greedy(xyz, pool[np.argsort(-sc, kind="stable")], MIN_SEP)
    pos = {int(i): k for k, i in enumerate(pool)}
    return q, acc, sc[[pos[int(i)] for i in acc]], int(use.sum()), int(y.sum())


def cmd_stage2(a):
    """for each held-out structure T: gradient boosting on the p >= 0.5 points of the four training structures, each
    scored by networks that saw neither it nor T (ci_pair); T's own p >= 0.5 points are then walked in the order q x p"""
    import position as PO
    outer = np.load(os.path.join(a.work, "scores", f"{a.name}_{a.first}_{a.arch}.npz"))
    nested = np.load(os.path.join(a.work, "scores", f"{a.name}pair_{a.first}_{a.arch}.npz"))
    E = Evidence(a.work, a.features)
    out = {t: {} for t in a.targets}
    for T in CI_IDS:
        X, lab, pool, XT, p = stage2_data(a, PO, E, outer, nested, T, which=a.first)
        if hide_rate(a.first) is not None:
            hid, cols = stage2_hide(PO, X, XT, a.first, T, a.seed0)
            used = (lab == 1) | (lab == 0) | (lab == 2)  # the rows a fit with target "rest" uses
            nan_tr, nan_te = np.isnan(X[:, cols]).all(1), np.isnan(XT[:, cols]).any(1)
            assert np.array_equal(nan_tr, hid) and np.isnan(X).sum() == len(cols) * hid.sum() and np.isnan(XT).sum() == len(cols) * nan_te.sum()
            print(f"{T}: Dowser-energy columns {cols.tolist()} missing in {int(hid.sum())} of {len(X)} training rows ({100 * hid.mean():.1f}%), "
                  f"{int((hid & used).sum())} of the {int(used.sum())} rows of target rest ({100 * hid[used].mean():.1f}%); in {int(nan_te.sum())} of the {len(XT)} rows of {T}", flush=True)
            for target in a.targets:
                out[target].update({f"{T}|hidden_train_rows": int(hid.sum()), f"{T}|train_rows": len(X), f"{T}|hidden_test_rows": int(nan_te.sum())})
        for target in a.targets:
            q, acc, sc, n_rows, n_wat = stage2_fit(E.cand[T]["xyz"], X, lab, pool, XT, p, target, range(a.seed0, a.seed0 + a.refits), a.shuffle)
            out[target].update({f"{T}|i": acc, f"{T}|s": sc, f"{T}|pool": pool, f"{T}|q": q.astype(np.float32)})
            print(T, target, "rows", n_rows, "waters", n_wat, "placed", len(acc), flush=True)
    for target in a.targets:  # refits other than the first set (--seed0) are stored beside it
        np.savez_compressed(os.path.join(a.work, stage2_file(a.name, target, a.first, a.shuffle, a.seed0, a.arch)), **out[target])


def lists_from_stage2(path):
    z = np.load(path)
    return {p: (z[f"{p}|i"], np.ones(len(z[f"{p}|i"]))) for p in CI_IDS}  # every water of the list was placed at p >= 0.5; stored best first


# ----------------------------------------------------------------------------- tally
CLASSES = ["deposited", "beside a deposited water", "new: density peak", "new: other structure", "new: no evidence"]


def classify(E, pid, idx, sources=None):
    """class of each placed water (index into CLASSES), whether it lies on a free density peak, whether another structure models a water there"""
    cd = E.cand[pid]
    xa = cd["xyz"][idx]
    k = XS.klass(cd["dw"][idx])
    pk, ot = E.peak(pid, xa) >= E.h_min, E.other(pid, xa, sources)
    return np.where(k < 2, k, np.where(pk, 2, np.where(ot, 3, 4))), pk, ot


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
    """a stored placed list of the earlier X-ray-trained pipeline (written by the re-scoring script, no longer in the branch): every water of it was placed at p >= 0.5; its own score orders it"""
    z, out = np.load(path), {}
    for p in CI_IDS:
        i, s = z[f"{key}|ens|{p}|i"], z[f"{key}|ens|{p}|s"]
        o = np.argsort(-s, kind="stable")
        out[p] = (i[o], np.ones(len(o)))
    return out


def lists_from_energy(E, features):
    """no network: lowest Dowser energy first, 2.4 A apart. The list has no probability (its score is NaN), so it only enters at a fixed number of placed waters"""
    out = {}
    for p in CI_IDS:
        e, k = np.load(os.path.join(features, f"{p}_candidates.npz"))["phys"][:, 0], 32 * N_REF[p]
        while True:  # the walk over the k best points is the start of the walk over all of them
            acc = greedy(E.cand[p]["xyz"], np.argsort(e, kind="stable")[:k], MIN_SEP)
            if len(acc) >= 2 * N_REF[p] or k >= len(e):
                break
            k *= 2
        out[p] = (acc, np.full(len(acc), np.nan))
    return out


_LISTS = {}


def load_list(E, a, src):
    """kind:args -> structure -> (indices best first, scores). scores: a file of <work>/scores; followup: tag,arch,split of the
    X-ray-trained models' stored scores; stage2: a file of cmd_stage2; energy: Dowser energy alone; place: file,key of a stored list of the earlier pipeline"""
    if src not in _LISTS:
        kind, arg = src.split(":", 1)
        _LISTS[src] = (lists_from_scores(E, os.path.join(a.work, "scores", arg + ".npz")) if kind == "scores" else
                       lists_from_followup(E, a.cache, *arg.split(",")) if kind == "followup" else
                       lists_from_stage2(os.path.join(a.work, arg + ".npz")) if kind == "stage2" else
                       lists_from_energy(E, a.features) if kind == "energy" else lists_from_place(*arg.split(",")))
    return _LISTS[src]


# Lists are compared at the same number of placed waters, structure by structure. The number is what the earlier
# reference (Model B trained on X-ray proteins + the four other Complex I structures) placed at p >= 0.5. It is
# written here so that the tables do not need that model; cmd_report checks it against the stored scores when
# they are there.
N_REF = {"8OM1": 2706, "7O71": 2730, "7R44": 2516, "7ZMB": 2638, "6YJ4": 2733}


def n_ref(ref):
    return {p: int((ref[p][1] >= 0.5).sum()) for p in CI_IDS}


def tally_models(E, L, N=None):
    res = {}
    for label, ll in L.items():
        r = {}
        for mode in ("p>=0.5",) + (("same number placed",) if N else ()):
            by = {p: tally(E, p, cut(ll[p], t=0.5) if mode == "p>=0.5" else cut(ll[p], n=N[p])) for p in CI_IDS}
            r[mode] = {"total": total(by), "by_structure": by}
        res[label] = r
    return res


def cmd_tally(a):
    E = Evidence(a.work, a.features)
    L = {spec.split("=", 1)[0]: load_list(E, a, spec.split("=", 1)[1]) for spec in a.models}  # label=kind:args
    ref = dict(N_REF) if a.match == "ref" else n_ref(L[a.match]) if a.match else None
    res = {"h_min": E.h_min, "models": tally_models(E, L, ref)}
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


# ----------------------------------------------------------------------------- water list
B_CODE = [0.0, 10.0, 20.0, 30.0, 40.0]  # B-factor column of the PDB files, by class
W_CHAIN = "w"                           # chain of the placed waters: a letter none of the five deposited models uses
W_FIELDS = ["structure", "rank", "p", "order_score", "x", "y", "z", "class", "density_peak", "other_structures", "dist_deposited_water", "nearest_residue", "dist_nearest_atom"]
# Two lists place "the same water" where their waters lie within 1 A. Both sit on the 0.5 A grid, so pairs exactly 1.0 A apart exist;
# the margin keeps them on the right side whatever the rounding of the stored coordinates (the next grid distance is 1.12 A).
PARTNER_R = MATCH_R + 1e-3


def cmd_waters(a):
    """the waters placed in each structure by networks that never saw it -> <out>/waters/<ID>_waters<suffix>.pdb, complex1_waters<suffix>.csv.
    --also: a second list; the column <also-name>_rank gives the rank of that list's water within 1 A of this one (empty: it places none there),
    <also-name>_dist the distance to that list's nearest water wherever it is (1-2.4 A: the same site on another grid point)"""
    import csv
    import textwrap
    import common as C
    E = Evidence(a.work, a.features)
    L = load_list(E, a, a.list)
    L2 = load_list(E, a, a.also) if a.also else None
    col2, col3 = f"{a.also_name}_rank", f"{a.also_name}_dist"
    P = np.load(os.path.join(a.work, "scores", f"{a.name}_{a.first}_{a.arch}.npz"))
    kind, arg = a.list.split(":", 1)
    S2 = np.load(os.path.join(a.work, arg + ".npz")) if kind == "stage2" else None  # the second stage's score (q x p) orders the list
    dst = os.path.join(a.out, "waters")
    os.makedirs(dst, exist_ok=True)
    rows, summ = [], {}
    for pid in CI_IDS:
        idx = cut(L[pid], t=0.5)
        cd = E.cand[pid]
        xa, p = cd["xyz"][idx], ens_p(P[pid])[idx]
        assert (p >= 0.5).all()
        score = p if S2 is None else S2[f"{pid}|s"]
        assert len(score) == len(idx) and (np.diff(score) <= 1e-12).all(), "the list is not in the order of its score"
        cls, pk, _ = classify(E, pid, idx)
        hits = {b: cKDTree(x).query(xa)[0] <= MATCH_R for b, x in E.S[pid]["carried"].items() if len(x)}
        st = C.read_structure(os.path.join(a.ci_dir, f"{pid}.pdb"))
        if W_CHAIN in {ln[21] for ln in st["lines"]}:
            raise ValueError(f"{pid}: the deposited model already uses chain {W_CHAIN}")
        hl = [ln for ln, w in zip(st["lines"], st["is_water"]) if not w]
        da, ia = cKDTree(st["xyz"][~st["is_water"]]).query(xa)
        if L2 is not None:  # the other list's water at this place: the nearest one within 1 A
            d2, i2 = cKDTree(cd["xyz"][cut(L2[pid], t=0.5)]).query(xa)
        mine = []
        for i in range(len(idx)):
            ln = hl[ia[i]]
            mine.append({"structure": pid, "rank": i + 1, "p": f"{p[i]:.4f}", "order_score": f"{score[i]:.4f}", "x": f"{xa[i, 0]:.3f}", "y": f"{xa[i, 1]:.3f}", "z": f"{xa[i, 2]:.3f}",
                         "class": CLASSES[cls[i]], "density_peak": int(pk[i]), "other_structures": " ".join(b for b, h in hits.items() if h[i]),
                         "dist_deposited_water": f"{cd['dw'][idx[i]]:.2f}", "dist_nearest_atom": f"{da[i]:.2f}",
                         "nearest_residue": f"{ln[21].strip() or '_'}:{ln[17:20].strip()}{ln[22:27].strip()}:{ln[12:16].strip()}"})
            if L2 is not None:
                mine[-1][col2] = int(i2[i]) + 1 if d2[i] <= PARTNER_R else ""
                mine[-1][col3] = f"{d2[i]:.2f}"
        net = arch_seeds(a.arch)[0] in ARCHS  # a network of train.py; else gradient boosting (boost1.py)
        notes = [f"Waters placed in {pid} by " + ("the water-site network" if net else "gradient boosting in place of the water-site network,") + " trained on the other four Complex I structures only" + ("" if a.first == "B" else " (no Dowser energy among its inputs)")
                 + ". Same coordinate frame as the deposited model.",
                 "Positions are points of the 0.5 A search grid, not refined coordinates.",
                 "Residue number = rank within the structure (order of placement" + (", by the second stage's score" if S2 is not None else "") + "). Occupancy = " + ("network" if net else "first-stage") + " probability.",
                 "B-factor = class: " + "; ".join(f"{b:.0f} {c}" for b, c in zip(B_CODE, CLASSES)) + "."]
        out = ["REMARK   " + t for note in notes for t in textwrap.wrap(note, 70)]
        out += ["HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (n % 100000, W_CHAIN, n, *xa[n - 1], min(float(p[n - 1]), 1.0), B_CODE[cls[n - 1]])
                for n in range(1, len(idx) + 1)]
        open(os.path.join(dst, f"{pid}_waters{a.suffix}.pdb"), "w").write("\n".join(out + ["END"]) + "\n")
        rows += mine
        summ[pid] = {"placed": len(idx), **{c: int((cls == k).sum()) for k, c in enumerate(CLASSES)}}
        if L2 is not None:
            summ[pid][f"also in the {a.also_name} list"] = int((d2 <= PARTNER_R).sum())
            summ[pid][f"within 2.4 A of a water of the {a.also_name} list"] = int((d2 <= MIN_SEP).sum())
        print(pid, summ[pid], flush=True)
    with open(os.path.join(dst, f"complex1_waters{a.suffix}.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=W_FIELDS + ([col2, col3] if L2 is not None else []))
        w.writeheader()
        w.writerows(rows)
    json.dump({"list": a.list, "also": a.also, "classes": CLASSES, "h_min": E.h_min, "structures": summ}, open(os.path.join(dst, f"waters{a.suffix}.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- report
REF = "followup:shellhn,h4,ci_loso"  # every list is also cut to this model's number of placed waters (p >= 0.5), structure by structure
GROUPS = [
    ("training", "Training data (75 inputs, 4-2 network)", True,
     [("X-ray proteins only", "followup:shellhn,h4,ci_out"), ("X-ray proteins + four Complex I structures", REF),
      ("four Complex I structures, labels as deposited", "scores:v0_B_h4"), ("four Complex I structures, final labels", "scores:v2_B_h4")]),
    ("inputs", "Physics inputs one at a time (Complex I only, labels as deposited, 4-2 network)", False,
     [("no network: lowest Dowser energy first", "energy:"), ("70 inputs (Model A)", "scores:v0_A_h4"), ("+ Dowser energy", "scores:v0_Ae_h4"), ("+ electrostatic potential", "scores:v0_Ap_h4"),
      ("+ hydrogen-bond donors", "scores:v0_Ad_h4"), ("+ hydrogen-bond acceptors", "scores:v0_Aa_h4"), ("+ buriedness", "scores:v0_Ab_h4"),
      ("+ the four that are not Dowser energy", "scores:v0_Apdab_h4"), ("+ all five (Model B)", "scores:v0_B_h4")]),
    ("labels", "Training labels (Complex I only, 75 inputs, 4-2 network)", True,
     [("v0: as deposited", "scores:v0_B_h4"), ("v1: empty points cleaned", "scores:v1_B_h4"),
      ("v2: v1 + waters of the other training structures (final)", "scores:v2_B_h4"), ("v3: v2 + map waters as waters", "scores:v3_B_h4")]),
    ("network", "Inputs and network size (Complex I only, final labels)", True,
     [("70 inputs, 4-2", "scores:v2_A_h4"), ("75 inputs, 4-2", "scores:v2_B_h4"), ("70 inputs, 64-32-2", "scores:v2_A_h64-32"), ("75 inputs, 64-32-2", "scores:v2_B_h64-32")]),
    ("stage2", "Second stage (order of placement q x p)", False,
     [("first stage alone (75 inputs, 4-2, final labels)", "scores:v2_B_h4"), ("+ second stage: a water against the points beside one", "stage2:stage2_v2_beside"),
      ("+ second stage: a water against every other point", "stage2:stage2_v2_rest"),
      ("the same second stage, a second set of five refits", "stage2:stage2_v2_rest_s5"),
      ("control: beside, trained on shuffled labels", "stage2:stage2_v2_beside_shuffled"), ("control: every other point, trained on shuffled labels", "stage2:stage2_v2_rest_shuffled"),
      ("X-ray-trained first and second stage (earlier pipeline)", "place:data/rescore/place_ci_out.npz,stage2/mean")]),
]
MODE = "same number placed"
FINAL1 = ("training", "four Complex I structures, final labels")           # the final first-stage model
FINAL2 = ("stage2", "+ second stage: a water against every other point")  # the final list when the second stage is adopted


def there(a, src):
    """is the file behind a list present? (the X-ray-trained rows are comparisons; their stored scores are not rebuilt by this script)"""
    kind, arg = src.split(":", 1)
    if kind == "scores":
        return os.path.exists(os.path.join(a.work, "scores", arg + ".npz"))
    if kind == "stage2":
        return os.path.exists(os.path.join(a.work, arg + ".npz"))
    if kind == "place":
        return os.path.exists(arg.split(",")[0])
    if kind == "energy":
        return True
    tag, arch, split = arg.split(",")
    return all(os.path.exists(os.path.join(a.cache, f"{tag}_{arch}_{split}_{fold}.npz")) for fold in (["all"] if split == "ci_out" else CI_IDS))


def ev_recall(r):
    return 100.0 * (r["found"] + r["map_found"]) / (r["n_int"] + r["n_map"])


def seed_spread(E, a, src, N):
    """deposited found and evidence recall of each seed's own list, cut to the reference's number of placed waters"""
    kind, arg = src.split(":", 1)
    if kind == "scores":
        z = np.load(os.path.join(a.work, "scores", arg + ".npz"))
        M = {p: z[p] for p in CI_IDS}
    else:
        tag, arch, split = arg.split(",")
        M = {}
        for fold in (["all"] if split == "ci_out" else CI_IDS):
            d = np.load(os.path.join(a.cache, f"{tag}_{arch}_{split}_{fold}.npz"))
            off, m = np.concatenate([[0], np.cumsum(d["n"])]), d["m"]
            M.update({str(p): m[:, off[i]:off[i + 1]] for i, p in enumerate(d["pid"])})
    out = []
    for k in range(len(SEEDS)):
        t = total({p: tally(E, p, cut(placed_list(E.cand[p]["xyz"], sig(M[p][k].astype(np.float32)).astype(np.float32)), n=N[p])) for p in CI_IDS})
        out.append([100.0 * t["found"] / t["n_int"], ev_recall(t)])
    return np.array(out)


def first_rank(xa, pts):
    """for each point, the position in the list xa of the first placed water within 1 A (len(xa) if none)"""
    if not len(xa) or not len(pts):
        return np.full(len(pts), len(xa))
    return np.array([min(j) if len(j) else len(xa) for j in cKDTree(xa).query_ball_point(pts, MATCH_R)])


def curves(E, ll, N, fr):
    """% of deposited internal waters and of map waters found against the number of placed waters (fr x the reference's number, per structure)"""
    R = {p: (first_rank(E.cand[p]["xyz"][ll[p][0]], E.cand[p]["pos"]), first_rank(E.cand[p]["xyz"][ll[p][0]], E.S[p]["map_waters"])) for p in CI_IDS}
    fr = fr[[all(int(round(f * N[p])) <= len(ll[p][0]) for p in CI_IDS) for f in fr]]
    n_int, n_map = sum(len(R[p][0]) for p in CI_IDS), sum(len(R[p][1]) for p in CI_IDS)
    return {"placed": [int(sum(int(round(f * N[p])) for p in CI_IDS)) for f in fr],
            "found": [100.0 * sum(int((R[p][0] < int(round(f * N[p]))).sum()) for p in CI_IDS) / n_int for f in fr],
            "map_found": [100.0 * sum(int((R[p][1] < int(round(f * N[p]))).sum()) for p in CI_IDS) / n_map for f in fr]}


def extras(E, a, N):
    """numbers the write-up quotes that are not rows of the tables"""
    out = {"label_waters": {}}
    for T in CI_IDS:  # the final labels: waters of the training sets, by held-out structure
        k = np.concatenate([np.load(os.path.join(a.work, "v2", T, f"{s}_points.npz"))["kind"] for s in CI_IDS if s != T])
        out["label_waters"][T] = {"deposited": int((k == K_WATER).sum()), "carried": int((k == K_CARRIED).sum())}
    f1, f2 = (os.path.join(a.work, f"stage2_v2_rest{x}.npz") for x in ("", "_s5"))
    if os.path.exists(f1) and os.path.exists(f2):  # two disjoint sets of five second-stage refits: the share of placed waters they have in common
        z1, z2 = np.load(f1), np.load(f2)
        out["refit_sets_same_waters"] = float(sum(len(set(z1[f"{p}|i"][:N[p]].tolist()) & set(z2[f"{p}|i"][:N[p]].tolist())) for p in CI_IDS) / sum(N.values()))
        near = lambda p: cKDTree(E.cand[p]["xyz"][z2[f"{p}|i"][:N[p]]]).query(E.cand[p]["xyz"][z1[f"{p}|i"][:N[p]]])[0] <= MATCH_R  # noqa: E731
        out["refit_sets_within_1A"] = float(sum(int(near(p).sum()) for p in CI_IDS) / sum(N.values()))  # the same site, not necessarily the same grid point
    f = os.path.join(os.path.dirname(a.cache), "rescore", "place_ci_loso.npz")
    if os.path.exists(f):  # the earlier X-ray + four pipeline with its second stage: its stored list is shorter than the cut in some structures, so it is tallied at its own length
        L = lists_from_place(f, "stage2/mean")
        out["xray4_stage2_own_length"] = {"total": total({p: tally(E, p, L[p][0][:N[p]]) for p in CI_IDS}), "short_by": {p: max(0, N[p] - len(L[p][0])) for p in CI_IDS}}
    return out


def cmd_report(a):
    E = Evidence(a.work, a.features)
    os.makedirs(a.out, exist_ok=True)
    N = dict(N_REF)
    if there(a, REF):
        assert n_ref(load_list(E, a, REF)) == N, "N_REF is not what the stored reference places at p >= 0.5"
    spread_file = os.path.join(a.work, "seed_spread.json")
    spread = json.load(open(spread_file)) if os.path.exists(spread_file) else {}
    res = {"h_min": E.h_min, "reference": REF, "placed_reference": N, "classes": CLASSES, "groups": {}, "curves": {}}
    for key, title, with_seeds, models in GROUPS:
        missing = [lab for lab, src in models if not there(a, src)]
        if missing:
            print(key, "- left out, no stored list:", missing)
        models = [(lab, src) for lab, src in models if there(a, src)]
        T = tally_models(E, {lab: load_list(E, a, src) for lab, src in models}, N)
        for lab, src in models:
            if with_seeds:
                if src not in spread:
                    spread[src] = seed_spread(E, a, src, N).tolist()
                    json.dump(spread, open(spread_file, "w"))
                T[lab]["seeds"] = spread[src]
            T[lab]["source"] = src
        res["groups"][key] = {"title": title, "models": T}
        print(key, "done", flush=True)
    fr = np.round(np.arange(0.1, 1.61, 0.05), 2)
    res["final"] = list(FINAL2 if a.final_stage2 else FINAL1)
    for lab, src in GROUPS[0][3] + [m for m in GROUPS[4][3] if a.final_stage2 and m[0] == FINAL2[1]]:
        if there(a, src):
            res["curves"][lab] = curves(E, load_list(E, a, src), N, fr)
    res["extra"] = extras(E, a, N)
    json.dump(res, open(os.path.join(a.out, "cionly.json"), "w"), indent=1)
    write_md(a, res)
    plot(a, res)


def row(lab, r):
    t = r[MODE]["total"]
    pc = lambda x, n: f"{100 * x / n:.1f}%" if n else "–"  # noqa: E731
    sd = f" ± {np.std(np.array(r['seeds'])[:, 0], ddof=1):.1f}" if "seeds" in r else ""
    return (f"| {lab} | {pc(t['found'], t['n_int'])}{sd} | {pc(t['map_found'], t['n_map'])} | {ev_recall(t):.1f}% | {pc(t['deposited'], t['placed'])} | {pc(t['beside'], t['placed'])} | "
            f"{pc(t['new_density'], t['new'])} ({100 * t['chance_density']:.0f}%) | {pc(t['new_other_any'], t['new'])} ({100 * t['chance_other']:.0f}%) | {pc(t['new_none'], t['new'])} | "
            + (f"{r['p>=0.5']['total']['placed']:,}" if r['p>=0.5']['total']['placed'] else "–") + " |")


HEAD2 = ("| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | "
         "new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |\n|---|---|---|---|---|---|---|---|---|---|")


def write_md(a, res):
    n = sum(res["placed_reference"].values())
    L = ["# Complex I only: results", "",
         f"Every row is cut to the same number of placed waters, structure by structure ({n:,} over the five structures: what the X-ray + four reference places at p ≥ 0.5), "
         "so rows differ in where waters are put, not in how many. Each structure is predicted by networks that never saw it. "
         f"\"New\" waters lie more than 2.4 Å from every deposited water. Density peak: a peak of the structure's own cryo-EM map (height ≥ {res['h_min']:g}) within 1 Å that no deposited water explains. "
         "Chance: the same test on random cavity points at the same distance from the protein. ± is the standard deviation over the five seeds, each seed placed on its own.", ""]
    for key, g in res["groups"].items():
        L += [f"## {g['title']}", "", HEAD2] + [row(lab, r) for lab, r in g["models"].items()] + [""]
    final = res["groups"][res["final"][0]]["models"][res["final"][1]]
    L += [f"## The final list ({'first and second stage' if res['final'][0] == 'stage2' else 'first stage'}), structure by structure", "", HEAD2] + [row(p, {MODE: {"total": final[MODE]["by_structure"][p]}, "p>=0.5": {"total": final["p>=0.5"]["by_structure"][p]}}) for p in CI_IDS] + [""]
    open(os.path.join(a.out, "cionly.md"), "w").write("\n".join(L))
    print("wrote", os.path.join(a.out, "cionly.md"))


MARK = ("<!-- tables written by scripts/ci_only.py readme from results_cionly/cionly.json -->", "<!-- end of the tables written by scripts/ci_only.py readme -->")
HEAD3 = ("| deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |\n"
         "|---|---|---|---|---|---|")


def row3(lab, r, n_placed=False):
    t = r[MODE]["total"]
    pc = lambda x, n: f"{100 * x / n:.1f}%" if n else "–"  # noqa: E731
    sd = f" ± {np.std(np.array(r['seeds'])[:, 0], ddof=1):.1f}" if "seeds" in r else ""
    return (f"| {lab} | " + (f"{t['placed']:,} | " if n_placed else "") + f"{pc(t['found'], t['n_int'])}{sd} | {pc(t['map_found'], t['n_map'])} | {ev_recall(t):.1f}% | "
            f"{pc(t['new_density'], t['new'])} ({100 * t['chance_density']:.0f}%) | {pc(t['new_other_any'], t['new'])} ({100 * t['chance_other']:.0f}%) | {pc(t['new_none'], t['new'])} |")


def cmd_readme(a):
    """the tables of README.md, between the two marker lines, from the result file"""
    res = json.load(open(os.path.join(a.out, "cionly.json")))
    G = {k: g["models"] for k, g in res["groups"].items()}
    two = res["final"][0] == "stage2"
    head = lambda first: f"| {first} " + HEAD3.replace("|---|", f"|---|---|", 1)  # noqa: E731
    en = "no network: lowest Dowser energy first"
    top = [("no network: Dowser energy alone, lowest first", G["inputs"][en])] if en in G["inputs"] else []
    top += [("70 inputs (the DowserNN descriptor)", G["network"]["70 inputs, 4-2"]), ("75 inputs (+ 5 physics inputs)", G["network"]["75 inputs, 4-2"])]
    top += [("75 inputs + second stage (final)", G["stage2"][FINAL2[1]])] if two else []
    old = "X-ray-trained first and second stage (earlier pipeline)"
    top += [("for comparison: the earlier pipeline, both stages trained on 233 X-ray proteins", G["stage2"][old])] if old in G["stage2"] else []
    n = sum(res["placed_reference"].values())
    L = [MARK[0], "", f"Complex I only, each structure predicted by networks that never saw it; every row at the same number of placed waters ({n:,} over the five structures).", "",
         head("network")] + [row3(lab, {k: v for k, v in r.items() if k != "seeds"}) for lab, r in top]
    L += ["", "![deposited waters and map waters found against the number of placed waters](results_cionly/cionly_curves.png)", ""]
    for key, g in res["groups"].items():
        L += [f"**{g['title']}**", "", head("")] + [row3(lab, r) for lab, r in g["models"].items()] + [""]
    final = G[res["final"][0]][res["final"][1]]
    L += [f"**The final list ({'first and second stage' if two else 'first stage'}), structure by structure**", "", "| structure | placed " + HEAD3.replace("|---|", "|---|---|---|", 1)]
    L += [row3(p, {MODE: {"total": final[MODE]["by_structure"][p]}}, n_placed=True) for p in CI_IDS] + ["", MARK[1]]
    path = os.path.join(os.path.dirname(os.path.abspath(a.out)), "README.md")
    s = open(path).read()
    assert s.count(MARK[0]) == 1 and s.count(MARK[1]) == 1, "README.md needs the two marker lines once each"
    i, j = s.index(MARK[0]), s.index(MARK[1]) + len(MARK[1])
    open(path, "w").write(s[:i] + "\n".join(L) + s[j:])
    print("wrote the tables of", path)


def plot(a, res):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = ["#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2"]
    short = {"X-ray proteins + four Complex I structures": "X-ray proteins + four Complex I", "four Complex I structures, labels as deposited": "Complex I only, labels as deposited",
             "four Complex I structures, final labels": "Complex I only, final labels", FINAL2[1]: "Complex I only, final labels + second stage"}
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharex=True)
    for ax, k, title in ((axes[0], "found", "Deposited internal waters found (%)"), (axes[1], "map_found", "Map waters found (%)")):
        for c, (lab, cv) in zip(col, res["curves"].items()):
            ax.plot(cv["placed"], cv[k], color=c, lw=2, label=short.get(lab, lab))
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel("placed waters, five structures together")
        ax.grid(color="#e6e6e6", lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.axvline(sum(res["placed_reference"].values()), color="#888888", lw=1, ls=":")
    axes[0].legend(frameon=False, fontsize=9, loc="lower right")
    axes[1].annotate("tables are read here", (sum(res["placed_reference"].values()), axes[1].get_ylim()[0]), xytext=(6, 8), textcoords="offset points", fontsize=8.5, color="#555555")
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, "cionly_curves.png"), dpi=200)
    print("wrote", os.path.join(a.out, "cionly_curves.png"))


# ----------------------------------------------------------------------------- self-check
def blind(E, held):
    """the evidence with everything of the held-out structures taken out: their waters carried elsewhere, their maps, the waters carried into them"""
    import copy
    B = copy.copy(E)
    B.S = {p: dict(v) for p, v in E.S.items()}
    for p in CI_IDS:
        if p in held:
            B.S[p].update({"carried": {b: np.zeros((0, 3)) for b in E.S[p]["carried"]}, "peak_pos": np.zeros((0, 3)), "peak_h": np.zeros(0), "map_waters": np.zeros((0, 3))})
        else:
            B.S[p]["carried"] = {b: (np.zeros((0, 3)) if b in held else x) for b, x in E.S[p]["carried"].items()}
    return B


def check_set(E, a, variant, held, folder):
    """problems found in the stored training sets of one fold (empty list: none)"""
    T = fold_name(held)
    bad, train = [], [s for s in CI_IDS if s not in held]
    if sorted(f[:4] for f in os.listdir(folder) if f.endswith("_points.npz")) != sorted(train):
        return [f"{variant}/{T}: the folder does not hold exactly the training structures"]
    Eb = blind(E, held)
    for s in train:
        src = [b for b in train if b != s]
        d = np.load(os.path.join(folder, f"{s}_points.npz"))
        base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
        cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
        cx = {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}
        ref, _ = build_one(Eb, base, cx, s, src, variant, set_seed(variant, held, s))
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


SOFT_RUNS = {"Bx": "runs_cionlysoft_hide", "Bc": "runs_cionlysoft_blunt"}  # softened-energy first stages (energy_soft.py): input code -> their runs folder, + "pair" for ci_pair


def score_runs(a, name, which):
    """the runs folder that holds the networks behind the score file <name>_<which>_<model>.npz"""
    soft = SOFT_RUNS.get(which[:2])
    return os.path.join(os.path.dirname(a.runs), soft + ("pair" if name.endswith("pair") else "") if soft else f"runs_cionly_{name}")


def train_set(a, runs, fold):
    """the folder a runs folder took its training points from (run_all.sh): labels as deposited for v0, else the label variant's set of the fold;
    the softened-energy networks were trained on the final labels (v2)"""
    if os.path.basename(runs).replace("pair", "") in SOFT_RUNS.values():
        return os.path.join(a.work, "v2", fold)
    v = os.path.basename(runs)[len("runs_cionly_"):].replace("pair", "")
    return a.base_features if v == "v0" else os.path.join(a.work, v, fold)


def provenance(d, f, split, fold, train_ids, folder, cache):
    """does what a stored network recorded (training and validation sizes, the mean and spread its inputs were scaled with) follow from the stored
    training set of its own fold? Recomputed the way train.py does it. Returns the problems (empty list: none)"""
    which, _, seed = os.path.basename(f)[:-4].split("_")
    if folder not in cache:
        cache[folder] = (load_points(folder), load_xyz(folder))
    (pid, X, phys, _), xyz = cache[folder]
    if not all((pid == p).any() for p in train_ids):
        return ["a training structure has no points in this set"]
    va = block_validation(pid, xyz, train_ids, np.random.default_rng([int(seed[1:]), zlib.crc32(f"{split}{fold}".encode())]))
    tr = np.isin(pid, train_ids) & ~va
    mu, sd = scaling(inputs(X, phys, which)[tr], which)
    bad = []
    if int(d["n_train"]) != int(tr.sum()) or int(d["n_val"]) != int(va.sum()):
        bad.append("number of training or validation points")
    if d["mu"].shape != mu.shape or not (np.allclose(d["mu"], mu, rtol=1e-4, atol=1e-4) and np.allclose(d["sd"], sd, rtol=1e-4, atol=1e-4)):
        bad.append("mean or spread of the inputs")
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
    say("tally on a made-up structure", all(t[k] == v for k, v in want.items()), str({k: t[k] for k in want if t[k] != want[k]}) if any(t[k] != v for k, v in want.items()) else "")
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
            have = [h for h in HELD if len(h) == 1 or os.path.isdir(os.path.join(a.work, variant, fold_name(h)))]  # two-out folds exist for the final labels only
            bad = [b for held in have for b in check_set(E, a, variant, held, os.path.join(a.work, variant, fold_name(held)))]
            say(f"{variant}: the stored sets of {len(have)} folds rebuilt without the held-out structure(s), label rules", not bad, "; ".join(bad[:3]))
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
                bad = check_set(E, a, variant, (T,), dst)
                say(f"broken copy caught: {name}", bool(bad), bad[0] if bad else "not caught")

            def onto_evidence(d):
                i = np.flatnonzero(d["y"] == 0)[0]
                d["xyz"][i] = E.sites(s, [b for b in CI_IDS if b not in (T, s)])[0]

            def leak(d):  # the set as it would be if the held-out structure's waters had been used
                train = [x for x in CI_IDS if x != T]
                base = dict(np.load(os.path.join(a.base_features, f"{s}_points.npz")))
                cand = np.load(os.path.join(a.features, f"{s}_candidates.npz"))
                out, _ = build_one(E, base, {"X": cand["X"], "phys": cand["phys"], "xyz": cand["xyz"]}, s, [b for b in train if b != s] + [T], "v2",
                                   set_seed("v2", (T,), s))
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
    cache, caught = {}, None
    soft = [os.path.join(os.path.dirname(a.runs), b + s_) for b in SOFT_RUNS.values() for s_ in ("", "pair")]
    for runs in sorted(glob.glob(a.runs_glob)) + [r for r in soft if os.path.isdir(r)]:
        folds = {(f["split"], f["fold"]): f for f in json.load(open(os.path.join(runs, "folds.json")))}
        n, bad = 0, []
        for f in sorted(glob.glob(os.path.join(runs, "ci_*", "*", "*.npz"))):
            d = np.load(f)
            split, name = f.split(os.sep)[-3], f.split(os.sep)[-2]
            fold = folds[(split, name)]
            good = not set(d["train_pids"]) & set(fold["test"]) and set(d["train_pids"]) == set(fold["train"]) and set(d["pid"]) == set(fold["test"]) and int(d["n_val"]) > 0
            n += 1
            if not good:
                say(f"{f}: training structures", False)
            bad += [f"{f}: {b}" for b in provenance(d, f, split, name, fold["train"], train_set(a, runs, name), cache)]
            if caught is None and train_set(a, runs, name) != a.base_features:  # broken copies: a network held against the set of another fold, and against its own fold's set of another label variant
                other = next(k for (sp, k) in folds if sp == split and k != name)
                swap = os.path.join(a.work, "v2" if os.path.basename(runs).endswith("_v1") else "v1", name)
                caught = (provenance(d, f, split, name, fold["train"], train_set(a, runs, other), cache), provenance(d, f, split, name, fold["train"], swap, cache))
        say(f"{runs}: {n} models, none trained or validated on a held-out structure (as the training runs recorded)", n > 0)
        say(f"{runs}: training-set size, validation size and input scaling of every model recomputed from the stored training set of its own fold", not bad, "; ".join(bad[:2]))
    if caught is not None:
        say("broken copy caught: a network held against the training set of another fold", bool(caught[0]), "; ".join(caught[0]))
        say("broken copy caught: a network held against its own fold's set of another label variant", bool(caught[1]), "; ".join(caught[1]))
    # 4b. stored scores: a sample of every score file against a forward pass from the weight files
    cand, rng, wrong = {}, np.random.default_rng(0), None
    for sf in sorted(glob.glob(os.path.join(a.work, "scores", "*.npz"))):
        name, which, tag = os.path.basename(sf)[:-4].split("_")
        arch, seeds = arch_seeds(tag)
        if arch not in ARCHS:  # not a network of train.py: gradient boosting, fitted again from its training sets by boost1.py selfcheck
            continue
        runs, split = score_runs(a, name, which), "ci_pair" if name.endswith("pair") else "ci_only"
        hidden = hide_rate(which) is not None and which.endswith("h")  # scores with the energy input at each network's stored mean (score --hide-energy)
        net = which[:-1] if hidden else which
        S, worst = np.load(sf), 0.0
        for key in S.files:
            pid, fold = key.split("@") if "@" in key else (key, key)
            if pid not in cand:
                c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
                pick = np.sort(rng.choice(len(c["xyz"]), 2000, replace=False))
                cand[pid] = (pick, c["X"][pick], c["phys"][pick])
            pick, X, phys = cand[pid]
            Z, M, e = inputs(X, phys, net), S[key][:, pick], X.shape[1] + PHYS.index("e")
            for k, seed in enumerate(seeds):
                d, W = model(runs, split, fold, net, arch, seed)
                if hidden:
                    Z = Z.copy()
                    Z[:, e] = d["mu"][e]
                worst = max(worst, float(np.abs(margin(Z, d["mu"], d["sd"], W) - M[k]).max()))
            if wrong is None and split == "ci_only":  # broken copy: the same scores against the weights of another fold
                d, W = model(runs, split, next(c for c in CI_IDS if c != fold), net, arch, seeds[0])
                wrong = float(np.abs(margin(Z, d["mu"], d["sd"], W) - M[0]).max())
        say(f"scores {os.path.basename(sf)[:-4]}: forward pass from the weight files, 2,000 points per structure", worst < 5e-3, f"largest difference {worst:.1e}")
    if wrong is not None:
        say("broken copy caught: scores held against the weights of another fold", wrong > 0.1, f"largest difference {wrong:.1f}")
    # 5. second stage: each stored list against the stored scores, by the properties that define the walk (not by running it again)
    ER = Evidence(a.work, a.features)
    lists = {}
    for f in sorted(glob.glob(os.path.join(a.work, "stage2_*.npz"))):
        z, tag = np.load(f), os.path.basename(f)[len("stage2_"):-4]
        P = np.load(os.path.join(a.work, "scores", "%s_%s_%s.npz" % stage2_first(tag)))
        bad = []
        for T in CI_IDS:
            xyz, p = ER.cand[T]["xyz"], ens_p(P[T])
            pool, q, acc, sc = z[f"{T}|pool"], z[f"{T}|q"], z[f"{T}|i"], z[f"{T}|s"]
            s_all = q.astype(np.float64) * p[pool]
            pos = {int(i): k for k, i in enumerate(pool)}
            placed = np.zeros(len(pool), bool)
            placed[[pos[int(i)] for i in acc]] = True
            near, rest = cKDTree(xyz[acc]).query_ball_point(xyz[pool[~placed]], MIN_SEP), s_all[~placed]
            blocked = all(len(j) and sc[j].max() >= rest[k] - 1e-6 for k, j in enumerate(near))
            good = (np.array_equal(pool, np.flatnonzero(p >= 0.5)) and np.allclose(sc, s_all[placed][np.argsort(-s_all[placed], kind="stable")], atol=1e-6) and (np.diff(sc) <= 1e-12).all()
                    and not len(cKDTree(xyz[acc]).query_pairs(MIN_SEP)) and blocked)
            if not good:
                bad.append(T)
            lists[(tag, T)] = set(acc.tolist())
        say(f"second stage {tag}: every p >= 0.5 point is in the pool, score = q x p, best first, 2.4 A apart, every point left out lies within 2.4 A of a placed one that scores at least as high", not bad, str(bad) if bad else "")
    for (tag, T), acc in sorted(lists.items()):
        if tag.endswith("_shuffled") and (tag[:-len("_shuffled")], T) in lists and T == CI_IDS[0]:
            same = len(acc & lists[(tag[:-len("_shuffled")], T)]) / len(acc)
            say(f"second stage {tag}: the shuffled-label control is a different list ({T})", same < 0.9, f"{100 * same:.0f}% of its waters are in the real list")
    # 6. second stage, leak rule: every stored second stage fitted again, for every structure, with made-up waters in place of the structure's own
    FILES = [(f, target, s0, which) for f, target, s0, which in (("stage2_v2_rest.npz", "rest", 0, "B"), ("stage2_v2_rest_s5.npz", "rest", 5, "B"), ("stage2_v2_beside.npz", "beside", 0, "B"),
                                                                 ("stage2_v2-Apdab_rest.npz", "rest", 0, "Apdab")) if os.path.exists(os.path.join(a.work, f))]
    if FILES:
        import position as PO
        Z = {f: np.load(os.path.join(a.work, f)) for f, _, _, _ in FILES}
        same = lambda z, T, pool, q, acc: bool(np.array_equal(pool, z[f"{T}|pool"]) and np.abs(q - z[f"{T}|q"]).max() < 1e-5 and np.array_equal(acc, z[f"{T}|i"]))  # noqa: E731
        for which in dict.fromkeys(w for _, _, _, w in FILES):
            outer, nested = np.load(os.path.join(a.work, "scores", f"v2_{which}_{a.arch}.npz")), np.load(os.path.join(a.work, "scores", f"v2pair_{which}_{a.arch}.npz"))
            for T in CI_IDS:
                xyz = ER.cand[T]["xyz"]
                made_up = xyz[np.random.default_rng(0).choice(len(xyz), len(ER.cand[T]["water"]), replace=False)]
                X, lab, pool, XT, p = stage2_data(a, PO, ER, outer, nested, T, wat_T=made_up, which=which)
                for f, target, s0, w in FILES:
                    if w == which:
                        q, acc = stage2_fit(xyz, X, lab, pool, XT, p, target, range(s0, s0 + a.refits))[:2]
                        say(f"{f} fitted again for {T} with made-up waters in place of its own: the stored q and the stored list", same(Z[f], T, pool, q, acc), f"largest difference in q {np.abs(q - Z[f][f'{T}|q']).max():.1e}")
                if which == "B" and T in ("8OM1", "6YJ4") and "stage2_v2_rest.npz" in Z:
                    z, n = Z["stage2_v2_rest.npz"], N_REF[T]
                    X, lab, pool, XT, p = stage2_data(a, PO, ER, outer, nested, T, leak=True)
                    q, acc = stage2_fit(xyz, X, lab, pool, XT, p, "rest", range(a.refits))[:2]
                    say(f"broken copy caught: a second stage trained with {T}'s own points and waters among its rows", not same(z, T, pool, q, acc),
                        f"q differs by up to {np.abs(q - z[f'{T}|q']).max():.2f}; deposited waters found at the cut {tally(ER, T, acc[:n])['found']} against {tally(ER, T, z[f'{T}|i'][:n])['found']} stored")
        # 7. the no-energy list: no Dowser energy among the inputs of its first or its second stage. The energies of a structure are shuffled among its points; nothing may change
        if "stage2_v2-Apdab_rest.npz" in Z:
            T, ecol = "6YJ4", PO.N_X - len(PHYS) + PHYS.index("e")
            P = PO.protein(a, T)
            perm = np.random.default_rng(1).permutation(len(P["E"]))
            Zs = P["Z"].copy()
            Zs[:, ecol] = P["Z"][perm, ecol]
            shuffled = dict(P, Z=Zs, E=P["E"][perm])
            c = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
            ph = c["phys"].copy()
            ph[:, PHYS.index("e")] = ph[perm, PHYS.index("e")]
            for which, name in (("Apdab", "no-energy"), ("B", "75-input")):
                m = np.load(os.path.join(a.work, "scores", f"v2_{which}_{a.arch}.npz"))[T]
                pool = np.flatnonzero(ens_p(m) >= 0.5)[::7]
                unchanged = bool(np.array_equal(inputs(c["X"], c["phys"], which), inputs(c["X"], ph, which)) and np.array_equal(stage2_inputs(PO, P, m, pool, which), stage2_inputs(PO, shuffled, m, pool, which)))
                if which == "Apdab":
                    say(f"{T}: the inputs of the no-energy first and second stage are the same after the Dowser energies of the structure are shuffled ({len(pool):,} points)", unchanged)
                else:
                    say("broken copy caught: the 75-input list's inputs do change when the energies are shuffled", not unchanged)
            # end to end: the second stage of T fitted again with the Dowser energies of all five structures scrambled among their points
            saved = {s_: PO.protein(a, s_) for s_ in CI_IDS}
            try:
                for s_ in CI_IDS:
                    pm = np.random.default_rng(2).permutation(len(saved[s_]["E"]))
                    Zs = saved[s_]["Z"].copy()
                    Zs[:, ecol] = saved[s_]["Z"][pm, ecol]
                    PO._P[s_] = dict(saved[s_], Z=Zs, E=saved[s_]["E"][pm])
                for which, f in (("Apdab", "stage2_v2-Apdab_rest.npz"), ("B", "stage2_v2_rest.npz")):
                    if f in Z:
                        outer, nested = np.load(os.path.join(a.work, "scores", f"v2_{which}_{a.arch}.npz")), np.load(os.path.join(a.work, "scores", f"v2pair_{which}_{a.arch}.npz"))
                        X, lab, pool, XT, p = stage2_data(a, PO, ER, outer, nested, T, which=which)
                        q, acc = stage2_fit(ER.cand[T]["xyz"], X, lab, pool, XT, p, "rest", range(a.refits))[:2]
                        dq = float(np.abs(q - Z[f][f"{T}|q"]).max())
                        if which == "Apdab":
                            say(f"{f} fitted again for {T} with the Dowser energies of all five structures scrambled: the stored q and the stored list", same(Z[f], T, pool, q, acc), f"largest difference in q {dq:.1e}")
                        else:
                            say("broken copy caught: the 75-input second stage fitted with scrambled energies does not give its stored scores", not same(Z[f], T, pool, q, acc), f"q differs by up to {dq:.2f}")
            finally:
                PO._P.update(saved)
            keep = stage2_keep(PO, "Apdab")
            left = [("input", int(k)) if k < PO.N_X else PO.FIELD_NAMES[k - PO.N_X] for k in sorted(set(stage2_keep(PO, "B")) - set(keep))]
            say("the no-energy second stage leaves out the energy input and the three energy columns of the field", left == [("input", ecol), "E_above_min_1.0", "E_above_min_1.5", "share_lower_E_1.5"], str(left))
    print("SELF-CHECK", "PASSED" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["evidence", "build", "score", "stage2", "tally", "waters", "report", "readme", "selfcheck"])
    ap.add_argument("--out", default="results_cionly")
    ap.add_argument("--list", default="scores:v2_B_h4", help="waters: the placed list written out")
    ap.add_argument("--first", default="B", help="stage2, waters: input code of the first stage (B = all 75 inputs; Apdab = no Dowser energy, and then none in the second stage either; "
                                             "Bx50 = B with Dowser energy hidden in half the training rows of both stages)")
    ap.add_argument("--also", default=None, help="waters: a second list to cross-reference")
    ap.add_argument("--also-name", default="other", help="waters: name of the second list in the column <name>_rank")
    ap.add_argument("--suffix", default="", help="waters: suffix of the output file names")
    ap.add_argument("--final-stage2", action="store_true", help="report: the second stage is part of the final pipeline (drawn in the figure)")
    ap.add_argument("--labels", default="v2", help="label variant whose waters the second stage is trained on")
    ap.add_argument("--arch", default="h4", help="stage2, waters: model tag of the first stage (h4; hgb = gradient boosting, boost1.py; <tag>.s2 = second set of seeds)")
    ap.add_argument("--targets", nargs="*", default=["beside", "rest"], help="second stage: a water against the points beside one / against every other point")
    ap.add_argument("--refits", type=int, default=5)
    ap.add_argument("--seed0", type=int, default=0, help="second stage: first refit seed (5: a second, disjoint set of five refits)")
    ap.add_argument("--shuffle", action="store_true", help="second stage trained on shuffled labels (control)")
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
    ap.add_argument("--hide-energy", action="store_true", help="score: Bx networks with the Dowser-energy input at each network's stored mean (hidden at test time); stored under the code <inputs>h")
    ap.add_argument("--archs", nargs="*", default=["h4"])
    ap.add_argument("--models", nargs="*", default=[])
    ap.add_argument("--match", default=None, help="label of the model whose number of placed waters (p >= 0.5) every list is also cut to; ref: the numbers in N_REF")
    ap.add_argument("--tag", default="pilot")
    a = ap.parse_args()
    {"evidence": cmd_evidence, "build": cmd_build, "score": cmd_score, "stage2": cmd_stage2, "tally": cmd_tally, "waters": cmd_waters, "report": cmd_report,
     "readme": cmd_readme, "selfcheck": cmd_selfcheck}[a.cmd](a)
