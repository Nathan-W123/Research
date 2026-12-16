"""Do the Complex I placed waters sit on cryo-EM density?

Each structure's deposited EMDB map is searched for density peaks: local maxima at least 2 A from every modelled
non-water atom. A peak's height is measured between two levels of the same map:
  0 = the median map value at cavity points with no modelled water within 2.4 A (empty cavity)
  1 = the median map value at the modelled non-water atoms within 8 A of the peak (local protein density)
A point is "on a density peak" when such a peak of at least H_MIN lies within 1 A of it. For points that are not
on a modelled water, peaks within 1 A of a modelled water are left out (they belong to that water).

Anchors that say how to read the rate:
  own waters            the structure's internal modelled waters; they were built into this map, so this is a ceiling
  known-missing waters  waters modelled in another Complex I structure, carried over (scripts/xstruct.py), where
                        this structure has no water within 2.4 A: real waters elsewhere that this model lacks
  random points         random cavity points with no modelled water within 2.4 A: chance

  python3 scripts/mapcheck.py fetch          # downloads the five maps to data/maps (3.5 GB)
  python3 scripts/mapcheck.py selfcheck      # map reader on a synthetic map, map-model registration, peak finder
  python3 scripts/mapcheck.py run            # -> results_map/mapcheck.json, mapcheck.md
  python3 scripts/mapcheck.py plot           # -> results_map/mapcheck.png
"""
import argparse
import gzip
import json
import os
import shutil
import sys
import tempfile
import urllib.request
import zlib
from types import SimpleNamespace

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import xstruct as XS  # noqa: E402
from evaluate import MATCH_R  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, load_part, place, tally  # noqa: E402
from train import CI_IDS  # noqa: E402

EMDB = {"8OM1": 16965, "7R44": 14266, "7O71": 12742, "6YJ4": 10815, "7ZMB": 14794}  # "associated EM volume" of each PDB entry
MAP_KIND = {"8OM1": "sharpened", "7R44": "composite of 3 focused maps", "7O71": "RELION post-processed",
            "6YJ4": "RELION post-processed", "7ZMB": "density-modified"}  # from the EMDB headers
URL = "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-{e}/map/emd_{e}.map.gz"
D_PROT = 2.0      # a peak closer than this to a modelled non-water atom is that atom's density
D_NEAR = 5.0      # ... and one further than this from all of them is bulk solvent
R_LEVEL = 8.0     # non-water atoms within this distance set the local protein level
MIN_ATOMS = 20    # ... at least this many
H_MIN = 0.5       # smallest peak height that counts; `run` replaces it by the height in H_GRID that best separates
                  # own waters from random cavity points over the five maps (placed waters play no part in the choice)
H_GRID = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
SPLITS = XS.SPLITS


# ----------------------------------------------------------------------------- map
def read_mrc(path):
    """MRC / CCP4 map, mode 2, orthogonal cell. Position of a voxel along an axis = (index + start) * voxel + origin."""
    h = np.fromfile(path, dtype="<i4", count=256)
    hf = h.view("<f4")
    nc, nr, ns = (int(v) for v in h[0:3])
    if h[3] != 2:
        raise ValueError(f"{path}: mode {h[3]} is not supported")
    if not np.allclose(hf[13:16], 90.0):
        raise ValueError(f"{path}: cell is not orthogonal")
    crs = [int(v) - 1 for v in h[16:19]]  # axis (0 x, 1 y, 2 z) of columns, rows, sections
    if sorted(crs) != [0, 1, 2]:
        raise ValueError(f"{path}: bad axis order {crs}")
    start_crs = h[4:7].astype(float)
    data = np.memmap(path, dtype="<f4", mode="r", offset=1024 + int(h[23]), shape=(ns, nr, nc))
    return {"data": data, "vox": (hf[10:13] / h[7:10]).astype(float), "origin": hf[49:52].astype(float),
            "start": np.array([start_crs[crs.index(a)] for a in range(3)]),  # start along x, y, z
            "dim": {crs[0]: 2, crs[1]: 1, crs[2]: 0}}  # x/y/z axis -> dimension of data (sections, rows, columns)


def grid_of(M, pts):
    return (pts - M["origin"]) / M["vox"] - M["start"]


def sample(M, pts):
    """trilinear interpolation of the map at pts (N, 3); nan outside the map"""
    g = grid_of(M, np.asarray(pts, float))
    i0 = np.floor(g).astype(np.int64)
    f = g - i0
    shape = M["data"].shape
    out = np.zeros(len(g))
    inside = np.ones(len(g), bool)
    for corner in np.ndindex(2, 2, 2):
        idx = i0 + np.array(corner)
        w = np.prod(np.where(np.array(corner) == 1, f, 1.0 - f), axis=1)
        sel = [None] * 3
        for a in range(3):
            sel[M["dim"][a]] = idx[:, a]
        good = np.all([(sel[d] >= 0) & (sel[d] < shape[d]) for d in range(3)], axis=0)
        inside &= good
        v = np.zeros(len(g))
        v[good] = M["data"][sel[0][good], sel[1][good], sel[2][good]]
        out += w * v
    out[~inside] = np.nan
    return out


def find_peaks(M, lo, hi):
    """local maxima (26 neighbours) of the map inside the box lo..hi (A); position refined by a parabola along
    each axis. Returns positions (A) and map values."""
    shape = M["data"].shape
    g0 = np.floor(grid_of(M, lo)).astype(int) - 1
    g1 = np.ceil(grid_of(M, hi)).astype(int) + 2
    sl = [None] * 3
    for a in range(3):
        d = M["dim"][a]
        g0[a], g1[a] = max(g0[a], 0), min(g1[a], shape[d])
        sl[d] = slice(g0[a], g1[a])
    sub = np.asarray(M["data"][tuple(sl)], dtype=np.float32)
    sub = np.moveaxis(sub, [M["dim"][0], M["dim"][1], M["dim"][2]], [0, 1, 2])  # -> x, y, z
    mx = ndimage.maximum_filter(sub, size=3, mode="constant", cval=np.inf)
    ii = np.argwhere((sub == mx) & (sub > ndimage.minimum_filter(sub, size=3, mode="nearest")))  # flat regions (masked maps) are not peaks
    ii = ii[np.all((ii > 0) & (ii < np.array(sub.shape) - 1), axis=1)]
    h = sub[tuple(ii.T)].astype(float)
    off = np.zeros((len(ii), 3))
    for a in range(3):
        e = np.zeros(3, int)
        e[a] = 1
        m, p = sub[tuple((ii - e).T)].astype(float), sub[tuple((ii + e).T)].astype(float)
        curv = m - 2.0 * h + p
        off[:, a] = np.where(curv < 0, 0.5 * (m - p) / np.where(curv < 0, curv, -1.0), 0.0)
    pos = (ii + np.clip(off, -0.5, 0.5) + g0 + M["start"]) * M["vox"] + M["origin"]
    order = np.argsort(-h)  # voxels that tie give the same peak twice: keep one of any two within half a voxel
    pos, h = pos[order], h[order]
    drop = np.zeros(len(h), bool)
    for i, j in cKDTree(pos).query_pairs(0.5 * float(M["vox"].min())):
        drop[max(i, j)] = True
    return pos[~drop], h[~drop]


class Density:
    """one structure's map: its peaks with their heights on the 0 (empty cavity) .. 1 (local protein) scale"""

    def __init__(self, pid, S, cand_xyz, water_xyz, maps_dir):
        self.M = M = read_mrc(os.path.join(maps_dir, f"emd_{EMDB[pid]}.map"))
        self.heavy = S["heavy"]
        self.tree_heavy = cKDTree(self.heavy)
        self.rho_heavy = sample(M, self.heavy)
        if np.isnan(self.rho_heavy).mean() > 0.01:
            raise ValueError(f"{pid}: {100 * np.isnan(self.rho_heavy).mean():.0f}% of the atoms lie outside the map")
        dw = cKDTree(water_xyz).query(cand_xyz)[0]
        rng = np.random.default_rng(zlib.crc32((pid + "base").encode()))
        iso = np.flatnonzero(dw > MIN_SEP)
        self.base = float(np.nanmedian(sample(M, cand_xyz[rng.choice(iso, min(20000, len(iso)), replace=False)])))
        pos, h = find_peaks(M, self.heavy.min(0) - D_NEAR - 1, self.heavy.max(0) + D_NEAR + 1)
        d = self.tree_heavy.query(pos)[0]
        keep = (d >= D_PROT) & (d <= D_NEAR) & (h > self.base)
        pos, h = pos[keep], h[keep]
        lv = self.level(pos)
        ok = ~np.isnan(lv) & (lv > self.base)
        self.pos, self.height = pos[ok], (h[ok] - self.base) / (lv[ok] - self.base)
        self.own = cKDTree(water_xyz).query(self.pos)[0] <= MATCH_R  # the peak of a modelled water
        self.tree_all = cKDTree(self.pos)
        self.free = np.flatnonzero(~self.own)
        self.tree_free = cKDTree(self.pos[self.free])

    def level(self, pts):
        nb = self.tree_heavy.query_ball_point(pts, R_LEVEL)
        return np.array([np.nanmedian(self.rho_heavy[i]) if len(i) >= MIN_ATOMS else np.nan for i in nb])

    def best(self, pts, free):
        """height of the highest peak within 1 A of each point (-1 if none). free: leave out peaks of modelled waters"""
        if len(pts) == 0:
            return np.zeros(0)
        tree, hh = (self.tree_free, self.height[self.free]) if free else (self.tree_all, self.height)
        return np.array([hh[j].max() if len(j) else -1.0 for j in tree.query_ball_point(pts, MATCH_R)])

    def registration(self, n=20000, shift=3.0):
        """mean map value at the atoms and at the same atoms moved by `shift` along +-x, +-y, +-z"""
        rng = np.random.default_rng(0)
        at = self.heavy[rng.choice(len(self.heavy), min(n, len(self.heavy)), replace=False)]
        moved = [np.nanmean(sample(self.M, at + s * np.eye(3)[a] * shift)) for a in range(3) for s in (1, -1)]
        return float(np.nanmean(sample(self.M, at))), [float(v) for v in moved]

    def map_waters(self, water_xyz, cand_xyz, h_min):
        """density peaks the model lacks: height >= h_min, no modelled water within 2.4 A, 2.4 A apart (highest
        first). Returns positions and whether each is internal (on the cavity grid)."""
        idx = np.flatnonzero(self.height >= h_min)
        idx = idx[cKDTree(water_xyz).query(self.pos[idx])[0] > MIN_SEP]
        idx = idx[np.argsort(-self.height[idx])]
        x = self.pos[idx]
        x = x[greedy(x, np.arange(len(x)), MIN_SEP)] if len(x) else x
        internal = cKDTree(cand_xyz).query(x)[0] <= XS.G_INT if len(x) else np.zeros(0, bool)
        return x, internal


# ----------------------------------------------------------------------------- counting
def counts(h):
    return {"n": int(len(h)), **{f"{t:g}": int((h >= t).sum()) for t in H_GRID}}


def add(*ds):
    return {k: sum(d[k] for d in ds) for k in ds[0]}


def pct(d, t=None):
    return 100.0 * d[f"{H_MIN if t is None else t:g}"] / d["n"] if d["n"] else float("nan")


def share(f, t, n):
    """share of a set that behaves like the yardstick: its rate placed between chance (n) and the yardstick (t)"""
    return (f - n) / (t - n) if t > n else float("nan")


def found_elsewhere(F):
    return np.array([ok & (dw <= MATCH_R) for ok, dw in F.values()]).any(0)


def crosstab(m, fe, h):
    """the two tests on the points m: found as a modelled water in another structure (fe), on a density peak here"""
    pk = h >= H_MIN
    return {"n": int(m.sum()), "elsewhere_only": int((m & fe & ~pk).sum()), "peak_only": int((m & ~fe & pk).sum()),
            "both": int((m & fe & pk).sum()), "neither": int((m & ~fe & ~pk).sum())}


def known_missing(f):
    """the known-missing set used as a yardstick: waters of the related structure (the other mammal, or the same
    species), when there are at least 100. Waters of the more distant structures often do not exist here."""
    return f["known-missing, related"] if f["known-missing, related"]["n"] >= 100 else None


def cmd_run(a):
    global H_MIN
    X = XS.Complexes(a.ci_dir)
    ns = SimpleNamespace(runs=a.base_runs, cache=a.cache, features=a.features)
    out = {"settings": {"H_MIN": H_MIN, "H_GRID": H_GRID, "D_PROT": D_PROT, "D_NEAR": D_NEAR, "R_LEVEL": R_LEVEL, "tag": a.tag, "arch": a.arch},
           "maps": {}, "fixed": {}, "splits": {}}
    D, cand, fix, extra, mapw, rnd_iso = {}, {}, {}, {}, {}, {}
    for pid in CI_IDS:  # everything that does not depend on the model
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        cand[pid] = cd = {"xyz": c["xyz"].astype(np.float64), "water": c["water_xyz"].astype(np.float64), "pos": c["pos_xyz"].astype(np.float64)}
        cd["dw"] = cKDTree(cd["water"]).query(cd["xyz"])[0]
        D[pid] = d = Density(pid, X.S[pid], cd["xyz"], cd["water"], a.maps)
        at, moved = d.registration()
        out["maps"][pid] = {"emdb": EMDB[pid], "kind": MAP_KIND[pid], "voxel": float(d.M["vox"][0]), "base": d.base, "at_atoms": at,
                            "at_moved_atoms": moved, "peaks": int(len(d.pos)), "peaks_free": int(len(d.free))}
        rng = np.random.default_rng(zlib.crc32(pid.encode()))
        k = XS.klass(cd["dw"])
        f = {"own waters": counts(d.best(cd["pos"], False))}
        for name, kk in (("beside", 1), ("isolated", 2)):
            idx = XS.spaced_sample(cd["xyz"], np.flatnonzero(k == kk), a.n_random, rng)
            hr = d.best(cd["xyz"][idx], True)
            f[f"random, {name}"] = counts(hr)
            if name == "isolated":  # chance level of the two tests together
                rnd_iso[pid] = (hr, found_elsewhere(X.found(pid, cd["xyz"][idx])), cd["xyz"][idx])
        extra[pid] = {"related": XS.added_waters(X, pid, cd, [XS.RELATED[pid]] if pid in XS.RELATED else []),
                      "all": XS.added_waters(X, pid, cd, XS.SOURCES[pid])}
        for name, (xw, internal) in extra[pid].items():
            f[f"known-missing, {name}"] = counts(d.best(xw[internal], True))
        fix[pid] = f
        print(pid, f"map values: atoms {at:.3g}, moved atoms {np.mean(moved):.3g}, empty cavity {d.base:.3g};", len(d.pos), "peaks;",
              "own waters on a peak", f"{pct(f['own waters']):.1f}%;", "random isolated", f"{pct(f['random, isolated']):.1f}%", flush=True)
    # the peak height that best separates own waters from random cavity points, pooled over the maps
    own, rnd = add(*[fix[p]["own waters"] for p in CI_IDS]), add(*[fix[p]["random, isolated"] for p in CI_IDS])
    sep = {f"{t:g}": pct(own, t) - pct(rnd, t) for t in H_GRID}
    H_MIN = max(H_GRID, key=lambda t: sep[f"{t:g}"])
    out["settings"].update({"H_MIN": H_MIN, "separation": sep})
    print("own waters minus random points on a peak, by height:", {k: round(v, 1) for k, v in sep.items()}, "-> height", H_MIN, flush=True)
    for pid in CI_IDS:
        mapw[pid] = D[pid].map_waters(cand[pid]["water"], cand[pid]["xyz"], H_MIN)
        mw, mi = mapw[pid]
        fix[pid]["map waters"] = {"all": int(len(mw)), "internal": int(mi.sum()),
                                  "found_elsewhere": int(found_elsewhere(X.found(pid, mw[mi])).sum()) if mi.any() else 0}
        fix[pid]["own found elsewhere"] = int(found_elsewhere(X.found(pid, cand[pid]["pos"])).sum())
        hr, fe, _ = rnd_iso[pid]
        fix[pid]["evidence, random isolated"] = crosstab(np.ones(len(hr), bool), fe, hr)
    out["fixed"] = fix
    for split in a.splits:
        res = {"label": SPLITS[split], "by_structure": {}}
        tl = []
        for c in load_part(ns, a.tag, a.arch, split):
            pid = c["pid"]
            d, cd = D[pid], cand[pid]
            p = ens_p(c["m"])
            acc = place(c, p, nms=MIN_SEP)  # the reference pipeline's placement
            tl.append(tally(c, acc))
            xa, pa = cd["xyz"][acc], p[acc]
            ka = XS.klass(cd["dw"][acc])
            h = np.where(ka == 0, d.best(xa, False), d.best(xa, True))
            row = {"placed": int(len(acc)), "n_internal": int(len(cd["pos"])),
                   "sets": {"placed, on a water": counts(h[ka == 0]), "placed, beside a water": counts(h[ka == 1]), "placed, isolated": counts(h[ka == 2])}}
            # the two tests together, for the false waters: a modelled water in another structure, a density peak here
            fe = found_elsewhere(X.found(pid, xa))
            row["evidence"] = {name: crosstab(m, fe, h) for name, m in (("beside", ka == 1), ("isolated", ka == 2))}
            # every placed water by model probability: on a modelled water of its own structure, else supported by
            # another structure's water or a density peak, else by neither
            sup = fe | (h >= H_MIN)
            row["support_by_p"] = [{"lo": lo, "hi": min(hi, 1.0), "n": int(m.sum()), "own": int((m & (ka == 0)).sum()),
                                    "other": int((m & (ka > 0) & sup).sum()), "neither": int((m & (ka > 0) & ~sup).sum())}
                                   for lo, hi in XS.P_BINS if lo >= 0.5 for m in [(pa >= lo) & (pa < hi)]]
            # isolated points by model probability: unplaced below 0.5, placed above
            rng = np.random.default_rng(zlib.crc32((pid + split).encode()))
            k = XS.klass(cd["dw"])
            unplaced = np.ones(len(p), bool)
            unplaced[acc] = False
            row["by_p"] = []
            for lo, hi in XS.P_BINS:
                if lo >= 0.5:
                    hh = h[(ka == 2) & (pa >= lo) & (pa < hi)]
                else:
                    idx = XS.spaced_sample(cd["xyz"], np.flatnonzero(unplaced & (k == 2) & (p >= lo) & (p < hi)), a.n_random, rng)
                    hh = d.best(cd["xyz"][idx], True)
                row["by_p"].append({"lo": lo, "hi": min(hi, 1.0), **counts(hh)})
            # tallies against fuller references (numerator and denominator from the same reference)
            mw, mi = mapw[pid]
            row["refs"] = {"deposited": XS.tally_ref(xa, cd["water"], cd["pos"]),
                           "map": XS.tally_ref(xa, np.vstack([cd["water"], mw]), np.vstack([cd["pos"], mw[mi]]))}
            xw, xi = extra[pid]["all"]
            far = cKDTree(mw).query(xw)[0] > MIN_SEP if len(mw) and len(xw) else np.ones(len(xw), bool)
            row["refs"]["map+all"] = XS.tally_ref(xa, np.vstack([cd["water"], mw, xw[far]]), np.vstack([cd["pos"], mw[mi], xw[far & xi]]))
            row["map_waters_recovered"] = int((cKDTree(xa).query(mw[mi])[0] <= MATCH_R).sum()) if mi.any() else 0
            row["random_isolated_placed"] = int((cKDTree(xa).query(rnd_iso[pid][2])[0] <= MATCH_R).sum())  # chance of lying within 1 A of a placed water
            res["by_structure"][pid] = row
            print(split, pid, "placed", len(acc), "isolated false on a peak", f"{pct(row['sets']['placed, isolated']):.1f}%", flush=True)
        n_pos = sum(t["n_pos"] for t in tl)
        res["reference"] = {"recovered_pct": 100.0 * sum(t["rec"] for t in tl) / n_pos, "false_per_100": 100.0 * sum(t["false"] for t in tl) / n_pos}
        out["splits"][split] = res
    os.makedirs(a.out, exist_ok=True)
    json.dump(out, open(os.path.join(a.out, "mapcheck.json"), "w"), indent=1)
    write_md(a, out)


# ----------------------------------------------------------------------------- report
def summary(out, split):
    """pooled sets, per-structure shares and the count-weighted shares for one split"""
    F, B = out["fixed"], out["splits"][split]["by_structure"]
    ids = [p for p in CI_IDS if p in B]
    pooled = {name: add(*[F[p][name] for p in ids]) for name in ("own waters", "known-missing, related", "known-missing, all", "random, beside", "random, isolated")}
    pooled.update({name: add(*[B[p]["sets"][name] for p in ids]) for name in ("placed, on a water", "placed, beside a water", "placed, isolated")})
    est = {}
    for t in H_GRID:
        rows = {}
        for p in ids:
            f, n = pct(B[p]["sets"]["placed, isolated"], t), pct(F[p]["random, isolated"], t)
            km = known_missing(F[p])
            rows[p] = {"w": B[p]["sets"]["placed, isolated"]["n"], "own": share(f, pct(F[p]["own waters"], t), n),
                       "known": share(f, pct(km, t), n) if km else float("nan")}
        w = np.array([rows[p]["w"] for p in ids], float)
        est[f"{t:g}"] = {"by_structure": rows}
        for key in ("own", "known"):
            v = np.array([rows[p][key] for p in ids])
            ok = ~np.isnan(v)
            est[f"{t:g}"][key] = float((w[ok] * v[ok]).sum() / w[ok].sum()) if ok.any() else float("nan")
    return ids, pooled, est


def write_md(a, out):
    global H_MIN
    H_MIN = out["settings"]["H_MIN"]
    F = out["fixed"]
    L = ["### Do the Complex I placed waters sit on cryo-EM density?", "",
         f"Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). "
         f"A density peak is a local maximum of the deposited map at least {D_PROT:g} Å from every modelled non-water atom. "
         f"Its height is 0 at the map's empty-cavity level and 1 at the level of the modelled atoms within {R_LEVEL:g} Å. "
         f"A point is on a peak when one of height ≥ {H_MIN:g} lies within 1 Å; for points not on a modelled water, peaks within 1 Å of a modelled water are left out. "
         f"{H_MIN:g} is the height that best separates own waters from random cavity points over the five maps (own minus random, by height: " +
         ", ".join(f"{k}: {v:.1f}" for k, v in out["settings"]["separation"].items()) + ").", "",
         "Maps and registration (mean map value at the atoms, and at the same atoms moved 3 Å in six directions):", "",
         "| Structure | map | kind | voxel, Å | at atoms | at moved atoms | empty cavity | peaks kept |", "|---|---|---|---|---|---|---|---|"]
    for p, m in out["maps"].items():
        L.append(f"| {p} | EMD-{m['emdb']} | {m['kind']} | {m['voxel']:.3f} | {m['at_atoms']:.3g} | {np.mean(m['at_moved_atoms']):.3g} | {m['base']:.3g} | {m['peaks']} |")
    L.append("")
    for split, res in out["splits"].items():
        ids, pooled, est = summary(out, split)
        B = res["by_structure"]
        L += [f"#### Placements from models {res['label']}", "", f"**1. On a density peak of height ≥ {H_MIN:g}, % (other heights beside it).**", "",
              "| Point set | points | on a peak, % | " + " | ".join(f"≥ {t:g}" for t in H_GRID if t != H_MIN) + " |", "|---|---|---|" + "---|" * (len(H_GRID) - 1)]
        names = {"own waters": "own internal waters (built into this map)", "known-missing, related": "known-missing waters, from the related structure",
                 "known-missing, all": "known-missing waters, from all four others", "placed, on a water": "placed, on a modelled water",
                 "placed, beside a water": "placed, beside a modelled water: false", "placed, isolated": "placed, isolated: false",
                 "random, beside": "random cavity points, beside a water", "random, isolated": "random cavity points, isolated"}
        for name, label in names.items():
            d = pooled[name]
            L.append(f"| {label} | {d['n']} | {pct(d):.1f} | " + " | ".join(f"{pct(d, t):.1f}" for t in H_GRID if t != H_MIN) + " |")
        L += ["", "By structure, on a peak, % (points):", "",
              "| Structure | own waters | known-missing, related | known-missing, all four | placed, isolated | random, isolated | "
"isolated false waters that behave like own waters | ... like the related structure's waters that this model lacks |", "|---|---|---|---|---|---|---|---|"]
        e = est[f"{H_MIN:g}"]
        cell = lambda d: f"{pct(d):.1f} ({d['n']})" if d["n"] else "–"  # noqa: E731
        sh = lambda v: "–" if np.isnan(v) else f"{100 * v:.0f}%"  # noqa: E731
        for p in ids:
            L.append(f"| {p} | {cell(F[p]['own waters'])} | {cell(F[p]['known-missing, related'])} | {cell(F[p]['known-missing, all'])} | "
                     f"{cell(B[p]['sets']['placed, isolated'])} | {cell(F[p]['random, isolated'])} | {sh(e['by_structure'][p]['own'])} | {sh(e['by_structure'][p]['known'])} |")
        L += ["", f"Weighted by each structure's isolated false waters, {sh(e['own'])} of them behave like the structure's own waters (by peak height: " +
              "; ".join(f"≥ {t:g}: {sh(est[f'{t:g}']['own'])}" for t in H_GRID) + "). This is a floor: the own waters were built into this map, so nearly all of them are on a peak. "
              "The last column uses the waters of the related structure that this model lacks as the yardstick (two structures have 100 or more); "
              "it is an estimate, not a bound: some of those waters may not exist here, and they are well-ordered waters.", "",
              "Isolated points by model probability (unplaced below 0.5, placed above), on a peak:", "",
              "| p | " + " | ".join(f"{lo:g}–{min(hi, 1):g}" for lo, hi in XS.P_BINS) + " |", "|---|" + "---|" * len(XS.P_BINS)]
        bp = [add(*[{k: v for k, v in B[p]["by_p"][i].items() if k not in ("lo", "hi")} for p in ids]) for i in range(len(XS.P_BINS))]
        L += ["| on a peak, % | " + " | ".join(f"{pct(d):.1f}" for d in bp) + " |", "| points | " + " | ".join(str(d["n"]) for d in bp) + " |", "",
              "**2. The two tests together, false placed waters**: a modelled water within 1 Å in another structure (carried over), a density peak in the own map.", "",
              "| False placed waters | number | another structure only, % | density peak only, % | both, % | neither, % |", "|---|---|---|---|---|---|"]
        rows = [(name, add(*[B[p]["evidence"][name] for p in ids])) for name in ("beside", "isolated")]
        rows.append(("random cavity points, isolated (chance)", add(*[F[p]["evidence, random isolated"] for p in ids])))
        for name, ev in rows:
            L.append(f"| {name} | {ev['n']} | " + " | ".join(f"{100 * ev[k] / ev['n']:.1f}" for k in ("elsewhere_only", "peak_only", "both", "neither")) + " |")
        ev = add(*[B[p]["evidence"]["isolated"] for p in ids])
        L += ["", f"The two tests agree: isolated false waters found in another structure are on a density peak {100 * ev['both'] / (ev['both'] + ev['elsewhere_only']):.0f}% of the time, "
              f"the others {100 * ev['peak_only'] / (ev['peak_only'] + ev['neither']):.0f}%."]
        placed = sum(B[p]["placed"] for p in ids)
        ev = add(*[B[p]["evidence"][n] for p in ids for n in ("beside", "isolated")])
        on = sum(B[p]["sets"]["placed, on a water"]["n"] for p in ids)
        L += ["", f"Of all {placed} placed waters: {100 * on / placed:.0f}% lie on a modelled water of their own structure, "
              f"{100 * (ev['elsewhere_only'] + ev['both'] + ev['peak_only']) / placed:.0f}% are supported by another structure or a density peak, "
              f"{100 * ev['neither'] / placed:.0f}% by neither. By model probability:", "",
              "| p | placed waters | on a modelled water of the own structure, % | another structure or a density peak, % | neither, % |", "|---|---|---|---|---|"] + [
              f"| {s['lo']:g}–{s['hi']:g} | {s['n']} | {100 * s['own'] / s['n']:.0f} | {100 * s['other'] / s['n']:.0f} | {100 * s['neither'] / s['n']:.0f} |"
              for s in [add(*[{k: v for k, v in B[p]["support_by_p"][i].items() if k not in ("lo", "hi")} for p in ids]) | {"lo": B[ids[0]]["support_by_p"][i]["lo"],
                        "hi": B[ids[0]]["support_by_p"][i]["hi"]} for i in range(len(B[ids[0]]["support_by_p"]))]] + ["",
              f"**3. Density peaks the model lacks** (height ≥ {H_MIN:g}, no modelled water within 2.4 Å, 2.4 Å apart, internal). Are they waters? "
              "Two checks, each beside the same rate for the structure's own waters and for random cavity points:", "",
              "| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | "
              "placed by the pipeline, %: peaks / own waters / random |", "|---|---|---|---|---|"]
        for p in ids:
            mw, r = F[p]["map waters"], B[p]["refs"]["deposited"]
            er = F[p]["evidence, random isolated"]
            L.append(f"| {p} | {B[p]['n_internal']} | {mw['internal']} | {100 * mw['found_elsewhere'] / mw['internal']:.0f} / {100 * F[p]['own found elsewhere'] / B[p]['n_internal']:.0f} / "
                     f"{100 * (er['elsewhere_only'] + er['both']) / er['n']:.0f} | {100 * B[p]['map_waters_recovered'] / mw['internal']:.0f} / {100 * r['rec'] / r['n_int']:.0f} / "
                     f"{100 * B[p]['random_isolated_placed'] / er['n']:.0f} |")
        tot = {k: add(*[B[p]["refs"][k] for p in ids]) for k in ("deposited", "map", "map+all")}
        L += ["", "Only where the model is sparse (7R44, 6YJ4) are the unmodelled peaks mostly waters, so the peaks are not used as a reference. "
              f"Counting every one of them as a water gives a floor for the false count: {100 * tot['map']['false'] / tot['map']['n_int']:.0f} per 100 internal reference waters "
              f"({100 * tot['map+all']['false'] / tot['map+all']['n_int']:.0f} with the waters of the other four structures added; "
              f"{100 * tot['deposited']['false'] / tot['deposited']['n_int']:.0f} against the deposited waters). By structure: " +
              "; ".join(f"{p} {100 * B[p]['refs']['map']['false'] / B[p]['refs']['map']['n_int']:.0f}" for p in ids) + ".", ""]
    path = os.path.join(a.out, "mapcheck.md")
    open(path, "w").write("\n".join(L))
    print("\n".join(L))
    print("wrote", path)


# ----------------------------------------------------------------------------- checks
def write_mrc(path, arr_xyz, vox, start_xyz, crs):
    """test helper: a map with the given axis order (crs = axis of columns, rows, sections; 0 x, 1 y, 2 z)"""
    data = np.transpose(arr_xyz, (crs[2], crs[1], crs[0])).astype("<f4")  # -> sections, rows, columns
    h = np.zeros(256, "<i4")
    hf = h.view("<f4")
    h[0:3] = data.shape[::-1]
    h[3] = 2
    h[4:7] = [start_xyz[crs[0]], start_xyz[crs[1]], start_xyz[crs[2]]]
    h[7:10] = arr_xyz.shape
    hf[10:13] = np.array(arr_xyz.shape) * vox
    hf[13:16] = 90.0
    h[16:19] = np.array(crs) + 1
    with open(path, "wb") as f:
        f.write(h.tobytes())
        f.write(data.tobytes())


def cmd_selfcheck(a):
    ok = True
    # 1. reader, sampler and peak finder on a synthetic map with a scrambled axis order and non-zero starts
    rng = np.random.default_rng(3)
    vox, start, shape = 0.8, np.array([7, -4, 11]), (40, 50, 60)
    centres = np.array([[12.3, 9.1, 21.7], [20.0, 25.4, 30.2], [27.6, 14.9, 39.3], [15.2, 30.8, 44.4]]) + start * vox
    gx, gy, gz = np.meshgrid(*[(np.arange(n) + s) * vox for n, s in zip(shape, start)], indexing="ij")
    arr = np.zeros(shape)
    for k, c in enumerate(centres):
        arr += (1.0 + 0.5 * k) * np.exp(-((gx - c[0]) ** 2 + (gy - c[1]) ** 2 + (gz - c[2]) ** 2) / (2 * 0.9 ** 2))
    coef = np.array([0.3, 0.5, -0.2])
    ramp = coef[0] * gx + coef[1] * gy + coef[2] * gz
    pts = (start + 1) * vox + rng.random((200, 3)) * (np.array(shape) - 3) * vox
    for crs in ([0, 1, 2], [2, 1, 0], [1, 2, 0]):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "t.map")
            write_mrc(path, arr, vox, start, crs)
            M = read_mrc(path)
            pos, h = find_peaks(M, centres.min(0) - 5, centres.max(0) + 5)
            top = pos[np.argsort(-h)[:4]]
            err = cKDTree(top).query(centres)[0].max()
            order_ok = np.array_equal(np.argsort(-h)[:4], np.arange(4)) and np.array_equal(cKDTree(centres).query(top)[1], [3, 2, 1, 0])
            grid_pt = (np.array([10, 20, 30]) + start) * vox
            exact = abs(sample(M, grid_pt[None])[0] - arr[10, 20, 30])
            good = err < 0.15 and order_ok and exact < 1e-6 and np.isnan(sample(M, centres + 500.0)).all()
            # a linear ramp is reproduced exactly by trilinear interpolation, at any point
            write_mrc(path, ramp, vox, start, crs)
            R = read_mrc(path)
            lin = np.abs(sample(R, pts) - pts @ coef).max()
            good &= lin < 1e-4
            ok &= bool(good)
            print(f"synthetic map, axis order {crs}: 4 peaks found in height order, largest position error {err:.3f} Å; value on a grid point exact to {exact:.0e}; "
                  f"linear ramp reproduced to {lin:.0e} at 200 random points; outside the map nan: {'ok' if good else 'FAIL'}")
    # 2. each real map: registration, and the modelled waters on a peak
    X = SimpleNamespace(S={p: XS.load_structure(p, a.ci_dir) for p in CI_IDS})
    for pid in CI_IDS:
        if not os.path.exists(os.path.join(a.maps, f"emd_{EMDB[pid]}.map")):
            print(pid, "map not downloaded: skipped")
            ok = False
            continue
        c = np.load(os.path.join(a.features, f"{pid}_candidates.npz"))
        d = Density(pid, X.S[pid], c["xyz"].astype(float), c["water_xyz"].astype(float), a.maps)
        at, moved = d.registration()
        own = pct(counts(d.best(c["pos_xyz"].astype(float), False)))
        rnd = pct(counts(d.best(c["xyz"][np.random.default_rng(1).choice(len(c["xyz"]), 4000, replace=False)].astype(float), True)))
        contrast = (at - d.base) / (max(moved) - d.base) if max(moved) > d.base else float("inf")
        good = at > 3 * max(max(moved), 0) and own > 60 and own > 4 * rnd
        ok &= bool(good)
        print(f"{pid} EMD-{EMDB[pid]}: map value at atoms {at:.3g}, at atoms moved 3 Å {min(moved):.3g} to {max(moved):.3g} (contrast {contrast:.1f}); "
              f"own internal waters on a peak {own:.1f}%, random cavity points {rnd:.1f}%: {'ok' if good else 'FAIL'}")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


def cmd_fetch(a):
    os.makedirs(a.maps, exist_ok=True)
    for pid, e in EMDB.items():
        path = os.path.join(a.maps, f"emd_{e}.map")
        if os.path.exists(path):
            print(path, "present")
            continue
        print("downloading", URL.format(e=e), flush=True)
        with urllib.request.urlopen(URL.format(e=e)) as r, open(path + ".gz", "wb") as f:
            shutil.copyfileobj(r, f)
        with gzip.open(path + ".gz", "rb") as r, open(path, "wb") as f:
            shutil.copyfileobj(r, f)
        os.remove(path + ".gz")


def cmd_plot(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    global H_MIN
    out = json.load(open(os.path.join(a.out, "mapcheck.json")))
    H_MIN = out["settings"]["H_MIN"]
    split = "ci_out" if "ci_out" in out["splits"] else list(out["splits"])[0]
    ids, pooled, est = summary(out, split)
    F, B = out["fixed"], out["splits"][split]["by_structure"]
    order = sorted(ids, key=lambda p: -len(np.load(os.path.join(a.features, f"{p}_candidates.npz"))["water_xyz"]))
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4), gridspec_kw={"width_ratios": [1.25, 1]})
    series = [("own waters", lambda p: F[p]["own waters"], "#9a9a9a", "o", "own modelled waters"),
              ("known", lambda p: F[p]["known-missing, all"], "#d98b1f", "D", "waters of the other structures that this model lacks"),
              ("placed", lambda p: B[p]["sets"]["placed, isolated"], "#1f6fd9", "o", "placed, no modelled water within 2.4 Å"),
              ("random", lambda p: F[p]["random, isolated"], "#444444", "x", "random cavity points")]
    for i, p in enumerate(order):
        y = len(order) - 1 - i
        ax[0].plot([0, 100], [y, y], color="#e6e6e6", lw=1, zorder=1)
        for key, get, col, mk, label in series:
            d = get(p)
            if d["n"] >= 100:
                ax[0].scatter(pct(d), y, color=col, marker=mk, s=60, zorder=3, label=label if i == 0 else None)
    ax[0].set_yticks(range(len(order)), [f"{p}\n{out['maps'][p]['kind']}" for p in order[::-1]], fontsize=8.5)
    ax[0].set_xlim(-2, 102)
    ax[0].set_ylim(-0.6, len(order) - 0.4)
    ax[0].set_xlabel(f"on a density peak (height ≥ {H_MIN:g}) within 1 Å, %")
    ax[0].legend(fontsize=8, loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, frameon=False)
    bp = [add(*[{k: v for k, v in B[p]["by_p"][i].items() if k not in ("lo", "hi")} for p in ids]) for i in range(len(XS.P_BINS))]
    x = np.arange(len(bp))
    cols = ["#b5b5b5" if lo < 0.5 else "#1f6fd9" for lo, _ in XS.P_BINS]
    ax[1].bar(x, [pct(d) for d in bp], color=cols, width=0.7)
    for xi, d in zip(x, bp):
        ax[1].text(xi, pct(d) + 1.2, f"{pct(d):.0f}", ha="center", fontsize=9)
    own = pct(pooled["own waters"])
    ax[1].axhline(own, color="#9a9a9a", lw=1, ls="--")
    ax[1].text(len(bp) - 0.5, own - 2, f"own modelled waters {own:.0f}%", ha="right", va="top", fontsize=8.5, color="#666666")
    ax[1].set_xticks(x, [f"{lo:g}–{min(hi, 1):g}" for lo, hi in XS.P_BINS], fontsize=8)
    ax[1].set_xlabel("model probability of a point with no modelled water within 2.4 Å\n(grey: not placed, blue: placed as a water)")
    ax[1].set_ylabel("on a density peak, %")
    ax[1].set_ylim(0, 100)
    fi = pct(pooled["placed, isolated"])
    fig.suptitle(f"Complex I: {fi:.0f}% of the placed waters with no modelled water nearby sit on a cryo-EM density peak "
                 f"(random points {pct(pooled['random, isolated']):.0f}%, modelled waters {own:.0f}%)", x=0.01, ha="left", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(a.out, "mapcheck.png"), dpi=170)
    print("wrote", os.path.join(a.out, "mapcheck.png"))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["fetch", "selfcheck", "run", "plot"])
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data", help="folder with the 5 Complex I PDB files")
    ap.add_argument("--maps", default="data/maps", help="folder with the unpacked EMDB maps (emd_<id>.map)")
    ap.add_argument("--base-runs", default="data/runs")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--cache", default="data/followup")
    ap.add_argument("--tag", default="shellhn", help="score tag of the pipeline whose placed waters are checked")
    ap.add_argument("--arch", default="h4")
    ap.add_argument("--splits", nargs="*", default=list(SPLITS))
    ap.add_argument("--n-random", type=int, default=2000, help="random / unplaced points sampled per structure and class")
    ap.add_argument("--out", default="results_map")
    a = ap.parse_args()
    {"fetch": cmd_fetch, "selfcheck": cmd_selfcheck, "run": cmd_run, "plot": cmd_plot}[a.cmd](a)
