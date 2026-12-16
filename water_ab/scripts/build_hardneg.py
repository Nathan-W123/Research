"""Training sets with harder negatives than random cavity points.

Two kinds, each replacing a share of a protein's original negatives (set size and the
water : non-water ratio stay the same):

  hard (--frac)         favourable-energy sites that hold no crystal water
  shell (--shell-frac)  "near misses": cavity points 1.2-2.4 A from a crystal water, i.e. beside
                        the site but too close to it to hold a second water
  gap (--gap-frac)      cavity points 2.4-3.0 A from a crystal water: at hydrogen-bond distance
                        from a water but not a water themselves (X-ray only). The other kinds
                        leave this band empty, which matters once neighbouring waters are an input.

Hard negatives

Model B's false waters have favourable Dowser energy, but the original negatives are random
cavity points and only ~7% of them do. This swaps a share of each X-ray protein's negatives
for "energy-placed" empty sites:

  1. candidate points with Dowser energy < 0 and no crystal water (any kind) within --excl A
  2. greedy pick by lowest energy with --nms A spacing (what Dowser energy alone would place)
  3. a random --frac of the protein's negatives is replaced by a random draw of these sites

The number of points and the water : non-water ratio are unchanged, so scores stay comparable
with the original model at the same threshold. Complex I (cryo-EM) points are left as they
are: an empty favourable site is trusted only in <= 2.0 A X-ray structures.

Shell negatives are drawn at random from the candidate points whose nearest crystal water
(any kind) lies within --shell. They are used for Complex I as well: the label rests on the
modelled water being there, not on the map showing that a site is empty.

Only training/validation points are meant to come from the output; test points stay the
original ones (train.py --train-features). The `hard` array marks each point: 0 = water or
original negative, 1 = hard, 2 = shell, 3 = gap.

  python3 scripts/build_hardneg.py --dst data/features_hn                                  # hard only
  python3 scripts/build_hardneg.py --dst data/features_shell --frac 0 --shell-frac 0.5     # shell only
  python3 scripts/build_hardneg.py --dst data/features_shellhn --frac 0.33 --shell-frac 0.33
  python3 scripts/build_hardneg.py --dst data/features_gap --frac 0.33 --shell-frac 0.33 --gap-frac 0.15
"""
import argparse
import glob
import json
import os
import shutil
import zlib

import numpy as np
from scipy.spatial import cKDTree


def energy_sites(xyz, E, ok, spacing):
    idx = np.flatnonzero(ok)
    order = idx[np.argsort(E[idx], kind="stable")]
    if len(order) == 0:
        return order
    tree = cKDTree(xyz[order])
    sup = np.zeros(len(order), bool)
    keep = []
    for i in range(len(order)):
        if sup[i]:
            continue
        keep.append(i)
        sup[tree.query_ball_point(xyz[order[i]], spacing)] = True
    return order[np.array(keep)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default="data/features")
    ap.add_argument("--dst", default="data/features_hn")
    ap.add_argument("--frac", type=float, default=0.5, help="share of a protein's negatives to replace")
    ap.add_argument("--excl", type=float, default=3.0, help="min distance to any crystal water")
    ap.add_argument("--nms", type=float, default=2.8)
    ap.add_argument("--shell-frac", type=float, default=0.0, help="share of negatives to replace by near misses")
    ap.add_argument("--shell", type=float, nargs=2, default=[1.2, 2.4], help="near-miss distance range to a crystal water (A)")
    ap.add_argument("--gap-frac", type=float, default=0.0,
                    help="share of an X-ray protein's negatives to replace by points just outside the near-miss range")
    ap.add_argument("--gap-max", type=float, default=3.0, help="gap negatives lie between --shell's upper end and this (A)")
    a = ap.parse_args()
    os.makedirs(a.dst, exist_ok=True)

    tot = {"proteins": 0, "neg": 0, "hard": 0, "sites": 0, "short": 0, "neg_x": 0, "shell": 0, "shell_short": 0, "gap": 0, "gap_short": 0}
    E_hard, E_easy, E_shell, D_shell = [], [], [], []
    for f in sorted(glob.glob(os.path.join(a.src, "*_points.npz"))):
        out = os.path.join(a.dst, os.path.basename(f))
        d = np.load(f)
        meta = json.loads(str(d["meta"]))
        is_ci = bool(meta.get("is_ci"))
        if "X" not in d.files or (is_ci and a.shell_frac == 0):
            shutil.copy(f, out)
            continue
        pid = meta["pdb_id"]
        c = np.load(os.path.join(a.src, f"{pid}_candidates.npz"))
        cx, E = c["xyz"].astype(np.float64), c["phys"][:, 0]
        wat = c["water_xyz"]
        dw = cKDTree(wat).query(cx)[0] if len(wat) else np.full(len(cx), np.inf)
        y = d["y"]
        neg = np.flatnonzero(y == 0)
        take = drop = np.zeros(0, int)
        if not is_ci and a.frac > 0:
            used = cKDTree(d["xyz"][neg].astype(np.float64)).query(cx)[0] < 1e-3 if len(neg) else np.zeros(len(cx), bool)
            sites = energy_sites(cx, E, (dw >= a.excl) & (E < 0) & ~used, a.nms)
            want = int(round(a.frac * len(neg)))
            n_hard = min(want, len(sites))
            rng = np.random.default_rng([zlib.crc32(pid.encode()), 7])
            take = rng.choice(sites, n_hard, replace=False)
            drop = rng.choice(neg, n_hard, replace=False)
            tot["sites"] += len(sites)
            tot["short"] += int(n_hard < want)
            tot["neg_x"] += len(neg)
            E_hard.append(c["phys"][take, 0])
        take2 = drop2 = np.zeros(0, int)
        rest = np.setdiff1d(neg, drop)
        if a.shell_frac > 0:
            pool = np.flatnonzero((dw >= a.shell[0]) & (dw <= a.shell[1]))
            want = int(round(a.shell_frac * len(neg)))
            n_shell = min(want, len(pool), len(rest))
            rng2 = np.random.default_rng([zlib.crc32(pid.encode()), 11])
            take2 = rng2.choice(pool, n_shell, replace=False)
            drop2 = rng2.choice(rest, n_shell, replace=False)
            tot["shell_short"] += int(n_shell < want)
            E_shell.append(c["phys"][take2, 0])
            D_shell.append(dw[take2])
        take3 = drop3 = np.zeros(0, int)
        if a.gap_frac > 0 and not is_ci:
            pool3 = np.flatnonzero((dw > a.shell[1]) & (dw <= a.gap_max))
            rest3 = np.setdiff1d(rest, drop2)
            want = int(round(a.gap_frac * len(neg)))
            n_gap = min(want, len(pool3), len(rest3))
            rng3 = np.random.default_rng([zlib.crc32(pid.encode()), 13])
            take3 = rng3.choice(pool3, n_gap, replace=False)
            drop3 = rng3.choice(rest3, n_gap, replace=False)
            tot["gap_short"] += int(n_gap < want)
        keep = np.ones(len(y), bool)
        keep[drop] = False
        keep[drop2] = False
        keep[drop3] = False
        add = np.concatenate([take, take2, take3]).astype(int)
        meta.update({"n_hard": int(len(take)), "n_shell": int(len(take2)), "n_gap": int(len(take3))})
        np.savez_compressed(
            out, X=np.concatenate([d["X"][keep], c["X"][add]]),
            phys=np.concatenate([d["phys"][keep], c["phys"][add]]),
            y=np.concatenate([y[keep], np.zeros(len(add), y.dtype)]),
            xyz=np.concatenate([d["xyz"][keep], c["xyz"][add]]),
            hard=np.concatenate([np.zeros(keep.sum(), np.int8), np.ones(len(take), np.int8), np.full(len(take2), 2, np.int8),
                                 np.full(len(take3), 3, np.int8)]),
            meta=json.dumps(meta))
        tot["proteins"] += 1
        tot["neg"] += len(neg)
        tot["hard"] += len(take)
        tot["shell"] += len(take2)
        tot["gap"] += len(take3)
        E_easy.append(d["phys"][neg, 0])
    shutil.copy(os.path.join(a.src, "vocab.json"), os.path.join(a.dst, "vocab.json"))
    Ee = np.concatenate(E_easy)
    print(f"proteins changed: {tot['proteins']}; negatives {tot['neg']}")
    print(f"Dowser energy, original negatives: median {np.median(Ee):.1f}, share < 0: {100 * (Ee < 0).mean():.0f}%")
    if E_hard:
        Eh = np.concatenate(E_hard)
        print(f"hard: {tot['hard']} of {tot['neg_x']} X-ray negatives replaced ({100 * tot['hard'] / tot['neg_x']:.0f}%); "
              f"energy-placed empty sites available {tot['sites']}; proteins with fewer than wanted: {tot['short']}")
        print(f"  Dowser energy: median {np.median(Eh):.1f}, quartiles {np.percentile(Eh, 25):.1f} / {np.percentile(Eh, 75):.1f}")
    if E_shell:
        Es, Ds = np.concatenate(E_shell), np.concatenate(D_shell)
        print(f"shell: {tot['shell']} of {tot['neg']} negatives replaced ({100 * tot['shell'] / tot['neg']:.0f}%); "
              f"proteins with fewer than wanted: {tot['shell_short']}")
        print(f"  distance to nearest crystal water: median {np.median(Ds):.2f} A, quartiles "
              f"{np.percentile(Ds, 25):.2f} / {np.percentile(Ds, 75):.2f}")
        print(f"  Dowser energy: median {np.median(Es):.1f}, share < 0: {100 * (Es < 0).mean():.0f}%")

    if tot["gap"]:
        print(f"gap: {tot['gap']} X-ray negatives replaced by points {a.shell[1]}-{a.gap_max} A from a crystal water; "
              f"proteins with fewer than wanted: {tot['gap_short']}")


if __name__ == "__main__":
    main()
