"""Training set with hard negatives: favourable-energy sites that hold no crystal water.

Model B's false waters have favourable Dowser energy, but the original negatives are random
cavity points and only ~7% of them do. This swaps a share of each X-ray protein's negatives
for "energy-placed" empty sites:

  1. candidate points with Dowser energy < 0 and no crystal water (any kind) within --excl A
  2. greedy pick by lowest energy with --nms A spacing (what Dowser energy alone would place)
  3. a random --frac of the protein's negatives is replaced by a random draw of these sites

The number of points and the water : non-water ratio are unchanged, so scores stay comparable
with the original model at the same threshold. Complex I (cryo-EM) points are left as they
are: an empty favourable site is trusted only in <= 2.0 A X-ray structures.

Only training/validation points are meant to come from the output; test points stay the
original ones (train.py --train-features).

  python3 scripts/build_hardneg.py --dst data/features_hn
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
    a = ap.parse_args()
    os.makedirs(a.dst, exist_ok=True)

    tot = {"proteins": 0, "neg": 0, "hard": 0, "sites": 0, "short": 0}
    E_hard, E_easy = [], []
    for f in sorted(glob.glob(os.path.join(a.src, "*_points.npz"))):
        out = os.path.join(a.dst, os.path.basename(f))
        d = np.load(f)
        meta = json.loads(str(d["meta"]))
        if "X" not in d.files or meta.get("is_ci"):
            shutil.copy(f, out)
            continue
        pid = meta["pdb_id"]
        c = np.load(os.path.join(a.src, f"{pid}_candidates.npz"))
        cx, E = c["xyz"].astype(np.float64), c["phys"][:, 0]
        wat = c["water_xyz"]
        dw = cKDTree(wat).query(cx)[0] if len(wat) else np.full(len(cx), np.inf)
        y = d["y"]
        neg = np.flatnonzero(y == 0)
        used = cKDTree(d["xyz"][neg].astype(np.float64)).query(cx)[0] < 1e-3 if len(neg) else np.zeros(len(cx), bool)
        sites = energy_sites(cx, E, (dw >= a.excl) & (E < 0) & ~used, a.nms)
        want = int(round(a.frac * len(neg)))
        n_hard = min(want, len(sites))
        rng = np.random.default_rng([zlib.crc32(pid.encode()), 7])
        take = rng.choice(sites, n_hard, replace=False)
        drop = rng.choice(neg, n_hard, replace=False)
        keep = np.ones(len(y), bool)
        keep[drop] = False
        meta.update({"n_hard": int(n_hard), "n_energy_sites": int(len(sites))})
        np.savez_compressed(
            out, X=np.concatenate([d["X"][keep], c["X"][take]]),
            phys=np.concatenate([d["phys"][keep], c["phys"][take]]),
            y=np.concatenate([y[keep], np.zeros(n_hard, y.dtype)]),
            xyz=np.concatenate([d["xyz"][keep], c["xyz"][take]]),
            hard=np.concatenate([np.zeros(keep.sum(), np.int8), np.ones(n_hard, np.int8)]),
            meta=json.dumps(meta))
        tot["proteins"] += 1
        tot["neg"] += len(neg)
        tot["hard"] += n_hard
        tot["sites"] += len(sites)
        tot["short"] += int(n_hard < want)
        E_hard.append(c["phys"][take, 0])
        E_easy.append(d["phys"][neg, 0])
    shutil.copy(os.path.join(a.src, "vocab.json"), os.path.join(a.dst, "vocab.json"))
    Eh, Ee = np.concatenate(E_hard), np.concatenate(E_easy)
    print(f"X-ray proteins: {tot['proteins']}; negatives {tot['neg']}, of which replaced by hard {tot['hard']} "
          f"({100 * tot['hard'] / tot['neg']:.0f}%)")
    print(f"energy-placed empty sites available: {tot['sites']}; proteins with fewer than wanted: {tot['short']}")
    print(f"Dowser energy, original negatives: median {np.median(Ee):.1f}, share < 0: {100 * (Ee < 0).mean():.0f}%")
    print(f"Dowser energy, hard negatives:     median {np.median(Eh):.1f}, quartiles "
          f"{np.percentile(Eh, 25):.1f} / {np.percentile(Eh, 75):.1f}")


if __name__ == "__main__":
    main()
