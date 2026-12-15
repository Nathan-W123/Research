"""Rebuild the Z-matrix descriptor at a different neighbour count, reusing cached physics.

Context check: does giving the MLP more context (more nearest atoms) help?
Only X changes. phys, y, xyz, water_xyz, pos_xyz and meta are copied from --src
unchanged, so the slow Dowser / pdb2pqr steps are not rerun.

The environment is rebuilt from the cached clean PDB (waters already removed),
which reproduces the original environment atom-for-atom. --check proves this by
rebuilding at the original 10 atoms and comparing with the stored descriptor.

  python3 scripts/rebuild_desc.py --check            # validate env reconstruction
  python3 scripts/rebuild_desc.py --k 30 --dst data/features_k30
"""
import argparse
import glob
import os
import shutil
import sys
import time
from multiprocessing import Pool

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402


def desc(xyz, env_xyz, enc, tree, k, chunk=100_000):
    """Z descriptor in chunks to bound memory on large candidate sets."""
    out = np.empty((len(xyz), 7 * k), np.float32)
    for i in range(0, len(xyz), chunk):
        out[i:i + chunk] = C.z_descriptors(xyz[i:i + chunk], env_xyz, enc, tree, n=k)
    return out


def job(args):
    pid, a = args
    t0 = time.time()
    vocab = C.load_vocab(os.path.join(a.src, "vocab.json"))
    env = None
    res = {}
    parts = ("points",) if a.check else ("points", "candidates")
    for part in parts:
        src = os.path.join(a.src, f"{pid}_{part}.npz")
        dst = os.path.join(a.dst, f"{pid}_{part}.npz")
        if not os.path.exists(src):
            continue
        if not a.check and os.path.exists(dst):
            res[part] = "cached"
            continue
        d = np.load(src, allow_pickle=True)
        arrs = {k: d[k] for k in d.files}
        if "X" in arrs and len(arrs["xyz"]):
            if env is None:
                s = C.read_structure(os.path.join(a.tmp, f"{pid}_clean.pdb"))
                enc, env_xyz = C.encode_env(s, *vocab)
                env = (env_xyz, enc, cKDTree(env_xyz))
            xyz = arrs["xyz"].astype(np.float64)
            if a.check:
                X10 = desc(xyz, *env, C.N_NEIGHBOURS)
                diff = np.abs(X10 - arrs["X"]).max(axis=1)
                res["n"] = int(len(diff))
                res["frac_match"] = float((diff < 1e-3).mean())
                res["max"] = float(diff.max())
                continue
            arrs["X"] = desc(xyz, *env, a.k)
        if a.check:
            continue
        np.savez_compressed(dst, **arrs)
        res[part] = list(arrs["X"].shape) if "X" in arrs else "meta-only"
    return pid, res, round(time.time() - t0, 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--src", default="data/features")
    ap.add_argument("--dst", default="data/features_k30")
    ap.add_argument("--tmp", default="data/features/tmp", help="cached *_clean.pdb")
    ap.add_argument("--k", type=int, default=30)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--check", action="store_true", help="validate env rebuild at 10 atoms; write nothing")
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()

    pids = sorted({os.path.basename(f).rsplit("_", 1)[0] for f in glob.glob(os.path.join(a.src, "*_points.npz"))})
    if a.only:
        pids = [p for p in pids if p in a.only]
    if not a.check:
        os.makedirs(a.dst, exist_ok=True)
        shutil.copy(os.path.join(a.src, "vocab.json"), os.path.join(a.dst, "vocab.json"))

    t0 = time.time()
    rows = []
    with Pool(a.workers) as pool:
        for pid, res, dt in pool.imap_unordered(job, [(p, a) for p in pids]):
            rows.append((pid, res))
            if not a.check:
                print(f"{pid} {res} {dt}s", flush=True)

    if a.check:
        real = [r for _, r in rows if "n" in r]
        n = sum(r["n"] for r in real)
        match = sum(r["frac_match"] * r["n"] for r in real) / n
        worst = max(real, key=lambda r: r["max"])["max"]
        print(f"proteins checked: {len(real)}  points: {n}")
        print(f"rows matching stored descriptor (<1e-3): {match:.5f}")
        print(f"max abs diff (any row): {worst:.3g}")
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
