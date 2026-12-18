"""Build per-protein feature files.

  --part vocab       parse every structure, extend DowserPy's type vocabulary (sorted, deterministic)
  --part points      positives (internal crystal water O) + sampled negatives (internal grid points
                     with no crystal water within --neg-excl A), ratio pos:neg = --ratio : 1
  --part candidates  every internal candidate grid point (for the placement / recovery metric)

Each point gets the 70-dim Z-matrix descriptor (environment = all non-water heavy atoms,
crystal waters are never part of the environment) and 5 physics features:
dowser_E, esp, n_donor, n_acceptor, buried (see README).
"""
import argparse
import csv
import json
import os
import sys
import time
import traceback
import urllib.request
import zlib
from multiprocessing import Pool

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402

PHYS_NAMES = ["dowser_E", "esp", "n_donor", "n_acceptor", "buried"]
CI_IDS = ["8OM1", "7O71", "7R44", "7ZMB", "6YJ4"]


def get_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--part", choices=["vocab", "points", "candidates"], required=True)
    ap.add_argument("--manifest", default=None, help="CSV with a pdb_id column: further structures to fetch from the PDB (the earlier X-ray set, see EARLIER.md)")
    ap.add_argument("--ci-dir", default="../../wang-py/dowsernn/test_data",
                    help="folder with the 5 Complex I PDBs from DowserNN")
    ap.add_argument("--dowser-dir", required=False, default=os.environ.get("DOWSER_DIR"),
                    help="DowserPy bin/dowser folder (reform, placeWat, *.db)")
    ap.add_argument("--pdb-dir", default="data/pdb")
    ap.add_argument("--out", default="data/features")
    ap.add_argument("--only", nargs="*", help="restrict to these PDB ids")
    ap.add_argument("--skip-ci", action="store_true")
    ap.add_argument("--only-ci", action="store_true")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--grid", type=float, default=0.5)
    ap.add_argument("--probe", type=float, default=2.0)
    ap.add_argument("--depth", type=float, default=3.5)
    ap.add_argument("--clear", type=float, default=2.4, help="min distance of a point to any heavy atom")
    ap.add_argument("--neg-excl", type=float, default=3.0)
    ap.add_argument("--ratio", type=float, default=0.7, help="positives : negatives = ratio : 1")
    ap.add_argument("--min-pos", type=int, default=3)
    return ap.parse_args()


def fetch(pdb_id, pdb_dir):
    path = os.path.join(pdb_dir, f"{pdb_id}.pdb")
    if os.path.exists(path):
        return path
    os.makedirs(pdb_dir, exist_ok=True)
    try:
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.pdb", path)
    except Exception:  # no PDB-format file: convert mmCIF
        import gemmi
        cif = os.path.join(pdb_dir, f"{pdb_id}.cif.gz")
        urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pdb_id}.cif.gz", cif)
        st = gemmi.read_structure(cif)
        st.setup_entities()
        st.shorten_chain_names()
        st.write_pdb(path)
    return path


def structures(a):
    out = []
    if not a.skip_ci:
        out += [(i, os.path.join(a.ci_dir, f"{i}.pdb"), True) for i in CI_IDS]
    if a.manifest and not a.only_ci:
        with open(a.manifest) as f:
            out += [(r["pdb_id"], None, False) for r in csv.DictReader(f)]
    if a.only:
        out = [x for x in out if x[0] in a.only]
    return out


def prepare(pid, path, a):
    path = path or fetch(pid, a.pdb_dir)
    s = C.read_structure(path)
    env = ~s["is_water"]
    env_xyz = s["xyz"][env]
    grid = C.internal_grid(env_xyz, C.radii_for(s["el"][env]), h=a.grid, probe=a.probe, depth_cut=a.depth)
    tree = cKDTree(env_xyz)
    pts = C.internal_points(grid)
    d, _ = tree.query(pts, workers=4)
    cands = pts[d >= a.clear]
    wat = s["xyz"][s["water_O"]]
    dw, _ = tree.query(wat, workers=4) if len(wat) else (np.zeros(0), None)
    is_pos = (C.depth_at(grid, wat) > a.depth) & (dw >= a.clear) if len(wat) else np.zeros(0, bool)
    return s, tree, env_xyz, cands, wat, is_pos


def features(points, s, tree, env_xyz, atom_types, res_types, clean, pqr, a, n_jobs=1, enc=None):
    """enc: the name codes of the environment atoms if the caller made them (predict.py, which gives names outside the vocabulary a code of their own)"""
    if enc is None:
        enc, _ = C.encode_env(s, atom_types, res_types)
    X = C.z_descriptors(points, env_xyz, enc, tree)
    if not os.path.exists(pqr):
        C.run_pdb2pqr(clean, pqr)
    qxyz, q = C.read_pqr(pqr)
    E = C.dowser_energy(points, clean, a.dowser_dir, n_jobs=n_jobs)
    don, acc = C.hb_counts(points, s)
    phys = np.stack([E, C.esp(points, qxyz, q), don, acc, C.buriedness(points, env_xyz, tree=tree)], 1)
    return X, phys.astype(np.float32)


def do_vocab(a):
    atoms, res = set(), set()
    for pid, path, _ in structures(a):
        try:
            s = C.read_structure(path or fetch(pid, a.pdb_dir))
        except Exception as e:
            print(f"{pid}: {e}")
            continue
        env = ~s["is_water"]
        atoms |= set(s["atom"][env])
        res |= set(s["res"][env])
    at, rt = C.extend_vocab(os.path.join(os.path.dirname(__file__), "vocab_base.json"),
                            atoms, res, os.path.join(a.out, "vocab.json"))
    print(f"vocabulary: {len(at)} atom types, {len(rt)} residue types")


def do_one(job):
    pid, path, is_ci, a = job
    out_npz = os.path.join(a.out, f"{pid}_{a.part}.npz")
    if os.path.exists(out_npz):
        return pid, "cached"
    t0 = time.time()
    try:
        atom_types, res_types = C.load_vocab(os.path.join(a.out, "vocab.json"))
        s, tree, env_xyz, cands, wat, is_pos = prepare(pid, path, a)
        clean = os.path.join(a.out, "tmp", f"{pid}_clean.pdb")
        pqr = os.path.join(a.out, "tmp", f"{pid}.pqr")
        os.makedirs(os.path.dirname(clean), exist_ok=True)
        C.write_clean_pdb(s, clean)
        pos = wat[is_pos]
        meta = {"pdb_id": pid, "is_ci": is_ci, "n_atoms_env": int(len(env_xyz)), "n_waters": int(len(wat)),
                "n_pos": int(len(pos)), "n_candidates": int(len(cands))}
        n_jobs = 4 if is_ci else 1
        if a.part == "points":
            if len(pos) < a.min_pos:
                meta["skipped"] = f"only {len(pos)} internal waters"
                np.savez_compressed(out_npz, meta=json.dumps(meta))
                return pid, meta["skipped"]
            near = cKDTree(wat).query(cands, workers=4)[0] < a.neg_excl
            pool = cands[~near]
            rng = np.random.default_rng(zlib.crc32(pid.encode()))
            n_neg = min(len(pool), int(round(len(pos) / a.ratio)))
            neg = pool[rng.choice(len(pool), n_neg, replace=False)]
            pts = np.concatenate([pos, neg])
            y = np.r_[np.ones(len(pos)), np.zeros(len(neg))].astype(np.int8)
            X, phys = features(pts, s, tree, env_xyz, atom_types, res_types, clean, pqr, a, n_jobs)
            # leakage diagnostic: would a crystal water be among the 10 nearest atoms if the
            # environment contained the crystal waters (DowserNN setting)?
            all_xyz = np.concatenate([env_xyz, wat])
            lab = np.r_[np.zeros(len(env_xyz)), np.ones(len(wat))]
            d10, i10 = cKDTree(all_xyz).query(pts, k=11)
            first = (d10[:, 0] < 1e-3)  # positives coincide with themselves
            nb = np.where(first[:, None], i10[:, 1:], i10[:, :10])
            water_nb = lab[nb].any(1)
            meta["frac_pos_with_water_nb"] = float(water_nb[y == 1].mean())
            meta["frac_neg_with_water_nb"] = float(water_nb[y == 0].mean()) if (y == 0).any() else None
            meta["n_neg"] = int(n_neg)
            np.savez_compressed(out_npz, X=X, phys=phys, y=y, xyz=pts.astype(np.float32), meta=json.dumps(meta))
        else:
            X, phys = features(cands, s, tree, env_xyz, atom_types, res_types, clean, pqr, a, n_jobs)
            np.savez_compressed(out_npz, X=X, phys=phys, xyz=cands.astype(np.float32),
                                water_xyz=wat.astype(np.float32), pos_xyz=pos.astype(np.float32),
                                meta=json.dumps(meta))
        return pid, f"ok {time.time() - t0:.0f}s {meta}"
    except Exception as e:
        traceback.print_exc()
        return pid, f"FAILED: {e!r}"


if __name__ == "__main__":
    a = get_args()
    os.makedirs(a.out, exist_ok=True)
    if a.part == "vocab":
        do_vocab(a)
        sys.exit()
    if not a.dowser_dir:
        sys.exit("--dowser-dir (or $DOWSER_DIR) is required")
    jobs = [(pid, path, ci, a) for pid, path, ci in structures(a)]
    ci_jobs = [j for j in jobs if j[2]]
    xr_jobs = [j for j in jobs if not j[2]]
    log = open(os.path.join(a.out, f"build_{a.part}.log"), "a")
    for j in ci_jobs:  # big: one at a time, placeWat parallel inside
        pid, msg = do_one(j)
        print(pid, msg, flush=True)
        log.write(f"{pid}\t{msg}\n")
        log.flush()
    with Pool(a.workers) as p:
        for pid, msg in p.imap_unordered(do_one, xr_jobs):
            print(pid, msg, flush=True)
            log.write(f"{pid}\t{msg}\n")
            log.flush()
