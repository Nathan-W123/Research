"""Shared code: PDB parsing, internal-point grid, Z-matrix descriptors, physics features.

Conventions follow DowserNN/DowserPy:
* atom name for type encoding = line[13:16].strip(), residue = line[17:20].strip()
* per neighbour atom: cos(atom_id), sin(atom_id), sin(res_id), cos(res_id), then the
  3 Z-matrix terms (r_i.r_i, r_i.r_i-1, r_i.r_i-2) of the water->atom vectors / sqrt(10)
* 10 nearest atoms -> 70 features
"""
import json
import os
import subprocess
import tempfile

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
WATER_RES = {"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"}
N_NEIGHBOURS = 10
COULOMB = 332.0636  # kcal mol^-1 A e^-2

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "SE": 1.90,
       "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98}
METAL_R = 1.40

# hydrogen-bond donors / acceptors of standard residues (heavy atoms)
DONORS = {("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"), ("ASN", "ND2"), ("GLN", "NE2"),
          ("HIS", "ND1"), ("HIS", "NE2"), ("LYS", "NZ"), ("SER", "OG"), ("THR", "OG1"),
          ("TYR", "OH"), ("TRP", "NE1"), ("CYS", "SG")}
ACCEPTORS = {("ASP", "OD1"), ("ASP", "OD2"), ("GLU", "OE1"), ("GLU", "OE2"), ("ASN", "OD1"),
             ("GLN", "OE1"), ("HIS", "ND1"), ("HIS", "NE2"), ("SER", "OG"), ("THR", "OG1"),
             ("TYR", "OH"), ("MET", "SD")}
STANDARD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
            "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "MSE"}


# ----------------------------------------------------------------------------- parsing
def _element(line):
    el = line[76:78].strip().upper()
    if el:
        return el
    name = line[12:16]
    return (name[:2] if name[0] != " " else name[1]).strip().upper()


def read_structure(path):
    """First model, one altloc per atom, no hydrogens. Returns dict of lists."""
    seen, recs = set(), []
    with open(path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            el = _element(line)
            if el in ("H", "D"):
                continue
            key = (line[21], line[22:27], line[17:20], line[12:16])
            if key in seen:  # keep first altloc only
                continue
            seen.add(key)
            line = line.rstrip("\n").ljust(80)
            if line[17:20] == "MSE":  # selenomethionine -> methionine (Dowser/pdb2pqr know MET)
                line = "ATOM  " + line[6:17] + "MET" + line[20:]
                if line[12:16].strip() == "SE":
                    line = line[:12] + " SD " + line[16:76] + " S" + line[78:]
            recs.append(line)
    res = np.array([r[17:20].strip() for r in recs])
    is_water = np.isin(res, list(WATER_RES))
    el = np.array([_element(r) for r in recs])
    return {
        "lines": recs,
        "xyz": np.array([[float(r[30:38]), float(r[38:46]), float(r[46:54])] for r in recs]),
        "atom": np.array([r[13:16].strip() for r in recs]),
        "fullname": np.array([r[12:16].strip() for r in recs]),
        "res": res,
        "el": el,
        "record": np.array([r[:6] for r in recs]),
        "is_water": is_water,
        "water_O": is_water & (el == "O"),
    }


def write_clean_pdb(s, path):
    """Environment atoms only (no waters, no H, altloc blanked) for reform / pdb2pqr."""
    with open(path, "w") as f:
        for line, w in zip(s["lines"], s["is_water"]):
            if not w:
                f.write(line[:16] + " " + line[17:] + "\n")
        f.write("END\n")


# ----------------------------------------------------------------------------- vocabulary
def load_vocab(path):
    with open(path) as f:
        v = json.load(f)
    return v["atom_types"], v["residue_types"]


def extend_vocab(base_path, names_atom, names_res, out_path):
    atoms, res = load_vocab(base_path)
    for n in sorted(set(names_atom) - set(atoms)):
        atoms[n] = max(atoms.values()) + 1
    for n in sorted(set(names_res) - set(res)):
        res[n] = max(res.values()) + 1
    with open(out_path, "w") as f:
        json.dump({"atom_types": atoms, "residue_types": res}, f, indent=0)
    return atoms, res


def encode_env(s, atom_types, residue_types):
    env = ~s["is_water"]
    a = np.array([atom_types[n] for n in s["atom"][env]], float)
    r = np.array([residue_types[n] for n in s["res"][env]], float)
    enc = np.stack([np.cos(a), np.sin(a), np.sin(r), np.cos(r)], axis=1)
    return enc, s["xyz"][env]


# ----------------------------------------------------------------------------- descriptors
def z_descriptors(points, env_xyz, env_enc, tree=None, n=N_NEIGHBOURS):
    """70-dim descriptor of DowserPy nn_evaluate.generate_Z_descriptors (vectorised)."""
    tree = tree or cKDTree(env_xyz)
    _, idx = tree.query(points, k=n, workers=1)
    rel = (env_xyz[idx] - points[:, None, :]) / np.sqrt(10.0)  # W x n x 3
    z = np.zeros((len(points), n, 3))
    z[:, :, 0] = np.einsum("wij,wij->wi", rel, rel)
    z[:, 1:, 1] = np.einsum("wij,wij->wi", rel[:, 1:], rel[:, :-1])
    z[:, 2:, 2] = np.einsum("wij,wij->wi", rel[:, 2:], rel[:, :-2])
    X = np.concatenate([env_enc[idx], z], axis=2)  # W x n x 7
    return X.reshape(len(points), 7 * n).astype(np.float32)


# ----------------------------------------------------------------------------- internal grid
def radii_for(el):
    return np.array([VDW.get(e, METAL_R if len(e) <= 2 and e not in VDW else 1.8) for e in el])


def internal_grid(xyz, radii, h=0.5, probe=2.0, depth_cut=3.5):
    """AllWaters-like internal region on a grid.

    probe centres that fit (d_i - r_i >= probe for all atoms) and are connected to the
    box border are 'outside'; everything within `probe` of them is outside the SES.
    depth = distance to the outside region; internal points have depth > depth_cut
    (AllWaters: > 3.5 A from the msms surface, probe 2 A as in DowserPy).
    """
    pad = probe * 2 + 3.0
    lo = xyz.min(0) - pad
    shape = tuple(np.ceil((xyz.max(0) + pad - lo) / h).astype(int) + 1)
    tree = cKDTree(xyz)
    rmax = radii.max()
    free = np.ones(int(np.prod(shape)), bool)
    gi = np.indices(shape).reshape(3, -1).T if np.prod(shape) < 2e6 else None
    chunk = 1_000_000
    total = int(np.prod(shape))
    for start in range(0, total, chunk):
        ids = np.arange(start, min(start + chunk, total))
        ijk = np.stack(np.unravel_index(ids, shape), axis=1) if gi is None else gi[ids]
        pts = lo + ijk * h
        d, nb = tree.query(pts, k=8, distance_upper_bound=rmax + probe, workers=4)
        valid = np.isfinite(d)
        nb = np.where(valid, nb, 0)
        clear = np.where(valid, d - radii[nb], np.inf).min(1) >= probe
        free[ids] = clear
    free = free.reshape(shape)
    lab, _ = ndimage.label(free)
    border = np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(),
                                       lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()]))
    reach = np.isin(lab, border[border > 0])
    del lab, free
    outside = ndimage.distance_transform_edt(~reach).astype(np.float32) * h <= probe + 1e-6
    del reach
    depth = (ndimage.distance_transform_edt(~outside) * h).astype(np.float32)
    return {"lo": lo, "h": h, "shape": shape, "depth": depth, "depth_cut": depth_cut}


def depth_at(grid, pts):
    ijk = np.rint((pts - grid["lo"]) / grid["h"]).astype(int)
    ijk = np.clip(ijk, 0, np.array(grid["shape"]) - 1)
    return grid["depth"][ijk[:, 0], ijk[:, 1], ijk[:, 2]]


def internal_points(grid, step=1):
    """Grid points (every `step` voxels) with depth > depth_cut."""
    d = grid["depth"][::step, ::step, ::step]
    ijk = np.argwhere(d > grid["depth_cut"]) * step
    return grid["lo"] + ijk * grid["h"]


# ----------------------------------------------------------------------------- physics
def hb_counts(points, s, cutoff=3.5):
    env = ~s["is_water"]
    res, name, el, xyz = s["res"][env], s["fullname"][env], s["el"][env], s["xyz"][env]
    std = np.isin(res, list(STANDARD))
    don = np.array([(r, a) in DONORS for r, a in zip(res, name)])
    acc = np.array([(r, a) in ACCEPTORS for r, a in zip(res, name)])
    don |= std & (name == "N") & (res != "PRO")           # backbone NH
    acc |= std & np.isin(name, ["O", "OXT"])               # backbone O
    don |= ~std & (el == "N")                              # hetero groups: by element
    acc |= ~std & (el == "O")
    out = []
    for mask in (don, acc):
        if mask.any():
            t = cKDTree(xyz[mask])
            out.append(np.array(t.query_ball_point(points, cutoff, return_length=True, workers=4)))
        else:
            out.append(np.zeros(len(points), int))
    return out[0].astype(np.float32), out[1].astype(np.float32)


def buriedness(points, env_xyz, radius=10.0, tree=None):
    tree = tree or cKDTree(env_xyz)
    return np.array(tree.query_ball_point(points, radius, return_length=True, workers=4), np.float32)


def read_pqr(path):
    xyz, q = [], []
    with open(path) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                parts = line[30:].split()
                xyz.append([float(parts[0]), float(parts[1]), float(parts[2])])
                q.append(float(parts[3]))
    return np.array(xyz), np.array(q)


def run_pdb2pqr(clean_pdb, out_pqr):
    cmd = ["pdb2pqr", "--ff=AMBER", "--keep-chain"]
    try:
        subprocess.run(cmd + [clean_pdb, out_pqr], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError:
        # retry with standard residues that have a complete N/CA/C backbone only
        # (pdb2pqr aborts on broken residues and on caps such as ACE)
        with open(clean_pdb) as f:
            lines = [l for l in f if l.startswith("ATOM  ") and l[17:20].strip() in STANDARD - {"SEC", "MSE"}]
        have = {}
        for l in lines:
            have.setdefault((l[21], l[22:27]), set()).add(l[12:16].strip())
        ok = {k for k, v in have.items() if {"N", "CA", "C"} <= v}
        retry = clean_pdb.replace(".pdb", "_pqrin.pdb")
        with open(retry, "w") as f:
            f.writelines(l for l in lines if (l[21], l[22:27]) in ok)
        subprocess.run(cmd + [retry, out_pqr], check=True,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return read_pqr(out_pqr)


def esp(points, qxyz, q, cutoff=12.0, chunk=20000):
    """Coulomb potential with distance-dependent dielectric eps = 4r (kcal/mol/e)."""
    tree = cKDTree(qxyz)
    out = np.zeros(len(points), np.float32)
    for s in range(0, len(points), chunk):
        p = points[s:s + chunk]
        sp = tree.sparse_distance_matrix(cKDTree(p), cutoff, output_type="coo_matrix")
        r = np.maximum(sp.data, 1.0)
        np.add.at(out, s + sp.col, (COULOMB * q[sp.row] / (4.0 * r * r)).astype(np.float32))
    return out


def dowser_energy(points, clean_pdb, dowser_dir, chunk=50000, clip=30.0, n_jobs=1):
    """Dowser placeWat 'rotate' energy (kcal/mol) of a water O at each point vs. protein."""
    dowser_dir = os.path.abspath(dowser_dir)
    with open(os.path.join(dowser_dir, "atomdict.db")) as f:
        known = {l.split()[1] for l in f if l.startswith("RESIDUE")}
    with tempfile.TemporaryDirectory() as tmp:
        prot_in = os.path.join(tmp, "prot_in.pdb")  # reform aborts on residues it does not know (e.g. UNK)
        with open(clean_pdb) as fi, open(prot_in, "w") as fo:
            fo.writelines(l for l in fi if l.startswith("ATOM  ") and l[17:20].strip() in known)
        prot = os.path.join(tmp, "prot_dowser.pdb")
        subprocess.run(["./reform", "-pdbin", prot_in, "-pdbout", prot],
                       cwd=dowser_dir, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        if len(points) == 0:
            return np.zeros(0, np.float32)
        chunk = int(min(chunk, np.ceil(len(points) / n_jobs)))
        starts = list(range(0, len(points), chunk))

        def run(k):
            p = points[starts[k]:starts[k] + chunk]
            wat = os.path.join(tmp, f"w{k}.pdb")
            with open(wat, "w") as f:
                for i, (x, y, z) in enumerate(p):
                    f.write("HETATM%5d  OW  HOH W%4d    %8.3f%8.3f%8.3f  1.00  0.00           O\n"
                            % (i % 99999 + 1, i % 9999 + 1, x, y, z))
            r = subprocess.run(["./placeWat", prot, wat, "rotate"], cwd=dowser_dir,
                               capture_output=True, text=True, check=True)
            e = [l[60:].split()[0] for l in r.stdout.splitlines()
                 if l.startswith("HETATM") and l[12:16].strip() == "OW"]
            if len(e) != len(p):
                raise RuntimeError(f"placeWat returned {len(e)} energies for {len(p)} points")
            return np.array([float(x) if x.lower() not in ("nan", "-nan") else np.nan for x in e])

        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=n_jobs) as ex:
            E = list(ex.map(run, range(len(starts))))
    E = np.concatenate(E)
    E = np.where(np.isfinite(E), E, clip)
    return np.clip(E, -clip, clip).astype(np.float32)
