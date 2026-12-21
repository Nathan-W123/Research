"""A/B training: DowserNN model (Keras, Adam, binary cross-entropy, batch 32, softmax 2-class)
on the 70-dim Z-matrix descriptor (A) vs. the same + 5 physics features (B).

Rebuilt from wang-py/DowserNN train_model.py (build_NN): Dense(relu, he_normal) layers ->
Dense(2, softmax), Adam, loss="binary_crossentropy", batch_size=32, label [1,0] = water.
Changes vs. the original, applied identically to A and B:
  * split by protein (never by point); inner validation = 10 % of training X-ray proteins
  * features standardised with training-set mean/std
  * early stopping on inner-validation loss (max 150 epochs, patience 15, best weights)
  * seeds pinned (keras.utils.set_random_seed + TF op determinism, 1 thread)

Splits
  xray_cv : X-ray proteins in 5 folds (by protein); train = other 4 folds + all Complex I
  ci_out  : test = the 5 Complex I structures; train = all X-ray proteins (no CI homologs)
  ci_loso : test = one Complex I structure; train = X-ray + the other 4 CI
            (homologs of the test protein ARE in training: the "new CI structure" use case)
  xray_only : as xray_cv but with no Complex I in training (only with --splits xray_only)
  xray_pair : X-ray proteins minus two folds, no Complex I; test = those two folds (only with --splits xray_pair)
  ci_only : test = one Complex I structure; train = the other four, no X-ray protein (only with --splits ci_only).
            Inner validation = 10 % of the training structures' 20 A blocks (there is no X-ray protein to hold out).
  ci_pair : test = two Complex I structures; train = the other three (only with --splits ci_pair)
  ci_all  : no test structure; train = all five Complex I structures (only with --splits ci_all): the networks of the
            stored model for structures outside the five (model5.py, predict.py)
"""
import argparse
import glob
import json
import os
import sys
import zlib
from multiprocessing import get_context

import numpy as np

BLOCK = 20.0  # edge (A) of the blocks a Complex I structure is cut into for the ci_only inner validation
ARCHS = {"h4": [4], "h64-32": [64, 32]}  # 70-4-2 and 70-64-32-2 (75-... for B)
SEEDS = [1029, 1030, 1031, 1032, 1033]  # 1029 = DowserNN's seed
CI_IDS = ["8OM1", "7O71", "7R44", "7ZMB", "6YJ4"]


def load_points(feat_dir):
    P = []
    for f in sorted(glob.glob(os.path.join(feat_dir, "*_points.npz"))):
        d = np.load(f)
        meta = json.loads(str(d["meta"]))
        if "skipped" in meta or "X" not in d:
            continue
        P.append((meta["pdb_id"], d["X"], d["phys"], d["y"], meta["is_ci"]))
    pid = np.concatenate([[p[0]] * len(p[3]) for p in P])
    X = np.concatenate([p[1] for p in P]).astype(np.float32)
    phys = np.concatenate([p[2] for p in P]).astype(np.float32)
    y = np.concatenate([p[3] for p in P]).astype(np.int8)
    return pid, X, phys, y


def load_xyz(feat_dir):
    """coordinates of the points, in the order of load_points"""
    out = []
    for f in sorted(glob.glob(os.path.join(feat_dir, "*_points.npz"))):
        d = np.load(f)
        if "skipped" in json.loads(str(d["meta"])) or "X" not in d:
            continue
        out.append(d["xyz"])
    return np.concatenate(out).astype(np.float64)


def block_validation(pid, xyz, train_ids, rng, share=0.1):
    """mask of the validation points: for each training structure, the points in `share` of its BLOCK-sized cubes"""
    va = np.zeros(len(pid), bool)
    for p in sorted(train_ids):
        m = np.flatnonzero(pid == p)
        cube = np.floor(xyz[m] / BLOCK).astype(np.int64)
        uniq, inv = np.unique(cube, axis=0, return_inverse=True)
        pick = rng.choice(len(uniq), max(1, int(round(share * len(uniq)))), replace=False)
        va[m[np.isin(inv.ravel(), pick)]] = True
    return va


def make_folds(pid, split_seed=0, n_folds=5):
    xray = sorted(set(pid) - set(CI_IDS))
    rng = np.random.default_rng(split_seed)
    order = rng.permutation(xray)
    fold_of = {p: i % n_folds for i, p in enumerate(order)}
    folds = []
    for k in range(n_folds):
        test = [p for p in xray if fold_of[p] == k]
        folds.append(("xray_cv", f"f{k}", [p for p in xray if fold_of[p] != k] + CI_IDS, test))
    folds.append(("ci_out", "all", xray, CI_IDS))
    for c in CI_IDS:
        folds.append(("ci_loso", c, xray + [c2 for c2 in CI_IDS if c2 != c], [c]))
    for k in range(n_folds):  # not run by default: X-ray folds with no Complex I in training (an earlier experiment, see EARLIER.md)
        folds.append(("xray_only", f"f{k}", [p for p in xray if fold_of[p] != k], [p for p in xray if fold_of[p] == k]))
    for j in range(n_folds):  # not run by default: X-ray proteins minus two folds, no Complex I (position.py: held-out scores for the X-ray folds)
        for k in range(j + 1, n_folds):
            folds.append(("xray_pair", f"f{j}{k}", [p for p in xray if fold_of[p] not in (j, k)],
                          [p for p in xray if fold_of[p] in (j, k)]))
    for c in CI_IDS:  # not run by default: Complex I only, one structure held out
        folds.append(("ci_only", c, [c2 for c2 in CI_IDS if c2 != c], [c]))
    for i, c in enumerate(CI_IDS):  # not run by default: Complex I only, two structures held out (nested models for a second stage)
        for c2 in CI_IDS[i + 1:]:
            folds.append(("ci_pair", f"{c}_{c2}", [x for x in CI_IDS if x not in (c, c2)], [c, c2]))
    folds.append(("ci_all", "all", list(CI_IDS), []))  # not run by default: all five in training, nothing held out
    return folds


PHYS = "epdab"  # columns of phys: Dowser energy, electrostatic potential, H-bond donors, H-bond acceptors, buriedness
HIDE = "Bx"  # input codes "Bx<percent>" (Bx50): the 75 inputs of B; in training, Dowser energy is hidden in that share of the rows (run_job)


def hide_rate(which):
    """share of a network's training and validation rows whose Dowser-energy input is hidden; None for every code that is not "Bx<percent>".
    A trailing "h" (Bx50h) names scores of the same networks with the energy hidden at test time too (ci_only.py score --hide-energy)"""
    return int(which[len(HIDE):].rstrip("h")) / 100.0 if which.startswith(HIDE) else None


# The 70 inputs hold, for each of the 10 nearest atoms, 4 numbers for its names (cos and sin of the atom name's number in the vocabulary, sin and cos of
# the residue name's number: common.encode_env) and 3 distance and angle numbers (common.z_descriptors). Input codes that start with "O" give the names
# as one input of 0 / 1 per name instead. The names are read back from the 4 numbers, so no feature file has to be built again.
N_NEIGHBOURS, PER_ATOM, N_NAME = 10, 7, 4
ATOM_NAMES = ["N", "CA", "C", "O", "CB", "CG", "CG1", "CG2", "CD", "CD1", "CD2", "CE", "CE1", "CE2", "CE3", "CZ", "CZ2", "CZ3", "CH2", "ND1", "ND2", "NE", "NE1", "NE2",
              "NH1", "NH2", "NZ", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH", "SD", "SG"]  # the 36 heavy-atom names of the 20 amino acids; every other name is "other"
RES_NAMES = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]  # every other residue is "other"
N_ONEHOT = N_NEIGHBOURS * (len(ATOM_NAMES) + 1 + len(RES_NAMES) + 1)  # 580 inputs of 0 / 1
CODE_TOL = 1e-4  # two names' codes are at least 0.0088 apart on the circle (663 atom names) and 0.018 (200 residue names)
_CODES = []


def name_codes():
    """the 4-number code of every listed name, as train.py's inputs hold it: (cos a, sin a) for atom names, (sin r, cos r) for residue names.
    Numbers from DowserPy's own table (vocab_base.json); build_features only appends names to it."""
    if not _CODES:
        v = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vocab_base.json")))
        a = np.array([v["atom_types"][n] for n in ATOM_NAMES], float)
        r = np.array([v["residue_types"][n] for n in RES_NAMES], float)
        _CODES.extend([np.stack([np.cos(a), np.sin(a)], 1), np.stack([np.sin(r), np.cos(r)], 1)])
    return _CODES


def name_index(X):
    """for each point and each of its 10 neighbours: the place of the atom name in ATOM_NAMES and of the residue name in RES_NAMES
    (len(ATOM_NAMES) and len(RES_NAMES) = any other name)"""
    from scipy.spatial import cKDTree
    ca, cr = name_codes()
    S = np.asarray(X, np.float64).reshape(len(X), N_NEIGHBOURS, PER_ATOM)
    ia = cKDTree(ca).query(S[:, :, 0:2].reshape(-1, 2), distance_upper_bound=CODE_TOL)[1]  # no listed code within the tolerance -> len(ca)
    ir = cKDTree(cr).query(S[:, :, 2:4].reshape(-1, 2), distance_upper_bound=CODE_TOL)[1]
    return ia.reshape(len(X), N_NEIGHBOURS), ir.reshape(len(X), N_NEIGHBOURS)


def geometry(X):
    """the 30 distance and angle numbers of the 70 inputs"""
    return X[:, (np.arange(X.shape[1]) % PER_ATOM) >= N_NAME]


def one_hot(X, phys, cols):
    """names as 0 / 1 inputs (per neighbour: 37 atom-name inputs, then 21 residue-name inputs), then the 30 distance and angle numbers, then the physics columns asked for"""
    ia, ir = name_index(X)
    na, nr = len(ATOM_NAMES) + 1, len(RES_NAMES) + 1
    out = np.zeros((len(X), N_ONEHOT + N_NEIGHBOURS * (PER_ATOM - N_NAME) + len(cols)), np.float32)
    row, slot = np.repeat(np.arange(len(X)), N_NEIGHBOURS), np.tile(np.arange(N_NEIGHBOURS), len(X)) * (na + nr)
    out[row, slot + ia.ravel()] = 1.0
    out[row, slot + na + ir.ravel()] = 1.0
    out[:, N_ONEHOT:N_ONEHOT + 30] = geometry(X)
    out[:, N_ONEHOT + 30:] = phys[:, cols]
    return out


def energy_cap(which):
    """the level (kcal/mol) the Dowser energy is capped at from above for the input code `which`: "Bc" + a number = minus that number
    (Bc6: -6, Bc12: -12); None for every other code"""
    return -float(which[2:]) if which.startswith("Bc") else None


def capped(e, cap):
    """Dowser energies capped from above, E' = min(E, cap): at or below the cap an energy is what it was, above it every energy is the cap.
    Applied to the energy as stored (kcal/mol), before any scaling. A new array; the one passed in is not changed."""
    return np.minimum(e, np.asarray(cap, e.dtype))


def inputs(X, phys, which):
    """A = the 70 descriptor inputs; B = A + all five physics inputs; "A" + letters of PHYS = A + those physics inputs
    (Ae: + Dowser energy only; Apdab: every physics input except Dowser energy).
    Ag = only the 30 distance and angle numbers of the 70; An = only the 40 name numbers.
    "O" + letters of PHYS = the information of the 70 inputs with the names as one 0 / 1 input per name (610 inputs), + those physics inputs.
    "Bx" + percent (Bx50) = the 75 inputs of B; Dowser energy is hidden in that share of a network's training rows (hide_rate, run_job).
    "Bc" + a number = B with the Dowser energy capped from above at minus that number (energy_cap, capped): Bc6 = min(E, -6)"""
    if which == "A":
        return X
    if which == "B" or which.startswith(HIDE):  # "Bx" codes read the same 75 columns as B
        return np.concatenate([X, phys], axis=1)
    if energy_cap(which) is not None:
        Z = np.concatenate([X, phys], axis=1)
        e = X.shape[1] + PHYS.index("e")
        Z[:, e] = capped(Z[:, e], energy_cap(which))
        return Z
    if which in ("Ag", "An"):
        name = (np.arange(X.shape[1]) % PER_ATOM) < N_NAME
        return X[:, name if which == "An" else ~name]
    cols = [PHYS.index(ch) for ch in which[1:]]
    assert which[0] in "AO" and cols == sorted(set(cols)), which
    return one_hot(X, phys, cols) if which[0] == "O" else np.concatenate([X, phys[:, cols]], axis=1)


def scaling(Ztr, which):
    """mean and spread the inputs are scaled with, from the training points. The 0 / 1 name inputs of the "O" codes are left as they are."""
    mu, sd = Ztr.mean(0), Ztr.std(0)
    sd[sd < 1e-8] = 1.0
    if which[0] == "O":
        mu[:N_ONEHOT], sd[:N_ONEHOT] = 0.0, 1.0
    return mu, sd


def build(n_in, hidden, lr=5e-4):
    import keras
    from keras import layers
    m = keras.Sequential([keras.Input((n_in,))] +
                         [layers.Dense(h, activation="relu", kernel_initializer="he_normal",
                                       bias_initializer="zeros") for h in hidden] +
                         [layers.Dense(2, activation="softmax")])
    m.compile(optimizer=keras.optimizers.Adam(learning_rate=lr), loss="binary_crossentropy",
              steps_per_execution=16)
    return m


def run_job(job):
    (split, fold, train_ids, test_ids, which, arch, seed, a) = job
    out = os.path.join(a.runs, split, fold, f"{which}_{arch}_s{seed}")
    if os.path.exists(out + ".npz"):
        return out, "cached"
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    import keras
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    keras.utils.set_random_seed(seed)
    tf.config.experimental.enable_op_determinism()

    pid, X, phys, y = load_points(a.features)
    Z = inputs(X, phys, which)
    tf_dir = a.train_features.format(fold=fold) if a.train_features else a.features
    if a.train_features:  # train/validation points from another feature set; test points stay the same
        pid_t, X_t, phys_t, y_t = load_points(tf_dir)
        Zt = inputs(X_t, phys_t, which)
    else:
        pid_t, y_t, Zt = pid, y, Z
    xray_train = sorted(set(train_ids) - set(CI_IDS))
    rng = np.random.default_rng([seed, zlib.crc32(f"{split}{fold}".encode())])
    if xray_train:
        val_ids = set(rng.choice(xray_train, max(1, int(round(0.1 * len(xray_train)))), replace=False))
        va = np.isin(pid_t, list(val_ids))
    else:  # Complex I only: no protein to hold out, so validation is by block of each training structure
        val_ids = set()
        va = block_validation(pid_t, load_xyz(tf_dir), train_ids, rng)
    tr = np.isin(pid_t, train_ids) & ~va
    te = np.isin(pid, test_ids)
    assert not (set(pid_t[tr]) | set(pid_t[va])) & set(test_ids) and tr.any() and va.any()
    mu, sd = scaling(Zt[tr], which)
    f = lambda Z_, m: ((Z_[m] - mu) / sd).astype(np.float32)  # noqa: E731
    onehot = lambda y_, m: np.stack([y_[m] == 1, y_[m] == 0], 1).astype(np.float32)  # [1,0] = water  # noqa: E731
    Xtr, Xva, hid = f(Zt, tr), f(Zt, va), {}
    if hide_rate(which) is not None:  # "Bx" codes: Dowser energy set to its training mean (0 after scaling) in a random share of the training rows
        hrng = np.random.default_rng([seed, zlib.crc32(f"hide{split}{fold}".encode())])  # and of the validation rows; a generator of its own, so no other draw moves
        for name, Xs in (("train", Xtr), ("val", Xva)):
            h = np.zeros(len(Xs), bool)
            h[hrng.choice(len(Xs), int(round(hide_rate(which) * len(Xs))), replace=False)] = True
            Xs[h, X.shape[1] + PHYS.index("e")] = 0.0
            hid.update({f"hidden_{name}": h, f"n_hidden_{name}": int(h.sum())})
        hid["hide_rate"] = hide_rate(which)
    if a.dump_fit:  # the arrays handed to fit, as they are (a check of the hiding; not used by any step)
        os.makedirs(a.dump_fit, exist_ok=True)
        np.savez_compressed(os.path.join(a.dump_fit, f"{split}_{fold}_{which}_{arch}_s{seed}_fit.npz"), Xtr=Xtr, Xva=Xva)
    model = build(Z.shape[1], ARCHS[arch])
    es = keras.callbacks.EarlyStopping(monitor="val_loss", patience=a.patience, restore_best_weights=True)
    hist = model.fit(Xtr, onehot(y_t, tr), validation_data=(Xva, onehot(y_t, va)), epochs=a.epochs,
                     batch_size=32, shuffle=True, callbacks=[es], verbose=0)
    p = model.predict(f(Z, te), batch_size=4096, verbose=0)[:, 0] if te.any() else np.zeros(0, np.float32)  # ci_all has no test point
    os.makedirs(os.path.dirname(out), exist_ok=True)
    model.save(out + ".keras")
    np.savez_compressed(out + ".npz", p=p.astype(np.float32), y=y[te], pid=pid[te], mu=mu, sd=sd,
                        loss=np.array(hist.history["loss"]), val_loss=np.array(hist.history["val_loss"]),
                        val_ids=np.array(sorted(val_ids)), n_train=int(tr.sum()), n_val=int(va.sum()),
                        train_pids=np.array(sorted(set(pid_t[tr]))), **hid)
    return out, f"epochs={len(hist.history['loss'])} best_val={min(hist.history['val_loss']):.4f}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--train-features", default=None,
                    help="take training/validation points from this feature set (test points stay --features); "
                         "{fold} in the path is replaced by the fold name")
    ap.add_argument("--folds", nargs="*", default=None, help="only these folds of the chosen splits")
    ap.add_argument("--inputs", nargs="*", default=["A", "B"], help="which input sets to train")
    ap.add_argument("--splits", nargs="*", default=["xray_cv", "ci_out", "ci_loso"])
    ap.add_argument("--archs", nargs="*", default=list(ARCHS))
    ap.add_argument("--seeds", nargs="*", type=int, default=SEEDS)
    ap.add_argument("--epochs", type=int, default=150)
    ap.add_argument("--patience", type=int, default=15)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--dump-fit", default=None, help="folder: also store the scaled training and validation arrays handed to fit (a check; large for many networks)")
    a = ap.parse_args()

    pid, X, phys, y = load_points(a.features)
    folds = [f for f in make_folds(pid) if f[0] in a.splits]
    os.makedirs(a.runs, exist_ok=True)
    with open(os.path.join(a.runs, "folds.json"), "w") as fh:
        json.dump([{"split": s, "fold": k, "train": tr, "test": te} for s, k, tr, te in folds], fh, indent=1)
    print(f"{len(set(pid))} proteins, {len(y)} points ({y.sum()} water), {len(folds)} folds")
    jobs = [(s, k, tr, te, w, ar, sd, a) for s, k, tr, te in folds if not a.folds or k in a.folds
            for ar in a.archs for w in a.inputs for sd in a.seeds]
    with get_context("spawn").Pool(a.workers) as pool:
        for i, (out, msg) in enumerate(pool.imap_unordered(run_job, jobs)):
            print(f"[{i + 1}/{len(jobs)}] {out}: {msg}", flush=True)
