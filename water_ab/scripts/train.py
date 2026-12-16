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
"""
import argparse
import glob
import json
import os
import sys
import zlib
from multiprocessing import get_context

import numpy as np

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
    for k in range(n_folds):  # not run by default: X-ray folds with no Complex I in training (wctx.py strict check)
        folds.append(("xray_only", f"f{k}", [p for p in xray if fold_of[p] != k], [p for p in xray if fold_of[p] == k]))
    for j in range(n_folds):  # not run by default: X-ray proteins minus two folds, no Complex I (mine.py: miners for the X-ray folds)
        for k in range(j + 1, n_folds):
            folds.append(("xray_pair", f"f{j}{k}", [p for p in xray if fold_of[p] not in (j, k)],
                          [p for p in xray if fold_of[p] in (j, k)]))
    return folds


def inputs(X, phys, which):
    return X if which == "A" else np.concatenate([X, phys], axis=1)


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
    if a.train_features:  # train/validation points from another feature set; test points stay the same
        pid_t, X_t, phys_t, y_t = load_points(a.train_features)
        Zt = inputs(X_t, phys_t, which)
    else:
        pid_t, y_t, Zt = pid, y, Z
    xray_train = sorted(set(train_ids) - set(CI_IDS))
    rng = np.random.default_rng([seed, zlib.crc32(f"{split}{fold}".encode())])
    val_ids = set(rng.choice(xray_train, max(1, int(round(0.1 * len(xray_train)))), replace=False))
    tr = np.isin(pid_t, train_ids) & ~np.isin(pid_t, list(val_ids))
    va = np.isin(pid_t, list(val_ids))
    te = np.isin(pid, test_ids)
    mu = Zt[tr].mean(0)
    sd = Zt[tr].std(0)
    sd[sd < 1e-8] = 1.0
    f = lambda Z_, m: ((Z_[m] - mu) / sd).astype(np.float32)  # noqa: E731
    onehot = lambda y_, m: np.stack([y_[m] == 1, y_[m] == 0], 1).astype(np.float32)  # [1,0] = water  # noqa: E731
    model = build(Z.shape[1], ARCHS[arch])
    es = keras.callbacks.EarlyStopping(monitor="val_loss", patience=a.patience, restore_best_weights=True)
    hist = model.fit(f(Zt, tr), onehot(y_t, tr), validation_data=(f(Zt, va), onehot(y_t, va)), epochs=a.epochs,
                     batch_size=32, shuffle=True, callbacks=[es], verbose=0)
    p = model.predict(f(Z, te), batch_size=4096, verbose=0)[:, 0]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    model.save(out + ".keras")
    np.savez_compressed(out + ".npz", p=p.astype(np.float32), y=y[te], pid=pid[te], mu=mu, sd=sd,
                        loss=np.array(hist.history["loss"]), val_loss=np.array(hist.history["val_loss"]),
                        val_ids=np.array(sorted(val_ids)))
    return out, f"epochs={len(hist.history['loss'])} best_val={min(hist.history['val_loss']):.4f}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--train-features", default=None,
                    help="take training/validation points from this feature set (test points stay --features)")
    ap.add_argument("--inputs", nargs="*", default=["A", "B"], help="which input sets to train")
    ap.add_argument("--splits", nargs="*", default=["xray_cv", "ci_out", "ci_loso"])
    ap.add_argument("--archs", nargs="*", default=list(ARCHS))
    ap.add_argument("--seeds", nargs="*", type=int, default=SEEDS)
    ap.add_argument("--epochs", type=int, default=150)
    ap.add_argument("--patience", type=int, default=15)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()

    pid, X, phys, y = load_points(a.features)
    folds = [f for f in make_folds(pid) if f[0] in a.splits]
    os.makedirs(a.runs, exist_ok=True)
    with open(os.path.join(a.runs, "folds.json"), "w") as fh:
        json.dump([{"split": s, "fold": k, "train": tr, "test": te} for s, k, tr, te in folds], fh, indent=1)
    print(f"{len(set(pid))} proteins, {len(y)} points ({y.sum()} water), {len(folds)} folds")
    jobs = [(s, k, tr, te, w, ar, sd, a) for s, k, tr, te in folds
            for ar in a.archs for w in a.inputs for sd in a.seeds]
    with get_context("spawn").Pool(a.workers) as pool:
        for i, (out, msg) in enumerate(pool.imap_unordered(run_job, jobs)):
            print(f"[{i + 1}/{len(jobs)}] {out}: {msg}", flush=True)
