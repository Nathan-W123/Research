"""Evaluate the A/B runs on held-out proteins.

Point set (crystal-water positives + sampled cavity negatives, by-protein held out):
  precision, recall, F1, PR-AUC, ROC-AUC, confusion matrix (water class, p >= 0.5),
  Brier, ECE; mean +/- std over the 5 seeds; "always no" baseline;
  5-seed ensemble (mean p) with seed spread (std) as uncertainty; calibration;
  protein-level bootstrap of the ensemble PR-AUC difference B - A.
Placement (every internal candidate grid point of each held-out protein):
  greedy non-max suppression (2.8 A, as DowserPy nn_prune_clashes), placed if p >= t;
  % internal crystal waters with a placed water within 1 A, and false waters
  (placed waters with no crystal water within 1 A).
"""
import argparse
import glob
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402
from sklearn.metrics import average_precision_score, precision_recall_curve, roc_auc_score  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train import ARCHS, SEEDS, inputs, load_points  # noqa: E402

SPLIT_LABEL = {"xray_cv": "X-ray, 5-fold by protein",
               "ci_out": "Complex I held out (train X-ray only)",
               "ci_loso": "Complex I leave-one-structure-out (CI homologs in train)"}
ARCH_LABEL = {"h4": "4-2", "h64-32": "64-32-2"}
N_DESC = 70  # descriptor width (7 x nearest atoms); set from the data in __main__


def lab(arch, which=None):
    """Layer widths, e.g. 70-4-2 for A and 75-4-2 for B at 10 atoms."""
    return f"{N_DESC + (5 if which == 'B' else 0)}-{ARCH_LABEL[arch]}"
COL = {"A": "#4C72B0", "B": "#DD8452"}
NMS_R, MATCH_R = 2.8, 1.0


# ----------------------------------------------------------------------------- metrics
def ece(p, y, bins=10):
    idx = np.minimum((p * bins).astype(int), bins - 1)
    e = 0.0
    for b in range(bins):
        m = idx == b
        if m.any():
            e += m.mean() * abs(y[m].mean() - p[m].mean())
    return e


def point_metrics(p, y, t=0.5):
    pred = p >= t
    tp, fp = int((pred & (y == 1)).sum()), int((pred & (y == 0)).sum())
    fn, tn = int((~pred & (y == 1)).sum()), int((~pred & (y == 0)).sum())
    prec = tp / (tp + fp) if tp + fp else np.nan
    rec = tp / (tp + fn)
    return {"TP": tp, "FP": fp, "FN": fn, "TN": tn, "precision": prec, "recall": rec,
            "F1": 2 * prec * rec / (prec + rec) if tp else 0.0, "accuracy": (tp + tn) / len(y),
            "PR_AUC": average_precision_score(y, p) if np.ptp(p) > 0 else y.mean(),
            "ROC_AUC": roc_auc_score(y, p) if np.ptp(p) > 0 else 0.5,
            "Brier": float(np.mean((p - y) ** 2)), "ECE": ece(p, y)}


def mean_std(rows, keys):
    return {k: (float(np.nanmean([r[k] for r in rows])), float(np.nanstd([r[k] for r in rows]))) for k in keys}


def load_split(runs, split, which, arch, folds):
    """concatenate held-out predictions over the folds of a split -> per seed arrays"""
    per_seed = {}
    for sd in SEEDS:
        P, Y, G = [], [], []
        for f in folds:
            d = np.load(os.path.join(runs, split, f, f"{which}_{arch}_s{sd}.npz"))
            P.append(d["p"]), Y.append(d["y"]), G.append(d["pid"])
        per_seed[sd] = (np.concatenate(P), np.concatenate(Y), np.concatenate(G))
    return per_seed


def bootstrap_delta(pA, pB, y, pid, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    prots = np.unique(pid)
    idx = {g: np.flatnonzero(pid == g) for g in prots}
    d = []
    for _ in range(n):
        s = np.concatenate([idx[g] for g in rng.choice(prots, len(prots))])
        if y[s].min() == y[s].max():
            continue
        d.append(average_precision_score(y[s], pB[s]) - average_precision_score(y[s], pA[s]))
    d = np.array(d)
    return float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5)), float((d > 0).mean())


# ----------------------------------------------------------------------------- placement
def nms_accept(xyz, p, t_min=0.05, r=None):
    """greedy NMS in descending p; accepted set at threshold t = accepted with p >= t"""
    r = NMS_R if r is None else r
    order = np.argsort(-p)
    order = order[p[order] >= t_min]
    if len(order) == 0:
        return np.zeros(0, int)
    tree = cKDTree(xyz[order])
    sup = np.zeros(len(order), bool)
    acc = []
    for i in range(len(order)):
        if sup[i]:
            continue
        acc.append(i)
        sup[tree.query_ball_point(xyz[order[i]], r)] = True
    return order[np.array(acc)]


def placement_curve(cands, probs, thresholds):
    """cands: list of dicts per protein; probs: list of p arrays -> totals per threshold"""
    rec_n = np.zeros(len(thresholds))
    false_n = np.zeros(len(thresholds))
    placed_n = np.zeros(len(thresholds))
    n_pos = 0
    for c, p in zip(cands, probs):
        acc = nms_accept(c["xyz"], p)
        n_pos += len(c["pos"])
        if len(acc) == 0:
            continue
        pa, xa = p[acc], c["xyz"][acc]
        true = cKDTree(c["water"]).query(xa)[0] <= MATCH_R
        dpos, ipos = cKDTree(xa).query(c["pos"]) if len(c["pos"]) else (np.zeros(0), np.zeros(0, int))
        for k, t in enumerate(thresholds):
            on = pa >= t
            placed_n[k] += on.sum()
            false_n[k] += (on & ~true).sum()
            rec_n[k] += ((dpos <= MATCH_R) & on[ipos]).sum() if len(c["pos"]) else 0
    return {"recovered_pct": 100 * rec_n / max(n_pos, 1), "false": false_n, "placed": placed_n, "n_pos": n_pos}


def load_cands(feat_dir, prots, which):
    out = []
    for g in prots:
        f = os.path.join(feat_dir, f"{g}_candidates.npz")
        if not os.path.exists(f):
            return None
        d = np.load(f)
        out.append({"pid": g, "xyz": d["xyz"], "Z": inputs(d["X"], d["phys"], which),
                    "water": d["water_xyz"], "pos": d["pos_xyz"]})
    return out


def predict_cands(runs, split, fold, which, arch, seed, cands):
    import keras
    base = os.path.join(runs, split, fold, f"{which}_{arch}_s{seed}")
    m = keras.models.load_model(base + ".keras")
    d = np.load(base + ".npz")
    return [m.predict(((c["Z"] - d["mu"]) / d["sd"]).astype(np.float32), batch_size=8192, verbose=0)[:, 0]
            for c in cands]


def plot_summary(results, out):
    """PR-AUC and placement recovery per split (re-run with --summary-only)"""
    sp = [s for s in ("xray_cv", "ci_out", "ci_loso") if s in results]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
    w = 0.18
    for i, s in enumerate(sp):
        for j, arch in enumerate(ARCHS):
            for k, which in enumerate("AB"):
                r = results[s][f"{which}_{arch}"]
                x = i + (j * 2 + k - 1.5) * w
                m, e = r["mean_std"]["PR_AUC"]
                axs[0].bar(x, m, w, yerr=e, color=COL[which], alpha=1.0 if j else 0.55, capsize=2,
                           label=f"{which} {lab(arch, which)}" if i == 0 else None)
                if "placement" in r:
                    m, e = r["placement"]["t0.5_mean_std"]["recovered_pct"]
                    axs[1].bar(x, m, w, yerr=e, color=COL[which], alpha=1.0 if j else 0.55, capsize=2,
                               label=f"{which} {lab(arch, which)}" if i == 0 else None)
        axs[0].plot([i - 2 * w, i + 2 * w], [results[s]["always_no"]["PR_AUC"]] * 2, "k--", lw=1,
                    label="always no" if i == 0 else None)
        axs[0].plot([i - 2 * w, i + 2 * w], [results[s]["dowser_E_only"]["PR_AUC"]] * 2, ":", color="0.3", lw=1.5,
                    label="Dowser E alone" if i == 0 else None)
        if "placement" in results[s]["dowser_E_only"]:
            axs[1].plot([i - 2 * w, i + 2 * w], [results[s]["dowser_E_only"]["placement"]["t0.5"]["recovered_pct"]] * 2,
                        ":", color="0.3", lw=1.5, label="Dowser E alone (E<0)" if i == 0 else None)
    for ax, t in zip(axs, ["PR-AUC, point set (mean ± std, 5 seeds)",
                           f"% internal crystal waters recovered ≤1 Å (p ≥ 0.5, NMS {NMS_R} Å)"]):
        ax.set_xticks(range(len(sp)))
        ax.set_xticklabels([SPLIT_LABEL[s].replace(" (", "\n(") for s in sp], fontsize=8)
        ax.set_title(t, fontsize=10)
    axs[0].set_ylim(0, 1.05)
    axs[1].set_ylim(0, 100)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=6, fontsize=8, frameon=False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(os.path.join(out, "summary.png"), dpi=150)
    plt.close(fig)


# ----------------------------------------------------------------------------- main
def fmt(ms, k, pct=False, nd=3):
    m, s = ms[k]
    if np.isnan(m):
        return "—"
    return f"{100 * m:.1f} ± {100 * s:.1f}" if pct else f"{m:.{nd}f} ± {s:.{nd}f}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runs", default="data/runs")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--out", default="results")
    ap.add_argument("--no-placement", action="store_true")
    ap.add_argument("--nms", type=float, default=NMS_R, help="minimum spacing between placed waters (A)")
    ap.add_argument("--summary-only", action="store_true", help="redraw summary.png from metrics.json")
    a = ap.parse_args()
    NMS_R = a.nms
    os.makedirs(a.out, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(a.features, "*_points.npz"))):
        with np.load(f) as d:
            if "X" in d.files:
                N_DESC = d["X"].shape[1]
                break
    if a.summary_only:
        plot_summary(json.load(open(os.path.join(a.out, "metrics.json"))), a.out)
        sys.exit()
    # dataset table + leakage diagnostic (share of points with a crystal water among the 10
    # nearest atoms if waters were part of the environment, as in DowserNN)
    metas = [json.loads(str(np.load(f)["meta"])) for f in sorted(glob.glob(os.path.join(a.features, "*_points.npz")))]
    cols = ["pdb_id", "is_ci", "n_atoms_env", "n_waters", "n_pos", "n_neg", "n_candidates",
            "frac_pos_with_water_nb", "frac_neg_with_water_nb", "skipped"]
    with open(os.path.join(a.out, "dataset.csv"), "w") as f:
        f.write(",".join(cols) + "\n")
        for m in metas:
            f.write(",".join(str(m.get(c, "")) for c in cols) + "\n")
    used = [m for m in metas if "skipped" not in m]
    for grp, sel in (("X-ray", [m for m in used if not m["is_ci"]]), ("Complex I", [m for m in used if m["is_ci"]])):
        npos = np.array([m["n_pos"] for m in sel])
        print(f"{grp}: {len(sel)} proteins, {npos.sum()} internal waters (median {np.median(npos):.0f}/protein), "
              f"{sum(m['n_neg'] for m in sel)} negatives; water among 10 NN if waters in env: "
              f"pos {np.average([m['frac_pos_with_water_nb'] for m in sel], weights=npos):.2f}, "
              f"neg {np.average([m['frac_neg_with_water_nb'] for m in sel], weights=[m['n_neg'] for m in sel]):.2f}")
    print(f"skipped (< 3 internal waters): {len(metas) - len(used)}")
    folds = json.load(open(os.path.join(a.runs, "folds.json")))
    splits = {}
    for f in folds:
        splits.setdefault(f["split"], []).append(f["fold"])
    KEYS = ["precision", "recall", "F1", "PR_AUC", "ROC_AUC", "Brier", "ECE", "TP", "FP", "FN", "TN"]
    results, rows_md = {}, []
    thresholds = np.round(np.arange(0.05, 1.0, 0.05), 2)
    PID, _, PHYS, Y = load_points(a.features)
    p_from_E = lambda E: 1.0 / (1.0 + np.exp(np.clip(E, -30, 30)))  # noqa: E731  p >= 0.5  <=>  E <= 0

    for split, fl in splits.items():
        if not all(os.path.exists(os.path.join(a.runs, split, f, f"B_{ar}_s{SEEDS[-1]}.npz"))
                   for f in fl for ar in ARCHS):
            print(f"skip {split}: runs incomplete")
            continue
        res = results.setdefault(split, {})
        test_by_fold = {f["fold"]: f["test"] for f in folds if f["split"] == split}
        te_idx = np.concatenate([np.flatnonzero(np.isin(PID, test_by_fold[f])) for f in fl])
        E_te, y_te = PHYS[te_idx, 0], Y[te_idx]
        res["dowser_E_only"] = point_metrics(p_from_E(E_te), y_te)
        fig_pr, ax_pr = plt.subplots(1, len(ARCHS), figsize=(10, 4.2), squeeze=False)
        fig_cal, ax_cal = plt.subplots(1, len(ARCHS), figsize=(10, 4.2), squeeze=False)
        for j, arch in enumerate(ARCHS):
            ens = {}
            for which in ("A", "B"):
                ps = load_split(a.runs, split, which, arch, fl)
                per = [point_metrics(*ps[sd][:2]) for sd in SEEDS]
                P = np.stack([ps[sd][0] for sd in SEEDS])
                y, pid = ps[SEEDS[0]][1], ps[SEEDS[0]][2]
                pm, pstd = P.mean(0), P.std(0)
                em = point_metrics(pm, y)
                wrong = (pm >= 0.5) != (y == 1)
                terc = np.quantile(pstd, [1 / 3, 2 / 3])
                tbin = np.digitize(pstd, terc)
                unc = {"auroc_std_vs_error": float(roc_auc_score(wrong, pstd)) if wrong.any() and (~wrong).any() else None,
                       "error_rate_by_std_tercile": [float(wrong[tbin == b].mean()) for b in range(3)],
                       "mean_seed_std": float(pstd.mean())}
                ens[which] = (pm, y, pid)
                res[f"{which}_{arch}"] = {"per_seed": per, "mean_std": mean_std(per, KEYS),
                                          "ensemble": em, "uncertainty": unc,
                                          "n_test_points": int(len(y)), "n_test_water": int(y.sum()),
                                          "n_test_proteins": int(len(np.unique(pid)))}
                ms = res[f"{which}_{arch}"]["mean_std"]
                rows_md.append([SPLIT_LABEL[split], f"{which} ({len(ARCHS[arch]) and lab(arch, which)})",
                                fmt(ms, "precision"), fmt(ms, "recall"), fmt(ms, "PR_AUC"),
                                f"{ms['TP'][0]:.0f}/{ms['FP'][0]:.0f}/{ms['FN'][0]:.0f}/{ms['TN'][0]:.0f}",
                                fmt(ms, "ECE"), f"{em['PR_AUC']:.3f}", f"{em['ECE']:.3f}"])
                pr, rc, _ = precision_recall_curve(y, pm)
                ax_pr[0, j].plot(rc, pr, color=COL[which], label=f"{which}: ens. PR-AUC {em['PR_AUC']:.3f}")
                # reliability
                bins = np.linspace(0, 1, 11)
                bi = np.minimum((pm * 10).astype(int), 9)
                xs = [pm[bi == b].mean() for b in range(10) if (bi == b).sum() >= 5]
                ys = [y[bi == b].mean() for b in range(10) if (bi == b).sum() >= 5]
                ax_cal[0, j].plot(xs, ys, "o-", color=COL[which], label=f"{which}: ECE {em['ECE']:.3f}")
            assert (ens["A"][1] == y_te).all()
            pr, rc, _ = precision_recall_curve(y_te, -E_te)
            ax_pr[0, j].plot(rc, pr, color="0.5", lw=1, label=f"Dowser E alone: PR-AUC {res['dowser_E_only']['PR_AUC']:.3f}")
            prev = ens["A"][1].mean()
            base = point_metrics(np.zeros_like(ens["A"][0]), ens["A"][1])
            res["always_no"] = base
            lo, hi, frac = bootstrap_delta(ens["A"][0], ens["B"][0], ens["A"][1], ens["A"][2])
            res[f"delta_PR_AUC_{arch}"] = {"B_minus_A_seed_mean": res[f"B_{arch}"]["mean_std"]["PR_AUC"][0] - res[f"A_{arch}"]["mean_std"]["PR_AUC"][0],
                                           "ensemble_bootstrap_95CI": [lo, hi], "bootstrap_frac_B_better": frac}
            ax_pr[0, j].axhline(prev, color="grey", ls="--", label=f"always no (= prevalence {prev:.2f})")
            ax_pr[0, j].set(title=lab(arch), xlabel="recall (water)", ylabel="precision", xlim=(0, 1), ylim=(0, 1.02))
            ax_pr[0, j].legend(fontsize=8, loc="lower left")
            ax_cal[0, j].plot([0, 1], [0, 1], color="grey", ls="--", lw=1)
            ax_cal[0, j].set(title=lab(arch), xlabel="mean predicted p(water), 5-seed ensemble",
                             ylabel="observed water fraction", xlim=(0, 1), ylim=(0, 1))
            ax_cal[0, j].legend(fontsize=8, loc="upper left")
        de = res["dowser_E_only"]
        rows_md.append([SPLIT_LABEL[split], "Dowser E alone (water if E < 0)", f"{de['precision']:.3f}", f"{de['recall']:.3f}",
                        f"{de['PR_AUC']:.3f}", f"{de['TP']}/{de['FP']}/{de['FN']}/{de['TN']}", "n/a", "—", "—"])
        rows_md.append([SPLIT_LABEL[split], "always no", "—", "0.0 ± 0.0", f"{res['always_no']['PR_AUC']:.3f}",
                        f"0/0/{res['always_no']['FN']}/{res['always_no']['TN']}", "—", "—", "—"])
        fig_pr.suptitle(f"PR curves, held-out proteins — {SPLIT_LABEL[split]}")
        fig_pr.tight_layout(), fig_pr.savefig(os.path.join(a.out, f"pr_{split}.png"), dpi=150)
        fig_cal.suptitle(f"Calibration (reliability) — {SPLIT_LABEL[split]}")
        fig_cal.tight_layout(), fig_cal.savefig(os.path.join(a.out, f"calibration_{split}.png"), dpi=150)
        plt.close("all")

        # ---------------- placement
        if a.no_placement:
            continue
        fig, axs = plt.subplots(1, len(ARCHS), figsize=(10, 4.2), squeeze=False)
        ok = True
        eC = sum([load_cands(a.features, prots, "B") or [None] for prots in test_by_fold.values()], [])
        if all(c is not None for c in eC):
            ecE = placement_curve(eC, [p_from_E(c["Z"][:, N_DESC]) for c in eC], thresholds)
            k5 = int(np.flatnonzero(thresholds == 0.5)[0])
            res["dowser_E_only"]["placement"] = {
                "t0.5": {"recovered_pct": float(ecE["recovered_pct"][k5]), "false": float(ecE["false"][k5]),
                         "placed": float(ecE["placed"][k5])},
                "curve": {"E_threshold": np.log(1 / thresholds - 1).tolist(), "recovered_pct": ecE["recovered_pct"].tolist(),
                          "false": ecE["false"].tolist(), "placed": ecE["placed"].tolist()}}
            for j in range(len(ARCHS)):
                axs[0, j].plot(ecE["false"] / max(ecE["n_pos"], 1) * 100, ecE["recovered_pct"], ".-", color="0.5",
                               lw=1, label="Dowser E alone")
                axs[0, j].plot(ecE["false"][k5] / ecE["n_pos"] * 100, ecE["recovered_pct"][k5], "k*", ms=10)
            del eC
        for j, arch in enumerate(ARCHS):
            for which in ("A", "B"):
                curves, ens_probs, ens_cands = [], [], []
                for fold, prots in test_by_fold.items():
                    cands = load_cands(a.features, prots, which)
                    if cands is None:
                        ok = False
                        break
                    seed_probs = [predict_cands(a.runs, split, fold, which, arch, sd, cands) for sd in SEEDS]
                    for k, sd in enumerate(SEEDS):
                        curves.append((sd, fold, cands, seed_probs[k]))
                    ens_cands += cands
                    ens_probs += [np.mean([sp[i] for sp in seed_probs], 0) for i in range(len(cands))]
                if not ok:
                    break
                per_seed = []
                for sd in SEEDS:
                    cs = [x for x in curves if x[0] == sd]
                    pc = placement_curve(sum([x[2] for x in cs], []), sum([x[3] for x in cs], []), thresholds)
                    k = int(np.flatnonzero(thresholds == 0.5)[0])
                    per_seed.append({"recovered_pct": pc["recovered_pct"][k], "false": pc["false"][k],
                                     "placed": pc["placed"][k], "n_pos": pc["n_pos"]})
                ec = placement_curve(ens_cands, ens_probs, thresholds)
                res[f"{which}_{arch}"]["placement"] = {
                    "t0.5_per_seed": per_seed,
                    "t0.5_mean_std": {k: (float(np.mean([r[k] for r in per_seed])), float(np.std([r[k] for r in per_seed])))
                                      for k in ("recovered_pct", "false", "placed")},
                    "n_internal_crystal_waters": int(ec["n_pos"]),
                    "n_candidates": int(sum(len(c["xyz"]) for c in ens_cands)),
                    "ensemble_curve": {"t": thresholds.tolist(), "recovered_pct": ec["recovered_pct"].tolist(),
                                       "false": ec["false"].tolist(), "placed": ec["placed"].tolist()}}
                axs[0, j].plot(ec["false"] / max(ec["n_pos"], 1) * 100, ec["recovered_pct"], "o-", ms=3,
                               color=COL[which], label=f"{which} (5-seed ensemble)")
                k = int(np.flatnonzero(thresholds == 0.5)[0])
                axs[0, j].plot(ec["false"][k] / ec["n_pos"] * 100, ec["recovered_pct"][k], "k*", ms=10)
            if not ok:
                break
            axs[0, j].plot([0], [0], "s", color="grey", label="always no")
            axs[0, j].set(title=f"{lab(arch)} (★ = p ≥ 0.5)", xlabel="false waters per 100 crystal waters",
                          ylabel="% internal crystal waters recovered (≤1 Å)")
            axs[0, j].legend(fontsize=8)
        if ok:
            fig.suptitle(f"Placement after NMS ({NMS_R} Å) — {SPLIT_LABEL[split]}")
            fig.tight_layout(), fig.savefig(os.path.join(a.out, f"placement_{split}.png"), dpi=150)
        else:
            print(f"{split}: candidate features missing, placement skipped")
        plt.close("all")

    plot_summary(results, a.out)

    with open(os.path.join(a.out, "metrics.json"), "w") as f:
        json.dump(results, f, indent=1, default=float)
    hdr = ["split", "model", "precision", "recall", "PR-AUC", "TP/FP/FN/TN", "ECE", "ens. PR-AUC", "ens. ECE"]
    with open(os.path.join(a.out, "point_metrics.md"), "w") as f:
        f.write("| " + " | ".join(hdr) + " |\n|" + "---|" * len(hdr) + "\n")
        for r in rows_md:
            f.write("| " + " | ".join(r) + " |\n")
    print(open(os.path.join(a.out, "point_metrics.md")).read())
    # placement table
    rows = []
    for s in ("xray_cv", "ci_out", "ci_loso"):
        if s not in results:
            continue
        for arch in ARCHS:
            for which in "AB":
                r = results[s][f"{which}_{arch}"].get("placement")
                if not r:
                    continue
                ms, n = r["t0.5_mean_std"], r["n_internal_crystal_waters"]
                k = r["ensemble_curve"]["t"].index(0.5)
                rows.append([SPLIT_LABEL[s], f"{which} ({lab(arch, which)})",
                             f"{ms['recovered_pct'][0]:.1f} ± {ms['recovered_pct'][1]:.1f}",
                             f"{ms['placed'][0]:.0f} ± {ms['placed'][1]:.0f}", f"{ms['false'][0]:.0f} ± {ms['false'][1]:.0f}",
                             f"{100 * ms['false'][0] / n:.0f}",
                             f"{r['ensemble_curve']['recovered_pct'][k]:.1f} / {r['ensemble_curve']['false'][k]:.0f}", str(n)])
        de = results[s]["dowser_E_only"].get("placement")
        if de:
            rows.append([SPLIT_LABEL[s], "Dowser E alone (E < 0)", f"{de['t0.5']['recovered_pct']:.1f}", f"{de['t0.5']['placed']:.0f}",
                         f"{de['t0.5']['false']:.0f}", f"{100 * de['t0.5']['false'] / n:.0f}", "—", str(n)])
            rows.append([SPLIT_LABEL[s], "always no", "0.0", "0", "0", "0", "—", str(n)])
    if rows:
        hdr = ["split", "model", "% recovered ≤1 Å", "placed", "false", "false / 100 crystal", "ens. recovered % / false", "internal crystal waters"]
        with open(os.path.join(a.out, "placement_metrics.md"), "w") as f:
            f.write("| " + " | ".join(hdr) + " |\n|" + "---|" * len(hdr) + "\n")
            for r in rows:
                f.write("| " + " | ".join(r) + " |\n")
        print(open(os.path.join(a.out, "placement_metrics.md")).read())
