#!/usr/bin/env python3
"""Checks of the capped Dowser-energy input (train.py input codes "Bc<k>": E' = min(E, -k) kcal/mol; scripts/run_blunt.sh).

  1  how exactly training repeats: one network of the final pipeline (code B, ci_only, 7R44, seed 1029) trained again, against the stored one
     (--retrained: one folder trained with the scripts before the change, one with the scripts after it)
  2  nothing else moved: a cap at +30 (where the stored energies are already clipped) gives the inputs of B bit for bit; the inputs of the
     first and second stage for the codes B and Apdab are bit for bit those of the scripts before the change (--base, read from git)
  3  the cap acted: the largest energy any network or any second-stage row sees is the cap; how many points had their energy changed;
     every other input unchanged; the saved networks give their saved predictions with capped inputs and not with the stored energies
  4  the field: its energy columns computed again point by point from the capped energies; its other columns the same as for B

  python3 scripts/blunt_check.py --code Bc6 --retrained data/runs_cionlysoft_blunt_det0 data/runs_cionlysoft_blunt_det1
"""
import argparse
import glob
import importlib
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ci_only as CO  # noqa: E402
import position as PO  # noqa: E402
from followup import ens_p, margin, sig  # noqa: E402
from train import CI_IDS, PHYS, SEEDS, capped, energy_cap, inputs  # noqa: E402

E_COL = PO.N_X - len(PHYS) + PHYS.index("e")  # the Dowser energy among the 75 inputs
OK = [True]


def say(text, good, detail=""):
    OK[0] &= bool(good)
    print(("ok    " if good else "FAILED"), text, f"[{detail}]" if detail else "", flush=True)


def same(x, y):
    return x.dtype == y.dtype and x.shape == y.shape and x.tobytes() == y.tobytes()


def base_modules(commit):
    """train, position and ci_only as they were at `commit`, imported from a copy of that commit's scripts beside the present ones"""
    tmp = tempfile.mkdtemp(prefix="blunt_base_")
    tar = subprocess.run(["git", "archive", commit, "scripts"], cwd=os.path.dirname(HERE), check=True, capture_output=True).stdout
    subprocess.run(["tar", "-x", "-C", tmp], input=tar, check=True)
    folder = os.path.join(tmp, "scripts")
    names = {os.path.basename(f)[:-3] for f in glob.glob(os.path.join(folder, "*.py"))}
    saved = {k: sys.modules.pop(k) for k in list(sys.modules) if k in names}
    sys.path.insert(0, folder)
    try:
        mods = {n: importlib.import_module(n) for n in ("train", "position", "ci_only")}
        assert all(os.path.dirname(os.path.abspath(m.__file__)) == folder for m in mods.values())
    finally:
        sys.path.remove(folder)
        for k in names:
            sys.modules.pop(k, None)
        sys.modules.update(saved)
    return mods


def point_files(a):
    """every file a network of the run reads: training points of each fold, test points and candidate points of the five structures"""
    out = [("training points", f) for h in CO.HELD for f in sorted(glob.glob(os.path.join(a.work, a.labels, CO.fold_name(h), "*_points.npz")))]
    return out + [("test points", os.path.join(a.features, f"{p}_points.npz")) for p in CI_IDS] + [("candidate points", os.path.join(a.features, f"{p}_candidates.npz")) for p in CI_IDS]


def check_repeat(a):
    ref = np.load(os.path.join(a.stored_runs, "ci_only", "7R44", "B_h4_s1029.npz"))
    for folder in a.retrained:
        d = np.load(os.path.join(folder, "ci_only", "7R44", "B_h4_s1029.npz"))
        diff = float(np.abs(d["p"] - ref["p"]).max())
        say(f"1/2  B, ci_only, 7R44, seed 1029 trained again in {folder}: the stored predictions", diff == 0.0,
            f"largest difference in p {diff:.1e} over {len(ref['p']):,} test points; epochs {len(d['loss'])} against {len(ref['loss'])}; scaling the same: {same(d['mu'], ref['mu']) and same(d['sd'], ref['sd'])}")


def check_noop(a):
    files = point_files(a)
    n, top, bad = 0, -np.inf, 0
    for _, f in files:
        d = np.load(f)
        bad += not same(inputs(d["X"], d["phys"], "Bc-30"), inputs(d["X"], d["phys"], "B"))
        n, top = n + len(d["X"]), max(top, float(d["phys"][:, PHYS.index("e")].max()))
    say("2    a cap at +30 (code Bc-30) gives the inputs of B bit for bit", bad == 0 and top <= 30.0, f"{len(files)} files, {n:,} points, highest stored energy {top:g}")
    B = base_modules(a.base)
    T = a.structure
    c = np.load(os.path.join(a.features, f"{T}_candidates.npz"))
    for which in ("B", "Apdab"):
        m = np.load(os.path.join(a.work, "scores", f"v2_{which}_h4.npz"))[T]
        pool = np.flatnonzero(ens_p(m) >= 0.5)
        z0, z1 = B["train"].inputs(c["X"], c["phys"], which), inputs(c["X"], c["phys"], which)
        r0 = B["ci_only"].stage2_inputs(B["position"], B["position"].protein(a, T), m, pool, which)
        r1 = CO.stage2_inputs(PO, PO.protein(a, T), m, pool, which)
        k0, k1 = B["ci_only"].stage2_keep(B["position"], which), CO.stage2_keep(PO, which)
        say(f"2    {T}, code {which}: first-stage inputs and second-stage inputs bit for bit those of the scripts at {a.base[:7]}", same(z0, z1) and same(r0, r1) and same(k0, k1),
            f"first stage {z1.shape[0]:,} x {z1.shape[1]}, second stage {r1.shape[0]:,} x {r1.shape[1]}")
    try:
        B["train"].inputs(c["X"][:5], c["phys"][:5], a.code)
        say(f"2    the scripts at {a.base[:7]} do not know the code {a.code}", False)
    except (ValueError, AssertionError):
        say(f"2    the scripts at {a.base[:7]} do not know the code {a.code} (the comparison above is against the code before the change)", True)


def check_cap(a):
    cap = energy_cap(a.code)
    rest = np.arange(PO.N_X) != E_COL
    # a. the inputs
    seen, tot = {}, {}
    for kind, f in point_files(a):
        d = np.load(f)
        zb, zc = inputs(d["X"], d["phys"], "B"), inputs(d["X"], d["phys"], a.code)
        s = seen.setdefault(kind, {"files": 0, "n": 0, "changed": 0, "top": -np.inf, "rest": True, "rule": True})
        s["files"], s["n"], s["changed"] = s["files"] + 1, s["n"] + len(zb), s["changed"] + int((zb[:, E_COL] != zc[:, E_COL]).sum())
        s["top"], s["rest"] = max(s["top"], float(zc[:, E_COL].max())), s["rest"] and same(zb[:, rest], zc[:, rest])
        s["rule"] = s["rule"] and np.array_equal(zc[:, E_COL], np.where(zb[:, E_COL] > cap, np.float32(cap), zb[:, E_COL]))
        if kind == "candidate points":
            tot[os.path.basename(f)[:4]] = (int((zb[:, E_COL] != zc[:, E_COL]).sum()), len(zb))
    for kind, s in seen.items():
        say(f"3    {a.code}, {kind}: highest energy input {s['top']:g}; energies above the cap set to it, the others as stored; the 74 other inputs unchanged", s["top"] == cap and s["rest"] and s["rule"],
            f"{s['files']} files, {s['changed']:,} of {s['n']:,} points changed ({100 * s['changed'] / s['n']:.1f}%)")
    print("      candidate points with a changed energy, by structure:", "; ".join(f"{p} {c:,} of {n:,} ({100 * c / n:.1f}%)" for p, (c, n) in tot.items()),
          f"; pooled {sum(c for c, _ in tot.values()):,} of {sum(n for _, n in tot.values()):,} ({100 * sum(c for c, _ in tot.values()) / sum(n for _, n in tot.values()):.1f}%)")
    # b. the saved networks: their saved predictions come from capped inputs
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    worst, least, n_net, mus, tops = 0.0, np.inf, 0, [], []
    for held in CO.HELD:
        runs, split, fold = (a.runs, "ci_only", held[0]) if len(held) == 1 else (a.runs + "pair", "ci_pair", CO.fold_name(held))
        tp = {p: np.load(os.path.join(a.features, f"{p}_points.npz")) for p in held}
        for seed in SEEDS:
            d, W = CO.model(runs, split, fold, a.code, "h4", seed)
            n_net += 1
            mus.append(float(d["mu"][E_COL]))
            tops.append(float((cap - d["mu"][E_COL]) / d["sd"][E_COL]))
            for p in held:
                saved = d["p"][d["pid"] == p]
                worst = max(worst, float(np.abs(sig(margin(inputs(tp[p]["X"], tp[p]["phys"], a.code), d["mu"], d["sd"], W)) - saved).max()))
                least = min(least, float(np.abs(sig(margin(inputs(tp[p]["X"], tp[p]["phys"], "B"), d["mu"], d["sd"], W)) - saved).max()))
    say(f"3    the {n_net} saved {a.code} networks give their saved test predictions from the capped inputs", worst < 1e-4, f"largest difference {worst:.1e}")
    say("3    broken copy caught: the same networks fed the stored energies do not", least > 1e-2, f"smallest of the largest differences {least:.2f}")
    say(f"3    mean of the energy input over each network's training points is below the cap (it is {cap:g} or lower at every point)", max(mus) < cap,
        f"means {min(mus):.2f} to {max(mus):.2f} kcal/mol; the cap after scaling, the highest value a network can be given: {min(tops):.2f} to {max(tops):.2f}")
    # c. the rows of the second stage, built as cmd_stage2 builds them
    outer, nested = np.load(os.path.join(a.work, "scores", f"v2_{a.code}_h4.npz")), np.load(os.path.join(a.work, "scores", f"v2pair_{a.code}_h4.npz"))
    E = CO.Evidence(a.work, a.features)
    top, n_tr, n_te, ch = -np.inf, 0, 0, {}
    keep = CO.stage2_keep(PO, a.code)
    for T in CI_IDS:
        X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T, which=a.code)
        top, n_tr, n_te = max(top, float(X[:, E_COL].max()), float(XT[:, E_COL].max())), n_tr + len(X), n_te + len(XT)
        ch[T] = (int((PO.protein(a, T)["E"][pool] > cap).sum()), len(pool))
    say(f"3    second stage, {a.code}: highest energy input over the training rows and the held-out rows of all five structures {top:g}", top == cap and list(keep[:PO.N_X]) == list(range(PO.N_X)),
        f"{n_tr:,} training rows, {n_te:,} held-out rows, {len(keep)} inputs")
    print("      held-out rows (p >= 0.5) whose stored energy is above the cap:", "; ".join(f"{p} {c:,} of {n:,} ({100 * c / n:.1f}%)" for p, (c, n) in ch.items()),
          f"; pooled {sum(c for c, _ in ch.values()):,} of {sum(n for _, n in ch.values()):,} ({100 * sum(c for c, _ in ch.values()) / sum(n for _, n in ch.values()):.1f}%)")
    return outer


def by_hand(P, e, pool):
    """the field's three energy columns point by point: the energy above the lowest energy within 1.0 and 1.5 A, the share of the points within 1.5 A with a lower energy"""
    xyz, out = P["xyz"], np.zeros((len(pool), 3))
    for k, (i, nb) in enumerate(zip(pool, P["tree"].query_ball_point(xyz[pool], 1.6))):
        nb = np.asarray(nb)
        d = np.linalg.norm(xyz[nb] - xyz[i], axis=1)
        out[k] = e[i] - e[nb[d <= 1.0]].min(), e[i] - e[nb[d <= 1.5]].min(), (e[nb[d <= 1.5]] < e[i]).mean()
    return out


def check_field(a, outer):
    cap = energy_cap(a.code)
    names = PO.FIELD_NAMES
    en = np.array([n.startswith(("E_", "share_lower_E")) for n in names])
    say("4    the field's energy columns are its last three", [n for n, e in zip(names, en) if e] == ["E_above_min_1.0", "E_above_min_1.5", "share_lower_E_1.5"] and en[-3:].all())
    for T in CI_IDS:
        P, m = PO.protein(a, T), outer[T]
        pool = np.flatnonzero(ens_p(m) >= 0.5)
        fb, fc = PO.field(P, m, pool), PO.field(dict(P, E=capped(P["E"], cap)), m, pool)
        xb, xc = CO.stage2_inputs(PO, P, m, pool, "B"), CO.stage2_inputs(PO, P, m, pool, a.code)
        above = P["E"][pool] > cap
        hand = by_hand(P, capped(P["E"], cap), pool)
        differ = (fb[:, en] != fc[:, en]).any(1)
        other = np.ones(xb.shape[1], bool)
        other[[E_COL] + list(PO.N_X + np.flatnonzero(en))] = False
        good = (same(fb[:, ~en], fc[:, ~en]) and same(fb[~above][:, en], fc[~above][:, en]) and not differ[~above].any() and np.abs(fc[:, en] - hand).max() < 1e-9
                and same(xc[:, PO.N_X:], fc.astype(np.float32)) and same(xb[:, other], xc[:, other]) and float(xc[:, E_COL].max()) <= cap and same(P["Z"][pool], xb[:, :PO.N_X]))
        say(f"4    {T}, {a.code} against B on the same {len(pool):,} points: the {int((~en).sum())} other field columns bit for bit the same; the energy columns the same at every point at or below the cap, "
            "and at every point what the capped energies give when computed point by point; the second stage's inputs differ in the energy input and these three columns only", good,
            f"{int(above.sum()):,} points above the cap, {int(differ.sum()):,} of them with a changed energy column ({', '.join(f'{n} {int((fb[:, k] != fc[:, k]).sum()):,}' for k, n in enumerate(names) if en[k])}); "
            f"largest difference from the point-by-point values {np.abs(fc[:, en] - hand).max():.1e}; largest change of a column {np.abs(fb[:, en] - fc[:, en]).max(0).round(2).tolist()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--code", default="Bc6")
    ap.add_argument("--base", default="f26ab4baf55b34c84fd107b36f8a52a3518462b8", help="the commit before the capped codes existed")
    ap.add_argument("--retrained", nargs="*", default=[], help="runs folders with the network B, ci_only, 7R44, seed 1029 trained again")
    ap.add_argument("--stored-runs", default="data/runs_cionly_v2")
    ap.add_argument("--runs", default="data/runs_cionlysoft_blunt")
    ap.add_argument("--structure", default="7R44")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--only", nargs="*", default=["repeat", "noop", "cap", "field"])
    a = ap.parse_args()
    if "repeat" in a.only:
        check_repeat(a)
    if "noop" in a.only:
        check_noop(a)
    outer = check_cap(a) if "cap" in a.only else np.load(os.path.join(a.work, "scores", f"v2_{a.code}_h4.npz"))
    if "field" in a.only:
        check_field(a, outer)
    print("CHECKS", "PASSED" if OK[0] else "FAILED")
    sys.exit(0 if OK[0] else 1)


if __name__ == "__main__":
    main()
