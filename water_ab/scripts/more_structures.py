#!/usr/bin/env python3
"""More Complex I structures in training: a side test. Nothing stored is replaced.

The networks of the final pipeline train on four of five Complex I structures. Here they also train on further
Complex I structures of the PDB (cryo-EM, 2.6 A or better, 500 or more waters, 4,000 or more residues; EXTRAS),
and the result is counted on the same five structures, by the rule of recentre.py, at the same number of waters.

  leak rule   no extra structure of the held-out structure's taxonomic family is in its training (FAMILY);
              9SMI, the outside check, is in no training
  points      an extra structure's training points are made as the five's base points were (labels as deposited):
              deposited internal waters, random empty cavity points 3 A or more from every water at 0.7 waters to 1,
              a third of them replaced by points 1.2 - 2.4 A beside a water. The five keep their v2 sets.
  arms        S: the extras of other species than the five's.  F: all extras.  Sx, Fx: the same points with the
              labels shuffled within each extra structure (control).  0: no extra (must give a stored network back)

  fetch    the structure files from the PDB -> <more>/pdb/<ID>/<ID>.cif.gz
  points   the training points of each extra structure -> <more>/points/<ID>_points.npz
  sets     one folder of training points per arm and fold -> <more>/sets/<arm>/<fold>/
  train    the networks (train.run_job, with the extras treated as the Complex I structures they are: validation by
           blocks of every training structure) -> <more>/runs_<arm>/
  score    the held-out structures' candidate points scored (ci_only.cmd_score) -> <work>/scores/more<arm>[pair]_B_<tag>.npz
  pilot    the first pass (p alone, 2.4 A apart) at the stored number of waters, against the stored first pass
  stage2   the second stage on an arm's scores (ci_only.cmd_stage2; needs the arm's ci_pair networks scored) -> <work>/stage2_more<arm>..._rest.npz
  run      every number of the page -> <out>/more_structures.json, more_structures.md
  check    self-check, with broken copies

`data/more` holds downloaded files: run this script with `python3 -I`.
"""
import argparse
import glob
import gzip
import json
import os
import shutil
import sys
import time
import zlib
from multiprocessing import get_context
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ci_only as CO  # noqa: E402
import misses as MS  # noqa: E402
import recentre as RC  # noqa: E402
from followup import MIN_SEP, ens_p, greedy  # noqa: E402
from train import CI_IDS, SEEDS  # noqa: E402

FIVE = list(CI_IDS)
N_REF = CO.N_REF
# the held-out structures: species (the files' SOURCE records) and taxonomic family
FAMILY = {"8OM1": ("Mus musculus", "Muridae"), "7O71": ("Yarrowia lipolytica", "Dipodascaceae"), "6YJ4": ("Yarrowia lipolytica", "Dipodascaceae"),
          "7R44": ("Bos taurus", "Bovidae"), "7ZMB": ("Chaetomium thermophilum", "Chaetomiaceae")}
_BOS = ["7QSM", "7R41", "7R42", "7R43", "7R45", "7R46", "7R47", "7R48", "7R4C", "7R4D", "7R4F", "7R4G", "8Q48", "8Q49", "8Q4A", "9R12", "9R13", "9R14", "9R15", "9SMF", "9SMG"]
_COLI = ["7Z7V", "7Z7S", "7P7C", "7P64", "28NI"]
# the extra structures: species (RCSB source organism of the chains, search of 2026-12-30) and family
EXTRAS = {**{e: ("Bos taurus", "Bovidae") for e in _BOS}, "6ZKA": ("Ovis aries", "Bovidae"), **{e: ("Escherichia coli", "Enterobacteriaceae") for e in _COLI},
          "8QBY": ("Paracoccus denitrificans", "Paracoccaceae"), "9F5Y": ("Chlamydomonas reinhardtii", "Chlamydomonadaceae")}
OUTSIDE = ("9SMI",)  # never in training: the outside check of 7R44's new waters
assert not set(EXTRAS) & (set(FIVE) | set(OUTSIDE)) and len(EXTRAS) == 29
BASE_ARMS = {"0": [], "S": sorted(e for e, (sp, _) in EXTRAS.items() if sp not in {s for s, _ in FAMILY.values()}), "F": sorted(EXTRAS)}
ARMS = {**BASE_ARMS, "Sx": BASE_ARMS["S"], "Fx": BASE_ARMS["F"]}  # ..x: labels shuffled within each extra structure
RATIO, NEG_EXCL, SHELL, SHELL_FRAC = 0.7, CO.NEG_EXCL, CO.SHELL, 0.33  # build_features.py --ratio, --neg-excl; build_hardneg.py --shell, --shell-frac (run_all.sh)
URL = "https://files.rcsb.org/download/{}.cif.gz"
GATE = 88  # the whole pipeline is run for an arm whose first pass finds this many deposited plus map waters more (the reported run's seeds)
CONTROL_MAX = 44  # the shuffled-label control must stay below this gain in the first pass


def extras_for(arm, held):
    """the extra structures in the training of a fold: those of the arm whose family is not a held-out structure's"""
    fam = {FAMILY[h][1] for h in held}
    return [e for e in ARMS[arm] if EXTRAS[e][1] not in fam]


def seeds_of(tag):
    return CO.arch_seeds(tag)[1]


# ----------------------------------------------------------------------------- files and training points
def cmd_fetch(a):
    import urllib.request
    for e in a.ids or sorted(EXTRAS):
        d = os.path.join(a.more, "pdb", e)
        out = os.path.join(d, f"{e}.cif.gz")
        if os.path.exists(out):
            continue
        os.makedirs(d, exist_ok=True)
        tmp = out + ".part"
        with urllib.request.urlopen(URL.format(e), timeout=120) as r, open(tmp, "wb") as fh:
            shutil.copyfileobj(r, fh)
        with gzip.open(tmp, "rt") as fh:  # a structure file of that entry, not an error page
            assert fh.readline().strip().lower() == f"data_{e.lower()}", e
        os.replace(tmp, out)
        print(e, os.path.getsize(out), "bytes", flush=True)


def sample(pid, cands, wat, is_pos):
    """the training points of a structure as build_features.py --part points and build_hardneg.py --frac 0 --shell-frac 0.33 draw them"""
    pos = wat[is_pos]
    near = cKDTree(wat).query(cands, workers=4)[0] < NEG_EXCL
    pool = cands[~near]
    rng = np.random.default_rng(zlib.crc32(pid.encode()))
    n_neg = min(len(pool), int(round(len(pos) / RATIO)))
    neg = pool[rng.choice(len(pool), n_neg, replace=False)]
    pts = np.concatenate([pos, neg])
    y = np.r_[np.ones(len(pos)), np.zeros(len(neg))].astype(np.int8)
    cx = cands.astype(np.float32).astype(np.float64)  # build_hardneg.py reads the candidates as stored
    dw = cKDTree(wat.astype(np.float32)).query(cx)[0]
    negi = np.flatnonzero(y == 0)
    shell = np.flatnonzero((dw >= SHELL[0]) & (dw <= SHELL[1]))
    n_shell = min(int(round(SHELL_FRAC * len(negi))), len(shell), len(negi))
    rng2 = np.random.default_rng([zlib.crc32(pid.encode()), 11])
    take = rng2.choice(shell, n_shell, replace=False)
    drop = rng2.choice(negi, n_shell, replace=False)
    keep = np.ones(len(y), bool)
    keep[drop] = False
    return (np.concatenate([pts[keep], cands[take]]), np.concatenate([y[keep], np.zeros(n_shell, np.int8)]),
            np.concatenate([np.zeros(int(keep.sum()), np.int8), np.full(n_shell, 2, np.int8)]))


def points_of(a, pid, path, out):
    import build_features as BF
    import common as C
    import predict as PR
    t0 = time.time()
    work = os.path.join(a.more, "work", pid)
    os.makedirs(work, exist_ok=True)
    pdb, _ = PR.as_pdb(path, work, pid)
    ns = SimpleNamespace(grid=PR.GRID["step"], probe=PR.GRID["probe"], depth=PR.GRID["depth"], clear=PR.GRID["clear"], dowser_dir=a.dowser_dir)
    atom_types, res_types = C.load_vocab(PR.VOCAB)
    s, tree, env_xyz, cands, wat, is_pos = BF.prepare(pid, pdb, ns)
    pts, y, hard = sample(pid, cands, wat, is_pos)
    enc, unknown, names = PR.encode(s, atom_types, res_types)
    clean, pqr = os.path.join(work, f"{pid}_clean.pdb"), os.path.join(work, f"{pid}.pqr")
    C.write_clean_pdb(s, clean)
    PR.numbered(clean)
    X, phys = BF.features(pts, s, tree, env_xyz, atom_types, res_types, clean, pqr, ns, n_jobs=a.workers, enc=enc)
    meta = {"pdb_id": pid, "is_ci": True, "n_atoms_env": int(len(env_xyz)), "n_waters": int(len(wat)), "n_pos": int(is_pos.sum()), "n_candidates": int(len(cands)),
            "n_neg": int((y == 0).sum()), "n_shell": int((hard == 2).sum()), "unknown_names": names, "n_atoms_unknown_name": int(unknown.sum()),
            "input_sha256": PR.sha(path), "seconds": round(time.time() - t0)}
    np.savez_compressed(out, X=X, phys=phys, y=y, xyz=pts.astype(np.float32), hard=hard, meta=json.dumps(meta))
    return meta


def cmd_points(a):
    os.makedirs(os.path.join(a.more, "points"), exist_ok=True)
    for e in a.ids or sorted(EXTRAS):
        out = os.path.join(a.more, "points", f"{e}_points.npz")
        if os.path.exists(out):
            continue
        path = os.path.join(a.ci_dir, f"{e}.pdb") if e in FIVE else os.path.join(a.more, "pdb", e, f"{e}.cif.gz")
        m = points_of(a, e, path, out)
        print(e, {k: m[k] for k in ("n_atoms_env", "n_waters", "n_pos", "n_neg", "n_shell", "n_atoms_unknown_name", "seconds")}, flush=True)


# ----------------------------------------------------------------------------- training sets, networks, scores
def cmd_sets(a):
    for arm in a.arms:
        for held in CO.HELD:
            fold = CO.fold_name(held)
            dst = os.path.join(a.more, "sets", arm, fold)
            os.makedirs(dst, exist_ok=True)
            for f in glob.glob(os.path.join(dst, "*_points.npz")):
                os.remove(f)
            for s in FIVE:
                if s not in held:
                    shutil.copy(os.path.join(a.work, a.labels, fold, f"{s}_points.npz"), dst)
            for e in extras_for(arm, held):
                d = dict(np.load(os.path.join(a.more, "points", f"{e}_points.npz")))
                if arm.endswith("x"):  # control: the same points, the labels in another order
                    d["y"] = np.random.default_rng(zlib.crc32((e + "shuffled labels").encode())).permutation(d["y"])
                np.savez_compressed(os.path.join(dst, f"{e}_points.npz"), **d)
        print(arm, {CO.fold_name(h): len(extras_for(arm, h)) for h in CO.HELD}, flush=True)


def _job(job):
    import train as TR
    TR.CI_IDS = FIVE + list(job[-1])  # the extras are Complex I structures: validation by blocks of each training structure, as for the five
    return TR.run_job(job[:-1])


def folds_of(arm, splits):
    out = []
    for held in CO.HELD:
        split = "ci_only" if len(held) == 1 else "ci_pair"
        if split in splits:
            ex = extras_for(arm, held)
            out.append((split, CO.fold_name(held), [s for s in FIVE if s not in held] + ex, list(held), ex))
    return out


def cmd_train(a):
    for arm in a.arms:
        runs = os.path.join(a.more, f"runs_{arm}")
        os.makedirs(runs, exist_ok=True)
        folds = folds_of(arm, ("ci_only", "ci_pair"))
        json.dump([{"split": s, "fold": k, "train": tr, "test": te} for s, k, tr, te, _ in folds], open(os.path.join(runs, "folds.json"), "w"), indent=1)
        ns = SimpleNamespace(features=a.features, runs=runs, train_features=os.path.join(a.more, "sets", arm, "{fold}"), epochs=150, patience=15, dump_fit=None)
        jobs = [(s, k, tr, te, "B", "h4", seed, ns, ex) for s, k, tr, te, ex in folds if s in a.splits and (not a.folds or k in a.folds) for tag in a.tags for seed in seeds_of(tag)]
        t0 = time.time()
        with get_context("spawn").Pool(a.workers) as pool:
            for i, (out, msg) in enumerate(pool.imap_unordered(_job, jobs)):
                print(f"{arm} [{i + 1}/{len(jobs)}] {out}: {msg} ({time.time() - t0:.0f} s)", flush=True)


def cmd_score(a):
    for arm in a.arms:
        for split in a.splits:
            CO.cmd_score(SimpleNamespace(work=a.work, runs=os.path.join(a.more, f"runs_{arm}"), split=split, inputs=["B"], archs=a.tags, hide_energy=False, features=a.features,
                                         name=f"more{arm}" + ("pair" if split == "ci_pair" else "")))


# ----------------------------------------------------------------------------- the first pass
def first_pass(xyz, p):
    pool = np.flatnonzero(p >= 0.5)
    return greedy(xyz, pool[np.argsort(-p[pool], kind="stable")], MIN_SEP)


def pass_tally(E, scores, short_ok=False):
    """the first pass counted at the stored numbers. short_ok: a pass that places fewer waters at p >= 0.5 is counted with those it places (the control)"""
    pos = {}
    for T in FIVE:
        xyz = E.cand[T]["xyz"]
        fp = first_pass(xyz, ens_p(scores[T]))
        assert short_ok or len(fp) >= N_REF[T], (T, len(fp))
        pos[T] = xyz[fp]
    return RC.tallied(E, pos)


def cmd_pilot(a):
    E = CO.Evidence(a.work, a.features)
    out = {}
    for tag in a.tags:
        base = pass_tally(E, np.load(os.path.join(a.work, "scores", f"v2_B_{tag}.npz")))
        b = RC.total(base)
        print(f"{tag} stored first pass: deposited {b['found']} map {b['map_found']} both {RC.both(base)}", flush=True)
        for arm in a.arms:
            f = os.path.join(a.work, "scores", f"more{arm}_B_{tag}.npz")
            if not os.path.exists(f):
                continue
            by = pass_tally(E, np.load(f), arm.endswith("x"))
            t, v = RC.total(by), RC.verdict(by, base)
            per = {T: [by[T]["found"] - base[T]["found"], by[T]["map_found"] - base[T]["map_found"]] for T in FIVE}
            out[f"{tag}|{arm}"] = {"deposited": t["found"], "map": t["map_found"], "gain": v["gain"], "kept by the rule": v["kept"], "failed": v["failed"], "per structure": per}
            print(f"{tag} arm {arm}: placed {t['placed']} of {sum(N_REF.values())}; deposited {t['found']} ({t['found'] - b['found']:+d}) map {t['map_found']} ({t['map_found'] - b['map_found']:+d}) both {v['gain']:+d} "
                  f"gate {'passed' if v['gain'] >= GATE else 'not passed'}; per structure {per}", flush=True)
    return out


# ----------------------------------------------------------------------------- the whole pipeline and the numbers of the page
TAGS = ("h4", "h4.s2", "h4.s3")  # the networks' seeds of the reported, second and third run (recentre.RUNS)
WAYS = ("as placed", "after the step")


def files_of(arm, k):
    """the second-stage file and the score file of an arm in run k (the names ci_only.py gives them)"""
    return CO.stage2_file(f"more{arm}", "rest", "B", False, 5 * k, TAGS[k]), f"more{arm}_B_{TAGS[k]}.npz"


def cmd_stage2(a):
    for arm in a.arms:
        for tag in a.tags:
            k = TAGS.index(tag)
            CO.cmd_stage2(SimpleNamespace(work=a.work, features=a.features, name=f"more{arm}", first="B", arch=tag, labels=a.labels, targets=["rest"], seed0=5 * k, refits=5,
                                          shuffle=False))


def positions(D):
    return {"as placed": {T: D[T]["orig"] for T in FIVE}, "after the step": {T: RC.step(D[T], *RC.NEW)[0] for T in FIVE}}


def per_structure(by, base):
    return {T: [by[T]["found"] - base[T]["found"], by[T]["map_found"] - base[T]["map_found"]] for T in FIVE}


def set_facts(a, arm):
    """what each single-structure fold of an arm trains on: extra structures, points, waters"""
    out = {}
    for held in CO.HELD:
        if len(held) == 1:
            n = {"five": [0, 0], "extra": [0, 0]}
            for f in sorted(glob.glob(os.path.join(a.more, "sets", arm, held[0], "*_points.npz"))):
                d = np.load(f)
                g = n["five" if os.path.basename(f)[:4] in FIVE else "extra"]
                g[0], g[1] = g[0] + len(d["y"]), g[1] + int((d["y"] == 1).sum())
            out[held[0]] = {"extras": extras_for(arm, held), "points of the four": n["five"][0], "waters of the four": n["five"][1], "points of the extras": n["extra"][0],
                            "waters of the extras": n["extra"][1]}
    return out


def compute(a):
    E = CO.Evidence(a.work, a.features)
    sc = lambda f: os.path.join(a.work, "scores", f)  # noqa: E731
    J = {"n_ref": N_REF, "gate": GATE, "control max": CONTROL_MAX, "extras": {}, "arms": {}, "runs": {}}
    for e, (sp, fam) in sorted(EXTRAS.items()):
        m = json.loads(str(np.load(os.path.join(a.more, "points", f"{e}_points.npz"))["meta"]))
        J["extras"][e] = {"species": sp, "family": fam, **{k: m[k] for k in ("n_atoms_env", "n_waters", "n_pos", "n_neg", "n_shell", "n_atoms_unknown_name", "input_sha256")}}
    for arm in ("S", "F"):
        J["arms"][arm] = set_facts(a, arm)
    for k, (name, s2, scf) in enumerate(RC.RUNS):
        base_fp = pass_tally(E, np.load(sc(scf)))
        r = {"first pass": {"stored": RC.total(base_fp)}, "lists": {}}
        for arm in ("S", "F", "Sx", "Fx"):
            if os.path.exists(sc(files_of(arm, k)[1])):
                by = pass_tally(E, np.load(sc(files_of(arm, k)[1])), arm.endswith("x"))
                r["first pass"][arm] = {"total": RC.total(by), "gain": RC.both(by) - RC.both(base_fp), "per structure": per_structure(by, base_fp),
                                        "placed": {T: by[T]["placed"] for T in FIVE}}
        have = [arm for arm in ("S", "F") if os.path.exists(os.path.join(a.work, files_of(arm, k)[0]))]
        if have:
            D0 = RC.load_lists(a, E, s2, scf)
            pos0 = positions(D0)
            base = {w: RC.tallied(E, pos0[w]) for w in WAYS}
            r["stored list"] = {w: dict(RC.total(base[w]), radii=MS.radii(E, pos0[w])) for w in WAYS}
            for arm in have:
                pos, r["lists"][arm] = positions(RC.load_lists(a, E, *files_of(arm, k))), {}
                for w in WAYS:
                    by = RC.tallied(E, pos[w])
                    r["lists"][arm][w] = {"tally": RC.total(by), "verdict": RC.verdict(by, base[w]), "per structure": per_structure(by, base[w]),
                                          "gained and lost": MS.gained_lost(E, pos0[w], pos[w]), "radii": MS.radii(E, pos[w])}
                    if k == 0:
                        r["lists"][arm][w]["reference"] = [MS.new_on_reference(a, E, pos0[w][a.target]), MS.new_on_reference(a, E, pos[w][a.target])]
        J["runs"][name] = r
    return J


def cmd_run(a):
    J = compute(a)
    os.makedirs(a.out, exist_ok=True)
    json.dump(J, open(os.path.join(a.out, "more_structures.json"), "w"), indent=1)
    for n, r in J["runs"].items():
        print(n, "first pass:", {arm: v["gain"] for arm, v in r["first pass"].items() if arm != "stored"},
              "lists:", {arm: {w: [v[w]["verdict"]["gain"], v[w]["verdict"]["kept"]] for w in WAYS} for arm, v in r["lists"].items()}, flush=True)
    print("wrote", a.out)


# ----------------------------------------------------------------------------- self-check
def leaks(train_ids, held):
    """the structures in a fold's training that must not be there: a held-out structure, the outside check, an extra of a held-out structure's family, a structure not in the lists"""
    fam = {FAMILY[h][1] for h in held}
    return sorted(t for t in train_ids if t in held or t in OUTSIDE or (t in EXTRAS and EXTRAS[t][1] in fam) or (t not in EXTRAS and t not in FIVE))


def file_species(path):
    """the source organisms the structure file itself names"""
    import gemmi
    b = gemmi.cif.read(path).sole_block()
    return sorted({gemmi.cif.as_string(v) for tag in ("_entity_src_nat.pdbx_organism_scientific", "_entity_src_gen.pdbx_gene_src_scientific_name",
                                                      "_pdbx_entity_src_syn.organism_scientific") for v in b.find_values(tag)})


def file_atoms(path):
    """water oxygens and the other heavy atoms as the structure file gives them (read here with no code of the pipeline)"""
    import gemmi
    st = gemmi.read_structure(path)
    wat, heavy = [], []
    for ch in st[0]:
        for r in ch:
            for at in r:
                if at.element.name in ("H", "D"):
                    continue
                (wat if r.name in ("HOH", "WAT", "DOD") else heavy).append([at.pos.x, at.pos.y, at.pos.z])
    return np.array(wat), np.array(heavy)


def points_ok(a, e):
    """an extra structure's training points against the file: [points, labelled waters not on a water of the file, empty points nearer than 3 A to a water,
    beside-water points outside 1.2 - 2.4 A, empty points nearer than 2.4 A to a heavy atom, counts as the recipe gives them]"""
    d = np.load(os.path.join(a.more, "points", f"{e}_points.npz"))
    wat, heavy = file_atoms(os.path.join(a.more, "pdb", e, f"{e}.cif.gz"))
    x, y, hard = d["xyz"].astype(np.float64), d["y"], d["hard"]
    dw, dh = cKDTree(wat).query(x)[0], cKDTree(heavy).query(x)[0]
    n_pos, n_neg, tol = int((y == 1).sum()), int((y == 0).sum()), 2e-3
    counts = n_neg == int(round(n_pos / RATIO)) and int((hard == 2).sum()) == int(round(SHELL_FRAC * n_neg)) and not (hard[y == 1] != 0).any()
    return [len(y), int((dw[y == 1] > tol).sum()), int((dw[(y == 0) & (hard == 0)] < NEG_EXCL - tol).sum()),
            int(((dw[hard == 2] < SHELL[0] - tol) | (dw[hard == 2] > SHELL[1] + tol)).sum()), int((dh[y == 0] < 2.4 - tol).sum()), bool(counts)]


def brute_first_pass(xyz, p):
    """the first pass with no search tree"""
    pool = np.flatnonzero(p >= 0.5)
    kept, n, acc = np.empty((len(pool), 3)), 0, []
    for i in pool[np.argsort(-p[pool], kind="stable")]:
        if n == 0 or ((kept[:n] - xyz[i]) ** 2).sum(1).min() > MIN_SEP ** 2:
            kept[n], n = xyz[i], n + 1
            acc.append(i)
    return np.array(acc)


def cmd_check(a, T="7R44"):
    import tempfile
    import position as PO
    ok_all = True

    def line(ok, text):
        nonlocal ok_all
        ok_all &= bool(ok)
        print(("ok   " if ok else "FAIL ") + text, flush=True)

    stored = json.load(open(os.path.join(a.out, "more_structures.json")))
    line(json.loads(json.dumps(compute(a))) == stored, "the numbers again from the stored scores and lists = the stored numbers")
    line(render(stored) == open(os.path.join(a.out, "more_structures.md")).read(), "the page = the stored numbers")

    sp = {e: file_species(os.path.join(a.more, "pdb", e, f"{e}.cif.gz")) for e in sorted(EXTRAS)}
    line(all(v and all(EXTRAS[e][0] in x for x in v) for e, v in sp.items()) and all(json.loads(str(np.load(os.path.join(a.more, "points", f"{e}_points.npz"))["meta"]))["input_sha256"] ==
                                                                                    stored["extras"][e]["input_sha256"] for e in EXTRAS),
         f"the species of each extra structure in the script = every source organism its file names ({len(sp)} files; the points were built from these files)")

    arms_done = [arm for arm in ("S", "F", "Fx") if os.path.isdir(os.path.join(a.more, f"runs_{arm}"))]
    n_sets = n_net = bad = 0
    for arm in arms_done:
        for held in CO.HELD:
            ids = sorted(os.path.basename(f)[:4] for f in glob.glob(os.path.join(a.more, "sets", arm, CO.fold_name(held), "*_points.npz")))
            want = sorted([s for s in FIVE if s not in held] + extras_for(arm, held))
            bad += ids != want or bool(leaks(ids, held))
            n_sets += 1
            for f in glob.glob(os.path.join(a.more, f"runs_{arm}", "ci_only" if len(held) == 1 else "ci_pair", CO.fold_name(held), "B_h4_s*.npz")):
                tp = sorted(set(np.load(f)["train_pids"].tolist()))
                bad += tp != want
                n_net += 1
    line(bad == 0 and n_net > 0, f"the leak rule: {n_sets} training sets and the structures {n_net} networks were trained on hold the four (or three) of the five and the extras the rule allows, "
         f"no held-out structure, no structure of a held-out structure's family, not {OUTSIDE[0]}")
    b1, b2, b3 = leaks([s for s in FIVE if s != T] + ARMS["F"], (T,)), leaks([s for s in FIVE if s != T] + extras_for("F", (T,)) + list(OUTSIDE), (T,)), leaks(FIVE, (T,))
    line(len(b1) == sum(f == FAMILY[T][1] for _, f in EXTRAS.values()) and b2 == list(OUTSIDE) and b3 == [T],
         f"broken copies: {T}'s training with every extra structure ({len(b1)} of its family found), with {OUTSIDE[0]} added (found), with {T} itself (found)")

    po = {e: points_ok(a, e) for e in sorted(EXTRAS)}
    line(all(v[1:5] == [0, 0, 0, 0] and v[5] for v in po.values()),
         f"the extras' training points against the files, read with no code of the pipeline: {sum(v[0] for v in po.values()):,} points of {len(po)} structures; "
         f"{sum(v[1] for v in po.values())} labelled waters off a water of the file, {sum(v[2] for v in po.values())} empty points nearer than {NEG_EXCL:g} Å to a water, "
         f"{sum(v[3] for v in po.values())} beside-water points outside {SHELL[0]} to {SHELL[1]} Å, {sum(v[4] for v in po.values())} empty points nearer than 2.4 Å to a heavy atom; "
         f"0.7 waters to 1 empty point and a third beside a water in each")

    if os.path.isdir(os.path.join(a.more, "sets", "Fx")):
        same = moved = n_lab = 0
        for held in CO.HELD:
            for f in sorted(glob.glob(os.path.join(a.more, "sets", "F", CO.fold_name(held), "*_points.npz"))):
                d, x = np.load(f), np.load(f.replace(os.path.join("sets", "F"), os.path.join("sets", "Fx")))
                extra = os.path.basename(f)[:4] in EXTRAS
                same += all(np.array_equal(d[k], x[k]) for k in ("X", "phys", "xyz")) and int(d["y"].sum()) == int(x["y"].sum()) and (extra or np.array_equal(d["y"], x["y"]))
                if extra and len(held) == 1:
                    moved, n_lab = moved + int((d["y"] != x["y"]).sum()), n_lab + len(d["y"])
        n_files = sum(len(glob.glob(os.path.join(a.more, "sets", "F", CO.fold_name(h), "*_points.npz"))) for h in CO.HELD)
        line(same == n_files and moved > 0.4 * n_lab, f"the control's training sets are arm F's with the labels of each extra structure in another order: the same points and the same number of waters "
             f"in {same} of {n_files} files, the five's labels untouched, {MS.pct(moved, n_lab)} of the extras' labels changed")

    E = CO.Evidence(a.work, a.features)
    sc = np.load(os.path.join(a.work, "scores", files_of("F", 0)[1]))
    bf = brute_first_pass(E.cand[T]["xyz"], ens_p(sc[T]))
    line(np.array_equal(bf, first_pass(E.cand[T]["xyz"], ens_p(sc[T]))), f"the first pass with no search tree = the first pass counted ({T}, arm F: {len(bf)} waters)")
    if os.path.exists(os.path.join(a.work, "scores", files_of("S", 0)[1])):
        s_sc = np.load(os.path.join(a.work, "scores", files_of("S", 0)[1]))
        line(extras_for("S", (T,)) == extras_for("F", (T,)) and np.array_equal(s_sc[T], sc[T]),
             f"{T}'s networks of arms S and F, trained apart on the same {len(extras_for('F', (T,)))} extras and seeds, give the same scores to the last digit ({s_sc[T].size:,} numbers)")

    tmp = tempfile.mkdtemp(prefix="more_check_")
    b = SimpleNamespace(**{**vars(a), "more": tmp})
    os.makedirs(os.path.join(tmp, "points"))
    points_of(b, T, os.path.join(a.ci_dir, f"{T}.pdb"), os.path.join(tmp, "points", f"{T}_points.npz"))
    new, old = np.load(os.path.join(tmp, "points", f"{T}_points.npz")), np.load(os.path.join(a.base_features, f"{T}_points.npz"))
    line(all(np.array_equal(new[k], old[k]) for k in ("xyz", "y", "hard", "X", "phys")),
         f"the path that makes the extras' points, run on {T}, gives its stored base points back: positions, labels and all 75 inputs of {len(old['y']):,} points")
    global SHELL_FRAC
    keep, SHELL_FRAC = SHELL_FRAC, 0.3
    import build_features as BF
    import predict as PR
    pdb = PR.as_pdb(os.path.join(a.ci_dir, f"{T}.pdb"), os.path.join(tmp, "work", T), T)[0]
    cands, wat, is_pos = BF.prepare(T, pdb, SimpleNamespace(grid=PR.GRID["step"], probe=PR.GRID["probe"], depth=PR.GRID["depth"], clear=PR.GRID["clear"], dowser_dir=a.dowser_dir))[3:]
    brk = sample(T, cands, wat, is_pos)
    SHELL_FRAC = keep
    again = sample(T, cands, wat, is_pos)
    line(np.array_equal(again[0].astype(np.float32), old["xyz"]) and not (len(brk[0]) == len(old["xyz"]) and np.array_equal(brk[0].astype(np.float32), old["xyz"])),
         f"broken copy: 30%, not a third, of the empty points beside a water: {int((brk[2] == 2).sum())} such points, not {int((old['hard'] == 2).sum())} (caught: the points differ)")

    os.makedirs(os.path.join(tmp, "runs"))
    ns = SimpleNamespace(features=a.features, runs=os.path.join(tmp, "runs"), train_features=os.path.join(a.work, a.labels, "{fold}"), epochs=150, patience=15, dump_fit=None)
    _job(("ci_only", T, [s for s in FIVE if s != T], [T], "B", "h4", SEEDS[0], ns, []))
    new, old = np.load(os.path.join(tmp, "runs", "ci_only", T, f"B_h4_s{SEEDS[0]}.npz")), np.load(os.path.join(a.stored_runs, "ci_only", T, f"B_h4_s{SEEDS[0]}.npz"))
    line(all(np.array_equal(new[k], old[k]) for k in ("p", "mu", "sd", "loss", "val_loss", "train_pids")),
         f"the training path with no extra structure gives the stored network back: {T}, seed {SEEDS[0]}, {len(old['loss'])} epochs, its scores to the last digit")
    shutil.rmtree(tmp)

    for arm, name, s2, scf in (("stored", "v2", RC.RUNS[0][1], RC.RUNS[0][2]), ("arm F", "moreF", *files_of("F", 0))):
        if not os.path.exists(os.path.join(a.work, s2)):
            continue
        outer, nested, Z = np.load(os.path.join(a.work, "scores", scf)), np.load(os.path.join(a.work, "scores", scf.replace("_B_", "pair_B_"))), np.load(os.path.join(a.work, s2))
        X, lab, pool, XT, p = CO.stage2_data(a, PO, E, outer, nested, T)
        q, acc = CO.stage2_fit(E.cand[T]["xyz"], X, lab, pool, XT, p, "rest", range(5))[:2]
        line(np.array_equal(q.astype(np.float32), Z[f"{T}|q"]) and np.array_equal(acc, Z[f"{T}|i"]),
             f"the second stage made now from the {arm} scores = the {arm} list ({T}, reported run: q and {len(acc)} waters)")
    print("ALL OK" if ok_all else "SOMETHING FAILED")
    sys.exit(0 if ok_all else 1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=["fetch", "points", "sets", "train", "score", "pilot", "stage2", "run", "check"])
    ap.add_argument("--more", default="data/more")
    ap.add_argument("--work", default="data/cionly")
    ap.add_argument("--features", default="data/features")
    ap.add_argument("--ci-dir", default="/home/user/wang-py/dowsernn/test_data")
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"))
    ap.add_argument("--labels", default="v2")
    ap.add_argument("--ids", nargs="*", default=None)
    ap.add_argument("--arms", nargs="*", default=["S", "F"])
    ap.add_argument("--splits", nargs="*", default=["ci_only"])
    ap.add_argument("--folds", nargs="*", default=None)
    ap.add_argument("--tags", nargs="*", default=["h4"], help="h4 = the reported run's seeds; h4.s2, h4.s3 = the second and third run's")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--target", default="7R44", help="the structure whose new waters are held against the reference structure")
    ap.add_argument("--ref-name", default="9SMI")
    ap.add_argument("--ref-dir", default="data/outside")
    ap.add_argument("--out", default="results_cionly/more_structures")
    ap.add_argument("--base-features", default="data/features_shellhn", help="check: the five's stored base points")
    ap.add_argument("--stored-runs", default="data/runs_cionly_v2", help="check: the stored networks")
    ap.add_argument("--maps", default="data/maps")
    ap.add_argument("--cache", default="data/followup")
    a = ap.parse_args()
    {"fetch": cmd_fetch, "points": cmd_points, "sets": cmd_sets, "train": cmd_train, "score": cmd_score, "pilot": cmd_pilot, "stage2": cmd_stage2, "run": cmd_run, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    main()
