#!/usr/bin/env python3
"""Waters for a Complex I structure outside the five the model was trained on.

  DOWSER_DIR=/path/to/DowserPy/bin/dowser python scripts/predict.py NEW.pdb --out out_dir

Reads a PDB or mmCIF file and writes, for the stored model (model/, made by model5.py from all five structures):

  <out>/<name>_waters.csv    one row per placed water, best first: rank, tier, p (networks), q (second stage), order_score = q x p,
                             position, nearest residue, unknown_names (how many of the 10 nearest atoms have an atom or residue name that
                             none of the training structures has), and, where the file has waters of its own, the distance to the nearest one
  <out>/<name>_waters.pdb    the same waters as HOH records (residue number = rank, occupancy = p, B-factor = tier: 10 A, 20 B, 30 C, 40 D)
  <out>/<name>_summary.json  counts, settings, names the model never saw
  <out>/work/                the cavity grid with its inputs (kept: a second run on the same file takes seconds)

  --recentre                 also runs the position step of recentre.py: each placed water is moved to the centre of the p >= 0.5 points
                             within 1.5 A of it (weighted by q x p), 2.4 A from every atom and every other water. Adds the columns x_moved,
                             y_moved, z_moved, moved and the file <name>_waters_recentred.pdb; rank, tier, p, q and x, y, z stay as they are

What it does: every point of a 0.5 A grid inside the structure's cavities (2.4 A from every atom) gets the 75 inputs of the
networks (the 10 nearest atoms; Dowser energy, electrostatic potential, hydrogen-bond donors and acceptors, buriedness). The
five networks give p; the second stage re-scores the points with p >= 0.5 (q); waters are placed best first in the order
q x p, 2.4 A apart. Waters of the input file are never used for placing, only for the last two columns.

A tier is a part of the order with the score cut-offs of the published list's tiers; it is not a probability.
Positions are grid points, not refined coordinates. A Complex I model takes 15 to 30 minutes on 4 CPUs (the Dowser energies).

Needs DowserPy's bin/dowser (reform, placeWat) and pdb2pqr, as the training features did. TensorFlow is not needed.
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import sys
import textwrap
import time
from types import SimpleNamespace

import numpy as np
from scipy.spatial import cKDTree
from scipy.special import expit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_features as BF  # noqa: E402
import common as C  # noqa: E402
from followup import MIN_SEP, ens_p, greedy, margin  # noqa: E402

MODEL = os.path.join(os.path.dirname(HERE), "model")
VOCAB = os.path.join(HERE, "vocab.json")
MATCH_R = 1.0            # a placed water within this distance of a water of the file is that water (evaluate.MATCH_R)
TIERS = "ABCD"
TIER_B = {"A": 10.0, "B": 20.0, "C": 30.0, "D": 40.0}  # B-factor column of the PDB file
CLASSES = ["deposited", "beside a deposited water", "new"]  # within 1 A of a water of the file; 1 - 2.4 A; further
TOL_MARGIN, TOL_TREE = 1e-4, 1e-9  # self-test: the networks' scores (float32 arithmetic), the trees' scores
SETTINGS = ("trained_on", "labels", "inputs", "networks", "second_stage", "grid", "min_sep", "p_min", "tier_cutoffs", "training_names", "vocab_sha256")


def settings_sha(meta):
    """one hash of the settings of model.json that decide the list (stored in selftest.npz, whose own hash model.json lists)"""
    return hashlib.sha256(json.dumps({k: meta[k] for k in SETTINGS}, sort_keys=True).encode()).hexdigest()


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ----------------------------------------------------------------------------- the stored model
def first_list(f):
    """[(mu, sd, [(w, b), ...])] per network from the arrays of first_stage.npz"""
    return [(f[f"mu{k}"], f[f"sd{k}"], [(f[f"w{k}_{j}"], f[f"b{k}_{j}"]) for j in range(int(f[f"n_layers{k}"]))]) for k in range(int(f["n_seeds"]))]


def margins(first, Z):
    """score of each network before the softmax (water minus not water), as ci_only.py score stores it"""
    return np.stack([margin(Z, mu, sd, W) for mu, sd, W in first]).astype(np.float32)


def trees_raw(T, r, X):
    """raw score of refit r of the second stage: the baseline plus the leaf value of every tree, as scikit-learn's
    HistGradientBoostingClassifier sums it. A row goes left at a node when its input is <= the threshold (NaN: the node's own direction)."""
    X = np.asarray(X, np.float64)
    out = np.full(len(X), T["baseline"][r])
    for t in range(int(T["refit_tree"][r]), int(T["refit_tree"][r + 1])):
        lo, hi = int(T["tree_start"][t]), int(T["tree_start"][t + 1])
        feat, thr, left, right, leaf, miss, val = (T[k][lo:hi] for k in ("feature", "threshold", "left", "right", "leaf", "missing_left", "value"))
        node = np.zeros(len(X), np.int64)
        live = np.flatnonzero(~leaf[node])
        while len(live):
            n = node[live]
            x = X[live, feat[n]]
            node[live] = np.where(np.where(np.isnan(x), miss[n], x <= thr[n]), left[n], right[n])
            live = live[~leaf[node[live]]]
        out += val[node]
    return out


def trees_q(T, X):
    """q: the mean of the refits' probabilities (ci_only.stage2_fit)"""
    return np.mean([expit(trees_raw(T, r, X)) for r in range(len(T["baseline"]))], 0)


def selftest(M):
    """the stored arrays must give the outputs stored with them, and the files must be the ones model.json lists"""
    t = np.load(os.path.join(M["dir"], "selftest.npz"))
    bad = [f"{f} is not the file model.json lists" for f, h in M["meta"]["files_sha256"].items() if sha(os.path.join(M["dir"], f)) != h]
    d1 = float(np.abs(margins(M["first"], t["Z"]) - t["margin"]).max())
    d2 = float(np.abs(np.stack([trees_raw(M["trees"], r, t["X2"]) for r in range(len(M["trees"]["baseline"]))]) - t["raw"]).max())
    d3 = float(np.abs(trees_q(M["trees"], t["X2"]) - t["q"]).max())
    bad += [f"the networks' scores differ from the stored ones by {d1:.1e}"] if not d1 <= TOL_MARGIN else []
    bad += [f"the second stage's scores differ from the stored ones by {max(d2, d3):.1e}"] if not max(d2, d3) <= TOL_TREE else []
    bad += ["scripts/vocab.json is not the vocabulary the model was trained with"] if sha(VOCAB) != M["meta"]["vocab_sha256"] else []
    bad += ["the settings of model.json (cut-offs, spacing, grid, training names ...) are not the ones the model was stored with"] if settings_sha(M["meta"]) != str(t["settings_sha256"]) else []
    return bad, {"networks": d1, "second stage": max(d2, d3), "rows": int(len(t["Z"]))}


def load_model(folder=MODEL, test=True):
    M = {"dir": folder, "meta": json.load(open(os.path.join(folder, "model.json"))), "first": first_list(np.load(os.path.join(folder, "first_stage.npz"))),
         "trees": dict(np.load(os.path.join(folder, "second_stage.npz")))}
    if test:
        bad, M["selftest"] = selftest(M)
        if bad:
            raise SystemExit("the model files in " + folder + " failed their self-test: " + "; ".join(bad))
    return M


# ----------------------------------------------------------------------------- the structure and its cavity grid
def as_pdb(path, work, name):
    """the file in PDB format, and the chain names of the input by the names in that file ({} when none changed).
    An mmCIF file is converted as build_features.py converts one: hydrogens are left out (they are not read anyway) and chain names longer
    than one character are replaced by free single characters, which the list then translates back."""
    if not path.lower().endswith((".cif", ".cif.gz", ".mmcif", ".mmcif.gz")):
        return checked(path), {}
    import gemmi
    st = gemmi.read_structure(path)
    st.setup_entities()
    st.remove_hydrogens()
    before = [ch.name for ch in st[0]]
    st.shorten_chain_names()
    after = [ch.name for ch in st[0]]
    if any(len(c) != 1 for c in after):
        raise SystemExit(f"{len(set(before))} chains: more than the 62 one-character chain names of the PDB format, which Dowser and pdb2pqr read. Cut the file to Complex I's chains.")
    chains = {new: old for old, new in zip(before, after) if old != new}
    out = os.path.join(work, f"{name}_from_cif.pdb")
    st.write_pdb(out)
    return checked(out), chains


def encode(s, atom_types, res_types):
    """name codes of the environment atoms as common.encode_env makes them. A name the vocabulary does not hold gets one number of
    its own kind (the next free one): a code no network was trained on. Returns the codes, which atoms have such a name, and the names."""
    env = ~s["is_water"]
    an, rn = s["atom"][env], s["res"][env]
    ua, ur = max(atom_types.values()) + 1, max(res_types.values()) + 1
    a = np.array([atom_types.get(n, ua) for n in an], float)
    r = np.array([res_types.get(n, ur) for n in rn], float)
    ka, kr = np.array([n not in atom_types for n in an], bool), np.array([n not in res_types for n in rn], bool)
    names = {"atom": dict(collections.Counter(an[ka].tolist())), "residue": dict(collections.Counter(rn[kr].tolist()))}
    return np.stack([np.cos(a), np.sin(a), np.sin(r), np.cos(r)], axis=1), ka | kr, names


def never_seen(s, tn):
    """which environment atoms carry an atom or residue name that none of the training structures has, and those names with their atom counts.
    Such a name has either no code at all (outside the vocabulary: `encode` gives it the one spare code) or a code that no network was trained on.
    tn = {"atom": [...], "residue": [...]}: the names of the training structures (model.json)"""
    env = ~s["is_water"]
    an, rn = s["atom"][env], s["res"][env]
    ka, kr = ~np.isin(an, tn["atom"]), ~np.isin(rn, tn["residue"])
    return ka | kr, {"atom": dict(collections.Counter(an[ka].tolist())), "residue": dict(collections.Counter(rn[kr].tolist()))}


def numbered(clean):
    """PDB-format tools (pdb2pqr) stop at an atom number that is not a number (a file of more than 99,999 atom records): number the atoms again, only then"""
    lines = open(clean).read().split("\n")
    if all(ln[6:11].strip().isdigit() for ln in lines if ln.startswith(("ATOM  ", "HETATM"))):
        return False
    k = 0
    for i, ln in enumerate(lines):
        if ln.startswith(("ATOM  ", "HETATM")):
            k += 1
            lines[i] = ln[:6] + f"{k:5d}" + ln[11:]
    if k > 99999:
        raise SystemExit(f"{k:,} atoms without hydrogens and waters: more than the PDB format's 99,999, which Dowser and pdb2pqr read. Cut the file to Complex I's chains.")
    open(clean, "w").write("\n".join(lines))
    return True


def checked(pdb):
    """stop at a file this reader would misread without saying so: atom records with no element column (a hydrogen would be read as a heavy atom)"""
    n = sum(1 for ln in open(pdb) if ln.startswith(("ATOM  ", "HETATM")) and not ln[76:78].strip())
    if n:
        raise SystemExit(f"{n:,} atom records of {pdb} have no element (columns 77-78). Without it hydrogens cannot be told from heavy atoms: "
                         "write the file again with a program that fills the column (gemmi convert, phenix, ChimeraX).")
    return pdb


GRID = {"step": 0.5, "probe": 2.0, "depth": 3.5, "clear": 2.4}  # the cavity grid of the training features


def candidates(path, name, work, dowser_dir, workers=4, say=print, grid=None):
    """the cavity grid of the structure with the 75 inputs of every point -> <work>/<name>_candidates.npz (the layout of build_features.py)"""
    grid = dict(grid or GRID)
    out, key = os.path.join(work, f"{name}_candidates.npz"), sha(path)
    old = json.loads(str(np.load(out)["meta"])) if os.path.exists(out) else {}
    if old.get("input_sha256") == key and old.get("grid", GRID) == grid:
        say(f"cavity grid: read from {out} (made from this file before)")
        return out
    if not dowser_dir or not os.path.exists(os.path.join(dowser_dir, "placeWat")):
        raise SystemExit("set DOWSER_DIR (or --dowser-dir) to DowserPy's bin/dowser folder: the Dowser energy is one of the inputs")
    t0 = time.time()
    a = SimpleNamespace(grid=grid["step"], probe=grid["probe"], depth=grid["depth"], clear=grid["clear"], dowser_dir=dowser_dir)
    atom_types, res_types = C.load_vocab(VOCAB)
    s, tree, env_xyz, cands, wat, is_pos = BF.prepare(name, path, a)
    if not len(cands):
        raise SystemExit("no cavity point found: the structure has no space 2.4 A from every atom below its surface")
    enc, unknown, names = encode(s, atom_types, res_types)
    tmp = os.path.join(work, "tmp")
    os.makedirs(tmp, exist_ok=True)
    clean, pqr = os.path.join(tmp, f"{name}_{key[:8]}_clean.pdb"), os.path.join(tmp, f"{name}_{key[:8]}.pqr")
    C.write_clean_pdb(s, clean)
    if numbered(clean):
        say("atom numbers of the working copy written again (the file has numbers that are not numbers: more than 99,999 atom records)")
    say(f"cavity grid: {len(cands):,} points in {len(env_xyz):,} atoms; inputs (the Dowser energies take most of the time) ...")
    X, phys = BF.features(cands, s, tree, env_xyz, atom_types, res_types, clean, pqr, a, n_jobs=workers, enc=enc)
    meta = {"pdb_id": name, "is_ci": True, "n_atoms_env": int(len(env_xyz)), "n_waters": int(len(wat)), "n_pos": int(is_pos.sum()), "n_candidates": int(len(cands)),
            "input_sha256": key, "grid": grid, "unknown_names": names, "n_atoms_unknown_name": int(unknown.sum()), "seconds": round(time.time() - t0)}
    np.savez_compressed(out, X=X, phys=phys, xyz=cands.astype(np.float32), water_xyz=wat.astype(np.float32), pos_xyz=wat[is_pos].astype(np.float32),
                        unknown=unknown, meta=json.dumps(meta))
    say(f"cavity grid: done in {meta['seconds']} s")
    return out


# ----------------------------------------------------------------------------- scoring and placing
def place(M, work, name):
    """the placed waters of a structure whose candidates file is in `work`: the steps of ci_only.py (score, stage2) with the stored model"""
    import ci_only as CO
    import position as PO
    PO._P.pop(name, None)  # position.py keeps structures by name
    P = PO.protein(SimpleNamespace(features=work), name)
    m = margins(M["first"], P["Z"])
    p = ens_p(m)
    pool = np.flatnonzero(p >= M["meta"]["p_min"])
    if not len(pool):
        return {"idx": np.zeros(0, int), "p": np.zeros(0), "q": np.zeros(0), "score": np.zeros(0), "pool": pool, "m": m, "p_all": p, "xyz": P["xyz"]}
    q = trees_q(M["trees"], CO.stage2_inputs(PO, P, m, pool, M["meta"]["inputs"]))
    sc = q * p[pool].astype(np.float64)
    acc = greedy(P["xyz"], pool[np.argsort(-sc, kind="stable")], M["meta"]["min_sep"])
    pos = {int(i): k for k, i in enumerate(pool)}
    k = np.array([pos[int(i)] for i in acc])
    return {"idx": acc, "p": p[acc], "q": q[k], "score": sc[k], "pool": pool, "q_pool": q, "m": m, "p_all": p, "xyz": P["xyz"]}


def tier_of(score, cut):
    """part of the order by the published list's score cut-offs (waterlist2.tier_of)"""
    return TIERS[int(sum(score < cut[t] for t in "ABC"))]


def rows_of(M, L, pdb, cand_file, chains=None, recentre=False):
    """the rows of the list, the structure, and the names no training structure has (with the number of atoms that carry one).
    chains: names of the input file's chains by the names in `pdb` (as_pdb), for the nearest-residue column"""
    d = np.load(cand_file)
    st = C.read_structure(pdb)
    chains = chains or {}
    tn = M["meta"].get("training_names")
    mask, names = never_seen(st, tn) if tn else (d["unknown"], json.loads(str(d["meta"])).get("unknown_names", {}))  # a model without the list: names outside the vocabulary
    env = ~st["is_water"]
    hl = [ln for ln, w in zip(st["lines"], st["is_water"]) if not w]
    xa = L["xyz"][L["idx"]]
    tree = cKDTree(st["xyz"][env])
    da, ia = tree.query(xa) if len(xa) else (np.zeros(0), np.zeros(0, int))
    unk = mask[tree.query(xa, k=C.N_NEIGHBOURS)[1]].sum(1) if len(xa) else np.zeros(0, int)  # among the 10 nearest atoms: the ones the inputs describe
    wat = d["water_xyz"].astype(np.float64)
    dw = cKDTree(wat).query(xa)[0] if len(wat) and len(xa) else None
    cut = M["meta"]["tier_cutoffs"]
    rows = []
    for i in range(len(xa)):
        ln = hl[ia[i]]
        r = {"rank": i + 1, "tier": tier_of(L["score"][i], cut), "p": f"{L['p'][i]:.4f}", "q": f"{L['q'][i]:.4f}", "order_score": f"{L['score'][i]:.4f}",
             "x": f"{xa[i, 0]:.3f}", "y": f"{xa[i, 1]:.3f}", "z": f"{xa[i, 2]:.3f}",
             "nearest_residue": f"{chains.get(ln[21], ln[21]).strip() or '_'}:{ln[17:20].strip()}{ln[22:27].strip()}:{ln[12:16].strip()}", "dist_nearest_atom": f"{da[i]:.2f}",
             "unknown_names": int(unk[i])}
        if dw is not None:
            r["dist_deposited_water"] = f"{dw[i]:.2f}"
            r["class"] = CLASSES[0 if dw[i] <= MATCH_R else 1 if dw[i] <= MIN_SEP else 2]
        rows.append(r)
    if recentre and len(xa):  # the position step: the list, its scores and the atoms; no water of the file
        import recentre as RE
        xm, moves = RE.step(RE.site_inputs(L["xyz"], L["idx"], L["pool"], L["q_pool"], L["p_all"], tree), *RE.NEW)
        dm = cKDTree(wat).query(xm)[0] if dw is not None else None
        L["moved"], L["moves"], L["moved_dw"] = xm, moves, dm
        for i, r in enumerate(rows):
            r.update(x_moved=f"{xm[i, 0]:.3f}", y_moved=f"{xm[i, 1]:.3f}", z_moved=f"{xm[i, 2]:.3f}", moved=f"{np.linalg.norm(xm[i] - xa[i]):.3f}")
            if dm is not None:
                r["dist_deposited_water_moved"] = f"{dm[i]:.2f}"
    return rows, st, {"names": names, "atoms": int(mask.sum())}


def write(M, rows, st, out, name, source):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, f"{name}_waters.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["rank"])
        w.writeheader()
        w.writerows(rows)
    used = {ln[21] for ln in st["lines"]}
    chain = next(c for c in "wxyzWXYZ0123456789abcdefghijklmnopqrstuvABCDEFGHIJKLMNOPQRSTUV" if c not in used)
    cut = M["meta"]["tier_cutoffs"]
    notes = [f"Waters placed in {source} by the Complex I water model (networks and second stage trained on {', '.join(M['meta']['trained_on'])}). "
             "Same coordinate frame as the input file.",
             "Positions are points of the 0.5 A search grid, not refined coordinates.",
             "Residue number = rank (order of placement, by the score q x p). Occupancy = network probability p.",
             "B-factor = tier, a part of the order (not a probability): " + "; ".join(
                 f"{TIER_B[t]:.0f} tier {t} (score " + (f"{cut[t]:.4f} or more" if t == "A" else f"below {cut[TIERS[k - 1]]:.4f}") + ")" for k, t in enumerate(TIERS)) + "."]
    for suffix, cols in (("", "xyz"),) + ((("_recentred", ("x_moved", "y_moved", "z_moved")),) if rows and "x_moved" in rows[0] else ()):
        nn = list(notes)
        if suffix:
            nn[1] = "Positions after the position step (recentre.py): each water moved to the centre of the scored points around it; they are off the search grid."
        lines = ["REMARK   " + t for note in nn for t in textwrap.wrap(note, 70)]
        lines += ["HETATM%5d  O   HOH %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f           O" % (r["rank"] % 100000, chain, r["rank"] % 10000, float(r[cols[0]]), float(r[cols[1]]), float(r[cols[2]]),
                                                                                        min(float(r["p"]), 1.0), TIER_B[r["tier"]]) for r in rows]
        open(os.path.join(out, f"{name}_waters{suffix}.pdb"), "w").write("\n".join(lines + ["END"]) + "\n")
    return chain


def summary(M, rows, L, cand_file, chain, source, unseen, chains=None):
    meta = json.loads(str(np.load(cand_file)["meta"]))
    S = {"input": source, "model": {k: M["meta"][k] for k in ("what", "trained_on", "tier_cutoffs")}, "model_selftest": M.get("selftest"),
         "atoms": meta["n_atoms_env"], "cavity_points": meta["n_candidates"], "points_p_0.5_or_more": int(len(L["pool"])), "placed": len(rows),
         "by_tier": {t: sum(r["tier"] == t for r in rows) for t in TIERS}, "water_chain_in_pdb_file": chain,
         "names_the_model_never_saw": unseen["names"], "atoms_with_such_a_name": unseen["atoms"],
         "of_them_outside_the_vocabulary": meta["unknown_names"], "chains_renamed_in_the_pdb_copy": chains or {},
         "placed_waters_with_such_an_atom_among_the_10_nearest": sum(r["unknown_names"] > 0 for r in rows),
         "waters_in_the_file": meta["n_waters"], "of_them_in_a_cavity": meta["n_pos"], "seconds_for_the_cavity_grid_and_inputs": meta["seconds"]}
    if rows and "class" in rows[0]:
        S["placed_by_class"] = {c: sum(r["class"] == c for r in rows) for c in CLASSES}
        S["placed_by_tier_and_class"] = {t: {c: sum(r["tier"] == t and r["class"] == c for r in rows) for c in CLASSES} for t in TIERS}
    return S


def names_text(names):
    """the names the vocabulary does not hold, as a line: 'residue names ARO (12 atoms), CHD (29 atoms)'; 'none' if there are none"""
    parts = [f"{kind} names " + ", ".join(f"{n} ({c:,} atom{'s' if c != 1 else ''})" for n, c in sorted(names.get(kind, {}).items())) for kind in ("atom", "residue") if names.get(kind)]
    return "; ".join(parts) if parts else "none"


def run(M, path, out, name=None, dowser_dir=None, workers=4, say=print, recentre=False):
    """file -> list. Returns the summary, the rows and the placed list."""
    name = name or os.path.basename(path).split(".")[0]
    work = os.path.join(out, "work")
    os.makedirs(work, exist_ok=True)
    pdb, chains = as_pdb(path, work, name)
    if chains:
        say(f"{len(chains)} chain names are longer than one character; the working copy calls them " + ", ".join(f"{new} = {old}" for new, old in sorted(chains.items())[:6])
            + (" ..." if len(chains) > 6 else "") + "; the list uses the input file's names")
    cand_file = candidates(pdb, name, work, dowser_dir, workers, say, M["meta"].get("grid"))
    L = place(M, work, name)
    rows, st, unseen = rows_of(M, L, pdb, cand_file, chains, recentre)
    chain = write(M, rows, st, out, name, os.path.basename(path))
    S = summary(M, rows, L, cand_file, chain, os.path.basename(path), unseen, chains)
    if "moved" in L:
        import recentre as RE
        S["position_step"] = {"radius": RE.NEW[0], "weight": RE.NEW[1], "moves": L["moves"], "mean_move": float(np.mean([float(r["moved"]) for r in rows]))}
        if L["moved_dw"] is not None:
            dm = L["moved_dw"]
            S["position_step"]["placed_by_class"] = dict(zip(CLASSES, (int((dm <= MATCH_R).sum()), int(((dm > MATCH_R) & (dm <= MIN_SEP)).sum()), int((dm > MIN_SEP).sum()))))
    json.dump(S, open(os.path.join(out, f"{name}_summary.json"), "w"), indent=1)
    return S, rows, L


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="PDB or mmCIF file of the structure")
    ap.add_argument("--out", default=None, help="output folder (default: <name>_waters_out beside the current folder)")
    ap.add_argument("--name", default=None, help="name used in the file names (default: the file's name)")
    ap.add_argument("--model", default=MODEL)
    ap.add_argument("--dowser-dir", default=os.environ.get("DOWSER_DIR"), help="DowserPy's bin/dowser (reform, placeWat, atomdict.db, atomparms.db)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--recentre", action="store_true", help="also write each water's position after the position step (recentre.py)")
    a = ap.parse_args()
    name = a.name or os.path.basename(a.structure).split(".")[0]
    out = a.out or f"{name}_waters_out"
    M = load_model(a.model)
    print(f"model: {M['meta']['what']}; self-test of the files passed")
    S, rows, _ = run(M, a.structure, out, name, a.dowser_dir, a.workers, recentre=a.recentre)
    print(f"placed {S['placed']:,} waters ({S['points_p_0.5_or_more']:,} of {S['cavity_points']:,} cavity points have p >= 0.5): "
          + ", ".join(f"tier {t} {n:,}" for t, n in S["by_tier"].items()))
    if "placed_by_class" in S:
        c = S["placed_by_class"]
        print(f"the file has {S['waters_in_the_file']:,} waters of its own ({S['of_them_in_a_cavity']:,} in a cavity): {c[CLASSES[0]]:,} placed waters lie within 1 A of one, "
              f"{c[CLASSES[1]]:,} are 1-2.4 A from one, {c[CLASSES[2]]:,} are further away (new)")
    if S["atoms_with_such_a_name"]:
        print(f"names that none of the training structures has: {names_text(S['names_the_model_never_saw'])}; "
              f"{S['placed_waters_with_such_an_atom_among_the_10_nearest']:,} placed waters have such an atom among their 10 nearest (column unknown_names): treat them with care")
    if "position_step" in S:
        ps = S["position_step"]
        print(f"position step: mean move {ps['mean_move']:.2f} A" + (f"; after it {ps['placed_by_class'][CLASSES[0]]:,} placed waters lie within 1 A of a water of the file" if "placed_by_class" in ps else ""))
    print(f"wrote {out}/{name}_waters.csv, {name}_waters.pdb, {name}_summary.json" + (f", {name}_waters_recentred.pdb" if "position_step" in S else ""))


if __name__ == "__main__":
    main()
