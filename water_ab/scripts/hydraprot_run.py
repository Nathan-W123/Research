#!/usr/bin/env python3
"""Run HydraProt (Zamanos et al., 3D U-Net + MLP, pretrained weights) on PDB files, on CPU.

HydraProt's own code does the work: this script only calls its functions in the order of its predict.py,
with three differences that do not change what is predicted:
  - the weights are loaded with weights_only=True (no code is executed from the checkpoint files)
  - nothing is written into HydraProt's folder and its predict.py (which runs `rm ./temp/*`) is not used
  - the last step, which turns scored points into waters, is repeated for several score cut-offs ("final cap");
    `postprocess` below is a copy of that step from prediction/mlp_prediction.py. `gate` runs HydraProt's own
    function at its default cut-off on the same scored points and compares the two outputs.
HydraProt's own evaluation keeps the default output (cap 0.05) and drops waters below a score; benchmark.py does the
same, so the waters at cap 0.05 with their scores are the main output and the other caps are a side check.

Input: each structure with its water records removed (HydraProt keeps waters apart from the atoms it reads, the
removal only makes that certain). It reads C, N, O and S atoms of the protein and of hetero groups.

  hydraprot_run.py run  --hp <HydraProt folder> --pdb-dir <dir> --ids 8OM1,7O71 --out data/benchmark/hp
  hydraprot_run.py gate --hp <HydraProt folder> --out data/benchmark/hp --ids 1J98

A stopped run can be started again with the same command: finished structures are skipped, and the scored points of
a structure (<out>/scored/<ID>.npz, the slow part) are read back instead of computed again.

Per structure: <out>/<ID>.npz with
  cand, cand_score     the scored points (after HydraProt's first cut-off 0.05) and their scores
  cap_<c>_xyz, cap_<c>_score   the waters at final cap c
  n_unet               points proposed by the U-Net; seconds of each stage
"""
import argparse
import os
import sys
import time
import zlib

import numpy as np

WATER_RES = {"HOH", "WAT", "DOD", "H2O", "SOL", "TIP", "TIP3"}
CAPS = (0.05, 0.11, 0.19, 0.3, 0.5)  # 0.05 is HydraProt's default; 0.11 and 0.19 are the other two caps of its own evaluation
COMMIT = "20fa6c05799c8008d34d5decb0bbd5f29538ca0a"


def cap_key(c):
    return f"cap_{int(round(100 * c)):03d}"


def strip_waters(src, dst):
    """first model only, water records removed"""
    n = 0
    with open(src) as f, open(dst, "w") as g:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if line.startswith(("ATOM", "HETATM")) and line[17:21].strip() in WATER_RES:
                n += 1
                continue
            g.write(line)
    return n


def setup(hp, threads):
    """HydraProt's modules, its settings (params/prediction_params.py with the device set to the CPU) and both networks"""
    sys.path.insert(0, hp)
    import torch
    from models.mlp_model import HydrationNN
    from models.unet_model import Unet3D
    from params.prediction_params import config
    config.device, config.threads, config.pin_memory, config.num_workers = "cpu", threads, False, 0
    torch.set_num_threads(threads)
    unet = Unet3D(config.in_channels, config.out_channels, config.intermediate_channels)
    unet.load_state_dict(torch.load(os.path.join(hp, config.unet_checkpoint), map_location="cpu", weights_only=True)["state_dict"])
    mlp = HydrationNN(config.first_part, config.second_part, 0)
    mlp.load_state_dict(torch.load(os.path.join(hp, config.mlp_checkpoint), map_location="cpu", weights_only=True)["state_dict"])
    return config, unet.eval(), mlp.eval()


def score_points(path, config, unet, mlp, seed, emb_batch=3000):
    """HydraProt up to the scored points: U-Net proposals (three random orientations), embedding, MLP score, first cut-off"""
    import torch
    from prediction.unet_prediction import unet_prediction_pass
    from utils.mlp_utils import model_pass_GPU
    from utils.utils import PDB, embedding_multiprocess, preprocess_pdb_for_unet, reform_dataset, shuffle_along_axis
    np.random.seed(seed)
    torch.manual_seed(seed)
    t0 = time.time()
    pdb = PDB(path)
    pdb, xyz, atype = preprocess_pdb_for_unet(pdb, config.radius, include_hetatm=config.include_hetatm)
    torch.set_num_threads(config.threads)
    print(f"  {len(xyz)} atoms read; U-Net ...", flush=True)
    prop, _ = unet_prediction_pass(xyz, atype, unet, config)
    t1 = time.time()
    print(f"  U-Net: {len(prop)} points in {t1 - t0:.0f} s; embedding ...", flush=True)
    torch.set_num_threads(1)  # as predict.py: the embedding runs in several processes
    pdb = PDB(path)
    # emb_batch = points per job (3000 in HydraProt); a smaller batch only lowers the memory of a large structure
    pdb, emb = embedding_multiprocess(pdb, prop, emb_batch, threads=config.threads, distance=config.radius, need_labels=False)
    atoms = np.concatenate((pdb.coords, pdb.HETATM_coords), axis=0) if len(pdb.HETATM_coords) and config.include_hetatm else np.copy(pdb.coords)
    emb[:, 1] /= 4
    emb[:, 2:5] /= np.pi
    emb, keep = reform_dataset(emb, 10)
    pts = np.asarray(prop)[keep]
    t2 = time.time()
    torch.set_num_threads(config.threads)
    x = torch.from_numpy(shuffle_along_axis(np.array(emb), 1)).float()
    with torch.no_grad():
        s = np.array(model_pass_GPU(x, mlp, config.mlp_batch_size, "cpu"))
    s[s > 1] = 1
    s = 1 - s
    t3 = time.time()
    print(f"  embedding {t2 - t1:.0f} s, MLP {t3 - t2:.0f} s: {len(pts)} points scored", flush=True)
    return {"prop": np.asarray(prop), "pts": pts, "score": s, "atoms": atoms, "emb": emb, "sec": (t1 - t0, t2 - t1, t3 - t2)}


def first_merge(pts, score, config):
    """the part of the last step that does not depend on the final cap: first cut-off and first merge at 1.4 A"""
    from utils.utils import remove_and_refine_duplicates
    low = np.where(score < config.initial_cap)[0]
    w_i, s_i = np.delete(pts, low, 0), np.delete(score, low, 0)
    w, s, drop = remove_and_refine_duplicates(w_i, s_i, config.initial_distance_to_water)
    if len(drop):
        w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
    return w_i, s_i, w, s


def postprocess(pts, score, atoms, config, final_cap, first=None):
    """Copy of the last step of HydraProt's mlp_prediction (prediction/mlp_prediction.py): scored points -> waters.
    Only the names differ, and a cap that leaves no water gives an empty list where the original stops with an error;
    `gate` compares it with the original at the default cap."""
    from utils.utils import batchify_dmatrix_computation_for_dmin as dmin
    from utils.utils import remove_and_refine_duplicates, remove_duplicates
    d0, d1 = config.initial_distance_to_water, config.final_distance_to_water
    w_i, s_i, w, s = first if first is not None else first_merge(pts, score, config)
    low = np.where(s < final_cap)[0]
    if len(low):
        w, s = np.delete(w, low, 0), np.delete(s, low, 0)
    drop = remove_duplicates(w, s, 0.5 * d0 + 0.5 * d1)
    if len(drop):
        w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
    drop = remove_duplicates(w, s, d1)
    if len(drop):
        w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
    low = np.where(s_i < final_cap)[0]
    if len(low):
        w_i, s_i = np.delete(w_i, low, 0), np.delete(s_i, low, 0)
    if len(w) and len(w_i):
        gaps = np.where(dmin(w, w_i) >= d1)[0]
    else:  # the original stops with an error when no water is left at this cap; here every point above the cap fills the gap
        gaps = np.arange(len(w_i))
    if len(gaps):
        w, s = np.concatenate((w.reshape(-1, 3), w_i[gaps])), np.concatenate((s, s_i[gaps]))
        w, s, drop = remove_and_refine_duplicates(w, s, d0)
        if len(drop):
            w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
        drop = remove_duplicates(w, s, d1)
        if len(drop):
            w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
    close = np.where(dmin(atoms, w) < config.distance_to_protein)[0] if len(w) else []
    if len(close):
        w, s = np.delete(w, close, 0), np.delete(s, close, 0)
    return np.asarray(w, float).reshape(-1, 3), np.asarray(s, float)


def save_npz(dst, **arrays):
    """written under another name first, so that a stopped run leaves no half-written file"""
    part = dst[:-4] + ".part.npz"
    np.savez_compressed(part, **arrays)
    os.replace(part, dst)


def store_scored(path, R, n_w):
    save_npz(path, pts=R["pts"], score=R["score"], atoms=R["atoms"], sec=np.array(R["sec"], float), n_unet=len(R["prop"]), waters_removed=n_w)


def load_scored(path):
    """the scored points as stored (same number types), so that the last step gives what it gives in the run that scored them"""
    z = np.load(path)
    return {"pts": z["pts"], "score": z["score"], "atoms": z["atoms"], "sec": tuple(z["sec"]), "n_unet": int(z["n_unet"])}, int(z["waters_removed"])


def seed_of(pid):
    return zlib.crc32(f"hydraprot|{pid}".encode()) % (2 ** 31)


def cmd_run(a):
    for sub in ("input", "scored"):
        os.makedirs(os.path.join(a.out, sub), exist_ok=True)
    config, unet, mlp = setup(a.hp, a.threads)
    for pid in a.ids.split(","):
        if not os.path.exists(os.path.join(a.pdb_dir, f"{pid}.pdb")):
            print(f"{pid}: no PDB file, skipped", flush=True)
            continue
        dst = os.path.join(a.out, f"{pid}.npz")
        if os.path.exists(dst) and not a.redo:
            print(f"{pid}: already there", flush=True)
            continue
        clean, keep = os.path.join(a.out, "input", f"{pid}.pdb"), os.path.join(a.out, "scored", f"{pid}.npz")
        t0 = time.time()
        try:  # a failure is reported; the other structures still run
            if os.path.exists(keep) and not a.redo:
                R, n_w = load_scored(keep)
                print(f"{pid}: scored points of an earlier run read back", flush=True)
            else:
                n_w = strip_waters(os.path.join(a.pdb_dir, f"{pid}.pdb"), clean)
                print(f"{pid}: {n_w} water records removed", flush=True)
                R = score_points(clean, config, unet, mlp, seed_of(pid), a.emb_batch)
                R["n_unet"] = len(R["prop"])
                store_scored(keep, R, n_w)
            first = first_merge(R["pts"], R["score"], config)
            out = {"cand": R["pts"].astype(np.float32), "cand_score": R["score"].astype(np.float32), "n_unet": R["n_unet"],
                   "n_atoms": len(R["atoms"]), "sec": np.array(R["sec"]), "waters_removed": n_w, "commit": COMMIT}
            for c in CAPS:
                w, sc = postprocess(R["pts"], R["score"], R["atoms"], config, c, first)
                out[cap_key(c) + "_xyz"], out[cap_key(c) + "_score"] = w.astype(np.float32), sc.astype(np.float32)
            save_npz(dst, **out)
        except Exception as e:
            print(f"{pid}: stopped with {type(e).__name__}: {e}", flush=True)
            continue
        print(f"{pid}: {len(R['atoms'])} atoms, {R['n_unet']} U-Net points, {len(R['pts'])} scored, "
              f"{len(out[cap_key(0.05) + '_xyz'])} waters at cap 0.05, {len(out[cap_key(0.5) + '_xyz'])} at 0.5; "
              f"U-Net {R['sec'][0]:.0f} s, embedding {R['sec'][1]:.0f} s, MLP {R['sec'][2]:.0f} s, all {time.time() - t0:.0f} s", flush=True)


def cmd_gate(a):
    """HydraProt's own last step (mlp_prediction, default cut-off) on the same scored points, against `postprocess`.
    Its function is run unchanged except for the file it writes at the end: numpy 2 refuses the format argument of
    its write_pdb_waters, so the waters it hands to that function are taken instead (unrounded)."""
    import h5py
    import torch
    from torch.utils.data import DataLoader
    config, unet, mlp = setup(a.hp, a.threads)
    import prediction.mlp_prediction as MP
    from datasets.mlp_dataset import PredictionEmbeddingLoader
    from utils.utils import save_embedding_dataset
    got = {}
    MP.write_pdb_waters = lambda w, s, filename: got.update(w=np.asarray(w, float).reshape(-1, 3), s=np.asarray(s, float))
    ok = True
    for pid in a.ids.split(","):
        try:
            work = os.path.join(a.out, "gate", pid)
            os.makedirs(os.path.join(a.out, "input"), exist_ok=True)
            os.makedirs(work, exist_ok=True)
            clean = os.path.join(a.out, "input", f"{pid}.pdb")
            if not os.path.exists(clean):
                strip_waters(os.path.join(a.pdb_dir, f"{pid}.pdb"), clean)
            R = score_points(clean, config, unet, mlp, seed_of(pid), a.emb_batch)
            mine_w, mine_s = postprocess(R["pts"], R["score"], R["atoms"], config, config.final_cap)
            h5 = os.path.join(work, "embeddings.h5")
            if os.path.exists(h5):
                os.remove(h5)
            with h5py.File(h5, "a") as f:
                save_embedding_dataset(f, pid, (R["emb"], R["pts"], R["atoms"]), range(3))
            config.pdb_list, config.results_dir = [pid], work + os.sep
            np.random.seed(seed_of(pid) + 1)  # another order of each point's neighbours than in the run above
            loader = DataLoader(PredictionEmbeddingLoader(h5, [pid], shuffle=True), batch_size=1, shuffle=False, num_workers=0)
            torch.set_num_threads(config.threads)
            got.clear()
            MP.mlp_prediction(loader, mlp, config)
            same_n = "w" in got and len(got["w"]) == len(mine_w)
            dx = float(np.abs(got["w"] - mine_w).max()) if same_n and len(mine_w) else float("nan")
            ds = float(np.abs(got["s"] - mine_s).max()) if same_n and len(mine_w) else float("nan")
            good = bool(same_n and dx <= 1e-4 and ds <= 1e-4)
            print(f"{pid}: HydraProt's own last step {len(got.get('w', []))} waters, the copy {len(mine_w)}; largest coordinate "
                  f"difference {dx:.2e} A, largest score difference {ds:.2e} -> {'same' if good else 'DIFFERENT'}", flush=True)
        except Exception as e:  # reported, so that a run started after the gate still starts
            good = False
            print(f"{pid}: gate stopped with {type(e).__name__}: {e}", flush=True)
        ok &= good
    print("gate:", "PASS" if ok else "FAIL", flush=True)
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "gate"])
    ap.add_argument("--hp", required=True)
    ap.add_argument("--pdb-dir")
    ap.add_argument("--ids", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--emb-batch", type=int, default=3000, help="points per embedding job (HydraProt: 3000)")
    ap.add_argument("--redo", action="store_true")
    a = ap.parse_args()
    a.hp, a.out = os.path.abspath(a.hp), os.path.abspath(a.out)
    return cmd_run(a) if a.cmd == "run" else cmd_gate(a)


if __name__ == "__main__":
    sys.exit(main())
