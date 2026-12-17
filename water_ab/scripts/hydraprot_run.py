#!/usr/bin/env python3
"""Run HydraProt (Zamanos et al., 3D U-Net + MLP, pretrained weights) on PDB files, on CPU.

HydraProt's own code does the work: this script only calls its functions in the order of its predict.py,
with three differences that do not change what is predicted:
  - the weights are loaded with weights_only=True (no code is executed from the checkpoint files)
  - nothing is written into HydraProt's folder and its predict.py (which runs `rm ./temp/*`) is not used
  - the last step, which turns scored points into waters, is repeated for several score cut-offs ("final cap");
    `postprocess` below is a copy of that step from prediction/mlp_prediction.py. `gate` runs HydraProt's own
    function at its default cut-off on the same scored points and compares the two outputs.

Input: each structure with its water records removed (HydraProt keeps waters apart from the atoms it reads, the
removal only makes that certain). It reads C, N, O and S atoms of the protein and of hetero groups.

  hydraprot_run.py run  --hp <HydraProt folder> --pdb-dir <dir> --ids 8OM1,7O71 --out data/benchmark/hp
  hydraprot_run.py gate --hp <HydraProt folder> --out data/benchmark/hp --ids 1J98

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
CAPS = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95)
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


def score_points(path, config, unet, mlp, seed):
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
    prop, _ = unet_prediction_pass(xyz, atype, unet, config)
    t1 = time.time()
    torch.set_num_threads(1)  # as predict.py: the embedding runs in several processes
    pdb = PDB(path)
    pdb, emb = embedding_multiprocess(pdb, prop, 3000, threads=config.threads, distance=config.radius, need_labels=False)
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
    return {"prop": np.asarray(prop), "pts": pts, "score": s, "atoms": atoms, "emb": emb, "sec": (t1 - t0, t2 - t1, t3 - t2)}


def postprocess(pts, score, atoms, config, final_cap):
    """Copy of the last step of HydraProt's mlp_prediction (prediction/mlp_prediction.py): scored points -> waters.
    Only the names differ; `gate` compares it with the original."""
    from utils.utils import batchify_dmatrix_computation_for_dmin as dmin
    from utils.utils import remove_and_refine_duplicates, remove_duplicates
    d0, d1 = config.initial_distance_to_water, config.final_distance_to_water
    low = np.where(score < config.initial_cap)[0]
    w_i, s_i = np.delete(pts, low, 0), np.delete(score, low, 0)
    w, s, drop = remove_and_refine_duplicates(w_i, s_i, d0)
    if len(drop):
        w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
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
    gaps = np.where(dmin(w, w_i) >= d1)[0]
    if len(gaps):
        w, s = np.concatenate((w, w_i[gaps])), np.concatenate((s, s_i[gaps]))
        w, s, drop = remove_and_refine_duplicates(w, s, d0)
        if len(drop):
            w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
        drop = remove_duplicates(w, s, d1)
        if len(drop):
            w, s = np.delete(w, drop, 0), np.delete(s, drop, 0)
    close = np.where(dmin(atoms, w) < config.distance_to_protein)[0]
    if len(close):
        w, s = np.delete(w, close, 0), np.delete(s, close, 0)
    return np.asarray(w, float).reshape(-1, 3), np.asarray(s, float)


def seed_of(pid):
    return zlib.crc32(f"hydraprot|{pid}".encode()) % (2 ** 31)


def cmd_run(a):
    os.makedirs(os.path.join(a.out, "input"), exist_ok=True)
    config, unet, mlp = setup(a.hp, a.threads)
    for pid in a.ids.split(","):
        dst = os.path.join(a.out, f"{pid}.npz")
        if os.path.exists(dst) and not a.redo:
            print(f"{pid}: already there", flush=True)
            continue
        clean = os.path.join(a.out, "input", f"{pid}.pdb")
        n_w = strip_waters(os.path.join(a.pdb_dir, f"{pid}.pdb"), clean)
        t0 = time.time()
        R = score_points(clean, config, unet, mlp, seed_of(pid))
        out = {"cand": R["pts"].astype(np.float32), "cand_score": R["score"].astype(np.float32), "n_unet": len(R["prop"]),
               "n_atoms": len(R["atoms"]), "sec": np.array(R["sec"]), "waters_removed": n_w, "commit": COMMIT}
        for c in CAPS:
            w, s = postprocess(R["pts"], R["score"], R["atoms"], config, c)
            out[cap_key(c) + "_xyz"], out[cap_key(c) + "_score"] = w.astype(np.float32), s.astype(np.float32)
        np.savez_compressed(dst, **out)
        print(f"{pid}: {len(R['atoms'])} atoms, {len(R['prop'])} U-Net points, {len(R['pts'])} scored, "
              f"{len(out[cap_key(0.05) + '_xyz'])} waters at cap 0.05, {len(out[cap_key(0.5) + '_xyz'])} at 0.5; "
              f"U-Net {R['sec'][0]:.0f} s, embedding {R['sec'][1]:.0f} s, MLP {R['sec'][2]:.0f} s, all {time.time() - t0:.0f} s", flush=True)


def read_waters(path):
    xyz, b = [], []
    for line in open(path):
        if line.startswith("HETATM"):
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            b.append(float(line[60:66]))
    return np.array(xyz).reshape(-1, 3), np.array(b)


def cmd_gate(a):
    """HydraProt's own last step (mlp_prediction, default cut-off) on the same scored points, against `postprocess`"""
    import h5py
    import torch
    from torch.utils.data import DataLoader
    config, unet, mlp = setup(a.hp, a.threads)
    from datasets.mlp_dataset import PredictionEmbeddingLoader
    from prediction.mlp_prediction import mlp_prediction
    from utils.utils import save_embedding_dataset
    ok = True
    for pid in a.ids.split(","):
        work = os.path.join(a.out, "gate", pid)
        os.makedirs(work, exist_ok=True)
        clean = os.path.join(a.out, "input", f"{pid}.pdb")
        R = score_points(clean, config, unet, mlp, seed_of(pid))
        mine_w, mine_s = postprocess(R["pts"], R["score"], R["atoms"], config, config.final_cap)
        h5 = os.path.join(work, "embeddings.h5")
        if os.path.exists(h5):
            os.remove(h5)
        with h5py.File(h5, "a") as f:
            save_embedding_dataset(f, pid, (R["emb"], R["pts"], R["atoms"]), range(3))
        config.pdb_list, config.results_dir = [pid], work + os.sep
        np.random.seed(seed_of(pid) + 1)
        loader = DataLoader(PredictionEmbeddingLoader(h5, [pid], shuffle=True), batch_size=1, shuffle=False, num_workers=0)
        torch.set_num_threads(config.threads)
        mlp_prediction(loader, mlp, config)
        theirs_w, theirs_s = read_waters(os.path.join(work, f"{pid}_waters.pdb"))
        same_n = len(theirs_w) == len(mine_w)
        dx = float(np.abs(theirs_w - np.round(mine_w, 3)).max()) if same_n and len(mine_w) else float("nan")
        ds = float(np.abs(theirs_s - mine_s).max()) if same_n and len(mine_w) else float("nan")
        good = same_n and dx <= 2e-3 and ds <= 6e-3
        ok &= good
        print(f"{pid}: HydraProt's own last step {len(theirs_w)} waters, the copy {len(mine_w)}; largest coordinate difference "
              f"{dx:.4f} A, largest score difference {ds:.4f} (file holds two decimals) -> {'same' if good else 'DIFFERENT'}", flush=True)
    print("gate:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "gate"])
    ap.add_argument("--hp", required=True)
    ap.add_argument("--pdb-dir")
    ap.add_argument("--ids", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--redo", action="store_true")
    a = ap.parse_args()
    a.hp, a.out = os.path.abspath(a.hp), os.path.abspath(a.out)
    return cmd_run(a) if a.cmd == "run" else cmd_gate(a)


if __name__ == "__main__":
    sys.exit(main())
