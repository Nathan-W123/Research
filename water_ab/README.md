# Do physics inputs improve the DowserPy water-site NN? (A/B test)

**Model A** is the current DowserNN input: 70 numbers per point (the 10 nearest atoms × 7).
**Model B** uses the same 70 plus 5 physics features: Dowser energy, electrostatic potential, H-bond donor count, H-bond acceptor count and buriedness.
Everything else is identical between A and B: data, splits, architecture, optimiser, seeds and early-stopping rule.

RESULTS_PLACEHOLDER

## Reproduce

```bash
pip install -r requirements.txt
DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
```

`DOWSER_DIR` must contain `reform`, `placeWat`, `atomdict.db` and `atomparms.db` from DowserPy.
`CI_DIR` must contain `8OM1.pdb 7O71.pdb 7R44.pdb 7ZMB.pdb 6YJ4.pdb` from DowserNN's `test_data/`.
Every step caches per-protein output under `data/` (git-ignored), so an interrupted run resumes where it stopped.

| Step | Script | Time on 4 CPUs |
|---|---|---|
| Pick X-ray set | `scripts/select_dataset.py` | 1 min |
| Point sets (train/test) | `build_features.py --part points` | ~25 min |
| Train 220 models | `scripts/train.py` | TRAIN_TIME |
| All candidate points (placement test) | `build_features.py --part candidates` | CAND_TIME |
| Metrics and plots | `scripts/evaluate.py` | EVAL_TIME |

## Methods

### Data
- **Complex I:** the 5 structures in DowserNN `test_data/` (8OM1, 7O71, 7R44, 7ZMB, 6YJ4), cryo-EM at 2.4–2.7 Å.
- **X-ray set:** RCSB search for X-ray structures at ≤ 2.0 Å with R-free ≤ 0.25 and ≥ 100 waters.
  - Each entry has one protein chain of 150–600 residues.
  - Entries are grouped at 30% sequence identity and the best-resolution member of each group is kept.
  - Any group sharing a 30% cluster with a Complex I entity is dropped (none did).
  - From the 5,779 groups, 260 were drawn with seed 0. Proteins with fewer than 3 internal waters are dropped.
  - The final list is in `data/xray_candidates.csv` and the per-protein counts are in `results/dataset.csv`.
- **Parsing:**
  - First model only, first alternate location only.
  - Hydrogens are removed and MSE is converted to MET.
  - The "environment" is every non-water heavy atom (protein, ligands, ions). Crystal waters are never part of the environment (see Deviations).

### Internal points (mirrors AllWaters + DowserPy settings)
- A 0.5 Å grid is laid over the protein. Points where a 2.0 Å probe fits and that connect to the box edge count as solvent. A point's depth is its distance from that solvent region.
- A point is **internal** if its depth is > 3.5 Å. This matches AllWaters `-r 3.5` with the msms probe of 2.0 Å that DowserPy uses.
- A **candidate** is an internal grid point at least 2.4 Å from every heavy atom.

### Labels
| Class | Definition |
|---|---|
| Positive | Crystal water O that is internal and ≥ 2.4 Å from every heavy atom |
| Negative | Candidate grid point with no crystal water (of any kind) within 3.0 Å |
| Balance | Negatives randomly sampled per protein so that positives : negatives = 0.7 : 1 |

### Inputs
- **A (70):** the DowserPy `generate_Z_descriptors` descriptor.
  - For each of the 10 nearest environment atoms: cos and sin of the atom-type id, sin and cos of the residue-type id, then the 3 Z-matrix terms of the point-to-atom vectors divided by √10.
  - Type ids come from DowserPy's `atom_types.pkl` / `residue_types.pkl`. Unseen names are appended in sorted order (`data/features/vocab.json`).
- **B (75):** the same 70 plus:

| Feature | Definition |
|---|---|
| `dowser_E` | DowserPy `placeWat … rotate` energy of a water at the point against the `reform`-ed protein, in kcal/mol. Clipped to ±30; failed minimisations are set to +30. |
| `esp` | Coulomb potential with dielectric ε = 4r and a 12 Å cutoff, using AMBER charges from `pdb2pqr` (waters removed). Units: kcal/mol/e. |
| `n_donor`, `n_acceptor` | Number of H-bond donor / acceptor heavy atoms within 3.5 Å. Standard residues use a lookup table; other groups count N as donor and O as acceptor. |
| `buried` | Number of heavy atoms within 10 Å. |

All inputs are standardised with the training-fold mean and standard deviation (for both A and B).

### Model and training (rebuilt from DowserNN `train_model.py`)
- **Layers:** Dense layers with relu and he_normal initialisation, then Dense(2) softmax. The label [1, 0] means water.
- **Optimiser and loss:** Adam with learning rate 5e-4, binary cross-entropy, batch size 32.
- **Architectures:** `70-4-2` and `70-64-32-2` (DowserNN's `hidden_dim=64`, 3 layers). For B these are `75-4-2` and `75-64-32-2`.
- **Early stopping:** on the loss of an inner validation set made of 10% of the training X-ray proteins (split by protein). Maximum 150 epochs, patience 15, best weights restored.
- **Seeds:** 1029 (DowserNN's seed) through 1033. Seeds are pinned with `keras.utils.set_random_seed`, TF op determinism is enabled, and each run uses 1 thread.

### Splits (always by protein, never by point)
| Split | Test set | Training set |
|---|---|---|
| `xray_cv` | One fold of X-ray proteins (5 folds) | The other 4 X-ray folds + all 5 Complex I structures |
| `ci_out` | All 5 Complex I structures | X-ray proteins only (no Complex I homologs) |
| `ci_loso` | One Complex I structure | X-ray proteins + the other 4 Complex I structures |

In `ci_loso`, homologs of the test structure (the same complex from other species) are in training. This is deliberate: it is the realistic "new Complex I structure" use case. It is a weaker test of generalisation than `ci_out`.

### Metrics (held-out proteins only)
- **Point set:**
  - Precision, recall, PR-AUC, ROC-AUC, Brier score, ECE (10 bins), and the water-class confusion matrix at p ≥ 0.5.
  - Each is reported as mean ± std over the 5 seeds, with predictions pooled over the folds of a split.
  - An "always no" baseline is included.
  - A 5-seed ensemble (mean p) is used for the reliability diagrams. Its spread (std over seeds) is the uncertainty, checked by how well it predicts the ensemble's errors (AUROC).
  - A protein-level bootstrap (1,000 resamples) gives a 95% CI for the ensemble's PR-AUC difference B − A.
- **Placement:**
  - Every candidate point of every held-out protein is scored.
  - Greedy non-max suppression at 2.8 Å (`CUTOFF` in DowserPy's `nn_prune_clashes.py`) is applied, and a water is placed where p ≥ t.
  - **Recovered:** an internal crystal water with a placed water within 1 Å.
  - **False:** a placed water with no crystal water (of any kind) within 1 Å.

## Deviations from DowserNN, and why
| DowserNN / DowserPy | Here | Why |
|---|---|---|
| Crystal waters are part of the environment for positives (the 10 nearest atoms can include other waters). Negatives with a water among their 10 nearest atoms are discarded. | Environment = non-water heavy atoms only, for every point | Leakage. With waters in the environment, a crystal water among the 10 nearest atoms almost identifies a positive (see the diagnostic below). That cue isn't available when placing waters in a new structure. |
| Negatives = CavitOmiX cavity points | Negatives = AllWaters-style internal grid points (probe 2.0 Å, depth > 3.5 Å), at least 3.0 Å from every crystal water | CavitOmiX isn't available here. The grid follows the DowserPy pipeline's own candidate generator, and the same grid serves as the candidates for the placement test. |
| All HOH are positives | Positives = internal crystal waters only | X-ray structures are dominated by surface waters. Mixing them with internal-only negatives would let "buriedness" trivially separate the classes. |
| Random split by point (`generate_train_test_set`) | Split by protein; X-ray deduplicated at 30% identity | A by-point split leaks a protein's environment between train and test. |
| No feature scaling; fixed 30 epochs | Standardised inputs; early stopping on held-out proteins | As requested; applied identically to A and B. |
| `find_n_nearest_atoms` skips the closest atom even for non-atom sites (DowserNN version) | The DowserPy version is used: a site's own atom is skipped only when it coincides with the site. Checked equal to DowserPy's `generate_Z_descriptors` (max abs diff 2e-7). | — |

**Leakage diagnostic:** the share of points that would have a crystal water among their 10 nearest atoms if waters were in the environment. LEAK_PLACEHOLDER
