# Water sites in respiratory Complex I: a neural network trained on Complex I only

Respiratory Complex I moves protons across the membrane along chains of buried water molecules. Cryo-EM models at 2.4–2.75 Å show only part of those waters. This repository trains a small neural network to say where the others sit.

- **Trained on Complex I only.** Five deposited structures are used: 8OM1 (mouse), 7R44 (bovine), 7O71 and 6YJ4 (*Y. lipolytica*), 7ZMB (*C. thermophilum*). To predict one structure the networks are trained on the other four. No other protein enters training.
- **The network** is the DowserNN one (a hidden layer of 4, softmax output) with its 70-number description of the 10 nearest atoms, plus 5 physics inputs: Dowser energy, electrostatic potential, hydrogen-bond donors, hydrogen-bond acceptors and buriedness (Model A = the 70 inputs, Model B = all 75). A second small classifier then decides which of several neighbouring high-scoring points gets the water.
- **Judged on evidence, not on a count of "false" waters.** The deposited models are incomplete, so a placed water with no deposited water beside it is not called wrong. It is checked against the structure's own cryo-EM map, which the networks never saw.

## Results

<!-- tables written by scripts/ci_only.py readme from results_cionly/cionly.json -->

Complex I only, each structure predicted by networks that never saw it; every row at the same number of placed waters (13,323 over the five structures).

| network | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| 70 inputs (the DowserNN descriptor) | 47.2% | 25.6% | 35.6% | 16.0% (10%) | 13.3% (7%) | 76.1% |
| 75 inputs (+ 5 physics inputs) | 64.0% | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% |
| 75 inputs + second stage (final) | 71.2% | 33.9% | 51.1% | 25.1% (10%) | 22.4% (7%) | 62.7% |
| for comparison: the earlier pipeline, both stages trained on 233 X-ray proteins | 70.8% | 32.9% | 50.4% | 25.0% (9%) | 22.5% (7%) | 62.6% |

![deposited waters and map waters found against the number of placed waters](results_cionly/cionly_curves.png)

**Training data (75 inputs, 4-2 network)**

|  | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| X-ray proteins only | 63.0% ± 0.6 | 31.0% | 45.7% | 23.2% (9%) | 20.7% (7%) | 65.0% |
| X-ray proteins + four Complex I structures | 66.1% ± 0.3 | 32.8% | 48.2% | 24.2% (10%) | 21.2% (7%) | 63.8% |
| four Complex I structures, labels as deposited | 62.2% ± 0.7 | 30.9% | 45.3% | 21.8% (10%) | 19.6% (7%) | 67.0% |
| four Complex I structures, final labels | 64.0% ± 0.6 | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% |

**Physics inputs one at a time (Complex I only, labels as deposited, 4-2 network)**

|  | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| 70 inputs (Model A) | 45.5% | 24.5% | 34.2% | 15.2% (10%) | 12.9% (7%) | 76.8% |
| + Dowser energy | 62.3% | 30.3% | 45.0% | 21.4% (10%) | 18.8% (7%) | 67.7% |
| + electrostatic potential | 46.3% | 25.0% | 34.8% | 15.6% (10%) | 13.0% (7%) | 76.7% |
| + hydrogen-bond donors | 51.1% | 26.4% | 37.8% | 17.3% (10%) | 14.8% (7%) | 74.0% |
| + hydrogen-bond acceptors | 51.1% | 26.9% | 38.1% | 17.4% (10%) | 15.6% (8%) | 73.2% |
| + buriedness | 45.5% | 24.4% | 34.1% | 15.0% (10%) | 12.8% (7%) | 77.0% |
| + the four that are not Dowser energy | 55.3% | 27.3% | 40.2% | 18.4% (10%) | 16.8% (7%) | 71.7% |
| + all five (Model B) | 62.2% | 30.9% | 45.3% | 21.8% (10%) | 19.6% (7%) | 67.0% |

**Training labels (Complex I only, 75 inputs, 4-2 network)**

|  | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| v0: as deposited | 62.2% ± 0.7 | 30.9% | 45.3% | 21.8% (10%) | 19.6% (7%) | 67.0% |
| v1: empty points cleaned | 63.1% ± 0.3 | 31.0% | 45.8% | 21.9% (11%) | 19.3% (8%) | 67.1% |
| v2: v1 + waters of the other training structures (final) | 64.0% ± 0.6 | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% |
| v3: v2 + map waters as waters | 64.1% ± 0.5 | 32.7% | 47.2% | 23.1% (10%) | 20.0% (7%) | 65.9% |

**Inputs and network size (Complex I only, final labels)**

|  | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| 70 inputs, 4-2 | 47.2% ± 0.4 | 25.6% | 35.6% | 16.0% (10%) | 13.3% (7%) | 76.1% |
| 75 inputs, 4-2 | 64.0% ± 0.6 | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% |
| 70 inputs, 64-32-2 | 48.3% ± 0.3 | 26.1% | 36.3% | 16.7% (11%) | 13.6% (8%) | 75.2% |
| 75 inputs, 64-32-2 | 63.3% ± 1.1 | 31.1% | 46.0% | 21.8% (11%) | 19.6% (8%) | 67.3% |

**Second stage (order of placement q x p)**

|  | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| first stage alone (75 inputs, 4-2, final labels) | 64.0% | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% |
| + second stage: a water against the points beside one | 67.7% | 33.0% | 49.0% | 22.0% (10%) | 19.6% (7%) | 67.4% |
| + second stage: a water against every other point | 71.2% | 33.9% | 51.1% | 25.1% (10%) | 22.4% (7%) | 62.7% |
| control: beside, trained on shuffled labels | 59.9% | 31.1% | 44.4% | 21.9% (10%) | 19.5% (7%) | 66.9% |
| control: every other point, trained on shuffled labels | 59.4% | 30.5% | 43.8% | 21.7% (10%) | 19.2% (7%) | 67.0% |
| X-ray-trained first and second stage (earlier pipeline) | 70.8% | 32.9% | 50.4% | 25.0% (9%) | 22.5% (7%) | 62.6% |

**The final list (first and second stage), structure by structure**

| structure | placed | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|---|
| 8OM1 | 2,706 | 69.0% | 26.7% | 60.5% | 16.2% (7%) | 5.6% (1%) | 79.5% |
| 7O71 | 2,730 | 74.2% | 21.1% | 39.7% | 32.1% (17%) | 14.3% (5%) | 60.8% |
| 7R44 | 2,516 | 82.4% | 54.7% | 66.1% | 27.3% (9%) | 31.0% (11%) | 56.1% |
| 7ZMB | 2,638 | 66.7% | 24.6% | 48.6% | 14.5% (6%) | 13.5% (4%) | 74.9% |
| 6YJ4 | 2,733 | 63.2% | 46.1% | 48.3% | 28.0% (10%) | 32.0% (11%) | 56.3% |

<!-- end of the tables written by scripts/ci_only.py readme -->

What the tables say:

- **The physics inputs carry most of the accuracy.** With the 70 inputs alone the networks find 47.2% of the deposited internal waters; with the 5 physics inputs 64.0%, at the same number of placed waters. Dowser energy alone gives 62.3% against 45.5% without it; the other four together give 55.3%.
- **The second stage adds about 7 points** (64.0% to 71.2%), in all five structures. Trained on shuffled labels it falls to 59.4%, so the gain comes from the labels.
- **Complex I alone is enough.** The final pipeline finds 71.2% of deposited waters and 33.9% of map waters. The earlier pipeline, with both stages trained on 233 X-ray proteins, found 70.8% and 32.9% ([EARLIER.md](EARLIER.md)).
- **New waters are supported by the map 2.5 times as often as chance.** Of the 7,862 placed waters that are not near any deposited water, 25.1% sit on a density peak that no deposited water explains (random cavity points at the same distance from the protein: 10%). 62.7% have neither a peak nor a water in another structure. Those are unconfirmed, not shown to be wrong.
- **A larger network does not help**: 64-32-2 finds 63.3% against 64.0% for 4-2.

Full tables with every column: [results_cionly/cionly.md](results_cionly/cionly.md).

### What the columns mean

| Column | Meaning |
|---|---|
| deposited internal waters found | Share of the structure's own buried deposited waters (4,050 over the five structures) with a placed water within 1 Å. |
| map waters found | Share of "map waters" (4,729) with a placed water within 1 Å. A map water is a buried peak of the structure's own cryo-EM map with no deposited water within 2.4 Å: a water the map shows and the model lacks. |
| both sets together | The two sets above pooled. This is the number the choices below were made on. |
| new waters | Placed waters more than 2.4 Å from every deposited water. |
| on a density peak (chance) | New waters within 1 Å of an unexplained peak of the structure's own map. Independent evidence: the map of the held-out structure is never used in training. Chance is the same test on random cavity points at the same distance from the protein. |
| where another structure has one (chance) | New waters within 1 Å of a water that another Complex I structure models at that place. Not independent here: those structures are the training set. |
| with neither | New waters with no peak and no water in another structure. |

Every row is cut to the same number of placed waters, structure by structure (13,323 in total), so rows differ in where the waters are, not in how many there are.

## How it works

1. **Candidate points.** A 0.5 Å grid is laid over the structure. A candidate is a buried grid point (more than 3.5 Å below the surface) at least 2.4 Å from every atom.
2. **Inputs.** Each point gets 75 numbers: the 70-number descriptor of its 10 nearest atoms and the 5 physics inputs.
3. **First stage.** Five networks (five seeds), trained on the other four structures, each give the point a probability of being a water; the five are averaged to p.
4. **Second stage.** For the points with p ≥ 0.5, a gradient-boosting classifier gives a second score q. It sees the 75 inputs and how p and the Dowser energy vary within 2.4 Å of the point, and it is trained on Complex I only.
5. **Placement.** Waters are placed in the order of q × p, each at least 2.4 Å from those already placed.
6. **Evidence.** Each placed water is put in a class: on a deposited water, beside one (1–2.4 Å: a position miss), new on a density peak, new where another structure has a water, or new with neither.

**One example.** 6YJ4 has only 174 buried waters in its deposited model. Networks trained on the other four structures place 3,623 waters in it. Among the first 2,733, 110 of the 174 deposited waters are found (63.2%) and 2,400 waters are new. Of the new ones, 672 (28.0%) sit on a peak of 6YJ4's own map that its model leaves unexplained, against 10% for random cavity points. The water ranked 2 is one of them: p = 0.999, 2.7 Å from atom N of ALA151 in chain B. The deposited model has no water within 5.7 Å, the map has an unexplained peak there, and all four other structures model a water at that place.

## The water list

`results_cionly/waters/` holds the final list: every structure's waters placed by networks that never saw that structure.

| File | Content |
|---|---|
| `<ID>_waters.pdb` | The placed waters in the frame of the deposited model, chain `w`. Residue number = rank, occupancy = p, B-factor = class (0 deposited, 10 beside, 20 new on a density peak, 30 new where another structure has a water, 40 new with neither). |
| `complex1_waters.csv` | One row per water: structure, rank, p, order score (q × p), coordinates, class, density peak (1 = an unexplained peak within 1 Å), which other structures model a water there, distance to the nearest deposited water and atom, nearest residue. |
| `waters.json` | Counts per structure and class. |

The list holds every water placed at p ≥ 0.5 (17,387 over the five structures). Rank orders them; a shorter list is the top of this one. Positions are 0.5 Å grid points, not refined coordinates.

## Reproduce

```bash
pip install -r requirements.txt
DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
```

`DOWSER_DIR` holds `reform`, `placeWat`, `atomdict.db` and `atomparms.db` from DowserPy. `CI_DIR` holds the five models as `<ID>.pdb` (DowserNN's `test_data/`). Every step caches under `data/` (git-ignored). [`run_all.sh`](run_all.sh) lists the commands in order.

| Script | Job |
|---|---|
| `scripts/build_features.py`, `common.py` | Candidate points, the 70-number descriptor, the 5 physics inputs. |
| `scripts/build_hardneg.py` | Empty training points beside a water. |
| `scripts/train.py` | The networks. Splits `ci_only` (one structure held out) and `ci_pair` (two held out, for the second stage). |
| `scripts/mapcheck.py`, `scripts/xstruct.py` | Density peaks of the five maps; waters carried from one structure into another. |
| `scripts/ci_only.py` | Evidence, training labels, scoring, second stage, tables, figure, water list, self-check. |
| `scripts/evaluate.py`, `followup.py`, `position.py` | Functions the scripts above share (placement, ensemble, second-stage inputs). |

`python scripts/ci_only.py selfcheck` rebuilds every training set without the held-out structure's data and requires the same set; checks that no trained network saw its held-out structure; checks the tally on a made-up structure; checks every stored second-stage list against the stored scores; and requires that broken copies fail.

## Methods

- **Structures and maps.** 8OM1, 7O71, 7R44, 7ZMB, 6YJ4 with their EMDB maps (EMD-16965, 12742, 14266, 14794, 10815).
- **Training points.** Waters: the buried deposited waters. Empty points: 0.7 waters to 1 empty point; a third of the empty points lie 1.2–2.4 Å from a deposited water (beside the site), the rest are random cavity points at least 3 Å from every water.
- **Labels cleaned with evidence** (per held-out structure; that structure's waters and map are never used). An empty point within 1.2 Å of a water another training structure models there, or of an unexplained peak of the structure's own map, is replaced by a clean point of the same kind. Buried waters of the other training structures, carried over by local superposition to places with no water within 2.4 Å, are added as waters, with empty points added to keep 0.7 : 1.
- **Networks.** Dense layers with relu, then softmax over 2 classes; Adam (5e-4), binary cross-entropy, batch 32, at most 150 epochs, early stopping with patience 15. Inputs standardised on the training set. Seeds 1029–1033. Validation for early stopping: 10% of each training structure, taken as whole 20 Å blocks.
- **Second stage.** Gradient boosting (scikit-learn `HistGradientBoostingClassifier`, 300 iterations, learning rate 0.08, five refits averaged). For held-out structure T it is trained on the p ≥ 0.5 points of the other four; each of those is scored by first-stage networks that saw neither it nor T. A point within 1 Å of a water counts as a water, every other point as not. Its inputs and settings are those of the earlier X-ray-trained second stage, unchanged.
- **Density peaks.** Local maxima of the map 2–5 Å from the modelled atoms, height at least 0.4 on a scale from empty cavity (0) to local protein density (1); peaks within 1 Å of a deposited water belong to that water.
- **Choices by rules fixed beforehand.** A change (cleaned labels, the second stage) was kept only if, at the same number of placed waters, the two recall numbers together rose by at least 1 point, at least four of five structures moved that way and deposited waters found did not fall by more than 1 point.

## Limits

- **Small data.** Five structures of three lineages (mammal, *Y. lipolytica*, *C. thermophilum*). The other four always include a relative of the held-out structure, except for 7ZMB.
- **Most new waters are unconfirmed.** A density peak supports about a quarter of them. The rest may be real waters below the peak cut, or wrong.
- **One number has seen every structure.** The peak-height cut (0.4) was chosen once from all five maps and deposited models. It enters the label cleaning and the map-water columns.
- **Choices were made on the same five structures.** Each structure is predicted by networks that never saw it, but two choices used all five: the label cleaning (one of four variants) and what the second stage is trained to tell apart (a water against every other point, 51.1% on both sets together, rather than against the points beside one, 49.0%). The reported gains are somewhat optimistic for that reason.
- **Design choices came from the earlier X-ray work.** No X-ray protein is in the training data, but the 2.4 Å spacing, the share of empty points beside a water and the second stage's inputs and settings were chosen there ([EARLIER.md](EARLIER.md)). Nothing was tuned on Complex I beyond the two choices above.
- **Agreement with another structure is not independent** for a network trained on those structures. The density column is the independent one.
- **The second-stage control was read one-sidedly.** The rule written beforehand said a second stage trained on shuffled labels should land within 1 point of the first stage. It landed 2.4 points below (3.0 for the second-stage variant that was kept), because shuffled scores scramble the order. That shows no gain without real labels, which is what the control is for, but it is not the wording of the rule.
- **Dowser energy is an input.** The networks are not independent of Dowser. Their labels are experimental waters only, so no label was picked by Dowser's energy.
- **Positions are grid points** (0.5 Å), and 16.8% of placed waters sit 1–2.4 Å from a deposited water: near the site but not on it.

## Earlier work

Before the project was narrowed to Complex I, the networks were trained on 233 X-ray proteins. That work is in [EARLIER.md](EARLIER.md): the X-ray A/B test of the physics inputs, the negatives and spacing studies, the cross-structure and density checks, the X-ray-trained second stage, and the water lists, site table, viewer files and water wires made from those networks. The `results*/` folders other than `results_cionly/` belong to it. Trained on X-ray proteins and the four other Complex I structures, the first stage found 66.1% of deposited waters (X-ray proteins only: 63.0%; Complex I only: 64.0%).

Removed from the branch and kept in commit `eb70401`: the X-ray dataset selection, the 10 against 30 nearest atoms check, the false-water diagnostics, neighbouring waters as an input, mined negatives, the re-scoring of earlier comparisons and the HydraProt benchmark.
