# Water sites in respiratory Complex I: a neural network trained on Complex I only

Respiratory Complex I moves protons across the membrane along chains of buried water molecules. Cryo-EM models at 2.4–2.75 Å show only part of those waters. This repository trains a small neural network to say where the others sit.

- **Trained on Complex I only.** Five deposited structures are used: 8OM1 (mouse), 7R44 (bovine), 7O71 and 6YJ4 (*Y. lipolytica*), 7ZMB (*C. thermophilum*). To predict one structure the networks are trained on the other four. No other protein enters training.
- **The network** is the DowserNN one (a hidden layer of 4, softmax output) with its 70-number description of the 10 nearest atoms, plus 5 physics inputs: Dowser energy, electrostatic potential, hydrogen-bond donors, hydrogen-bond acceptors and buriedness (Model A = the 70 inputs, Model B = all 75). A second small classifier then decides which of several neighbouring high-scoring points gets the water.
- **Judged on evidence, not on a count of "false" waters.** The deposited models are incomplete, so a placed water with no deposited water beside it is not called wrong. It is checked against the structure's own cryo-EM map, which the networks never saw.
- **Runs on a new structure.** `model/` holds the same pipeline trained on all five structures; one command takes a PDB or mmCIF file to a ranked water list ([below](#run-the-model-on-a-new-complex-i-structure)).
- **New waters held against a better structure.** Of the new waters placed in bovine 7R44 (2.4 Å), 31.9% of those that can be compared have a water within 1 Å in 9SMI, the same enzyme at 2.0 Å; random cavity points 7.1–7.3% ([below](#are-the-new-waters-real-7r44-against-a-better-resolved-structure-of-the-same-enzyme)).

## Results

<!-- tables written by scripts/ci_only.py readme from results_cionly/cionly.json -->

Complex I only, each structure predicted by networks that never saw it; every row at the same number of placed waters (13,323 over the five structures).

| network | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither |
|---|---|---|---|---|---|---|
| no network: Dowser energy alone, lowest first | 61.1% | 29.8% | 44.2% | 22.3% (10%) | 20.0% (7%) | 66.2% |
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
| no network: lowest Dowser energy first | 61.1% | 29.8% | 44.2% | 22.3% (10%) | 20.0% (7%) | 66.2% |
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
| the same second stage, a second set of five refits | 71.2% | 34.3% | 51.3% | 25.2% (10%) | 22.7% (7%) | 62.4% |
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

- **Dowser energy carries most of the first stage's accuracy.** Placing waters at the lowest Dowser energy, with no network at all, finds 61.1% of the deposited internal waters. The network with the 70 inputs alone finds 45.5%, with the four physics inputs that are not Dowser energy 55.3%, with Dowser energy added 62.3%, all at the same number of placed waters. The first-stage network (labels as deposited, 62.2%) is about 1 point ahead of Dowser energy alone; cleaned labels bring it to 64.0%. More under [Dowser energy as an input](#dowser-energy-as-an-input).
- **The second stage adds about 7 points of deposited waters found** (64.0% to 71.2%), in all five structures. Map waters found rise in 4 of the five (not in 8OM1). A second, separate set of five refits finds 71.2%; 94% of the first set's waters have a water of the second set within 1 Å (73% on the same grid point), so the refits agree on the sites and differ in the grid point chosen for them. Trained on shuffled labels the second stage falls to 59.4%, about 5 points below the first stage, so the gain comes from the labels.
- **A position step after placement adds 2.8 to 3.7 points of deposited waters found and 2.3 to 3.0 of map waters over three runs** (reported run, the largest: 71.2% to 74.9%, 33.9% to 36.9%), with nothing fitted ([below](#a-position-step-after-placement)). It finds no new site: it moves waters that sat just over 1 Å from one. It is a side list: the tables above are the final list without it.
- **Complex I alone matches the X-ray-trained pipeline.** The final pipeline finds 71.2% of deposited waters and 33.9% of map waters. The earlier pipeline, with both stages trained on 233 X-ray proteins, found 70.8% and 32.9% ([EARLIER.md](EARLIER.md)); deposited waters found are higher in 3 structures and lower in 2. With X-ray proteins and the four other Complex I structures in training, the first stage alone is ahead (66.1% ± 0.3 against 64.0% ± 0.6), and with its second stage that pipeline found 71.4% and 33.5% at 13,272 placed waters.
- **New waters are supported by the map about 2.5 times as often as chance.** Of the 7,862 placed waters that are not near any deposited water, 25.1% sit on a density peak that no deposited water explains (random cavity points at the same distance from the protein: 10%). 62.7% have neither a peak nor a water in another structure. Those are unconfirmed, not shown to be wrong.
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

Every row is cut to the same number of placed waters, structure by structure (13,323 in total), so rows differ in where the waters are, not in how many there are. A row's value is that of the five-seed average; ± is the standard deviation of the five single-seed lists, each placed on its own, so the value can lie outside the single-seed range.

## The manuscript's test, rebuilt

The DNN manuscript reports about 93% yes/no accuracy on test points. That measures something else than the tables above (waters found after placement), so the two cannot be set side by side. Here the points are made the manuscript's way (SI, "Training DNN") for the five structures, and both networks are trained and tested on them ([`scripts/paper_test.py`](scripts/paper_test.py)):

- **Yes** (6,951): every deposited water at least 2.3 Å from the protein. "Protein" here is every atom of the model that is not a water: protein, lipids, cofactors.
- **No-A** (6,951): for each Yes water, the point 2.1 Å from its closest protein atom, on the line to the water.
- **No-B** (7,993): cavity points of the group's own CavitOmix files with no water among their 10 nearest atoms, 100% / 10% / 5% of the number of Yes points at ≤ 3.5 Å / 3.5–4.5 Å / > 4.5 Å from the protein.
- No : Yes = 2.15, and a Yes point weighs 2.15 in the loss. Same network (one hidden layer of 4, softmax), optimiser and seeds as everywhere else here. Except in the last two rows, the 10 neighbours of a point are never waters, as in the rest of this repository.

| network | random 20% of a structure's points: all | without the No-A points | Yes points | No points | a whole held-out structure: all | without the No-A points |
|---|---|---|---|---|---|---|
| 70 inputs, 4 hidden nodes (the manuscript's network) | 84.8% ± 0.7 | 78.9% | 86.5% | 83.9% | 84.8% ± 0.7 | 77.9% |
| 70 inputs, 8 hidden nodes instead of 4 | 84.6% ± 0.5 | 78.8% | 85.8% | 84.1% | 85.6% ± 0.4 | 79.0% |
| 70 + the four physics inputs that are not Dowser energy | 87.8% ± 0.6 | 83.8% | 87.4% | 87.9% | 88.7% ± 0.5 | 83.8% |
| 70 + Dowser energy | 88.8% ± 0.8 | 83.9% | 91.6% | 87.4% | 89.3% ± 0.1 | 84.6% |
| 75 inputs (70 + 5 physics inputs) | 90.9% ± 0.6 | 87.2% | 92.6% | 90.1% | 91.0% ± 0.1 | 87.2% |
| 70 inputs, other deposited waters among the neighbours | 88.4% ± 0.4 | 85.0% | 88.6% | 88.3% | 88.3% ± 0.4 | 83.4% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 89.0% ± 0.4 | 85.5% | 88.6% | 89.2% | 88.6% ± 0.4 | 83.9% |
| the manuscript, as reported | about 93% | – | 92% | 95% | – | – |
| every point called No | 68.3% | 53.5% | 0% | 100% | 68.3% | 53.5% |

The same points with a stronger classifier in place of the 4-node network (gradient boosting with the second stage's settings, not tuned):

| gradient boosting, inputs | random 20% of a structure's points: all | without the No-A points | a whole held-out structure: all | without the No-A points |
|---|---|---|---|---|
| 70 inputs | 90.1% ± 0.5 | 85.5% | 90.2% ± 0.0 | 85.6% |
| 75 inputs (70 + 5 physics inputs) | 92.9% ± 0.6 | 89.7% | 92.2% ± 0.1 | 88.5% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 94.8% ± 0.6 | 92.5% | 94.9% ± 0.1 | 92.6% |
| the 5 physics inputs alone | 89.3% ± 0.5 | 84.9% | 89.2% ± 0.1 | 84.6% |
| Dowser energy alone (one number) | 83.0% ± 0.4 | 75.8% | 83.4% ± 0.1 | 76.2% |

- **The physics inputs help on the manuscript's kind of test; how much depends on the classifier.** With the 4-node network they add about 6 points (84.8% to 90.9%): Dowser energy alone about 4, the four other inputs about 3. With gradient boosting the gain is about 3 points (90.1% to 92.9%), and 2 on a held-out structure (90.2% to 92.2%). So about half of the gain is the small network not getting out of the 70 inputs what a stronger classifier gets. The five physics inputs alone, without the 70, reach 89.2% on a held-out structure; Dowser energy alone, one number, 83.4%.
- **The No-A points lift every number.** They are 31.7% of the points and nearly all right (97.6–99.7%), because they sit 2.1 Å from an atom. On Yes and No-B points only the 4-node network scores 78.9% with 70 inputs and 87.2% with 75 (every point called No: 53.5%). 17.8% of the No-B points are themselves closer than 2.3 Å to an atom, mostly of a lipid or cofactor; leaving them out moves the boosting accuracies by less than 1 point.
- **A held-out structure scores the same as a random 20% only when the five structures are pooled** (84.8% and 84.8%; 90.9% and 91.0%). By structure the 70-input network moves both ways: 6YJ4 rises from 68.2% to 77.5% (its own points are the smallest training set), 7R44 falls from 82.9% to 80.7%. The mean of the five structures is 81.7% and 83.1% with 70 inputs, 89.3% and 89.5% with 75.
- **The reported 93% is not reached by the 4-node network here (84.8%, at most 89.0%), but these points can support it.** With 8 hidden nodes the network reaches 84.6%. The manuscript says known waters are "used only for computing descriptors of Yes-case water", and DowserNN's public code builds its Yes points that way. Read that way (other deposited waters among the 10 neighbours of Yes points only) the network reaches 89.0%; with them among the neighbours of No-A points too, 88.4%. Either reading can be defended. In both, a water among the neighbours gives part of the answer away, since no No-B point has one; that helps on this test but not at places where no water is known yet. Gradient boosting in the first reading reaches 94.8%. So the gap to 93% can come from the network and how it is trained as much as from the points: the group's public training script defaults to a 64-32-2 network, 30 epochs and no loss weights, not the 4 to 8 hidden nodes and the weight of 2.15 the manuscript describes, and the manuscript's own points are not public. The comparison that holds is between the rows of one table.
- **Most errors are empty cavity points close to the protein** (No-B at ≤ 3.5 Å: 70% right with 70 inputs, 81% with 75). A real water that the deposited model lacks would sit at such a point, so part of these errors may not be errors.
- **The networks of this repository, without retraining**, score 89.6% on the held-out structure's points made the manuscript's way (70 inputs: 80.0%). They were trained on other points (buried waters against random and near-miss empty points), so this is a test on a kind of point they never saw.

All rows, the split by point kind and by structure: [results_cionly/paper_test/paper_test.md](results_cionly/paper_test/paper_test.md).

## Dowser energy as an input

Dowser energy is the energy DowserPy's `placeWat` gives a water at the point, from the protein alone. Is it a good input? Three questions, each answered at the same number of placed waters (13,323) by networks that never saw the structure ([`scripts/energy_input.py`](scripts/energy_input.py)).

| list | deposited internal waters found | map waters found | new waters on a density peak (chance) | placed waters within 1 Å of an energy-alone water | rank correlation of p with Dowser energy, all points | the same, points with energy ≤ −6 only |
|---|---|---|---|---|---|---|
| Dowser energy alone, no network | 61.1% | 29.8% | 22.3% (10%) | – | – | – |
| network, 70 inputs | 45.5% | 24.5% | 15.2% (10%) | 31.6% | 0.65 | 0.06 |
| network, 70 + the four other physics inputs | 55.3% | 27.3% | 18.4% (10%) | 42.8% | 0.78 | 0.18 |
| network, 70 + Dowser energy | 62.3% | 30.3% | 21.4% (10%) | 53.4% | 0.94 | 0.40 |
| network, all 75 inputs | 62.2% | 30.9% | 21.8% (10%) | 54.2% | 0.93 | 0.38 |
| final first stage (75 inputs, final labels) | 64.0% | 32.0% | 22.6% (10%) | 56.6% | 0.88 | 0.43 |
| final list (first and second stage) | 71.2% | 33.9% | 25.1% (10%) | 63.1% | – | – |

- **Accuracy: it helps, also by evidence no network was trained on.** Adding it to the 70 inputs raises deposited waters found from 45.5% to 62.3%, map waters found from 24.5% to 30.3% and the share of new waters on a density peak from 15.2% to 21.4%. The four other physics inputs together reach 55.3%.
- **Independence: reduced, not removed.** With the energy input the network and Dowser's energy agree on which points are bad: the rank correlation over all candidate points is 0.94 (0.65 for the 70 inputs, 0.78 with the four other inputs), and 24% of the points are tied at the energy's upper limit. Among the points where a water could sit (energy ≤ −6 kcal/mol) the two orders agree much less: 0.40 (0.06 and 0.18). In waters: 54% of the 75-input network's placed waters lie within 1 Å of a water that Dowser energy alone places (32% for the 70 inputs, 43% with the four other inputs, 13% for random buried points), and it finds about 1 point more deposited waters than Dowser energy alone (62.2% against 61.1%). The final list is closer still to the energy-alone list (63%), because the second stage sees the energy too. So about half of that network's list is Dowser's own list, and a water it places is a weak second opinion on Dowser. What adds to Dowser is the cleaned labels and the second stage (61.1% to 71.2%).
- **Bias: present for map peaks at sites Dowser's energy dislikes; how much it matters is open.** Two definitions of such a site give two sizes. By the best energy within 1 Å of the water, 110 deposited internal waters (2.7%) sit above −6 kcal/mol; the 75-input network finds 36 of them and the 70-input network 40. Dowser energy alone finds none, by construction: its list ends near −7. By the energy at the grid point nearest to the water, 613 (15.1%) sit above −6, and there the energy input costs nothing (45% found with 75 inputs, 40% with 70). For map waters the first definition puts 1,357 of 4,729 (29%) at such sites, and they are found less often with the energy input: 13.4% with 70 inputs, 8.3% with 75, 4.1% in the final list. Whether those peaks are waters this test cannot say: 2.2% of them have a water in another structure, twice the 1.1% of random cavity points with the same site energy, and most of them come from three maps (7O71 744, 7ZMB 301, 8OM1 164). At the most favourable sites (≤ −15) the energy input helps most (72% of deposited waters found against 45%).
- **Agreement of an independent network with Dowser is evidence.** Of the new waters placed both by the network without the energy input and by Dowser energy alone, 25.4% sit on a density peak; of those placed by the network only, 14.4%; by energy only, 19.6%.

So: Dowser energy is worth keeping as an input for accuracy, because it makes the list better by evidence that is independent of it. It has two costs. About half of the list is then Dowser's own, so a statement that "the network confirms a Dowser water" needs a network without that input, not the 75-input one. And map peaks at sites Dowser's energy dislikes are found less often; if those peaks are waters, that is a bias. Both costs are measured with a list made without the energy input in the [next section](#a-second-list-without-dowsers-energy). The labels are experimental waters only; none was picked by Dowser's energy.

![share of waters found by site energy](results_cionly/energy/energy_bins.png)

All four tables: [results_cionly/energy/energy.md](results_cionly/energy/energy.md).

## A second list without Dowser's energy

Does the water list depend on having Dowser's energy as an input? A second list was made by networks and a second stage that never see it: the 70 inputs and the four other physics inputs, with the same candidate points, labels, settings and held-out rule ([`scripts/independent.py`](scripts/independent.py)). Both lists are cut to the same number of placed waters (13,323). What to expect (P1, C1, P2 below) was committed to the repository before the second list existed.

| list | deposited internal waters found | map waters found | new waters on a density peak (chance) | placed waters within 1 Å of an energy-alone water |
|---|---|---|---|---|
| final list (75 inputs, both stages) | 71.2% | 33.9% | 25.1% (10%) | 63.1% |
| no-energy list (70 + 4 inputs, both stages) | 69.6% | 33.6% | 24.3% (11%) | 52.8% |
| no-energy list, first stage alone | 56.5% | 28.2% | 19.2% (10%) | 44.1% |
| no-energy list, second stage trained on shuffled labels | 53.4% | 27.1% | 18.6% (10%) | 42.2% |

- **A little less accurate on deposited waters, the same on map waters.** The no-energy list finds 69.6% of deposited internal waters against 71.2%: lower in 4 of 5 structures, most in 6YJ4 (50.6% against 63.2% of its 174 deposited waters). Map waters: 33.6% against 33.9%. The no-energy list has one set of seeds and refits, so how much of the difference is training noise is not measured. Its second stage does the same job as the final list's: 56.5% to 69.6%, and 53.4% when trained on shuffled labels.
- **Nearly the same sites, often on a different grid point.** 78.6% of the final list's waters have a water of the no-energy list within 1 Å, 95.2% within 2.4 Å. For comparison, two sets of refits of the final list's own second stage agree for 93.8% and 99.1%. Only 94 of the final list's waters (0.7%) have no water of the whole no-energy list within 2.4 Å. So a water "only one list places" is mostly the same site on a neighbouring grid point, or a water below the other list's cut.
- **Most of the overlap with Dowser's own list is there without the energy input.** The no-energy list never saw Dowser's energy, and 53% of its waters lie within 1 Å of a water that Dowser energy alone places (final list: 63%).
- **New waters both lists put on the same point are more often on a density peak (P1 holds).** Both lists 27.0%, only the final list 18.6%, only the no-energy list 15.3%, in all five structures. This is largely a contrast between sites the two lists pin to the same point and sites they pin differently.
- **For the final list, a partner says no more than its own order (C1 not met).** The final list's own best-scored new waters, as many as both lists place, do better: 28.9% on a peak. At the same place in the final list's order a partner in the no-energy list adds 0.0 to 3.6 points (by quarter of the list), in 1 to 3 of 5 structures: nothing clear. The other way round it does tell something: at the same place in the no-energy list's order a partner in the final list adds 2.0 to 14.3 points, in 3 to 5 of 5 structures. The quarter table was not written down beforehand.
- **More waters found at sites Dowser's energy dislikes (P2 holds), fewer at sites it likes.** Of the 1,357 map waters at sites above −6 kcal/mol the no-energy list finds 93 and the final list 56; of the 110 deposited waters at such sites, 40 and 31. At sites at or below −12 kcal/mol it finds fewer: 674 against 721 map waters and 1,557 against 1,626 deposited waters.
- **Not two independent methods.** The lists share the candidate points, the labels, the four other physics inputs and every setting. Three choices were made earlier on these five structures with models that had the energy input: which cleaned labels to use, what the second stage is trained to tell apart, and the number of placed waters. The lists differ in the energy input only.

So the final list stays the final list. The no-energy list shows that the result does not rest on Dowser's energy: without it the pipeline places nearly the same sites, with the same accuracy on map waters and about 2 points less on deposited waters.

All tables: [results_cionly/independent/independent.md](results_cionly/independent/independent.md).

## A stronger first stage: gradient boosting

How much does the 4-node network leave unused? One thing was changed: gradient boosting stands in for the network at the first stage, with the network's training points, validation blocks and seeds, and with settings that were not tuned ([`scripts/boost1.py`](scripts/boost1.py)). Each pipeline was trained twice from scratch, with other seeds and other refits, so a row with two numbers gives a rough noise level. A difference counts as clear only if both runs of one pipeline beat both runs of the other and at least four of five structures move that way. The predictions and this rule were committed before any boosted score existed (commit `2324fde`). Every list holds 13,323 waters. The first row is a list made with no model at all.

| | deposited internal waters found | map waters found | new waters on a density peak (chance) |
|---|---|---|---|
| no model: candidate points in random order, 2.4 Å apart (3 draws) | 13.2% | 10.6% | 6.3% (7%) |
| **First stage alone** | | | |
| 4-node network, 75 inputs (two runs) | 64.0%, 64.2% | 32.0%, 31.0% | 22.6%, 21.7% (10%) |
| gradient boosting, 75 inputs (two runs) | 66.5%, 66.1% | 30.8%, 30.6% | 22.7%, 22.8% (10%) |
| 64-32 network, 75 inputs | 63.3% | 31.1% | 21.8% (11%) |
| 4-node network, 70 inputs | 47.2% | 25.6% | 16.0% (10%) |
| 64-32 network, 70 inputs | 48.3% | 26.1% | 16.7% (11%) |
| gradient boosting, 70 inputs | 63.8% | 29.8% | 21.5% (11%) |
| gradient boosting, only the 30 distance and angle numbers of the 70 | 40.1% | 22.6% | 13.9% (11%) |
| gradient boosting, only the 40 name numbers of the 70 | 38.6% | 18.1% | 12.2% (7%) |
| 4-node network, 70 + 4 inputs (no Dowser energy) | 56.5% | 28.2% | 19.2% (10%) |
| gradient boosting, 70 + 4 inputs (no Dowser energy) | 64.8% | 31.0% | 22.2% (11%) |
| **First and second stage** | | | |
| final list: 4-node network + second stage (two runs) | 71.2%, 71.0% | 33.9%, 34.6% | 25.1%, 25.2% (10%) |
| boosted list: gradient boosting + second stage (two runs) | 72.8%, 71.8% | 34.9%, 34.5% | 25.7%, 25.4% (10%) |
| boosted list, second stage trained on shuffled labels | 65.5% | 30.4% | 22.6% (10%) |
| no-energy list: 4-node network + second stage | 69.6% | 33.6% | 24.3% (11%) |
| no-energy list with gradient boosting + second stage | 71.9% | 33.4% | 24.6% (10%) |

- **The network reads less from the 70 inputs than boosting does.** From the 70 inputs alone, boosting finds 63.8% of the deposited internal waters. The 4-node network finds 47.2% and a 64-32 network 48.3%, so a wider network does not help. A list made with no model finds 13.2%; above that floor the network gets 67% of what boosting gets. These rows were trained once; the gap is far larger than any run-to-run difference measured here.
- **Neither half of the 70 inputs is enough alone.** Boosting finds 40.1% from the 30 distance and angle numbers and 38.6% from the 40 numbers that encode the neighbours' atom and residue names, against 63.8% from both. Why the network gets less out of them was open when this was run: no network had been trained on either half. The [next section](#the-neighbours-names-as-one-input-each) tests the guess made then, that the names are coded in a way a tree can read and a small network cannot. A wider network is not the answer: the 64-32 network finds only 42 waters more than the 4-node network. No prediction was made for these two rows.
- **The physics inputs matter far less to a model that reads the 70 inputs well.** They add 16.8 points to the network's first stage and 2.7 to boosting's. Without Dowser's energy, boosting finds 64.8% at the first stage (network: 56.5%) and 71.9% with the second stage (network: 69.6%; one run each). On deposited waters that is level with the final list, except in 6YJ4 (52.9% against 63.2%). On map waters (33.4%) and on new waters on a density peak (24.6%) it is below both runs of the final list.
- **First stage with all 75 inputs: about 2 points more (+89 waters), not clear by the rule.** Boosting finds 66.5% and 66.1%, the network 64.0% and 64.2%. It is higher in only 3 of 5 structures, so the prediction as written does not hold. In the other two it is lower by less than two runs of the same model differ there: 7R44 (-3.5 waters on average, runs differ by up to 15) and 6YJ4 (-1.0 waters on average, runs differ by up to 13). Part of the gain comes with the five-model average: one model alone gains +60 waters on average, the five-model lists +99. Map waters found at this stage are lower in both runs (30.8% and 30.6% against 32.0% and 31.0%), in 3 of 5 structures, so that is not clear either.
- **Whole pipeline: about 1 point more (+48 waters), clear by the rule, on thin evidence.** The boosted list finds 72.8% and 71.8%, the final list 71.2% and 71.0%: higher in 4 of 5 structures, lower in 6YJ4 (61.2% against 64.1%). The smallest of the 4 gains is 8OM1's, +7.5 waters on average, less than two runs of either pipeline differ there (10 and 25 waters). Run by run, the boosted list is higher in 4 of 5 structures in run 1 and 3 of 5 in run 2. Map waters found do not differ clearly (34.9% and 34.5% against 33.9% and 34.6%). The gap shrinks from 89 waters at the first stage to 48 after the second stage, which is itself gradient boosting on the same inputs.
- **Run-to-run differences, one pair of runs per pipeline.** Deposited waters found: 6 waters between the final pipeline's two runs, 38 between the boosted pipeline's. Map waters found: 29 and 20. Neither pipeline is the steadier one on every measure. A boosting model's seed only changes which blocks of points are held back for validation; a network's seed also changes its starting weights.
- **Mostly the same sites.** 83.9% of the final list's waters have a boosted-list water within 1 Å and 96.5% within 2.4 Å. The final pipeline against its own retraining: 90.1% and 98.3%.

By the rule set beforehand the boosted list qualifies as the new final list. It has **not** been switched: that is the group's decision. For it: about 1 point more deposited waters found, with no loss on the evidence columns. Against it: the evidence is thin. With two runs per pipeline, "both above both" alone turns up one time in six when there is no difference; the by-structure clause rests on 7.5 waters in 8OM1; and pooled, the gain is larger at the first stage, where the prediction fails, than after the second stage, where it holds. The boosted list is also shorter before the cut (15,795 waters with a first-stage p of 0.5 or more against 17,387), every later analysis of this README would have to be redone, and a boosted first stage is not a neural network, which is what the manuscript describes. The boosted list's files are in `results_cionly/waters/` (`*_boost*`).

The larger result is the first bullet: 17 points separate boosting from the network on the same 70 inputs, far beyond the noise. The reason is the coding of the atom and residue names: see the [next section](#the-neighbours-names-as-one-input-each).

**A side finding about the network: its p is overconfident.** The network ends in a softmax over two outputs and is trained with binary cross-entropy, as in the group's training script. Keras gives that loss the two raw outputs of the softmax layer as two separate yes/no outputs, so training never sees the output probability p, and the log-odds of p come out twice as large as they should be. On the networks' own validation blocks the cross-entropy of p is 0.487; with the log-odds halved it is 0.386, which is the loss training saw (0.386; mean of 25 networks). The training itself is sound: the two raw outputs mirror each other, so the loss it sees is a proper one for half the log-odds. Only the reported p is too extreme. The order of points under one network and the p ≥ 0.5 line are not affected, and averaging the five networks in log-odds instead of p moves the first-stage tally by 2 waters, so this is not the reason for the gap. Both open points were followed up [below](#the-networks-p-how-over-confident-and-would-halving-it-change-the-list): on structures the networks never saw the best factor on the log-odds is 0.55 to 0.82, not one half; a list made with the halved p is no better; and the model stored with the group's pipeline carries the mark of the same pairing. Read every p in the water lists as overconfident.

All tables: [results_cionly/boost/boost.md](results_cionly/boost/boost.md).

## The neighbours' names as one input each

Why does the 4-node network read less from the 70 inputs than boosting? In the 70 inputs each neighbour's atom name and residue name is written as the cosine and sine of its number in a list of names. Here each neighbour gets one 0 / 1 input per atom name (the 36 heavy-atom names of the 20 amino acids, and one for every other name) and one per residue name (the 20 amino acids, and one for every other), then the same three distance and angle numbers: 610 inputs holding what the 70 hold ([`scripts/names1.py`](scripts/names1.py)). Network, training points, validation blocks, seeds and second stage are unchanged, and nothing was tuned. Five predictions and the rule for switching the final list were committed before any such network existed (commit `e9e8a5c`). The two whole pipelines were each trained three times from scratch. Every list holds 13,323 waters.

| | deposited internal waters found | map waters found | new waters on a density peak (chance) |
|---|---|---|---|
| no model: candidate points in random order, 2.4 Å apart (3 draws) | 13.2% | 10.6% | 6.3% (7%) |
| **First stage, no physics inputs (one run each)** | | | |
| 4-node network, only the 30 distance and angle numbers | 38.1% | 23.1% | 14.2% (11%) |
| 4-node network, only the 40 name numbers | 25.2% | 12.7% | 7.8% (6%) |
| 4-node network, 70 inputs (present coding) | 47.2% | 25.6% | 16.0% (10%) |
| 4-node network, one input per name (610 inputs) | 61.6% | 29.2% | 20.6% (10%) |
| 64-32 network, one input per name | 62.9% | 30.4% | 21.2% (11%) |
| gradient boosting, 70 inputs | 63.8% | 29.8% | 21.5% (11%) |
| **First stage with the 5 physics inputs (three runs each)** | | | |
| present coding (first stage of the final list) | 64.0%, 64.2%, 63.8% | 32.0%, 31.0%, 31.9% | 22.6%, 21.7%, 22.4% (10%) |
| one input per name | 64.0%, 64.0%, 64.4% | 30.1%, 29.6%, 30.5% | 21.3%, 21.3%, 22.1% (10%) |
| **First and second stage (three runs each)** | | | |
| final list | 71.2%, 71.0%, 71.7% | 33.9%, 34.6%, 34.4% | 25.1%, 25.2%, 25.2% (10%) |
| new-coding list: one input per name + 5 physics inputs, then the second stage | 71.9%, 71.6%, 71.1% | 33.9%, 33.9%, 33.6% | 25.1%, 25.1%, 25.0% (10%) |
| **Lists that read less of Dowser (one run each)** | | | |
| no-energy list, present coding | 69.6% | 33.6% | 24.3% (11%) |
| no-energy list, one input per name | 71.0% | 33.0% | 24.4% (10%) |
| no-physics list: one input per name, no physics input at either stage | 70.2% | 33.4% | 24.5% (10%) |

- **The coding of the names was the reason.** From the 40 name numbers alone the network finds 25.2% of the deposited internal waters and boosting 38.6% (543 waters short); from the 30 distance and angle numbers alone 38.1% and 40.1% (81 short). With one input per name the same 4-node network finds 61.6% where it found 47.2%: +14.3 points, +580 waters, more in every structure and far beyond any run-to-run difference seen here. Above the no-model floor (13.2%) it now gets 96% of what boosting gets from the 70 inputs (before: 67%). Map waters found rise from 25.6% to 29.2%, new waters on a density peak from 16.0% to 20.6%. The gain is the coding and not the size: a 64-32 network with the present coding finds 48.3%. So for a network without physics inputs, which is what the manuscript describes, the new coding is the better network. One run each.
- **A network that reads the names needs the physics inputs far less.** They add 2.4 points with the new coding and 16.8 with the present one. The new coding with no physics input (61.6%) comes within 2.2 points of the present first stage with all five (64.0%, 64.2%, 63.8%).
- **With the physics inputs the new coding gains nothing at the first stage.** Deposited waters found are level (64.0%, 64.0%, 64.4% against 64.0%, 64.2%, 63.8%; the runs overlap), and map waters found are lower in all three runs (1,423 / 1,401 / 1,441 against 1,513 / 1,464 / 1,509 waters).
- **Whole pipeline: no gain, and the final list stays.** The new-coding list finds 71.9%, 71.6%, 71.1% of the deposited waters, the final list 71.2%, 71.0%, 71.7%: the runs overlap, the mean difference is +9.7 waters, and two runs of one pipeline differ by up to 32. On map waters the new-coding list is below the final list in all three runs (1,602 / 1,604 / 1,588 against 1,605 / 1,634 / 1,629), though the nearest two runs are 1 water apart. Both predictions for the whole pipeline fail, so by the rule set beforehand the final list is not changed. One reading, not tested: the second stage is gradient boosting on the raw inputs and already reads what the first stage's coding hid.
- **Lists that read less of Dowser: more deposited waters with the new coding, not more map waters (one run each).** Without Dowser's energy the list finds 71.0% of the deposited waters with the new coding against 69.6% with the present one (+60 waters; two runs of one pipeline differ by up to 38), with map waters at 33.0% against 33.6%. A list with no physics input at either stage finds 70.2%, 33.4% of the map waters and has 24.5% of its new waters on a density peak: below every run of the final list on all three. No prediction was made for these rows.
- **Where the new coding is worse: next to atoms whose names are not on its lists.** Lipids, cofactors, detergents, ions, modified residues and the chain-end oxygen all get the same input. 8.3% of the candidate points have such a neighbour, and 190 deposited waters and 489 map waters sit at such points. There the new-coding list finds 122 / 114 / 119 deposited waters against the final list's 135 / 131 / 138, lower in all three runs; away from such atoms it finds 2,790 / 2,786 / 2,761 against 2,748 / 2,746 / 2,765 (the runs overlap). The first stage with physics inputs shows the same (106 / 103 / 100 against 107 / 110 / 107 deposited, 81 / 75 / 80 against 95 / 96 / 89 map waters). These include the waters beside the cofactors and lipids. Without physics inputs the new coding finds more deposited waters there too (104 against 85) but no more map waters (84 against 86).
- **The two lists differ more than a retraining does.** 81.9% of the final list's waters have a new-coding water within 1 Å; against its own retraining the final pipeline has 90.1%.
- **What the three runs can and cannot show.** Run k of both pipelines starts from the same seeds, so the runs are pairs and not independent draws: by run the new-coding list finds +29, +23, -23 deposited waters and -3, -30, -41 map waters against the final list. With runs 1 and 2 alone it is above the final list on deposited waters in both runs, but beyond the run-to-run difference in only 2 of 5 structures, which by the rule would be "higher on weak evidence" and not proposed either. Run 3 holds seed 1042, whose networks never give a p above 0.995 (present coding) and 0.972 (new coding) where every other seed reaches 0.9996 or more; whether that is why run 3 differs was not tested.
- **The new networks fit their training points sooner.** With 610 inputs the best validation loss comes after 12 epochs on average (with the 70 inputs: 55), with a wider gap between training and validation loss (0.351 and 0.395 against 0.470 and 0.491). Early stopping on the validation blocks is the only guard, as before.

All tables: [results_cionly/names/names.md](results_cionly/names/names.md).

## A position step after placement

Where does the final list lose deposited waters? Of the 1,167 it misses, 1,036 have a p ≥ 0.5 point within 1 Å and a placed water 1 to 2.4 Å away: the site is found and the water is put beside it. The first stage misses only 81 sites. So position is where there is most to gain, and the first stage can add 2.0% at most.

The step moves each placed water to the centre of the p ≥ 0.5 points around it, and keeps it 2.4 Å from every atom and every other water ([`scripts/recentre.py`](scripts/recentre.py)). It fits nothing and reads no water or map of the structure it moves; the sites and their order stay as they are. Its one setting is chosen among nine on the other four structures. The rule was committed before any result chosen that way (commit `3720ea0`). A first look at the nine settings on all five structures, on deposited waters alone, came before the rule; its best setting is the one the nested choice picks.

| | deposited internal waters found | map waters found | new waters on a density peak |
|---|---|---|---|
| final list, reported run | 71.2% (2,883) | 33.9% (1,605) | 25.1% |
| **after the step**, reported run | 74.9% (3,033) | 36.9% (1,747) | 27.1% |
| final list, second run | 71.0% (2,877) | 34.6% (1,634) | 25.2% |
| **after the step**, second run | 73.9% (2,992) | 36.8% (1,742) | 26.6% |
| final list, third run | 71.7% (2,903) | 34.4% (1,629) | 25.2% |
| **after the step**, third run | 74.6% (3,021) | 37.1% (1,755) | 26.9% |

- **The gain holds in all five structures and in all three runs.** One point of both sets together is 88 waters; the runs gain 292, 223, 244, so the reported run is the largest. Each of the nine settings used alone on every structure gains 155 to 292. Three runs of the final list differ by up to 26 deposited and 29 map waters.
- **The change is small and finds no new site.** The median distance from a deposited water to its placed water falls from 0.676 to 0.614 Å. At the 1 Å match radius 201 deposited waters are gained and 51 lost. The gain holds at every radius from 0.5 to 1.5 Å (+210 to +54 deposited waters). 100 deposited waters have no placed water within 2.4 Å before and 97 after.
- **A better structure of the same enzyme agrees, weakly.** Of the new waters of 7R44's whole list, 31.9% had a 9SMI water within 1 Å before the step and 33.4% after. On the same 2,179 waters: 57 gained, 23 lost.
- **Most of the gain needs no score values.** Moving a water to the centre of all cavity points around it, with no model, gains 183 of the 292 waters. With every p ≥ 0.5 point weighted alike the step gains 246; with the scores shuffled among those points, 224 to 251 over 5 draws. A water sits near the middle of the free space; the placement tends to pick a point at its edge.
- **A learned position adds nothing to the centre.** Gradient boosting was trained to predict a point's distance to the nearest water from the second stage's inputs. Weighting the centre by it gains 297; with shuffled distances 288. Repeating the step gains 311. Neither is more than 1 point above the plain step.
- **Position has room left.** Where the same enzyme was solved twice (7R44 and 9SMI), the two experimental models agree within 1 Å on 96.7% of the waters they share within 2.4 Å. 7R44's list agrees with 7R44's waters on 82.7% before the step and 85.9% after. Over all pairs of the five structures, mostly different species, the share is 68.4%; that pooled number is no ceiling.
- **Two structures outside the five gain too.** The stored model's lists, moved with the setting fixed on the five, find 349 → 362 of 437 deposited internal waters (7Z7V) and 1,185 → 1,229 of 1,718 deposited internal waters (9SMI). Neither had a part in the rule or the setting; they were counted after the result on the five was known. `python scripts/predict.py NEW.pdb --recentre` runs the step on a new structure and writes both positions.
- **Reviewed once.** One independent review read the first version of this result (commit `ed34597`). The text above holds its corrections and was not reviewed again; nor were the outside structures and the `--recentre` option.
- **What is still missed, and a placement that did not help.** Of the 1,017 deposited internal waters missed after the step, 527 have two or more placed waters within 2.4 Å of the site. Centring each water while the list is placed, so that a region is closed from its middle, changes deposited plus map waters found by +15, +20, +13 in the three runs, where the rule asks for 88, and leaves that class as large as it was (527 and 531 in the reported run): not kept. The lowest found rate is at waters with no N or O atom of the model within 3.5 Å: 27.3% to 29.2% of the deposited ones (216 waters, 194 with another deposited water within 3.5 Å) and 14.1% to 14.9% of the map waters (892, some of which may not be waters), against 76.5% to 77.5% and 47.5% to 47.9% for waters with one. Each point is scored against the model's atoms alone. One independent review recounted the first version with its own code; the corrected text and the counts added for it were not reviewed again ([`scripts/misses.py`](scripts/misses.py), [results_cionly/misses/misses.md](results_cionly/misses/misses.md)).
- **A bundle of inputs about neighbouring waters did not help the second stage.** The second stage scores a point from what lies within 2.4 Å of it; a hydrogen-bonded water is farther. It was given eleven more inputs per point, tested together: the waters a first pass (p alone) placed around it, out to 5 Å, and the N and O atoms near it. Deposited plus map waters found change by -30, -23, -56 as placed and -14, -27, -45 after the step in the three runs, where the rule asks for +88. The same inputs with their rows shuffled change it by +43, -29, -38 and +20, -34, -22. The waters it was built for, those with no N or O atom near, change by +4, +3, +1 as placed: not kept. The rule counts within 1 Å; within 0.5 Å the new list finds fewer waters in every run (-96 to -5), and the largest gain at any radius from 0.5 to 1.5 Å is +59. Retraining the first stage with first-pass waters in its descriptor was to follow only if this test moved that class by 30, and was not run. One independent review recounted the first version's counts; none differed ([`scripts/neighbours.py`](scripts/neighbours.py), [results_cionly/neighbours/neighbours.md](results_cionly/neighbours/neighbours.md)).
- **More Complex I structures in training help the first pass, not the final list.** As a side test the networks also trained on 29 further Complex I structures of the PDB (cryo-EM, 2.6 Å or better), none of the held-out structure's taxonomic family. The first pass finds +154, +210, +171 more deposited plus map waters in the three runs. The full list finds +36, +55, +8 as placed and 0, +64, +17 after the step, where the rule asks for +88: not kept. The 8 structures of other species alone gain +61 in the first pass; the same points with shuffled labels lose 1,725. The second stage already recovers most of what better networks find. No independent recount was run ([`scripts/more_structures.py`](scripts/more_structures.py), [results_cionly/more_structures/more_structures.md](results_cionly/more_structures/more_structures.md)).
- **One list from five pipelines finds more (a candidate, not the final list).** Waters are placed on the mean score of five separately trained pipelines: the final networks, gradient boosting, and networks, boosting and randomised trees trained with the extra Complex I structures. In two runs the list finds 74.1% and 74.4% of deposited internal waters (final list 71.2% and 71.0%) and 35.3% and 35.2% of map waters (33.9% and 34.6%); with the position step 76.9% and 77.1% and 37.9% and 38.0% (74.9% and 74.5% and 36.9% and 37.1%). Both sets together rise by +183, +167 as placed and +125, +149 after the step, where the rule asks for +88; no member alone reaches the mix, and three runs of the same networks averaged add +4. Without the members trained on extra structures the mix adds +101, +66 as placed and +68, +68 after the step. Most of the gain is waters placed closer to sites the final list already reaches loosely: at 1.5 Å the mix adds +65, +62, +73, +85. An independent recount rebuilt the list from the members' stored files and counted it again: the same 13,323 waters and the same numbers. Three of the five members saw structures outside the five: whether it becomes the final list is the owner's decision. `predict_mix.py` runs it on a new structure ([below](#the-mix-of-five-on-a-new-structure-a-candidate)) ([`scripts/mix.py`](scripts/mix.py), [results_cionly/mix/mix.md](results_cionly/mix/mix.md), list: [`mix_waters.csv`](results_cionly/mix/mix_waters.csv)).
- **The final list is not replaced.** The list after the step is a side file, [`results_cionly/recentre/recentre_waters.csv`](results_cionly/recentre/recentre_waters.csv). Whether it becomes the final list is the owner's decision.

All tables: [results_cionly/recentre/recentre.md](results_cionly/recentre/recentre.md).

## How it works

1. **Candidate points.** A 0.5 Å grid is laid over the structure. A candidate is a buried grid point (more than 3.5 Å below the surface) at least 2.4 Å from every atom.
2. **Inputs.** Each point gets 75 numbers: the 70-number descriptor of its 10 nearest atoms and the 5 physics inputs.
3. **First stage.** Five networks (five seeds), trained on the other four structures, each give the point a probability of being a water; the five are averaged to p.
4. **Second stage.** For the points with p ≥ 0.5, a gradient-boosting classifier gives a second score q. It sees the 75 inputs and how p and the Dowser energy vary within 2.4 Å of the point, and it is trained on Complex I only.
5. **Placement.** Waters are placed in the order of q × p, each at least 2.4 Å from those already placed.
6. **Evidence.** Each placed water is put in a class: on a deposited water, beside one (1–2.4 Å: a position miss), new on a density peak, new where another structure has a water, or new with neither.

**One example.** 6YJ4 has only 174 buried waters in its deposited model. Networks trained on the other four structures place 3,623 waters in it. Among the first 2,733, 110 of the 174 deposited waters are found (63.2%) and 2,400 waters are new. Of the new ones, 672 (28.0%) sit on a peak of 6YJ4's own map that its model leaves unexplained, against 10% for random cavity points. The water ranked 2 is one of them: p = 0.999, 2.7 Å from atom N of ALA151 in chain B. The deposited model has no water within 5.7 Å, the map has an unexplained peak there, and all four other structures model a water at that place.

## The water list

`results_cionly/waters/` holds the final list, the no-energy list and the boosted list: every structure's waters placed by models that never saw that structure.

| File | Content |
|---|---|
| `<ID>_waters.pdb` | The placed waters in the frame of the deposited model, chain `w`. Residue number = rank, occupancy = p, B-factor = class (0 deposited, 10 beside, 20 new on a density peak, 30 new where another structure has a water, 40 new with neither). |
| `complex1_waters.csv` | One row per water: structure, rank, p, order score (q × p), coordinates, class, density peak (1 = an unexplained peak within 1 Å), which other structures model a water there, distance to the nearest deposited water and atom, nearest residue. Last two columns: `no_energy_rank`, the rank of the no-energy list's water within 1 Å (empty: none that close), and `no_energy_dist`, the distance to that list's nearest water (1–2.4 Å: the same site on another grid point). |
| `waters.json` | Counts per structure and class. |
| `<ID>_waters_no_energy.pdb`, `complex1_waters_no_energy.csv`, `waters_no_energy.json` | The same for the no-energy list ([above](#a-second-list-without-dowsers-energy)); its last two columns are `final_rank` and `final_dist`. |
| `<ID>_waters_boost.pdb`, `complex1_waters_boost.csv`, `waters_boost.json` | The same for the boosted list ([above](#a-stronger-first-stage-gradient-boosting)): 15,795 waters, with `final_rank` and `final_dist`. Not the final list. |

The final list holds every water placed at p ≥ 0.5 (17,387 over the five structures). Rank orders them; a shorter list is the top of this one. Positions are 0.5 Å grid points, not refined coordinates. The tables of this README use the first 13,323 waters of each list (8OM1 2,706, 7O71 2,730, 7R44 2,516, 7ZMB 2,638, 6YJ4 2,733); the partner columns cover the whole lists (13,863 waters have a partner within 1 Å).

## Sites, viewer files and water wires from the final list

The final list has one row per water and structure. Three scripts read it across the five structures: which waters are the same place, which new places two or more structures agree on, and what a water there would link. They were written for the earlier X-ray-trained list ([EARLIER.md](EARLIER.md)); `scripts/ci_sites.py` writes the final list in the layout they read. New files only: the earlier folders are unchanged.

| Folder | Content |
|---|---|
| [`results_cionly/sites_list/`](results_cionly/sites_list/list.md) | How the list the three scripts read ties to the published one, and its tiers. |
| [`results_cionly/sites/`](results_cionly/sites/sites.md) | Every placed and deposited water grouped into sites: waters of different structures within 1 Å after a local fit. `complex1_sites.csv` has one row per site. |
| [`results_cionly/candidates/`](results_cionly/candidates/candidates.md) | The new sites that two or more structures place, as `<ID>_candidates.pdb` and a PyMOL script per structure. |
| [`results_cionly/wires/`](results_cionly/wires/wires.md) | What each candidate water would link in the hydrogen-bond network of its structure (titratable side chains and deposited waters, 3.5 Å). |

| | Final list | Same points, random order (3 draws) |
|---|---|---|
| Placed waters | 17,387 | 17,976–18,034 |
| Sites | 13,369 | 15,288–15,386 |
| Another structure places a water within 1 Å, % of the waters that can be compared | 60.4 | 47.7 |
| ... tier A (the first 1,972 waters by score) | 88.0 | 47.6 |
| ... tier D (the last 5,185) | 43.4 | 47.6 |
| New sites placed in two or more structures | 1,371 | 1,164–1,226 |
| ... in three or more | 317 | 259–273 |
| Sites without a deposited water, placed in two or more (the loosest definition of new) | 1,874 | 1,866–1,909 |

Random order: in all five structures the same points (the first stage's points with p ≥ 0.5, 2.4 Å apart) placed in a random order. It is the level the first stage's choice of points reaches before any ordering, so it is a floor for the order, not for the shape of the cavities; random cavity points chosen without the networks agree at 20.3%. A new site has no deposited water in it and no placed water within 2.4 Å of a deposited water of its structure. Tiers are parts of the list's order, not probabilities.

| Candidate waters (in the 1,371 new sites that two or more structures place) | n | Carbon within 3 Å, % | On a density peak, % | Random cavity points, % | Would join two or more groups, % | Random points with the same surroundings, % |
|---|---|---|---|---|---|---|
| the water itself tier A or B | 766 | 4.8 | 29.2 | 9.4 | 10.6 | 12.1 (10.4–14.1) |
| the water itself tier C or D | 2,439 | 38.9 | 11.3 | 10.0 | 5.5 | 7.9 (7.1–8.6) |
| all | 3,205 | 30.8 | 15.6 | 9.8 | 6.7 | 8.9 (8.2–9.7) |
| deposited waters inside a cavity | 4,050 | 1.8 | | | 29.0 | |

Would join: the water, tested alone, lies within 3.5 Å of two or more parts of the network that the deposited model leaves apart. For a deposited water: taken out and tested at its own position. The models have no hydrogens, so a link is a distance.

- **Structures agree on new sites more often than the same points in a random order, by a small margin.** 1,371 new sites are placed in two or more structures, against 1,164–1,226 for the random-order lists (12–18% more). That it would lie above all three draws was written down before the run; a list no better than a random order would also lie above all three 1 time in 4, so this is weak support. By the loosest definition of a new site the list is inside the random range (1,874 against 1,866–1,909).
- **The agreement sits at the top of the list.** In tier A another structure places a water within 1 Å for 88.0% of the waters, in tier D for 43.4%, which is below the random order (47.6%). The 4,475 new waters of tier D are on a density peak in 7.5% of cases (random cavity points: 9.5%) and another structure models a water there for 4.0% (4.4%): the new waters at the end of the list have no support beyond chance.
- **Among the candidates, the tier A and B waters are the ones to look at.** 766 of the 3,205 candidate waters are tier A or B themselves: 4.8% have a carbon within 3 Å and 29.2% sit on a density peak (random cavity points: 9.4%). The 2,439 tier C and D ones have a carbon within 3 Å in 38.9% of cases, which a deposited water almost never has (1.8%), and their density peaks are at the level of random points (11.3% against 10.0%). In the PDB files the chain letter describes the site (t and u: some structure has a tier A or B water there); each water's own tier is in `candidate_waters.csv`.
- **A water that would link parts of the network is not evidence that the water is there.** 214 of 3,205 candidates (6.7%) would join two or more groups; random cavity points with the same surroundings do at 8.9% (8.2–9.7), so the candidates join less often, not more. In the membrane-arm core (ND1–ND6, ND4L): 38 of 1,162 (3.3%) against 6.2% (5.2–7.5). 68 joins hold under four stricter tests (same-surroundings points: 87, 71–100). 21 candidates in the membrane-arm core would join titratable residues, 3 of them firmly; `wires.md` lists them.
- **The grid adds false joins.** Real waters tested at the list's 0.5 Å grid point instead of their deposited position: of those that do not join at the deposited position, 4.1% join at the grid point. If the candidates err the same way, about 40% of their joins would be joins at the true position, and none in the membrane-arm core, where their rate (3.3%) is below that 4.1%. For the candidates no true position is known, so this is an estimate.
- **Deposited waters over the whole list.** Of the 4,050 deposited waters inside a cavity, the list of 17,387 has a water within 1 Å of 2,938 (72.5%; the first-stage order: 66.8%; the same points in a random order: 47.2–47.9%), 1–2.4 Å from 1,068 and none within 2.4 Å of 44 (1.1%). The tables above this section count the first 13,323 waters.
- **Where the list read here differs from the published one.** The waters, ranks, p and scores are the same in all 17,387 rows. Two columns follow the three scripts' older rules: a deposited water's own density peak counts as a peak (2,967 waters), and "another structure models a water here" is asked by carrying the water into that structure instead of that structure's waters here. The two answers differ for 250 waters, and 106 new waters (0.6%) have another class than in `results_cionly/waters/`, so the classes of the two lists do not agree in every row. Measured cause for those 106: 31 within 0.25 Å of the 1 Å limit, 29 no fit or no room in the other structure, 39 no water of the other structure carried to within 2.4 Å, 7 other ([`class_differences.csv`](results_cionly/sites_list/class_differences.csv)). Neither rule was tested against the other.
- **Limits.** A site is a group at the 1 Å scale, and positions are grid points. Whether agreement with other structures raises the chance of a density peak rests on 6YJ4: at equal score and region the gain is +4.4 points (+2.4 to +6.3) with it and +1.5 (-0.7 to +3.8) without; the same test against the random-order lists of the other structures gives +1.3 to +2.2. The random points of the wires table were not scored by the networks. The number of candidates with a carbon within 3 Å is 986 in `candidates.md` and in the table above, and 984 in `wires.md`: 2 waters lie 3.0003 and 3.0005 Å from a carbon, and `candidates.md` reads its table's distance, printed as 3.000, where `wires.md` measures from the position. Of the 320,500 places of the same-surroundings random points (3,205 candidates × 100 draws), 15 stayed empty (14 in 8OM1, 1 in 7O71): in 8OM1 one candidate's kind of place has a single free cavity point, which the 2.4 Å spacing rule blocks in some draws. Not made for this list: the PyMOL figures, and a match of the ND4, ND5 and ND6 chains across lineages by name (the sequence match leaves some of them without a partner, listed in `wires.md`).

## Run the model on a new Complex I structure

`model/` holds the final pipeline trained on all five structures. One command takes a structure file (PDB or mmCIF) and writes a ranked water list:

```bash
DOWSER_DIR=/path/to/DowserPy/bin/dowser python scripts/predict.py NEW.pdb --out out_dir
```

| File | Content |
|---|---|
| `<name>_waters.csv` | One row per placed water, best first: rank, tier, p, q, order score (q × p), coordinates, nearest residue and its distance, and `unknown_names` (how many of the 10 nearest atoms have a name the model never saw). Where the file has waters of its own: the distance to the nearest one and a class (deposited: within 1 Å; beside: 1–2.4 Å; new). |
| `<name>_waters.pdb` | The same waters in the frame of the input file, in a chain of their own. Residue number = rank, occupancy = p, B-factor = tier (10 A, 20 B, 30 C, 40 D). |
| `<name>_waters_recentred.pdb` (only with `--recentre`) | The waters after the [position step](#a-position-step-after-placement). The CSV then also holds `x_moved`, `y_moved`, `z_moved` and `moved`. Off by default; the files above do not change with it. |
| `<name>_summary.json` | Counts, settings, names the model never saw. |

The cavity grid and the inputs of the two structures below took 6 and 13 minutes on 4 CPUs; they are kept, and a second run on the same file took under half a minute. It needs DowserPy's `bin/dowser` and pdb2pqr, as the training features did, and numpy, scipy, scikit-learn and matplotlib (its helper modules import the last two), with gemmi for an mmCIF file. TensorFlow is not needed. A tier is a part of the order, cut at the scores where the published list's tiers end; it is not a probability.

**What the model is.** The pipeline of the final list with nothing held out: five networks trained on all five structures, and the second stage (1,500 trees in 5 refits) fitted on the 417,927 points with p ≥ 0.5 of the five structures, each structure scored by the networks that never saw it. Both are stored as plain arrays (1.2 MB) that `predict.py` reads with numpy, so running it needs neither TensorFlow nor a pickled model; the tree walker gives scikit-learn's q on every one of those rows. At every start the files are tested against outputs stored with them. The waters of the input file are never used for placing.

**Tried on two structures outside the five.** The model cannot be tested on the structures it was trained on. Two entries of the PDB were chosen by a rule fixed before any run (cryo-EM Complex I, 2.5 Å or better, 800 waters or more): the best-resolved one outside the five, and the best-resolved one of a lineage with no structure in training. Their own waters are used for counting only ([`results_cionly/model5/outside.md`](results_cionly/model5/outside.md)).

| | 9SMI (bovine, 2.0 Å) | 7Z7V (*E. coli*, 2.3 Å) |
|---|---|---|
| Deposited waters, of them in a cavity (K) | 3,797, 1,718 | 1,297, 437 |
| Waters placed | 3,270 | 1,413 |
| Deposited cavity waters found within 1 Å, whole list, % | 69.0 | 79.9 |
| ... the same points in a random order (3 draws) | 43.0–44.6 | 50.3–54.0 |
| ... random cavity points (3 draws) | 14.6–15.3 | 11.7–15.1 |
| Found in the first K placed, % | 59.0 | 54.5 |
| ... first stage alone | 51.3 | 46.5 |
| ... the same points in a random order | 26.1–28.8 | 20.8–22.2 |
| ... random cavity points | 8.5–8.6 | 4.3–5.5 |
| Tier A waters on a deposited water, % | 83.4 (398 of 477) | 72.2 (179 of 248) |
| ... the same ranks of the random orders | 27.5–31.7 | 21.4–25.0 |
| All deposited waters with a placed water within 1 Å, % | 34.1 (1,295 of 3,797) | 31.7 (411 of 1,297) |
| ... the same points in a random order | 21.4–22.1 | 19.5–22.2 |
| ... random cavity points | 7.0–7.6 | 5.0–5.6 |
| Placed 1–2.4 Å from a deposited water | 861 of 3,270 | 239 of 1,413 |
| Placed more than 2.4 Å from every deposited water (new) | 1,114 | 763 |

- **9SMI is not a new protein.** It is the bovine enzyme, and bovine 7R44 is a training structure. 7Z7V is the one from a lineage the networks never saw.
- **What the percentages are of.** "Found" counts the deposited waters in a cavity, the places the grid covers. Of all deposited waters, surface ones included, 34.1% (9SMI) and 31.7% (7Z7V) have a placed water within 1 Å.
- **A placed water 1–2.4 Å from a deposited water is not a new water.** It cannot be there together with the deposited one: it is that water placed off its position, or a wrong one.
- **Written down before the runs.** (1) The model finds more deposited cavity waters than each random order: on 9SMI this holds for the whole list and holds for the first K; on 7Z7V it holds for the whole list and holds for the first K. (2) On 9SMI the second stage's order finds at least as many as the first stage's in the first K: holds. (3) On 7Z7V the margin over the random order is smaller than on 9SMI. How to measure the margin was not written down, so two readings were taken, the difference in points and the ratio, each against the best random order: whole list not decided (the two readings disagree) (+25.9 against +24.3 points, ratio 1.48 against 1.54); first K does not hold (+32.3 against +30.2, 2.45 against 2.05). With 3 draws a list no better than a random order would lie above all of them 1 time in 4, so the sizes carry the result, not the words.
- **The last tiers are worse than no order.** Tiers below the same ranks of every random order: D on 9SMI, C and D on 7Z7V. An order that takes the likeliest points first leaves the least likely for last.
- **Names that none of the training structures has** (a ligand or lipid of the new structure). Each placed water with such an atom among its 10 nearest is flagged in the column `unknown_names`. 9SMI: atom names CH3 (3 atoms), O25 (1 atom), O26 (1 atom); residue names ACE (9 atoms), ARO (12 atoms), CHD (29 atoms), NAI (44 atoms); 27 placed waters flagged. 7Z7V: atom names C01 (1 atom), C02 (1 atom), C03 (1 atom), C04 (1 atom), C05 (1 atom); residue names C14 (14 atoms), CA (1 atom), LFA (60 atoms), NAI (44 atoms); 14 placed waters flagged. The flag marks them; it does not repair them. The five structures hold 362 atom names and 49 residue names.
- **What the input file must be.** A PDB or mmCIF file with the element column filled; hydrogens and waters are ignored. The tools behind the inputs read PDB format, so the file may hold at most 62 chains and 99,999 atoms without hydrogens and waters: the command stops with a message otherwise. Chain names of more than one character are kept in the list.
- **Not tested here:** the new waters. No map was read for the two structures, so nothing says which of their new waters are real.

### The mix of five on a new structure (a candidate)

`model_mix/` holds the [mix of five pipelines](#a-position-step-after-placement) with nothing held out (11 MB; its first member is the model of `model/`). It is a candidate, not the published model:

```bash
DOWSER_DIR=/path/to/DowserPy/bin/dowser python scripts/predict_mix.py NEW.pdb --out out_dir
```

It writes `<name>_mix_waters.csv`, `<name>_mix_waters.pdb` and `<name>_mix_summary.json`, and with `--recentre` the positions after the position step. `score` is the mean over the five members of q × p (0 for a member whose p is below 0.5 there); `members` says how many of the five have p ≥ 0.5 at the point. It reads the cavity grid `predict.py` makes (either script reads the other's), needs no TensorFlow and no scikit-learn, and took under four minutes on 9SMI once the grid was there.

- **What is stored.** Each member trained with nothing held out, as plain arrays: its first stage (five seeds) and a second stage of its own, fitted on the five structures with each scored by the member's first stage that never saw it. Three members were trained with the 29 extra Complex I structures.
- **The tree member is smaller than in `mix.py`.** 200 trees a seed with 3 points a leaf would take about 100 MB; the stored one has 40 trees a seed with 10 points a leaf (1.2 million nodes). The setting was picked for size and then counted once, each structure held out in turn: the mix with it finds 2,989 deposited and 1,673 map waters as placed (+174 on the final list; `mix.py`'s mix +183) and 3,104 and 1,795 after the position step (+119; +125). It passes the rule both ways. The difference from `mix.py`'s mix is inside run-to-run noise (about 40).
- **Tiers.** The cut-offs give the published list's tier sizes on the leave-one-out mix of the five structures. A tier is a part of the order, not a probability, and the mix's scores are not on the published list's scale.
- **On 9SMI** (bovine, 2.0 Å, not in training). Of its 1,718 cavity waters, the first 1,718 placed find 1,050 against 1,013 for the model of `model/`; the first 3,270 find 1,243 against 1,185; after the position step 1,075 against 1,048 and 1,276 against 1,229 ([`outside_9SMI.json`](results_cionly/mix_model/outside_9SMI.json)). **This is not a clean test:** 22 of the extras are bovine or ovine, and two of them (9SMF, 9SMG) are other states from the study 9SMI comes from. 7Z7V, the other outside structure above, is one of the extras, so it tests nothing here.
- **Limits.** Nothing is held out, so the stored mix has no test among the five; the leave-one-out counts above stand in for it. No structure of a lineage unseen by every member was run. Three of the five members saw structures outside the group's five: whether such a list may be used is the owner's decision. One count on one structure decides nothing about the final list.

## Are the new waters real? 7R44 against a better-resolved structure of the same enzyme

Most placed waters are new: no deposited water lies within 2.4 Å. The structure's own map supports about a quarter of them. A second kind of evidence is a better-resolved structure of the same enzyme. 7R44 is bovine Complex I at 2.40 Å with 905 deposited waters; 9SMI is bovine Complex I at 2.01 Å with 3,797. No training, label or evidence step read 9SMI, and 7R44's list was placed by networks that never saw 7R44. Each point of 7R44 is carried into 9SMI by fitting the C-alpha atoms around it (`scripts/xstruct.py`, settings unchanged); percentages are of the points that can be compared. Full page: [`results_cionly/missed/missed.md`](results_cionly/missed/missed.md).

| points of 7R44 | n | comparable in 9SMI | a 9SMI water within 1 Å, % | one 1–2.4 Å away, % | none within 2.4 Å, % |
|---|---|---|---|---|---|
| deposited internal waters (what a known water scores) | 535 | 522 | 95.4 (498) | 3.3 | 1.3 |
| **new waters of the list** | 2,366 | 2,204 | 31.9 (704) | 26.8 | 41.3 |
| new waters of the first stage alone | 2,377 | 2,218 | 29.0 (644) | 29.4 | 41.6 |
| new waters placed by walking the same p ≥ 0.5 points in a random order (3 draws) | 2,399–2,444 | 2,239–2,294 | 20.6–21.5 (462–486) | 38.9–39.7 | 39.5–40.4 |
| random new cavity points (3 draws) | 2,643–2,674 | 2,453–2,497 | 7.1–7.3 (175–178) | 29.2–30.1 | 62.8–63.7 |
| random new cavity points as far from the cavity wall as the list's new waters (3 draws) | 2,355–2,366 | 2,171–2,201 | 11.2–12.1 (244–266) | 38.3–39.7 | 48.9–49.7 |

| new waters of the list | n | comparable | a 9SMI water within 1 Å |
|---|---|---|---|
| tier A | 172 | 165 | 72.7% (120 of 165) |
| tier B | 646 | 615 | 54.1% (333 of 615) |
| tier C | 734 | 673 | 30.3% (204 of 673) |
| tier D | 814 | 751 | 6.3% (47 of 751) |
| evidence before: a peak in the own map and a water in another structure | 255 | 243 | 82.3% (200 of 243) |
| evidence before: a peak in the own map only | 242 | 228 | 48.2% (110 of 228) |
| evidence before: a water in another structure only | 315 | 296 | 49.0% (145 of 296) |
| evidence before: neither | 1,554 | 1,437 | 17.3% (249 of 1,437) |

- **Tier D, 34% of the new waters, is no better than random points.** It (814 of the 2,366) scores 6.3%, below every draw of random cavity points (7.1–7.3%). Tier A scores 72.7%.
- **What the list adds.** 455 of the 704 new waters seen in 9SMI already had a density peak or a water in another structure; 249 had neither. Those are the ones nothing but the list pointed to: 17.3% of the new waters with no evidence, against 3.4–3.9% of random cavity points with no evidence and 11.1–11.9% for the random order. For comparison, the evidence itself, counted the same way: free peaks of 7R44's map 64.5%, the waters of 8OM1 carried into 7R44 62.9%; the list's tiers A and B together 58.1%.
- **What the second stage adds.** Among the first 165 comparable new waters, 72.7% are in 9SMI in the list's order and 55.2% in the first stage's.
- **The random order is a floor for position only.** The list, the first stage's list and the random orders fill the same patches of p ≥ 0.5 points. Within 2.4 Å of a 9SMI water lie 58.7% of the list's new waters and 59.6–60.5% of the random orders': the list's lead is where inside a patch the water is put. Whether a patch holds a water at all is what the random cavity points test.
- **The other way round.** 1,142 waters of 9SMI lie in a cavity of 7R44 where 7R44's model has no water within 2.4 Å. The list has a placed water within 1 Å of 684 (59.9%); the first stage alone 633 (55.4%); the random orders 447–472 (39.1–41.3%); random cavity points 172–190 (15.1–16.6%).
- **Written down before the run:** six expectations, each with its measure. 1, 2, 3, 5 and 6 hold. 4 does not: the published class "density peak" scores higher than the class "other structure" (65.8% against 49.0%). That class also holds the waters with both kinds of evidence; taken apart, the two kinds score alike (table).
- **31.9% is the share seen in 9SMI, not the share that is real.** 9SMI's water model is incomplete too, and the two structures are in different states (7R44 active with an inhibitor, 9SMI deactive and reduced). A new water 9SMI does not show is not thereby wrong; one 1–2.4 Å from a 9SMI water is that water placed off its position, or a wrong one. No rate here is a bound in either direction.
- **One pair of structures from one laboratory.** 162 of the 2,366 new waters cannot be compared and nothing is said about them. The two water models may share how waters were built, which nothing here can test.
- **Independent review.** A reviewer recounted every number with its own code and found none wrong; with two fits of its own in place of `xstruct.py`'s, the headline was 31.6% and 31.0%, the ceiling 95.2% and 94.1%. Its findings (mislabelled evidence rows, floors not matched on evidence and room, two faults the check did not catch) are fixed and listed at the end of the page.

## Where are the confirmed new waters? 7R44 by subunit

`results_cionly/where` takes the waters of the section above and says where they sit in 7R44: the 704 new waters that 9SMI confirms (a 9SMI water within 1 Å) and the 1,142 cavity waters 9SMI has where 7R44's model has none. The subunit of a water is the chain of its nearest protein atom; the membrane-arm core is the seven ND subunits. Every definition is reused from the two pages before it; nothing was tuned.

| | new waters | comparable | confirmed | random points with the new waters' surroundings confirmed | matched random points confirmed | confirmed with no evidence before | 9SMI-only waters | found by the list |
|---|---|---|---|---|---|---|---|---|
| whole complex | 2,366 | 2,204 | 704 (31.9%) | 19.6 (18.5–21.0)% | 11.2–12.1% | 249 | 1,142 | 684 (59.9%) |
| membrane-arm core | 919 | 819 | 228 (27.8%) | 18.8 (17.3–21.1)% | 9.1–10.6% | 112 | 398 | 229 (57.5%) |
| rest of the complex | 1,447 | 1,385 | 476 (34.4%) | 20.1 (19.0–21.0)% | 12.6–13.1% | 137 | 744 | 455 (61.2%) |

The list's share confirmed as a multiple of each random floor's:

| | points with the new waters' surroundings | those of them away from the list's waters | matched points |
|---|---|---|---|
| whole complex | 1.6 | 2.6 | 2.7 |
| membrane-arm core | 1.5 | 2.3 | 2.8 |
| rest of the complex | 1.7 | 2.7 | 2.7 |

| ND subunit | chain | C-alpha atoms moved | deposited waters | new waters | comparable | confirmed | no evidence before | 9SMI-only waters | found by the list |
|---|---|---|---|---|---|---|---|---|---|
| ND1 | H | 10% | 41 | 152 | 111 | 30 (27.0%) | 15 | 68 | 31 |
| ND2 | N | 0% | 30 | 168 | 159 | 48 (30.2%) | 21 | 81 | 46 |
| ND3 | A | 36% | 16 | 43 | 32 | 2 (6.2%) | 1 | 8 | 4 |
| ND4 | M | 0% | 28 | 222 | 218 | 75 (34.4%) | 35 | 115 | 75 |
| ND4L | K | 0% | 11 | 44 | 38 | 8 (21.1%) | 5 | 14 | 8 |
| ND5 | L | 1% | 23 | 218 | 201 | 55 (27.4%) | 29 | 82 | 50 |
| ND6 | J | 15% | 10 | 72 | 60 | 10 (16.7%) | 6 | 30 | 15 |

- **Where:** 228 of the 704 confirmed new waters (32%) lie in the membrane-arm core (the seven ND subunits): ND4 75, ND5 55, ND2 48, ND1 30, ND6 10, ND4L 8, ND3 2. The other 476 lie in the rest of the complex; the largest counts are in NDUFS1 (54), NDUFS2 (46), NDUFS3 (34), together 28% of them. For comparison, the core holds 819 of the 2,204 comparable new waters (37%), and these three subunits hold 371 of the rest's 1,385 (27%).
- **Share confirmed:** 27.8% of the comparable new waters in the membrane-arm core, 34.4% in the rest. Random cavity points with the new waters' surroundings are confirmed at 18.8 (17.3–21.1)% and 20.1 (19.0–21.0)%: the list's share is 1.5 times theirs in the core and 1.7 times in the rest. 39.4 (38.0–40.5)% of those random points lie within 1 Å of a water of the list (any of its waters, new or not), in the same sites. Those are confirmed at 29.1 (25.3–32.6)% in the core and 31.8 (30.2–33.3)% in the rest, against the list's 27.8% and 34.4%: in the core the list is not ahead of them (inside the draws' range), in the rest ahead of them in every draw. The ones away from the list's waters are confirmed at 11.9 (10.0–14.7)% and 12.5 (10.9–15.1)% (2.3 and 2.7 times). Against matched points, which share only the distance to the nearest atom, the multiples are 2.8 and 2.7.
- **Two states of the enzyme:** 7R44 is "BOVINE COMPLEX I IN THE PRESENCE OF IM1761092, ACTIVE CLASS IV (COMPOSITE MAP)", 9SMI is "REDUCED BOVINE COMPLEX I IN LIPID NANODISC, NADH-DEACTIVE". A water of one state need not exist in the other. In the ND subunits with a larger share of moved C-alpha atoms than the whole complex (2.7%), which are ND1, ND3, ND6 (16% of theirs moved or missing), 20.7% of the comparable new waters are confirmed and 24% of the new waters cannot be compared; in the other ND subunits (ND2, ND4, ND4L, ND5) 30.2% and 6%. By subunit: ND1 27.0% (30 of 111), ND3 6.2% (2 of 32), ND6 16.7% (10 of 60), against 21.1–34.4% in the other 4: 2 of the 3 lie below that range (ND3, ND6). This split was made after the results were seen and has no random floor.
- **Waters with no evidence before:** 112 of the core's 228 confirmed waters (49%) had neither a density peak nor a water in another structure, against 137 of 476 (29%) in the rest. The core holds more waters with no evidence: 603 of its 819 comparable new waters (74%), against 834 of 1,385 (60%) in the rest. Of the waters with no evidence 18.6% (112 of 603) are confirmed in the core and 16.4% (137 of 834) in the rest; of the waters with evidence 53.7% (116 of 216) and 61.5% (339 of 551). With the rest's two shares confirmed and the core's own numbers of waters, the 49% would be 43%: the number of waters with no evidence, not a higher share of them confirmed, accounts for 68% of the difference between the 29% and the 49%. In the whole complex 17.3% (249 of 1,437) of the waters with no evidence are confirmed. The 9SMI page's two floors for such waters, whole complex, 3 draws each: random cavity points with no evidence 3.4–3.9%, waters with no evidence placed in a random order 11.1–11.9%. No floor by region was drawn, and the page does not test whether the two regions' shares differ.
- **What they would link:** each confirmed water tested alone, held against random points with the same surroundings (20 draws: mean, lowest and highest). Apart, no link to the network: 43.9% against 38.7 (36.2–41.3)% (above every draw). Joins two or more groups: 95 of 704, 13.5% against 13.3 (10.8–16.3)% (inside the draws' range, above 11 of 20). In the membrane-arm core: apart 57.0% against 47.5 (42.5–52.6)% (above every draw); joins 15 of 228, 6.6% against 8.7 (5.7–12.7)% (inside the draws' range, above 2 of 20). 12 waters of the core would join groups that each hold a titratable residue; the page lists them.
- **The same waters from both sides:** 653 of the 704 confirmed new waters are also the 9SMI-only waters found by the list (684), seen at 9SMI's position. Those two rows of the page's network tables are mostly the same waters, not two tests. The two positions lie within 1 Å of each other and the labels move with them: 79 of the 653 have another subunit at 9SMI's position, 26 another region, 75 another network class.
- **So:** the confirmed waters are places where 9SMI shows a water. Tested alone against free cavity points with the same surroundings, they are apart from 7R44's network more often than such points in every draw and join two or more groups at a rate inside the draws' range; the same holds in the membrane-arm core. The page says where these waters are; it does not show that the list picks out linking positions.
- **Written down before the run:** five expectations; 5 hold as written. E3 and E5 were written against matched points, an easy floor. Against the same-surroundings points, added after the first run: E3 43.9% against 38.7 (36.2–41.3)%: does not hold (above every draw); E5 87 against 92 (82–103): does not hold (inside the draws' range). E1 (the core's share confirmed is the lower one) holds, but 51% of its gap is the mix of tiers: the core holds more waters of the lowest tier (38.6% of its comparable new waters against 31.4%). At the core's mix of tiers the rest would be confirmed at 31.0%, not 34.4%; the core's share is the lower one in 4 of the 4 tiers (a table made after the results, on the third review).
- **Files.** `new_waters_7R44.csv` (2,366 new waters) and `waters_9SMI_only.csv` (1,142) give each water's subunit, nearest residues, links and network class. `7R44_where.pml` shows them in PyMOL on the deposited model. The page lists the 12 confirmed waters of the membrane-arm core that would join titratable residues, with the residues they link.
- **Limits.** Confirmed means seen in 9SMI, one structure from the same laboratory in another state. A link is a distance between N and O atoms; the models have no hydrogens. A water's subunit and class are read at a grid point up to 1 Å from the 9SMI water: single rows are approximate.

## Do the new waters close the breaks in the membrane arm's network? 7R44 against 9SMI

`results_cionly/bridges` asks what the new waters would do for the network that protons could move along, if they are real. The titratable side chains (Asp, Glu, His, Lys, Arg, Tyr) and the deposited waters of 7R44, linked when two of their N or O atoms lie within 3.5 Å, fall into 234 separate groups in the membrane-arm core (the seven ND subunits). The waters of 9SMI, carried into 7R44, join 96 of these groups into 28 clusters: 68 breaks closed. The page asks whether the 2,366 new waters of 7R44's list close these breaks, and whether they close more of them than *like points*: random free cavity points, one for each new water, with the same surroundings (20 draws). The target and five expectations were written down before any water of the list was added to the network.

| links within | core groups | breaks 9SMI closes | closed by the list's new waters | closed by like points | the list among the 20 draws | of 100 further draws: more than the list / as many / fewer | precision of the list | of like points | the list among the 20 draws |
|---|---|---|---|---|---|---|---|---|---|
| 3.2 Å | 241 | 36 | 16 | 12.7 (9–15) | above 20 of 20 | 3 / 2 / 95 | 0.400 | 0.312 (0.220–0.385) | above 20 of 20 |
| 3.5 Å (fixed before the run) | 234 | 68 | 35 | 34.7 (31–39) | above 10 of 20, equal to 3 | 23 / 20 / 57 | 0.625 | 0.580 (0.532–0.629) | above 19 of 20 |
| 3.8 Å | 222 | 72 | 43 | 42.4 (38–47) | above 10 of 20, equal to 4 | 19 / 15 / 66 | 0.683 | 0.679 (0.641–0.714) | above 11 of 20 |

Like points: mean of 20 draws with the lowest and highest. Precision: of all the merges of core groups that a set makes, the share that are breaks 9SMI closes. The rows for 3.2 and 3.8 Å and the 100 further draws were made after the expectations were written, on a reviewer's finding; they are descriptions, not tests.

- **The list closes about half of these breaks, and so does any other filling of the same cavities.** At 3.5 Å: 35 of 68 against 34.7 (31–39) for like points. At 3.8 Å: 43 of 72 against 42.4 (38–47). At 3.2 Å the list closes 1 more than the highest of the 20 draws, and 5 of 100 further draws close as many as the list or more. That is a thin lead at one of three distances.
- **Whether the list is more precise is not settled.** At 3.5 Å, 35 of the list's 56 merges are breaks that 9SMI closes (0.625); like points reach 0.580 (0.532–0.629). The list is above 19 of 20 draws, and 11 of 100 further draws reach its precision. The comparison is not like for like: like points lie closer to each other (1,948.0 (1,907–1,998) links between two points against the list's 1,591), and chains of points make more merges.
- **The confirmed waters.** The 704 new waters that 9SMI confirms close 11 breaks. The confirmed points of a like draw (434.2 (406–466) a draw) close 7.3 (4–15); per 100 confirmed points that is 1.56 against 1.67 (0.90–3.54). Which points count as confirmed depends on how a point is carried from one structure into the other: a second way of carrying confirms 695 new waters, and the list's place among the draws stays the same at all three distances.
- **The list does not pick out the waters the network needs.** 49 of 9SMI's 1,142 cavity waters are needed: without one of them a pair of groups comes apart. The list finds 27 of 49 (55.1%) of them and 657 of 1,093 (60.1%) of the others. The 684 cavity waters it finds close 15 breaks at 9SMI's positions; random sets of 684 close 14.3 (9–20).
- **What the like points are.** They are another dense filling of the same cavities, not chance in the protein: 38.8% (36.2–40.4%) of them lie within 1 Å of a new water of the list, against 15.9% of all the free cavity points they are drawn from. Like points kept more than 1 Å from every new water of the list close 34.6 (32–37) breaks; kept away from 9SMI's waters as well, 33.5 (30–36).
- **Written down before the run:** 5 of the 8 forecasts hold. The three that do not were forecasts that the list would lie above every draw (the precision of all new waters and of tiers A and B; the breaks closed by the confirmed waters). Each lies above 19 of the 20.
- **So:** if the new waters are real, they would close about half of the breaks that the better-resolved structure closes. But that count does not show that they are real, or that the model puts waters where the network of residues needs them: random points in the same cavities do the same. The evidence that a new water is real is its confirmation in 9SMI (the two sections above). A closed break is a statement about distances in two models; the page does not show that protons move along any of these links.
- **Files.** `pairs.csv` has every pair of core groups that 9SMI's waters or the list's new waters join, with the list's waters on a way between them; `clusters.csv` the 28 clusters with their residues. `bridges_7R44.pml` shows the waters in PyMOL on the deposited model.
- **Limits.** One pair of structures, in two states of the enzyme. A link is a distance between N and O atoms; the models have no hydrogens. No residue list from the literature was used: the page does not say which residues carry protons. Two independent reviews recounted the numbers with their own code and found none wrong: first every number of the first run, then what was added on the first review's findings (the other distances, the further draws, what the like points are). What was added after the second review (the levels among all free cavity points, the distances exactly at a limit, the second carry) has not been reviewed independently.

Page: [`results_cionly/bridges/bridges.md`](results_cionly/bridges/bridges.md).

## Softening the Dowser-energy input: hide it or cap it

The energy input lifts accuracy, but it ties the list to Dowser, and the list finds few of the waters at sites Dowser dislikes (lowest energy within 1 Å above −6 kcal/mol: 110 deposited internal waters, 1,357 map waters). Two softer ways of feeding the energy were each trained once, with everything else as in the final pipeline, and scored by `scripts/energy_soft.py`, which was written and committed before either was trained. Three runs of the final pipeline with different seeds give the noise level.

- **Hide.** The energy input is replaced by its training mean in a random half (or 80%) of each network's training and validation rows, and is missing in the same share of the second stage's training rows. The structure being predicted keeps its energies.
- **Cap.** The energy is capped from above, min(E, −6) or min(E, −12), wherever it enters. It can still say how good a good site is, not how bad a bad one is.

| list | deposited internal waters found | map waters found | new waters on a density peak | disliked sites: deposited waters found (of 110) | disliked sites: map waters found (of 1,357) | placed waters beside an energy-alone water | reading |
|---|---|---|---|---|---|---|---|
| final list, three runs | 71.0–71.7% | 33.9–34.6% | 25.1–25.2% | 30–33 | 56–59 | 63.0–63.5% | |
| no-energy list | 69.6% | 33.6% | 24.3% | 40 | 93 | 52.8% | shrinks the blind spot, regains independence |
| energy hidden in 50% of training rows | 70.8% | 34.4% | 25.5% | 40 | 69 | 60.6% | shrinks the blind spot, regains independence |
| energy hidden in 80% of training rows | 71.5% | 34.5% | 25.4% | 38 | 75 | 58.6% | keeps the accuracy, shrinks the blind spot, regains independence |
| energy hidden in 80%, run 2 (other seeds) | 70.8% | 34.1% | 25.1% | 38 | 73 | 58.6% | shrinks the blind spot, regains independence |
| energy hidden in 80%, run 3 (other seeds) | 70.0% | 34.2% | 25.1% | 40 | 78 | 58.5% | shrinks the blind spot, regains independence |
| energy capped at −6 | 70.4% | 33.7% | 24.9% | 30 | 63 | 63.0% | none of the three |
| energy capped at −12 | 69.8% | 34.2% | 24.7% | 40 | 82 | 58.0% | shrinks the blind spot, regains independence |

The readings were fixed in advance: *keeps the accuracy* = deposited and map waters found both at least the lowest of the three runs; *shrinks the blind spot* = more deposited and more map waters at disliked sites than the highest run; *regains independence* = a smaller share beside an energy-alone water than the lowest run.

- **Hiding does better than capping.** With the energy hidden in 80% of the rows the list of the first run passes all three readings (its accuracy does not hold over three runs: below). At 50% it misses the first by 8 deposited waters (2,869 against 2,877). A cap at −6 changes nothing for the better: the capped value still marks a site as disliked. A cap at −12 finds as many deposited waters at disliked sites as the no-energy list (40 and 40) and loses about as much accuracy (69.8% and 69.6% of the deposited waters found).
- **The gain is small.** 38–40 of the 110 deposited waters at disliked sites are found, against 30–33; 69–75 of the 1,357 map waters, against 56–59. The blind spot shrinks; it does not close. The share of waters beside an energy-alone water falls from 63.0–63.5% to 58.6–60.6% (no-energy list: 52.8%).
- **One network, with or without the energy.** The same first-stage networks scored with the energy withheld find 56.0% and 56.1% of the deposited waters; the first stage trained without the energy finds 56.5%.
- **Limits.** One set of seeds for the 50% variant and for each cap. The 50% and 80% lists of the first run differ by 27 deposited waters, and the three final runs span 26, so the share to hide is not settled. The final list is unchanged.

**The 80% variant, three runs.** It was trained twice more, with the two other sets of seeds the final pipeline has. The rule was written before those runs (`energy_soft.py --confirm`): confirmed if the mean of the three runs keeps the accuracy, and every run shrinks the blind spot and regains independence.

| three runs: mean (range) | deposited internal waters found | map waters found | disliked sites: deposited waters found | disliked sites: map waters found | placed waters beside an energy-alone water |
|---|---|---|---|---|---|
| final list | 71.3% (2,877–2,903) | 34.3% (1,605–1,634) | 31.3 (30–33) | 57.7 (56–59) | 63.2% (63.0–63.5%) |
| energy hidden in 80% of training rows | 70.8% (2,835–2,896) | 34.3% (1,614–1,631) | 38.7 (38–40) | 75.3 (73–78) | 58.5% (58.5–58.6%) |

Keeps the accuracy: no. Shrinks the blind spot: yes. Regains independence: yes. **Not confirmed.** Against the final list, on average: deposited waters found −22 (−0.5 points), map waters found −3 (−0.1 points), deposited waters at disliked sites +7.3 of 110, map waters at disliked sites +17.7 of 1,357, share beside an energy-alone water −4.6 points. So hiding is a trade, not a free gain: a little accuracy for a few more waters at the sites Dowser dislikes and a looser tie to Dowser. The first run's accuracy was the best of the three.

**Would a better energy help?** Dowser's energy sees the protein alone: no waters, lipids, cofactors or ions. `scripts/blind_spot.py` counts, for each water, the atoms within 3.5 Å that the energy calculation left out.

| deposited internal waters | waters | another deposited water beside it | a lipid, cofactor or other left-out atom beside it | protein N or O atoms beside it (mean) |
|---|---|---|---|---|
| at sites Dowser dislikes (> −6) | 110 | 56% | 6% | 1.2 |
| all | 4,050 | 66% | 3% | 2.3 |
| found by the final list | 2,883 | 62% | 3% | 2.6 |
| missed by the final list | 1,167 | 75% | 3% | 1.7 |

The waters at disliked sites do not have left-out neighbours more often than other waters; they have fewer protein partners (1.2 against 2.3). Lipid and cofactor atoms sit beside 3% of the deposited waters and 7% of the map waters (14% of the map waters at disliked sites). The waters the list misses do have a water neighbour more often (75% against 62%), but the earlier test that gave the network its neighbouring waters as inputs gained at most 1.8 points on X-ray proteins and nothing on Complex I (−2.8 to +0.7 points; commit `eb70401`). A richer energy has not been built.

Tables: [`results_cionly/energy_soft/energy_soft.md`](results_cionly/energy_soft/energy_soft.md), [`results_cionly/blind_spot/blind_spot.md`](results_cionly/blind_spot/blind_spot.md). The two runs' own logs and checks: `results_cionly/energy_soft_hide/`, `results_cionly/energy_soft_blunt/`.

## The networks' p: how over-confident, and would halving it change the list?

`results_cionly/calibration` follows up the side finding [above](#a-stronger-first-stage-gradient-boosting). It is a side comparison: the final list, the networks and `model/` are unchanged.

**What p is.** A network's p estimates the probability that a point of its training set (deposited waters, waters carried over from the other structures, sampled empty points) is labelled a water. It is not the chance that a cavity grid point, or a water of the list, is a real water. The networks end in a two-output softmax and are trained with Keras's binary cross-entropy, as in the group's training script. Keras then fits each raw output with a sigmoid of its own, so the log-odds of p (the logarithm of p divided by one minus p) come out about twice what was fitted. The table gives the one factor on the log-odds that fits best: 1 means p is right as it is, 0.5 means the log-odds are doubled.

| where it is measured | best factor |
|---|---|
| made-up data with a known answer, this pairing of output layer and loss (two seeds) | 0.50, 0.52 |
| made-up data, a matching loss (categorical cross-entropy, or one sigmoid output) | 0.99 to 1.04 |
| the 75 networks, each on the test points of the structure it never saw | 0.55 to 0.82; 19 of 75 between 0.4 and 0.6 |
| the same networks, near-miss empty points added to the test points in the share of a training set (run 1, all points together) | 0.58 |
| the average of five networks, which the pipeline uses (mean over the five structures; runs 1 / 2 / 3) | 0.70 / 0.71 / 0.76 |

- **p is over-confident in all 75 networks, and halving is not the exact fix.** On made-up data halving gives the true probability back. On the real networks, all predictions of a run taken together, it reaches 66.8 / 65.2 / 56.2 % of the gain in cross-entropy that the best factor would give for single networks, and 34.0 / 25.5 / −70.5 % for the five-network average the pipeline uses (runs 1 / 2 / 3; below zero: worse than the average as it is). 16 of the 75 networks are worse halved, and 15 of them are the 15 networks judged on one structure, 7O71.
- **The best factor depends on the mix of points**, so no single number is the right one for the cavity grid.
- **No version of p is a share of real waters.** Of the 193,015 candidate grid points with a five-network p of 0.9 or more, 21.4 % lie within 1 Å of a deposited water; with the halved p, 28.7 % of 57,932.

**Would the list change?** The stored log-odds of every network were halved and the second stage fitted again on them with the same seeds, for all three runs; no network was trained again. An unchanged copy of the scores gives the final list back exactly (all 13,323 waters). The table gives, per measure, the halved list minus the final list of the same run. A measure counts as moved only if the three differences share a sign and the size of their mean is above the gap G: the highest minus the lowest value among four reference lists (the final list's three runs, and run 1 with other second-stage seeds). The rule and the forecasts were committed before the changed lists existed.

| measure | run 1 | run 2 | run 3 | mean | gap G | one sign | moved |
|---|---|---|---|---|---|---|---|
| deposited internal waters found | −11 | −15 | +52 | +8.67 | 26 | no | no |
| map waters found | +36 | +11 | −7 | +13.33 | 29 | no | no |
| new waters on a density peak | +25 | +16 | −26 | +5.00 | 21 | no | no |
| blind spot: deposited waters found | +3 | +1 | +2 | +2.00 | 3 | yes | no |
| blind spot: map waters found | +4 | −4 | +6 | +2.00 | 4 | no | no |
| placed waters beside an energy-alone water (% points) | +0.09 | +0.21 | +0.45 | +0.25 | 0.49 | yes | no |
| 9SMI: confirmed share of 7R44's comparable new waters (% points) | −1.53 | −0.34 | −0.90 | −0.92 | 0.93 | yes | no |

- **No measure moved by the rule.** 6 of the 21 single differences are larger than their gap, mostly with signs that disagree between the runs.
- **The 9SMI test leans against the halved p.** The share of 7R44's comparable new waters that 9SMI confirms fell in all three runs. By the rule it did not move, by 0.01 points (mean −0.92 against a gap of 0.93); counted as a share of all new waters it did (mean −0.82 against 0.76). Counted after the lists were seen and not part of the rule: of 7 other ways of counting, 4 say moved down, 3 not moved, 0 moved up, and one confirmed water more or fewer in one list would turn the rule's verdict in 7 of 14 cases.
- **How much of the list is the same waters** (of 13,323, against the final list of the same run):

| list | identical grid points | a water of the final list within 1 Å |
|---|---|---|
| halved p, second stage fitted again (runs 1 / 2 / 3) | 64.0 / 64.4 / 61.1 % | 92.1 / 92.3 / 91.2 % |
| halved p in the order q × p only, final second stage (runs 1 / 2 / 3) | 82.3 / 83.4 / 85.1 % | 96.6 / 96.6 / 96.9 % |
| log-odds times 0.65, second stage fitted again (run 1) | 68.7 % | 93.4 % |
| for scale: the final list with other second-stage seeds (run 1) | 73.2 % | 93.8 % |
| for scale: two full runs of the final pipeline | 53.3 to 58.0 % | 88.6 to 90.1 % |

- **Forecasts:** 8 of the 9 rows held. The one that did not: that the list with the factor 0.65 would be nearer the final list than the halved list on at least 4 of 6 measures (it was on 2).
- **So:** nothing here favours switching the pipeline to a halved p, and the one outside test leans against it. Read p as a rank, not as a probability.

**For the group.** `train_model.py` pairs the same output layer and loss (lines 221 and 224–225). The file of the model stored with the pipeline records the same pair (saved by Keras 2.10.0), and the two columns of its last layer are mirror images (largest sum of a pair 7.2e-07 beside weights up to 2.31). That fits this pairing and cannot come from a matching loss with a random start. It does not show how the model was trained: none of the 75 networks trained here with this pairing is a mirror image that exact (largest sums of a pair 0.000056 to 1.30).

**Why a last layer can be that exact** (tested 2026-12-25). Fresh networks of the stored model's shape were trained under Keras 2.10.0 on the group's four published arrays, with scaled inputs and three seeds, and judged by a rule committed before the runs (commit `bdc73fe`).

| training (3 seeds each) | steps | seeds whose last layer is as exact as the stored one |
|---|---|---|
| this pairing, learning rate held at 0.0005 | 853,036 | 3 of 3 |
| this pairing, 0.0005 for half the steps, then 0.00001 | 853,036 | 3 of 3 |
| this pairing, 0.0005 for 15,030 steps, then 0.00001 | 30,060 | 0 of 3 |
| the matching loss, 0.0005 | 853,036 | 0 of 3 (no pair sum moves by more than 0.000060) |
| *beside the rule:* this pairing, 0.00001 from the first step | 853,036 | 0 of 3 |
| *beside the rule:* this pairing, 0.0005, inputs unscaled | 853,036 | 1 of 3 |

- By the rule, a last layer that exact is 'explained by training steps under this pairing'. With the rate held at 0.0005, all 3 seeds pass from 334,000 steps on and none at 33,400; the networks trained here ran for 11,946 to 58,350 steps.
- The steps that were enough are steps at a rate like 0.0005 with scaled inputs, not the step count alone: at the rate that the stored file holds (0.00001) from the first step, 0 of 3 seeds pass after the same number of steps. In the second row every seed had passed before the rate was lowered, so that row shows only that lowering the rate afterwards does not undo it.
- The last two rows are no part of the rule. They were added after the independent review, which had run both, so their outcome was known beforehand.
- The test shows what is enough for such a layer, not how the stored model was trained: its file holds its step count (853,000) and its last learning rate, nothing of the rates before. No rate between 0.00001 and 0.0005 was run.

**Keras 2.10.0, the stored model's own version, read and run** (2026-12-24, in a separate environment; `scripts/calibration_keras2.py`). Its source takes the same path as the installed version: the softmax activation keeps its raw input, and binary cross-entropy takes it back and puts each raw output through a sigmoid of its own.

| under Keras 2.10.0 | Keras's own loss | by hand: a sigmoid on each raw output | by hand: from the two softmax probabilities, by Keras's formula |
|---|---|---|---|
| a network built as `train_model.py` builds it, not trained (graph and eager mode; `evaluate`, `train_on_batch`, `fit`) | 0.853675 | 0.853675 | 1.092044 |
| the same weights, last layer written in 3 ways in which Keras's own softmax function makes the output | 0.853675 | 0.853675 | 1.092044 |
| the same weights, last layer written in 3 ways in which another softmax makes it | 1.092044 | 0.853675 | 1.092044 |
| the stored model, loaded by its own version, on made-up inputs | 19.861488 | 19.861487 | 7.837381 |

- **The version behaves as the installed one.** On the made-up data it doubles the log-odds under this pairing (best factor 0.51 and 0.48) and not under the matching loss (1.02 and 0.96).
- **What decides is which function makes the softmax.** The doubling happens where Keras's own softmax activation function makes the output (`Dense(2, activation="softmax")`, `Dense(2, activation=keras.activations.softmax)`, `Dense(2), Activation("softmax")`). The name `"softmax"` selects that function, and `train_model.py` and this project's script write it by that name. It does not happen where another softmax makes it (`Dense(2), Softmax()`, `Dense(2, activation=tf.nn.softmax)`, `Dense(2), Activation(tf.nn.softmax)`): the same weights then give the loss worked out from p. Whether the softmax is the layer's `activation` or a layer of its own does not decide it.
- **The third column is Keras's formula, which clips p.** For the stored model the clip changes p at 454 of the 512 made-up inputs; without it the cross-entropy of p is 39.706495. Keras's own loss (19.861488) is neither.
- **The script that trained the stored model is not at hand.** The file's training record names two metric classes (`acc_n`, `acc_p`) found in no file of either repository but the stored model itself, and it counts 853,000 optimizer steps; the present `train_model.py` sets 64 hidden units where the stored model has 4, and calls a loading function that Keras 2.10.0 does not have (read, not run). So this shows what that version's code does with the pairing, not on which data or for how long the stored model was trained.

A cut-off of 0.5 on one network is unaffected by halving. What depends on the size of p: the cut-offs of 0.9 and 0.8 in `rotation_test.py` (0.75 and 0.667 once halved), every printed mean or sum of p, and the clash pruning of the pipeline, which keeps the clash-free subset with the highest sum of p. New training avoids the doubling with categorical cross-entropy on the two outputs, or with one sigmoid output. The page lists every place found, with line numbers; it does not say the group's results are wrong.

- **Limits.** One factor for a whole network is a simple correction. Every cross-entropy is against deposited labels, and deposited models are incomplete. No network of the pipeline was trained with a matching loss, so the page does not say what lists such networks would give. Three runs; the 9SMI test covers one structure, and its gap was not a number fixed beforehand. The stored model's p on real points was not measured. The test of why its last layer is so exact a mirror image used fresh networks on the group's published arrays, three seeds and two learning rates; it shows what is enough, not how the stored model was trained. Keras 2.10.0 was run in a separate environment that `run_all.sh` describes (step 13c), on an untrained network, on made-up data and on the stored model with made-up inputs; the group's training was not run, and the 6 ways of writing the last layer were run with that version only. Two independent reviews: the first recounted every number of the first version, the second what the first fix round added and the self-check with its broken copies; neither found a wrong number, both found sentences that said more than the numbers and check lines that tested less than they said. The second fix round (the rewording, the numbers marked as counted after the second review, the rewritten check) was not reviewed again. The round of 2026-12-24 (Keras 2.10.0 read and run, the exemption of one check line) was reviewed independently: the review counted the new numbers again and found none wrong, and it found edits that the new check lines let pass and sentences that said more than the numbers show. One further round fixed these (the tolerances, renamed files in the git lines, which ways of writing a softmax keep the raw outputs, the cross-entropy of p without a clip); that round has not been reviewed. The round of 2026-12-25 (the mirror-image test) was reviewed independently: the review found no wrong number and gave whole runs again with a script of its own, and it found that the page's sentence was taken to mean more than the test separates, sentences that covered one side only, and edits that the check let pass. One further round put these right (the two arms beside the rule, what is to be read with the rule's sentence, the full second run in the documented check command); that round has not been reviewed.

Page: [`results_cionly/calibration/calibration.md`](results_cionly/calibration/calibration.md).

## Reproduce

```bash
pip install -r requirements.txt
DOWSER_DIR=/path/to/DowserPy/bin/dowser CI_DIR=/path/to/DowserNN/test_data ./run_all.sh
```

`DOWSER_DIR` holds `reform`, `placeWat`, `atomdict.db` and `atomparms.db` from DowserPy. `CI_DIR` holds the five models as `<ID>.pdb` and the group's cavity files (DowserNN's `test_data/`). Every step caches under `data/` (git-ignored). [`run_all.sh`](run_all.sh) lists the commands in order.

The three comparison rows that involve X-ray proteins are not rebuilt by `run_all.sh`: they are read from stored scores of the earlier work (`data/followup/`, `data/rescore/`), which the scripts of commit `eb70401` make. Without those files the report leaves the rows out.

| Script | Job |
|---|---|
| `scripts/build_features.py`, `common.py` | Candidate points, the 70-number descriptor, the 5 physics inputs. |
| `scripts/build_hardneg.py` | Empty training points beside a water. |
| `scripts/train.py` | The networks. Splits `ci_only` (one structure held out), `ci_pair` (two held out, for the second stage) and `ci_all` (nothing held out, for the stored model). |
| `scripts/mapcheck.py`, `scripts/xstruct.py` | Density peaks of the five maps; waters carried from one structure into another. |
| `scripts/ci_only.py` | Evidence, training labels, scoring, second stage, tables, figure, water list, self-check. |
| `scripts/paper_test.py` | The manuscript's own test, rebuilt (points made its way, both networks trained and tested on them). |
| `scripts/energy_input.py` | Dowser energy as an input: accuracy, independence, bias. |
| `scripts/independent.py` | The final list and the no-energy list read against each other. |
| `scripts/boost1.py` | Gradient boosting in place of the network at the first stage; both pipelines trained twice for the noise level. |
| `scripts/names1.py` | The neighbours' names as one input each: networks on each half of the 70 inputs, the new coding at the first stage, both pipelines trained three times. |
| `scripts/recentre.py` | A position step after placement: each placed water moved to the centre of the scored points around it; controls, later variants, 9SMI. |
| `scripts/misses.py` | What the list still misses after the step: the misses by placed waters, cause and bonding partner; a placement that centres while it places (not kept). |
| `scripts/neighbours.py` | The second stage with the first-pass waters around each point as inputs, and its shuffled control (not kept). |
| `scripts/more_structures.py` | A side test: the networks trained on 29 more Complex I structures of the PDB (not kept). |
| `scripts/mix.py` | One list from five pipelines: a candidate for the final list, with its list files. |
| `scripts/mix_model.py`, `predict_mix.py` | The mix of five trained with nothing held out and stored (`model_mix/`); a structure file to the mix's water list. |
| `scripts/ci_sites.py` | The final list in the layout of the three scripts below, tied row by row to the published list. |
| `scripts/sites.py`, `candidates.py`, `wires.py` | Sites across the five structures, candidate new sites as viewer files, what each candidate would link. |
| `scripts/model5.py` | The stored model: labels and networks with nothing held out, the second stage on all five, the files of `model/`, the two outside structures, its check. |
| `scripts/predict.py` | A structure file to a water list with the stored model. |
| `scripts/missed.py` | The new waters of 7R44 held against 9SMI, a better-resolved structure of the same enzyme; its check. |
| `scripts/where.py` | Where those waters sit in 7R44: subunit, nearest residues, network links, viewer file; its check. |
| `scripts/bridges.py` | The breaks of the membrane arm's network of 7R44 that 9SMI's waters close, and how many of them the list's new waters close, beside random points with the same surroundings; viewer file; its check. |
| `scripts/calibration.py` | How far the networks' p is from a probability (made-up data, the 75 networks on held-out structures), the water list with a halved p beside the final list, a note for the group on the output layer and the loss; its check. |
| `scripts/calibration_keras2.py` | Run with an interpreter that has Keras 2.10.0, the version the group's stored model records (a separate environment, `run_all.sh` step 13c): that version's lines, its own loss beside the losses by hand, the made-up data trained under it, the stored model loaded by its own version. Writes `keras2.json`, which `calibration.py` reads. With `--mirror full` it trains the 21 runs of the mirror-image test and writes `mirror.json`. |
| `scripts/energy_soft.py`, `blind_spot.py` | The yardstick for softened energy inputs (train.py input codes `Bx50`, `Bc6`); what surrounds the waters at sites Dowser dislikes. `run_blunt.sh`, `blunt_check.py`: the capped run and its checks. |
| `scripts/evaluate.py`, `followup.py`, `position.py`, `waterlist.py`, `waterlist2.py` | Functions the scripts above share (placement, ensemble, second-stage inputs, the older list's row builder). |

`python scripts/ci_only.py selfcheck` checks the rule "nothing of the held-out structure enters training" at each step:

- every training set is rebuilt with the held-out structure's waters and map taken away and must come out the same;
- every network's recorded training structures, numbers of points and input scaling are recomputed from the stored training set of its fold;
- every stored score is recomputed from the stored weight files on a sample of points;
- every stored second stage (the final one, its second set of refits, the variant not kept and the no-energy one) is fitted again for each of the five structures, with made-up waters in place of the structure's own, and must give the stored scores and list;
- the inputs of the no-energy list's first and second stage must stay the same when the Dowser energies of a structure are shuffled among its points, and its second stage, fitted again with the energies of all five structures shuffled, must give the stored scores and list;
- every stored list is rebuilt from the stored scores, and the tally is run on a made-up structure.

`python scripts/boost1.py selfcheck` does the same for the boosted models: each one's training and validation points are recomputed and held against the record of the network with the same fold and seed (the number of points and the input means the network's run stored), one seed of every fold of every score file and the second-stage lists are fitted again from the stored files, the two main columns are counted again with plain distances, and broken copies (a model that has seen the held-out structure, scores of another fold's model, the split of another seed, a result called clear on three structures, another list's count) must be rejected.

`python scripts/names1.py selfcheck` covers the new coding: the 610 inputs are decoded another way from the full list of names and must agree for every candidate point; the name lists are held against the amino acids' atoms written out from chemistry; every new network's record is recomputed from the stored training set of its fold, and where a present network of the same fold and seed exists the two must have the same training points and input means; score files, second-stage refits and every row of the tables are made again from the stored files; and broken copies (two names exchanged, two neighbours exchanged, the next seed's network, a second stage that has seen the held-out structure, the rule with each clause failing in turn) must be rejected.

`python scripts/model5.py check --tamper --equiv all --rebuild 7R44` covers the stored model: the stored networks give the Keras models' probabilities and were trained on all five structures; the second stage fitted again gives the stored trees node for node, and the tree walker gives scikit-learn's q on every row; for each of the five structures, `predict.py`'s steps with the networks and second stage that never saw it give its published list, water by water; the cavity grid and the 75 inputs of 7R44 built again from its PDB file equal the training features, and the same file without its water records gives the same grid and the same files for Dowser and pdb2pqr; the numbers and the page of the two outside structures are made again from the folders `predict.py` wrote. Broken copies it must reject: a changed weight, scaling value, tree threshold, branch or leaf, another vocabulary, a changed setting of `model.json`, the networks of another fold, shuffled Dowser energies, a second stage that has seen the structure, a changed row of the published list and a changed count of the outside page.

`python scripts/missed.py check --tamper` covers the comparison with 9SMI: the rows used are the published rows of 7R44 and their evidence classes; the carry gives back known places on a made-up pair of structures, leaves out a region pushed out of shape and denies room to a point with an atom 1.9 Å away; the headline row, a tier, two floors and the reverse count are counted again by hand; the random points come from the whole cavity grid; the page and the numbers on file are the ones the inputs give. Broken copies it must reject: a changed count, a changed digit of the page, the grid moved, the list turned by one row, the waters of either structure moved, the map's peaks moved, the room rule switched off, random points drawn from the p ≥ 0.5 points, the pairing of the wrong direction.

`python scripts/where.py check --tamper` covers the page on where those waters sit: the six set counts are those of the 9SMI page; the rows are the published list's rows of the same rank, and every row's kind of evidence is the one the published list's own columns give; every water's subunit, nearest residues, and the kind and residue name of its nearest atom are found again by plain distances with a second parser, and the names read again from the header; every water's links by name and distance, its groups and class, each row of the two network tables with every random draw, the surroundings columns of every row and region, and the labels at 9SMI's position are found again by a second implementation; every random set is drawn again and tested as free new cavity points with the surroundings the page names; the titles and the moved C-alpha atoms are found again with the check's own fit; the page's short answer, its tables by region, by ND subunit and of the network test, the table of the share confirmed by tier and region, and the notes under them are built again from the stored counts with the check's own arithmetic and words, the numbers added on the third review (the bases, the waters with and without evidence in each region, the table by tier) counted for this from the rows of the two tables; PyMOL loads the viewer script and finds the chains, colours, counts and example described, and each legend line of the script is held against its colour command; every rule that makes a short subunit name is tested on a molecule name with a typed-out answer. The states come from the script's carry of a point from one structure into the other; the check carries every counted point a second way, with a local fit of its own, and the two must agree (the same state for at least 97.5% of the points both can compare). Broken copies it must reject: a changed chain, residue, class, link, flag, count, verdict, title, score, position or label in a table; a number or a word typed over on the page; a count changed with every file made again from it; a moved viewer water, a missing colour line, a command behind a semicolon in a comment line of the viewer script; seven rules of the script broken (links at 3.2 Å, two subunit names exchanged, every chain counted as core, the wrong set added together, random points matched on less or drawn from the wrong pool, 9SMI's waters moved); and one-line changes of the script's own code (among them the carry started 0.5 Å beside the point, a wrong word in the short answer, the two titles exchanged, the two kinds of evidence exchanged, the colour legend reversed, a naming rule changed, a wrong base), each run through the script and checked on its own output.

`python scripts/bridges.py check --tamper` covers the page on the bridged breaks: 28 numbered lines. The counts are made a second time with other code (a second parser for both structure files, links by plain distances, every pair of core groups held as an explicit pair, a union-find of the check's own): the network and the target, the list's three sets and every draw of like points (drawn again from the seeds), the confirmed points, the 1,000 random sets, every row of the two tables, the expectations read again from the text committed before the run, and every count made after the expectations (the three link distances, the further draws, the overlaps, the two stricter controls, the reach, the other sizes of a large group, the pairs by the number of waters between them) and after the second review (the levels among all free cavity points, the distances exactly at a limit, the pairs draw by draw, the second carry). Every line of the page above its last section is built again from the stored counts by a second builder with its own rounding, and two lines hold the counts of the first run and of the first fix round to the commits they were made in. Then 514 broken copies must each fail the line named for them: 230 edits of the stored files, 40 rules broken through switches of the analysis and 244 one-line changes of the script's own code. Two independent reviews counted the numbers again with their own code (the first run's; then what the first fix round added) and found none wrong. What the round after the second review added, and the check as it stands now, have not been reviewed independently. The page's last section lists what no line covers.

`python scripts/calibration.py check --tamper` covers the page on the networks' p: 120 numbered lines, listed on the page in 18 groups. The networks' cross-entropies, best factors and calibration errors are counted again from a forward pass through the stored weights, the pools, overlaps, paired differences, gaps, verdicts and forecasts with separate code; the changed score files are held against the stored ones times their factor, the unchanged copy's list against the final list, and each changed list against a placement made again from its stored q and the changed p. The reference values are read from the commit that fixed them. Every number of the page is traced to one of these. 326 broken copies (a wrong factor in one array, a list ordered by the unhalved p, a flipped difference, a gap from three lists, an edited cell, a changed verdict and others) are each put in the place the lines read, and the line each is aimed at has to fail. Not counted twice: the yardstick function and the 9SMI building blocks are shared with the run and tied to stored results; the second-stage fits and the made-up-data training are not repeated. The record of Keras 2.10.0 (lines 82 to 100) is tested as stored: every loss by hand and every measure of the made-up data is worked out again from the stored weights, Keras's own losses are held to them within a few float32 steps, and the group's script and the stored model's file are read again; with `--keras2-python` the second script is run again under that version and has to give every value of the record again, to the last digit, and with `--keras2-wheel` the quoted lines are read in the release's wheel. The record of the mirror-image test (lines 101 to 120) is tested as stored: every sum is formed again from the stored weights, the counts, the verdicts, the rule's sentence and what stands beside it by code of the check's own, and the quoted rule is held against the commit that fixed it; with `--keras2-python` and `--mirror-full` all 21 runs are trained again and have to give every value of the record again. Without `--mirror-full` only a short version is trained again (the arm with few steps whole, the others to epoch 30), and the last readings on which the verdicts rest are tested as stored. The two lines that ask git count both paths of a renamed file. The line on the files changed since the page's expectations were committed has one named exemption: the three files of the bridged-breaks page that its own later fix round changed, as changed by that commit only; this page reads none of them, and the line tests that.

`python scripts/recentre.py check` covers the position step: the tally by position must give `ci_only.py`'s tally for the unmoved lists of all three runs; the step is run again and must give the stored counts; the water file is counted again; every moved list must keep the 2.4 Å limits; the step is run from the candidate points, the list, the scores and the atoms alone; the counts at other match radii and the nine settings used alone are made again. `predict.py --recentre` is run on a copy of a stored outside run: the list's own columns must not change and the new columns must be the step's positions. Three broken copies must be caught: the limits switched off, a tally that matches at 1.2 Å, every water moved by 1 Å.

The position step was added after the page on the networks' p. Line 46 of `calibration.py check` says that no script or results file outside that page has changed since it was made, so it now reports the step's script and results and the check fails on that one line. It passed in full at commit `d497289`.

`python scripts/misses.py check` covers the page of misses: every number is made again; the placement with centring must give the stored list back when its move is switched off, must keep the 2.4 Å limits, and its move is checked from its definition on one structure; the split of the misses and their causes are counted again with no search tree, and the partner classes from the structure files' text. Four broken copies must be caught: the limits switched off, waters counted among the partner atoms, a match radius of 1.2 Å, every water moved by 1 Å. Line 46 of `calibration.py check` reports this script and its results as well.

`python scripts/neighbours.py check` covers the page of neighbouring waters: every number is made again from the stored fits; the fit on the stored inputs alone, as `fit` stored it, must be the stored list in every run (`fit` asserts that when it makes the fit); the first pass is placed again with no search tree; the eleven inputs are computed from their definition, with the atoms read from the file's text, at 300 sampled points of one structure less those with a distance exactly at a limit (19 of them); the shuffled inputs must hold the same values in other rows, in the held-out structure and in training; one fit is made again and must equal the stored one. Two broken copies must be caught: a shell limit moved by 0.1 Å, and the first pass replaced by the structures' own waters, which must then find at least 95% of 7R44's deposited internal waters. That pass mark was set after the line's first run (the page's Limits say how). Line 46 of `calibration.py check` reports this script and its results as well.

`python scripts/more_structures.py check` covers the page of extra training structures: every number is made again; each extra's species is read from its file; every training set and every network is held against the leak rule; the extras' training points are checked against the files with no code of the pipeline; the path that makes them must give 7R44's stored points back, and the training path with no extra must give a stored network back; the first pass is placed again with no search tree; the second stage is made again for one structure. Broken copies must be caught: a training set with structures of the held-out family, with 9SMI, with the held-out structure itself, and points drawn with another share beside a water. It needs the downloaded structures in `data/more`. Line 46 of `calibration.py check` reports this script and its results as well.

`python scripts/mix.py check` covers the list from five pipelines: every number is made again; the list files are made again and counted; each member alone must give its own stored list back, point for point; the list must be in the order of the mean score with every left-out point beside a higher-scoring water; one structure is counted with no search tree; every fold of the two new first stages is held against the leak rule; one fold of each is fitted again and one second stage is made again. Broken copies must be caught: a training set with a structure of the held-out family, with 9SMI, with the held-out structure itself, a mix of shuffled scores, and the final pipeline five times (which must give the final list). It needs `data/more` and the members' files in `data/cionly`. Line 46 of `calibration.py check` reports this script and its results as well.

`python scripts/mix_model.py check --tamper` covers the stored mix: the files are the ones `mix.json` lists and every member's arrays give the outputs stored with them; the stored trees and networks give scikit-learn's and Keras's own scores on 20,000 cavity points; every first-stage fit saw the five (and, for three members, the extras), nothing else; the runner's mixing step gives `mix.py`'s list for each of the five from the same leave-one-out scores, point for point; the tier cut-offs and the leave-one-out count are made again; the member "networks" alone, through the runner's code, gives `predict.py`'s own list for 9SMI. Six broken copies must be refused: a changed tree, two second stages swapped, a first stage replaced by another member's, a changed cut-off, the members in another order, a changed file with the old hashes. It needs the local working files of `mix_model.py` (first-stage fits and leave-one-out scores), which are not in the repository.

Each check is also run on a broken copy that it must reject (a network held against another fold's training set, weights of another fold, a second stage that has seen the held-out structure, for 8OM1 and for 6YJ4; the 75-input list's inputs and second stage, which do change when the energies are shuffled).

## Methods

- **Structures and maps.** 8OM1, 7O71, 7R44, 7ZMB, 6YJ4 with their EMDB maps (EMD-16965, 12742, 14266, 14794, 10815).
- **Training points.** Waters: the buried deposited waters. Empty points: 0.7 waters to 1 empty point; a third of the empty points lie 1.2–2.4 Å from a deposited water (beside the site), the rest are random cavity points at least 3 Å from every water.
- **Labels cleaned with evidence** (per held-out structure; that structure's waters and map are never used). An empty point within 1.2 Å of a water another training structure models there, or of an unexplained peak of the structure's own map, is replaced by a clean point of the same kind. Buried waters of the other training structures, carried over by local superposition to places with no water within 2.4 Å, are added as waters, with empty points added to keep 0.7 : 1. Carried waters are 31–44% of the waters of a training set, so a good part of what the networks learn as "water" is a water another structure models, not one deposited for that structure. The cleaned labels raise deposited waters found in 4 of the five structures (not in 7ZMB).
- **Networks.** Dense layers with relu, then softmax over 2 classes; Adam (5e-4), binary cross-entropy, batch 32, at most 150 epochs, early stopping with patience 15. Inputs standardised on the training set. Seeds 1029–1033. Validation for early stopping: 10% of each training structure, taken as whole 20 Å blocks.
- **Second stage.** Gradient boosting (scikit-learn `HistGradientBoostingClassifier`, 300 iterations, learning rate 0.08, five refits averaged). For held-out structure T it is trained on the p ≥ 0.5 points of the other four; each of those is scored by first-stage networks that saw neither it nor T. A point within 1 Å of a water (deposited, or carried as above) counts as a water, a point more than 1.2 Å from every water as not; points in between are left out. Its inputs and settings are those of the earlier X-ray-trained second stage, unchanged.
- **Density peaks.** Local maxima of the map 2–5 Å from the modelled atoms, height at least 0.4 on a scale from empty cavity (0) to local protein density (1); peaks within 1 Å of a deposited water belong to that water.
- **Choice rule.** A change (cleaned labels, the second stage) was kept only if, at the same number of placed waters, the two recall numbers together rose by at least 1 point, at least four of five structures moved that way and deposited waters found did not fall by more than 1 point. Among label variants that pass, the rule as written takes the highest; how v2 was kept over v3 is under [Limits](#limits). The rule for the labels was committed to the repository before their results existed. The rule for the second stage was written down before its run but committed only afterwards, so the record cannot show that it came first.

## Limits

- **Noise level.** Trained three times from scratch, the final pipeline finds 71.2%, 71.0%, 71.7% of the deposited waters and 33.9%, 34.6%, 34.4% of the map waters. Differences of that size between rows of this README mean nothing; most rows were trained once. Inside one structure the runs differ by up to 19 deposited waters (final list) and 30 (first stage alone); 6YJ4 has only 174 deposited internal waters, so one water there is 0.6 points.
- **Runs with the same seeds are not independent.** Where two pipelines are compared over several runs, run k of both starts from the same seeds, and a seed sets the starting weights of a network's last layer whatever its inputs. Three runs therefore carry less than three independent comparisons.
- **Points with exactly the same p.** A first-stage list takes them in an order the sort does not define. With the order fixed, 2 of 19 first-stage rows of the names section move, by 1 water at most; lists with a second stage are sorted with a defined order.
- **The network's p is overconfident.** Its log-odds are about twice what the training fitted, because of how Keras applies the loss to a two-output softmax; on structures the networks never saw, the factor that fits best is 0.55 to 0.82, where 1 would mean p is right ([above](#the-networks-p-how-over-confident-and-would-halving-it-change-the-list)). Order under one network and the p ≥ 0.5 line are unaffected; the size of p is not to be read as a probability, and a list made with a halved p is no better.
- **The stored model has no test among the five.** It was trained on all of them ([above](#run-the-model-on-a-new-complex-i-structure)); the numbers of this README are those of the same pipeline with each structure held out. The two outside structures are a first look: one is the bovine enzyme again, the other has 437 deposited waters in a cavity, and no map was read for either, so nothing tests their new waters.
- **Small data.** Five structures of three lineages (mammal, *Y. lipolytica*, *C. thermophilum*). The other four always include a relative of the held-out structure, except for 7ZMB.
- **Most new waters are unconfirmed.** A density peak supports about a quarter of them. The rest may be real waters below the peak cut, or wrong. For 7R44, a better-resolved structure of the same enzyme shows 31.9% of the comparable new waters and 6.3% of those in tier D ([above](#are-the-new-waters-real-7r44-against-a-better-resolved-structure-of-the-same-enzyme)).
- **One number has seen every structure.** The peak-height cut (0.4) was chosen once from all five maps and deposited models. It enters the label cleaning and the map-water columns.
- **Two choices were made on all five structures**, so a structure's own results helped to pick the pipeline it is tested with. Checked on 2026-12-25 from the stored results, with nothing retrained: each choice was made again for every structure from the results of the other four, by the rules written down on 2026-12-17 (the choice rule above).
  - **What the second stage is trained to tell apart: the choice holds.** "A water against every other point" (51.1% on both sets together) leads "against the points beside one" (49.0%) by 2.0 to 2.3 points for every structure, where the rule asks for 1, and by 2.0 to 3.1 with the two further stored runs of the final list.
  - **Label cleaning: the choice is not settled.** As written, the rule takes the highest variant that passes. That is v3 (v2 with density peaks also taken as waters), on all five and for every structure. v2 became the final labels because variants within 1 point were counted as tied and the lower-numbered one taken, a reading applied when the results were in; v2 also keeps density peaks out of the labels, so that a new water on a peak stays a test. With that reading the reported run gives v2 for every structure, but the two further stored runs of the v2 first stage give v3 on all five and for three structures of five. The data cannot tell the two apart: v2 finds 4,107, 4,063 and 4,091 deposited and map waters in its three runs, v3 4,143 in its one.
  - **What that does to the numbers.** v3 in place of v2 would move the first stage by −16 to +18 deposited waters of 4,050 and −7 to +41 map waters of 4,729, whichever structures get it (one run of each). After the second stage it is not known: no second stage was run on v3 labels. The cleaning's gain over the deposited labels, reported as +1.4 points on both sets together, is the highest of the three runs (+0.9 and +1.3 for the others, each against the one run of the deposited labels). The final list's 71.2% is the middle of its three runs.
  - **Not shown.** Every result of the other four was made with the fifth structure in training: its waters are in their labels, its points are in the training of their networks and second stage, and it is in the reference that sets how many waters are placed. A repeat with it fully out needs at least 200 more networks and was not run. The rule has other readings too; one of them (no structure may fall on either of its two numbers) keeps the deposited labels for three structures. Its shuffled-label condition fails for every structure as it does on all five (the limit on the second stage's control, below).
  - **Checked by an independent reader**, who recounted every number with its own code and found the first wording too strong on the labels; the text above is the corrected one and was not reviewed again.
- **Design choices came from the earlier X-ray work.** No X-ray protein is in the training data, but the 2.4 Å spacing, the share of empty points beside a water and the second stage's inputs and settings were chosen there ([EARLIER.md](EARLIER.md)). Nothing was tuned on Complex I beyond the two choices above.
- **Agreement with another structure is not independent** for a network trained on those structures. The density column is the independent one.
- **The second stage was kept although its control did not meet the rule as written.** The rule said a second stage trained on shuffled labels should land within 1 point of the first stage. It landed 2.4 points below on both sets together (3.0 for the variant that was kept; about 5 in deposited waters found), because shuffled scores scramble the order. That shows no gain without real labels, which is what the control is for, but it is not the wording of the rule. Whether to keep the second stage on that reading is an open decision for the project's owner; without it the result is the first-stage row.
- **Dowser energy is an input, and the first stage adds little to it.** The networks are not independent of Dowser: see [Dowser energy as an input](#dowser-energy-as-an-input). Their labels are experimental waters only, so no label was picked by Dowser's energy. A list made without the energy input places 79% of the same waters within 1 Å and 95.2% of the same sites within 2.4 Å ([A second list without Dowser's energy](#a-second-list-without-dowsers-energy)).
- **The accuracy numbers are not the manuscript's.** The DNN manuscript reports yes/no accuracy on points; this README reports waters found after placement. The two are joined under [The manuscript's test, rebuilt](#the-manuscripts-test-rebuilt).
- **Positions are grid points** (0.5 Å), and 16.8% of placed waters sit 1–2.4 Å from a deposited water: near the site but not on it.

## Earlier work

Before the project was narrowed to Complex I, the networks were trained on 233 X-ray proteins. That work is in [EARLIER.md](EARLIER.md): the X-ray A/B test of the physics inputs, the negatives and spacing studies, the cross-structure and density checks, the X-ray-trained second stage, and the water lists, site table, viewer files and water wires made from those networks. The `results*/` folders other than `results_cionly/` belong to it. Trained on X-ray proteins and the four other Complex I structures, the first stage found 66.1% of deposited waters (X-ray proteins only: 63.0%; Complex I only: 64.0%).

Removed from the branch and kept in commit `eb70401`: the X-ray dataset selection, the 10 against 30 nearest atoms check, the false-water diagnostics, neighbouring waters as an input, mined negatives, the re-scoring of earlier comparisons and the HydraProt benchmark.
