# Are the new waters of 7R44 in 9SMI?

Of the 2,366 new waters placed in 7R44, 2,204 can be compared in 9SMI, and 704 of those (31.9%) have a water of 9SMI within 1 A: more than of random cavity points (7.1-7.3%) or of the same points taken in a random order (20.6-21.5%). A deposited internal water of 7R44 scores 95.4% by the same count.

7R44 (bovine, 2.40 A, active, with an inhibitor) has 905 deposited waters, 535 of them in a cavity. Its list was placed by networks and a second stage that never saw it. 9SMI (bovine, 2.01 A, deactive, reduced with NADH) has 3,797 deposited waters; no training, label or evidence step has read it. A point of 7R44 is carried into 9SMI by fitting the C-alpha atoms within 12 A of it (xstruct.py, settings unchanged). It is comparable when the fit holds (rmsd <= 1.5 A) and no atom of 9SMI other than a water lies within 2 A of the carried place. Percentages are of the comparable points.

## The placed waters

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| deposited internal waters of 7R44 (ceiling) | 535 | 522 | 95.4 (498) | 3.3 (17) | 1.3 (7) |
| placed, on a deposited water | 520 | 506 | 90.7 (459) | 7.5 (38) | 1.8 (9) |
| placed, beside a deposited water (1-2.4 A) | 292 | 283 | 24.4 (69) | 68.6 (194) | 7.1 (20) |
| **placed, new** (more than 2.4 A from every deposited water) | 2,366 | 2,204 | 31.9 (704) | 26.8 (590) | 41.3 (910) |
| first stage alone, new | 2,377 | 2,218 | 29.0 (644) | 29.4 (652) | 41.6 (922) |
| the same p >= 0.5 points in a random order, new (3 draws) | 2,399-2,444 | 2,239-2,294 | 20.6-21.5 (462-486) | 38.9-39.7 (872-910) | 39.5-40.4 (892-912) |
| random cavity points, new (3 draws) | 2,643-2,674 | 2,453-2,497 | 7.1-7.3 (175-178) | 29.2-30.1 (719-744) | 62.8-63.7 (1,553-1,591) |

A new water with no 9SMI water is not thereby wrong: 9SMI's water model is incomplete too, and the two structures are in different states. A new water beside a 9SMI water (1-2.4 A) cannot be there together with it: it is that water placed off its position, or a wrong one.

## New waters by tier

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| tier A | 172 | 165 | 72.7 (120) | 18.8 (31) | 8.5 (14) |
| tier B | 646 | 615 | 54.1 (333) | 29.1 (179) | 16.7 (103) |
| tier C | 734 | 673 | 30.3 (204) | 35.8 (241) | 33.9 (228) |
| tier D | 814 | 751 | 6.3 (47) | 18.5 (139) | 75.2 (565) |

Tiers are parts of the order (cut at the scores of model.json), not probabilities. The floors of the table above apply: random cavity points 7.1-7.3%, the same points in a random order 20.6-21.5%. Below every draw of random cavity points: tier D. Below every random-order list: tier D.

## New waters by the evidence they had before

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| a water there in another of the five structures | 315 | 296 | 49.0 (145) | 30.4 (90) | 20.6 (61) |
| a peak in 7R44's own map | 497 | 471 | 65.8 (310) | 22.1 (104) | 12.1 (57) |
| no evidence | 1,554 | 1,437 | 17.3 (249) | 27.6 (396) | 55.1 (792) |

Tier by evidence, on a 9SMI water in % (of the comparable ones). This table was not among the expectations written down beforehand.

| | a water there in another of the five structures | a peak in 7R44's own map | no evidence |
|---|---|---|---|
| tier A | 78.8 (26 of 33) | 80.0 (76 of 95) | 48.6 (18 of 37) |
| tier B | 56.6 (73 of 129) | 71.9 (159 of 221) | 38.1 (101 of 265) |
| tier C | 37.5 (36 of 96) | 52.8 (65 of 123) | 22.7 (103 of 454) |
| tier D | 26.3 (10 of 38) | 31.2 (10 of 32) | 4.0 (27 of 681) |

## The waters 7R44's model lacks

9SMI's 3,797 waters carried into 7R44: 3,628 are comparable; 816 of them lie on a water of 7R44, 92 beside one, and 2,720 more than 2.4 A from every water of 7R44. Of those, 1,142 lie in a cavity of 7R44 (within 0.45 A of a point of its cavity grid): waters the 2.4 A model lacks, at places the lists can reach (or waters present in 9SMI's state only; the two cannot be told apart here). 1,094 of them have a point with p >= 0.5 within 1 A, which is the most any order of those points could find.

| list | placed | of the 1,142 found within 1 A | % | at equal number placed (3,178) | % |
|---|---|---|---|---|---|
| the list | 3,178 | 684 | 59.9 | 684 | 59.9 |
| first stage alone | 3,204 | 633 | 55.4 | 631 | 55.3 |
| the same p >= 0.5 points in a random order (3 draws) | 3,275-3,346 | 447-472 | 39.1-41.3 | 441-461 | 38.6-40.4 |
| random cavity points (3 draws) | 3,178 | 172-190 | 15.1-16.6 | 172-190 | 15.1-16.6 |

## Written down before the run

Six expectations were committed before anything was run on these two structures, each with its measure. With three draws a list no better than its floor lies above all three 1 time in 4, so the sizes carry the result, not the words.

1. The new waters' share on a 9SMI water is above every draw of random new cavity points: **holds** (31.9% against 7.1-7.3%).
2. It is above every random-order list of the same points: **holds** (31.9% against 20.6-21.5%).
3. It falls from tier A to D: **holds** (72.7%, 54.1%, 30.3%, 6.3%). By chance 1 in 24.
4. It falls from a water in another structure, to a peak in the own map, to no evidence: **does not hold** (49.0%, 65.8%, 17.3%). By chance 1 in 6.
5. The waters with no evidence alone are above every draw of random new cavity points: **holds** (17.3% against 7.1-7.3%).
6. The list finds more of the waters 7R44's model lacks than each random-order list and each set of random points: **holds** (684 against at most 472). At equal number placed, a reading not written down beforehand: holds (684 against at most 461).

## How to read it

- **31.9% is the share seen in 9SMI, not the share that is real.** 9SMI's water model is incomplete as well, so a new water it does not show is not thereby wrong. A water that was built at 2.4 A is nearly always in 9SMI (95.4%); how often 9SMI shows a water that was too weak to build at 2.4 A is not known. No rate on this page is a bound in either direction.
- **One pair of structures, in different states.** 162 of the 2,366 new waters cannot be compared (25 because the surroundings do not fit, 137 because an atom of 9SMI takes the place); nothing is said about them. That is 6.8% of them, against 6.6-7.2% of the random new cavity points. A water that 9SMI has and 7R44 lacks may also be there in 9SMI's state only; the two cases cannot be told apart here.
- **The carry.** The median fit rmsd of the comparable new waters is 0.16 A. A deposited water of 7R44 carried to 9SMI and back lands 0.001 A from where it started (median; 95% within 0.011 A). The error of the carry lowers every row alike, the ceiling included.
- **Chains.** 45 chain pairs; 99.94% of the 8,116 paired residues are identical.
- **Nothing was tuned on these numbers.** The list, its tiers and the fit settings are those published before 9SMI was read.
