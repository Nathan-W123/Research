# Are the new waters of 7R44 in 9SMI?

Of the 2,366 new waters placed in 7R44, 2,204 can be compared in 9SMI, and 704 of those (31.9%) have a water of 9SMI within 1 A: more than of random cavity points (7.1-7.3%; 11.2-12.1% when they are drawn as far from the cavity wall as the list's new waters) or of waters placed by walking the same p >= 0.5 points in a random order (20.6-21.5%). By tier the share runs from 72.7% (A) to 6.3% (D); tier D, 814 of the new waters (34%), is below every draw of random cavity points. A deposited internal water of 7R44 scores 95.4% by the same count.

7R44 (bovine, 2.40 A, active, with an inhibitor) has 905 deposited waters, 535 of them in a cavity. Its list was placed by networks and a second stage that never saw it. 9SMI (bovine, 2.01 A, deactive, reduced with NADH) has 3,797 deposited waters; no training, label or evidence step has read it. A point of 7R44 is carried into 9SMI by fitting the C-alpha atoms within 12 A of it (xstruct.py, settings unchanged). It is comparable when the fit holds (rmsd <= 1.5 A) and no atom of 9SMI other than a water lies within 2 A of the carried place. Percentages are of the comparable points.

## The placed waters

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| deposited internal waters of 7R44 (ceiling) | 535 | 522 | 95.4 (498) | 3.3 (17) | 1.3 (7) |
| placed, on a deposited water | 520 | 506 | 90.7 (459) | 7.5 (38) | 1.8 (9) |
| placed, beside a deposited water (1-2.4 A) | 292 | 283 | 24.4 (69) | 68.6 (194) | 7.1 (20) |
| **placed, new** (more than 2.4 A from every deposited water) | 2,366 | 2,204 | 31.9 (704) | 26.8 (590) | 41.3 (910) |
| first stage alone, new | 2,377 | 2,218 | 29.0 (644) | 29.4 (652) | 41.6 (922) |
| waters placed by walking the same p >= 0.5 points in a random order, new (3 draws) | 2,399-2,444 | 2,239-2,294 | 20.6-21.5 (462-486) | 38.9-39.7 (872-910) | 39.5-40.4 (892-912) |
| random cavity points, new (3 draws) | 2,643-2,674 | 2,453-2,497 | 7.1-7.3 (175-178) | 29.2-30.1 (719-744) | 62.8-63.7 (1,553-1,591) |
| random new cavity points as far from the cavity wall as the list's new waters (3 draws; added after the review) | 2,355-2,366 | 2,171-2,201 | 11.2-12.1 (244-266) | 38.3-39.7 (842-861) | 48.9-49.7 (1,066-1,093) |

- A new water with no 9SMI water is not thereby wrong: 9SMI's water model is incomplete too, and the two structures are in different states. A new water beside a 9SMI water (1-2.4 A) cannot be there together with it: it is that water placed off its position, or a wrong one.
- **What the random order is a floor for.** The list, the first stage's list and each random-order list are made from the same p >= 0.5 points, 2.4 A apart: every one of those points lies within 2.4 A of a water of each of them, so they fill the same patches. Within 2.4 A of a 9SMI water lie 58.7% of the list's new waters and 59.6-60.5% of the random orders': the list is not ahead there. Its lead over the random order is where inside a patch the water is put (within 1 A), not which patches are filled. Whether a patch holds a water at all is what the random cavity points are the floor for.
- **Room.** Random cavity points sit closer to the cavity wall than the list's new waters: 56.3-57.0% of them lie less than 2.6 A from the nearest atom of 7R44, against 21.6%. The last row draws them with the list's distances to the nearest atom instead (21.6-21.7% under 2.6 A): 11.2-12.1% on a 9SMI water.

## New waters by tier

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| tier A | 172 | 165 | 72.7 (120) | 18.8 (31) | 8.5 (14) |
| tier B | 646 | 615 | 54.1 (333) | 29.1 (179) | 16.7 (103) |
| tier C | 734 | 673 | 30.3 (204) | 35.8 (241) | 33.9 (228) |
| tier D | 814 | 751 | 6.3 (47) | 18.5 (139) | 75.2 (565) |

Tiers are parts of the order (cut at the scores of model.json), not probabilities. The floors of the table above apply: random cavity points 7.1-7.3%, the random order 20.6-21.5%. Below every draw of random cavity points: tier D. Below every random-order list: tier D.

The second stage's order against the first stage's, at equal rank: the first k comparable new waters of each list, k = the tiers added up. Not among the expectations written down beforehand.

| the first k comparable new waters | the list, on a 9SMI water, % | first stage alone, % |
|---|---|---|
| 165 | 72.7 (120) | 55.2 (91 of 165) |
| 780 | 58.1 (453) | 49.1 (383 of 780) |
| 1,453 | 45.2 (657) | 39.4 (572 of 1,453) |
| 2,204 | 31.9 (704) | 29.2 (643 of 2,204) |

## New waters by the evidence they had before

The classes of the published list, as the expectations were written for them. The list names the peak first, so its class "density peak" also holds the waters that have both.

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| a water there in another of the five structures, and no peak in 7R44's own map | 315 | 296 | 49.0 (145) | 30.4 (90) | 20.6 (61) |
| a peak in 7R44's own map, with or without a water in another structure | 497 | 471 | 65.8 (310) | 22.1 (104) | 12.1 (57) |
| neither (no evidence) | 1,554 | 1,437 | 17.3 (249) | 27.6 (396) | 55.1 (792) |

The two kinds of evidence taken apart, and the same split for the floors' points: on a 9SMI water in % of the comparable new points. Not among the expectations written down beforehand; added after the review.

| evidence the point had | the list | first stage alone | random order (3 draws) | random cavity points (3 draws) |
|---|---|---|---|---|
| a peak in the own map and a water in another structure | 82.3 (200 of 243) | 78.0 (167 of 214) | 72.5-82.2 | 60.0-83.9 |
| a peak in the own map only | 48.2 (110 of 228) | 53.3 (121 of 227) | 37.4-40.2 | 30.7-42.6 |
| a water in another structure only | 49.0 (145 of 296) | 48.1 (149 of 310) | 36.2-41.2 | 30.2-36.1 |
| neither | 17.3 (249 of 1,437) | 14.1 (207 of 1,467) | 11.1-11.9 | 3.4-3.9 |

- A peak, with or without a water in another structure: 65.8% (310 of 471). A water in another structure, with or without a peak: 64.0% (345 of 539). Alone, each kind scores about the same (48.2% and 49.0%); together 82.3%; neither 17.3%.
- **What the list adds.** 455 of the 704 new waters seen in 9SMI already had a peak or a water in another structure; 249 had neither. Those 249 (17.3% of the comparable waters with no evidence) are the ones nothing but the list pointed to; random cavity points with no evidence score 3.4-3.9%, the random order's 11.1-11.9%.

The evidence itself, counted the same way (points of 7R44's frame more than 2.4 A from each of its waters, in a cavity). Not among the expectations written down beforehand.

| points of 7R44 | n | comparable in 9SMI | on a 9SMI water, % | beside one (1-2.4 A), % | none within 2.4 A, % |
|---|---|---|---|---|---|
| free peaks of 7R44's own map (the map waters) | 769 | 704 | 64.5 (454) | 24.3 (171) | 11.2 (79) |
| waters of 8OM1 carried into 7R44 | 766 | 723 | 62.9 (455) | 24.3 (176) | 12.7 (92) |
| waters of 7O71 carried into 7R44 | 184 | 174 | 44.8 (78) | 40.2 (70) | 14.9 (26) |
| waters of 7ZMB carried into 7R44 | 242 | 218 | 36.2 (79) | 44.0 (96) | 19.7 (43) |
| waters of 6YJ4 carried into 7R44 | 40 | 37 | 43.2 (16) | 45.9 (17) | 10.8 (4) |
| the list's new waters, tiers A and B together | 818 | 780 | 58.1 (453) | 26.9 (210) | 15.0 (117) |

The evidence the list was checked with before, counted the same way: the free peaks score 64.5%, the waters of the other four structures 36.2-62.9%, and the list's first two tiers 58.1%.

Tier by evidence (the published classes), on a 9SMI water in % of the comparable ones. Not among the expectations written down beforehand.

| | a water there in another of the five structures, and no peak in 7R44's own map | a peak in 7R44's own map, with or without a water in another structure | neither (no evidence) |
|---|---|---|---|
| tier A | 78.8 (26 of 33) | 80.0 (76 of 95) | 48.6 (18 of 37) |
| tier B | 56.6 (73 of 129) | 71.9 (159 of 221) | 38.1 (101 of 265) |
| tier C | 37.5 (36 of 96) | 52.8 (65 of 123) | 22.7 (103 of 454) |
| tier D | 26.3 (10 of 38) | 31.2 (10 of 32) | 4.0 (27 of 681) |

## The waters 7R44's model lacks

9SMI's 3,797 waters carried into 7R44: 3,628 are comparable; 816 of them lie on a water of 7R44, 92 beside one, and 2,720 more than 2.4 A from every water of 7R44. Of those, 1,142 lie in a cavity of 7R44 (within 0.45 A of a point of its cavity grid): waters the 2.4 A model lacks, at places the lists can reach (or waters present in 9SMI's state only; the two cannot be told apart here). The other 1,578 lie outside the cavity grid, where no list places anything: of all 2,720 the list has a water within 1 A of 730 (26.8%). 1,094 of the 1,142 have a point with p >= 0.5 within 1 A: no order of those points can find more, and with 2.4 A between waters it may be fewer.

| list | placed | of the 1,142 found within 1 A | % | at equal number placed (3,178) | % | with a placed water within 2.4 A |
|---|---|---|---|---|---|---|
| the list | 3,178 | 684 | 59.9 | 684 | 59.9 | 1,109 |
| first stage alone | 3,204 | 633 | 55.4 | 631 | 55.3 | 1,110 |
| the same p >= 0.5 points walked in a random order (3 draws) | 3,275-3,346 | 447-472 | 39.1-41.3 | 441-461 | 38.6-40.4 | 1,111-1,120 |
| random cavity points (3 draws) | 3,178 | 172-190 | 15.1-16.6 | 172-190 | 15.1-16.6 | 894-926 |

## Written down before the run

Six expectations were committed before anything was run on these two structures, each with its measure. With three draws a list no better than its floor lies above all three 1 time in 4, so the sizes carry the result, not the words.

1. The new waters' share on a 9SMI water is above every draw of random new cavity points: **holds** (31.9% against 7.1-7.3%). By chance 1 in 4.
2. It is above every random-order list of the same points: **holds** (31.9% against 20.6-21.5%). By chance 1 in 4.
3. It falls from tier A to D: **holds** (72.7%, 54.1%, 30.3%, 6.3%). By chance 1 in 24.
4. It falls from the class "other structure", to the class "density peak", to no evidence: **does not hold** (49.0%, 65.8%, 17.3%). By chance 1 in 6. The class "density peak" holds the waters with both kinds of evidence; taken apart (table above) the two kinds alone score 49.0% and 48.2%, so this does not show that one kind of evidence is the stronger.
5. The waters with no evidence alone are above every draw of random new cavity points: **holds** (17.3% against 7.1-7.3%). By chance 1 in 4. Readings not written down beforehand: above every random-order list, does not hold (20.6-21.5%); above the random cavity points that have no evidence either, holds (3.4-3.9%); above the random orders' waters with no evidence, holds (11.1-11.9%).
6. The list finds more of the waters 7R44's model lacks, in a cavity, than each random-order list and each set of random points: **holds** (684 against at most 472). By chance about 1 in 7. At equal number placed, a reading not written down beforehand: holds (684 against at most 461).

## How to read it

- **31.9% is the share seen in 9SMI, not the share that is real.** 9SMI's water model is incomplete as well, so a new water it does not show is not thereby wrong. A water that was built at 2.4 A is nearly always in 9SMI (95.4%); how often 9SMI shows a water that was too weak to build at 2.4 A is not known. No rate on this page is a bound in either direction.
- **One pair of structures, in different states.** 162 of the 2,366 new waters cannot be compared (25 because the surroundings do not fit, 137 because an atom of 9SMI takes the place); nothing is said about them. That is 6.8% of them, against 6.6-7.2% of the random new cavity points and 2.4% of the deposited internal waters. Counted over all 2,366 new waters, the comparable or not, 29.8% have a 9SMI water within 1 A. A water that 9SMI has and 7R44 lacks may also be there in 9SMI's state only; the two cases cannot be told apart here.
- **The same laboratory.** Every author of 9SMI (2) is an author of 7R44 as well; 9SMI also shares an author with the training structures 8OM1 and 6YJ4; 9SMI's header names PDB entry 7QSM as its starting model. 9SMI was read by no step here, but the two water models may share how waters were built, which would raise the ceiling and the agreement alike. Nothing here can test that.
- **The carry.** The median fit rmsd of the comparable new waters is 0.16 A. A deposited water of 7R44 carried to 9SMI and back lands 0.001 A from where it started (median; 95% within 0.011 A): the two directions agree. That the carry puts a point in the right place is shown by the ceiling and by a made-up pair of structures in the check.
- **Chains.** 45 chain pairs; 99.94% of the 8,116 paired residues are identical.
- **Nothing was tuned on these numbers.** The list, its tiers and the fit settings are those published before 9SMI was read.

## Changed after the first run

The counts of the first run stand; the page around them changed twice.

- **Removed.** The first version printed an estimate of the share of the new waters that is real: where 31.9% lies between a floor and the ceiling (28% by the random cavity points, 14-15% by the random order). It was taken out after the first run and before the results were committed: random cavity points hold real water sites too, so a floor is not what a wrong water scores, and the number had no meaning.
- **Added after the first run, before an independent review:** the tier-by-evidence table, the tiers below the floors, the share that cannot be compared beside the floor's, and the note that a water of 9SMI may be there in its state only.
- **Added after the review:** the two kinds of evidence taken apart with the floors split the same way, the evidence itself as rows, the first stage at equal rank, the floor matched on room, what the random order is a floor for, the column within 2.4 A, the count over all new waters, the note on the laboratory, and this section. The review recounted every number with its own code and found none wrong; it found the evidence rows mislabelled and two faults the check did not catch (the room rule switched off; random points drawn from the p >= 0.5 points). Both are now among the broken copies the check has to reject.
