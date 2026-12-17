### Complex I comparisons re-scored against fuller water sets

Every earlier table counted a placed water as false when no water deposited with that structure lay within 1 Å. The other Complex I structures have waters at sites where a structure has none, so part of those false waters are real. Here each earlier pipeline is placed again, has to give its published numbers again, and is then tallied against three water sets: **deposited** (the structure's own waters, as published), **+ related** (those plus the waters of the related structure, carried over where this structure has no water within 2.4 Å) and **all five** (those plus the waters of all four other structures).

Recovered = internal water of the set with a placed water within 1 Å. False = placed water with no water of the set within 1 Å; the percentage beside it is its share of the placed waters. Missing waters found = recovered among the internal waters that all five adds. Counts are given because the sets differ in size: a rate per 100 waters of the set falls with the larger set even when no false water is explained. "Reference pipeline" is the best earlier single-stage pipeline (Model B trained with near-miss and hard negatives, waters 2.4 Å apart); "published pipeline" is Model B on its original training set, waters 2.8 Å apart.

| Structure | internal waters, deposited | + related | all five |
|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 1,545 | 1,572 | 1,664 |
| 7O71 (Y. lipolytica, 2.40 Å) | 914 | 961 | 1,355 |
| 7R44 (bovine, 2.40 Å) | 535 | 1,232 | 1,351 |
| 7ZMB (C. thermophilum, 2.75 Å) | 882 | 882 | 1,215 |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 174 | 900 | 1,302 |
| all five structures | 4,050 | 5,547 | 6,887 |

#### Complex I, trained on X-ray proteins only

54 of 54 pipelines give their published numbers again (placed, recovered and false against the deposited waters; where published, the mean and spread over seeds and the same-false gain). Second-stage rows may differ by one water: their stored scores are single precision and one water sits on the threshold. No earlier number exists for: Dowser energy alone, ties ordered by the energy, 2.8 Å apart; Dowser energy alone, ties ordered by the energy, 2.4 Å apart; Model B, original training set, 2.8 Å apart, ensemble in double precision; reference pipeline, ensemble in double precision.

**Physics inputs: Model A (70 inputs) against Model B (75 inputs)**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Dowser energy alone (E ≤ 0), 2.8 Å apart | 18,119 | 58.4% (2,367) | 15,413 (85%) | 56.6% (3,139) | 14,549 (80%) | 52.7% (3,631) | 13,998 (77%) | 1,264 of 2,837 (44.6%) |
| Dowser energy alone, ties ordered by the energy, 2.8 Å apart | 18,107 | 60.2% (2,440) | 15,330 (85%) | 58.2% (3,228) | 14,449 (80%) | 54.2% (3,730) | 13,894 (77%) | 1,290 of 2,837 (45.5%) |
| Dowser energy alone (E ≤ 0), 2.4 Å apart | 22,335 | 66.3% (2,686) | 19,293 (86%) | 64.1% (3,554) | 18,329 (82%) | 59.6% (4,104) | 17,712 (79%) | 1,418 of 2,837 (50.0%) |
| Dowser energy alone, ties ordered by the energy, 2.4 Å apart | 22,316 | 67.1% (2,719) | 19,233 (86%) | 64.8% (3,596) | 18,259 (82%) | 60.3% (4,153) | 17,640 (79%) | 1,434 of 2,837 (50.5%) |
| Model A, 4-2, 2.8 Å apart | 19,060 | 48.0% (1,942) | 16,892 (89%) | 46.4% (2,575) | 16,202 (85%) | 43.7% (3,010) | 15,723 (82%) | 1,068 of 2,837 (37.6%) |
| Model A, 4-2, 2.4 Å apart | 23,347 | 54.3% (2,201) | 20,901 (90%) | 52.7% (2,925) | 20,113 (86%) | 49.5% (3,411) | 19,571 (84%) | 1,210 of 2,837 (42.7%) |
| Model B, 4-2, 2.8 Å apart (the published pipeline) | 14,419 | 57.3% (2,322) | 11,774 (82%) | 55.0% (3,052) | 10,946 (76%) | 50.7% (3,489) | 10,450 (72%) | 1,167 of 2,837 (41.1%) |
| Model B, 4-2, 2.4 Å apart | 17,683 | 64.6% (2,617) | 14,721 (83%) | 62.0% (3,441) | 13,782 (78%) | 57.3% (3,944) | 13,213 (75%) | 1,327 of 2,837 (46.8%) |
| Model A, 64-32-2, 2.8 Å apart | 18,975 | 46.9% (1,899) | 16,853 (89%) | 45.6% (2,530) | 16,168 (85%) | 42.5% (2,930) | 15,725 (83%) | 1,031 of 2,837 (36.3%) |
| Model A, 64-32-2, 2.4 Å apart | 23,261 | 53.5% (2,168) | 20,844 (90%) | 51.8% (2,875) | 20,074 (86%) | 48.6% (3,346) | 19,555 (84%) | 1,178 of 2,837 (41.5%) |
| Model B, 64-32-2, 2.8 Å apart | 14,621 | 56.5% (2,289) | 12,025 (82%) | 53.8% (2,987) | 11,244 (77%) | 49.9% (3,439) | 10,738 (73%) | 1,150 of 2,837 (40.5%) |
| Model B, 64-32-2, 2.4 Å apart | 17,903 | 64.0% (2,594) | 14,966 (84%) | 61.3% (3,399) | 14,065 (79%) | 56.7% (3,905) | 13,502 (75%) | 1,311 of 2,837 (46.2%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Dowser energy alone, ties ordered by the energy, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | +1.8 | +1.6 | +1.5 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Dowser energy alone, ties ordered by the energy, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | +0.8 | +0.8 | +0.7 | 5 of 5; 5 of 5 | –; – | unclear → unclear |
| Model A, 4-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | −10.8 | −10.5 | −9.5 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −12.6 | −12.1 | −11.0 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −12.2 | −11.6 | −10.6 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −13.0 | −12.3 | −11.3 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Model A, 4-2, 2.8 Å apart | +13.4 | +12.9 | +11.8 | 5 of 5; 5 of 5 | +13.9 ± 1.4; +12.8 ± 0.9 | gain → gain |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Dowser energy alone (E ≤ 0), 2.8 Å apart | +0.0 | −0.4 | −0.3 | 3 of 5; 1 of 5 | –; – | unclear → unclear |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −1.8 | −2.1 | −1.8 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 4-2, 2.4 Å apart, against Model A, 4-2, 2.4 Å apart | +14.8 | +14.1 | +12.9 | 5 of 5; 5 of 5 | +15.1 ± 0.8; +13.7 ± 1.0 | gain → gain |
| Model B, 4-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −0.6 | −0.7 | −0.6 | 3 of 5; 1 of 5 | –; – | unclear → unclear |
| Model B, 4-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −1.3 | −1.4 | −1.3 | 2 of 5; 0 of 5 | –; – | unclear → loss |
| Model A, 64-32-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | −11.8 | −11.3 | −10.7 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −13.6 | −12.9 | −12.1 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −13.0 | −12.5 | −11.5 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −13.8 | −13.2 | −12.2 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 64-32-2, 2.8 Å apart, against Model A, 64-32-2, 2.8 Å apart | +13.2 | +11.8 | +11.6 | 5 of 5; 5 of 5 | +11.8 ± 1.2; +10.9 ± 0.9 | gain → gain |
| Model B, 64-32-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | −0.8 | −1.6 | −1.2 | 2 of 5; 0 of 5 | –; – | unclear → loss |
| Model B, 64-32-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −2.6 | −3.4 | −2.7 | 1 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 64-32-2, 2.4 Å apart, against Model A, 64-32-2, 2.4 Å apart | +14.2 | +13.4 | +12.5 | 5 of 5; 5 of 5 | +12.2 ± 0.8; +11.2 ± 0.2 | gain → gain |
| Model B, 64-32-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −1.3 | −1.6 | −1.2 | 1 of 5; 1 of 5 | –; – | loss → loss |
| Model B, 64-32-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −2.0 | −2.3 | −2.0 | 0 of 5; 0 of 5 | –; – | loss → loss |

**Thirty nearest atoms instead of ten**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model A, 4-2, 30 atoms, 2.8 Å apart | 16,744 | 42.2% (1,711) | 14,829 (89%) | 40.7% (2,259) | 14,228 (85%) | 38.0% (2,616) | 13,833 (83%) | 905 of 2,837 (31.9%) |
| Model B, 4-2, 30 atoms, 2.8 Å apart | 15,189 | 51.9% (2,102) | 12,794 (84%) | 49.5% (2,747) | 12,065 (79%) | 46.2% (3,182) | 11,573 (76%) | 1,080 of 2,837 (38.1%) |
| Model A, 64-32-2, 30 atoms, 2.8 Å apart | 16,491 | 43.8% (1,773) | 14,507 (88%) | 41.9% (2,322) | 13,904 (84%) | 39.5% (2,718) | 13,469 (82%) | 945 of 2,837 (33.3%) |
| Model B, 64-32-2, 30 atoms, 2.8 Å apart | 14,659 | 51.0% (2,067) | 12,305 (84%) | 49.0% (2,716) | 11,581 (79%) | 45.5% (3,136) | 11,107 (76%) | 1,069 of 2,837 (37.7%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model A, 4-2, 30 atoms, 2.8 Å apart, against Model A, 4-2, 2.8 Å apart | −4.5 | −4.5 | −4.5 | 1 of 5; 0 of 5 | −2.5 ± 1.5; −2.2 ± 1.3 | loss → loss |
| Model B, 4-2, 30 atoms, 2.8 Å apart, against Model B, 4-2, 2.8 Å apart (the published pipeline) | −5.9 | −6.0 | −5.2 | 0 of 5; 0 of 5 | −4.9 ± 0.8; −4.4 ± 0.4 | loss → loss |
| Model A, 64-32-2, 30 atoms, 2.8 Å apart, against Model A, 64-32-2, 2.8 Å apart | −2.0 | −2.6 | −1.9 | 2 of 5; 1 of 5 | −0.8 ± 0.7; −0.5 ± 0.7 | unclear → loss |
| Model B, 64-32-2, 30 atoms, 2.8 Å apart, against Model B, 64-32-2, 2.8 Å apart | −5.6 | −5.0 | −4.6 | 0 of 5; 0 of 5 | −4.0 ± 0.7; −3.8 ± 0.7 | loss → loss |

**Training set and placement rule of Model B (4-2)**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart (the published pipeline) | 14,419 | 57.3% (2,322) | 11,774 (82%) | 55.0% (3,052) | 10,946 (76%) | 50.7% (3,489) | 10,450 (72%) | 1,167 of 2,837 (41.1%) |
| Model B, original training set, 2.4 Å apart | 17,683 | 64.6% (2,617) | 14,721 (83%) | 62.0% (3,441) | 13,782 (78%) | 57.3% (3,944) | 13,213 (75%) | 1,327 of 2,837 (46.8%) |
| Model B, original training set, moved to the centre of its region | 13,984 | 59.5% (2,408) | 11,267 (81%) | 57.2% (3,172) | 10,412 (74%) | 52.6% (3,621) | 9,910 (71%) | 1,213 of 2,837 (42.8%) |
| Model B, + hard negatives, 2.8 Å apart | 11,486 | 53.2% (2,153) | 9,021 (79%) | 51.2% (2,842) | 8,244 (72%) | 46.4% (3,199) | 7,829 (68%) | 1,046 of 2,837 (36.9%) |
| Model B, + hard negatives, 2.4 Å apart | 14,297 | 60.7% (2,457) | 11,485 (80%) | 58.6% (3,253) | 10,588 (74%) | 53.3% (3,674) | 10,113 (71%) | 1,217 of 2,837 (42.9%) |
| Model B, + hard negatives, moved to the centre of its region | 11,138 | 55.0% (2,229) | 8,608 (77%) | 52.7% (2,923) | 7,837 (70%) | 47.7% (3,287) | 7,426 (67%) | 1,058 of 2,837 (37.3%) |
| Model B, + near-miss negatives, 2.8 Å apart | 12,802 | 60.7% (2,458) | 10,012 (78%) | 58.4% (3,242) | 9,137 (71%) | 53.2% (3,664) | 8,652 (68%) | 1,206 of 2,837 (42.5%) |
| Model B, + near-miss negatives, 2.4 Å apart | 15,177 | 64.9% (2,628) | 12,174 (80%) | 63.0% (3,497) | 11,204 (74%) | 57.6% (3,965) | 10,674 (70%) | 1,337 of 2,837 (47.1%) |
| Model B, + near-miss negatives, moved to the centre of its region | 12,375 | 62.9% (2,546) | 9,517 (77%) | 60.3% (3,345) | 8,638 (70%) | 54.8% (3,776) | 8,153 (66%) | 1,230 of 2,837 (43.4%) |
| Model B, + near-miss and hard negatives, 2.8 Å apart | 11,221 | 57.6% (2,331) | 8,534 (76%) | 55.4% (3,072) | 7,701 (69%) | 49.8% (3,428) | 7,284 (65%) | 1,097 of 2,837 (38.7%) |
| Model B, + near-miss and hard negatives, 2.4 Å apart (the reference pipeline) | 13,562 | 63.4% (2,569) | 10,604 (78%) | 61.2% (3,395) | 9,673 (71%) | 55.4% (3,814) | 9,189 (68%) | 1,245 of 2,837 (43.9%) |
| Model B, + near-miss and hard negatives, moved to the centre of its region | 10,834 | 59.6% (2,413) | 8,079 (75%) | 57.1% (3,167) | 7,249 (67%) | 51.4% (3,539) | 6,822 (63%) | 1,126 of 2,837 (39.7%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, original training set, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +6.4 | +6.0 | +5.2 | 5 of 5; 5 of 5 | +6.7 ± 0.4; +5.4 ± 0.2 | gain → gain |
| Model B, original training set, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +2.4 | +2.5 | +2.3 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, + hard negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | −1.7 | −1.2 | −1.3 | 2 of 5; 1 of 5 | −0.6 ± 1.8; −0.8 ± 1.7 | unclear → unclear |
| Model B, + hard negatives, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +3.5 | +3.9 | +3.0 | 5 of 5; 5 of 5 | +4.2 ± 1.1; +3.3 ± 1.0 | gain → gain |
| Model B, + hard negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +0.7 | +0.9 | +0.6 | 3 of 5; 4 of 5 | –; – | unclear → unclear |
| Model B, + near-miss negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +4.6 | +4.9 | +4.2 | 4 of 5; 5 of 5 | +5.2 ± 0.5; +4.5 ± 0.5 | gain → gain |
| Model B, + near-miss negatives, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +7.4 | +7.9 | +6.8 | 4 of 5; 5 of 5 | +8.8 ± 0.7; +7.6 ± 0.6 | gain → gain |
| Model B, + near-miss negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +7.3 | +7.3 | +6.6 | 4 of 5; 5 of 5 | –; – | gain → gain |
| Model B, + near-miss and hard negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +3.4 | +3.8 | +2.9 | 4 of 5; 5 of 5 | +4.2 ± 1.0; +3.6 ± 0.6 | gain → gain |
| Model B, + near-miss and hard negatives, 2.4 Å apart (the reference pipeline), against Model B, original training set, 2.8 Å apart (the published pipeline) | +6.7 | +7.2 | +5.9 | 5 of 5; 5 of 5 | +7.7 ± 1.3; +6.3 ± 0.8 | gain → gain |
| Model B, + near-miss and hard negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +6.1 | +6.3 | +5.4 | 5 of 5; 5 of 5 | –; – | gain → gain |

**Training set of Model B, 64-32-2 network**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 64-32-2, 2.8 Å apart | 14,621 | 56.5% (2,289) | 12,025 (82%) | 53.8% (2,987) | 11,244 (77%) | 49.9% (3,439) | 10,738 (73%) | 1,150 of 2,837 (40.5%) |
| Model B, + hard negatives, 64-32-2, 2.8 Å apart | 11,659 | 52.4% (2,121) | 9,232 (79%) | 50.1% (2,780) | 8,502 (73%) | 45.7% (3,146) | 8,085 (69%) | 1,025 of 2,837 (36.1%) |
| Model B, + near-miss negatives, 64-32-2, 2.8 Å apart | 13,040 | 59.8% (2,420) | 10,318 (79%) | 57.7% (3,199) | 9,450 (72%) | 52.5% (3,618) | 8,982 (69%) | 1,198 of 2,837 (42.2%) |
| Model B, + near-miss and hard negatives, 64-32-2, 2.8 Å apart | 11,318 | 56.9% (2,305) | 8,685 (77%) | 54.8% (3,037) | 7,864 (69%) | 49.5% (3,412) | 7,438 (66%) | 1,107 of 2,837 (39.0%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, + hard negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | −2.1 | −1.6 | −1.7 | 1 of 5; 0 of 5 | −0.6 ± 1.1; −0.6 ± 0.7 | unclear → loss |
| Model B, + near-miss negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | +4.1 | +5.0 | +4.2 | 5 of 5; 5 of 5 | +4.2 ± 0.9; +3.9 ± 0.5 | gain → gain |
| Model B, + near-miss and hard negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | +3.4 | +4.2 | +3.5 | 4 of 5; 5 of 5 | +3.6 ± 1.0; +3.2 ± 0.7 | gain → gain |

**Neighbouring waters as an input (Model C) and the swap step**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | 13,562 | 63.4% (2,569) | 10,604 (78%) | 61.2% (3,395) | 9,673 (71%) | 55.4% (3,814) | 9,189 (68%) | 1,245 of 2,837 (43.9%) |
| Model B, same training points as C (control) | 13,340 | 63.7% (2,580) | 10,383 (78%) | 61.2% (3,395) | 9,469 (71%) | 55.4% (3,817) | 8,986 (67%) | 1,237 of 2,837 (43.6%) |
| Model C, two-pass | 14,091 | 62.9% (2,549) | 11,169 (79%) | 60.8% (3,370) | 10,240 (73%) | 55.1% (3,792) | 9,759 (69%) | 1,243 of 2,837 (43.8%) |
| Model C, two-pass, repeated once | 14,315 | 64.2% (2,602) | 11,340 (79%) | 61.9% (3,431) | 10,405 (73%) | 56.3% (3,876) | 9,898 (69%) | 1,274 of 2,837 (44.9%) |
| Model C, one water at a time | 14,239 | 64.0% (2,593) | 11,272 (79%) | 61.6% (3,418) | 10,342 (73%) | 55.7% (3,839) | 9,857 (69%) | 1,246 of 2,837 (43.9%) |
| Model C trained on crystal-water context, two-pass | 14,843 | 62.1% (2,517) | 11,970 (81%) | 60.0% (3,326) | 11,062 (75%) | 54.8% (3,771) | 10,565 (71%) | 1,254 of 2,837 (44.2%) |
| Model C trained on crystal-water context, repeated once | 15,335 | 63.0% (2,551) | 12,414 (81%) | 61.1% (3,388) | 11,478 (75%) | 55.6% (3,828) | 10,979 (72%) | 1,277 of 2,837 (45.0%) |
| Model C trained on crystal-water context, repeated twice | 15,687 | 62.5% (2,532) | 12,787 (82%) | 60.4% (3,352) | 11,866 (76%) | 55.0% (3,785) | 11,378 (73%) | 1,253 of 2,837 (44.2%) |
| Model C trained on crystal-water context, one water at a time | 15,653 | 61.6% (2,495) | 12,810 (82%) | 59.6% (3,308) | 11,904 (76%) | 54.4% (3,746) | 11,398 (73%) | 1,251 of 2,837 (44.1%) |
| Oracle: crystal waters as context at test time | 12,385 | 68.6% (2,777) | 9,248 (75%) | 64.3% (3,565) | 8,361 (68%) | 58.0% (3,994) | 7,876 (64%) | 1,217 of 2,837 (42.9%) |
| Strict check: Model C, two-pass, training context from X-ray-only first-pass models | 14,125 | 62.9% (2,546) | 11,213 (79%) | 60.4% (3,350) | 10,306 (73%) | 55.0% (3,786) | 9,815 (69%) | 1,240 of 2,837 (43.7%) |
| Strict check: the same, repeated once | 14,360 | 63.2% (2,559) | 11,431 (80%) | 61.0% (3,383) | 10,502 (73%) | 55.5% (3,825) | 10,002 (70%) | 1,266 of 2,837 (44.6%) |
| Model B + swap step | 13,862 | 63.2% (2,560) | 10,912 (79%) | 61.0% (3,386) | 9,978 (72%) | 55.2% (3,803) | 9,493 (68%) | 1,243 of 2,837 (43.8%) |
| Model B (control) + swap step | 13,654 | 63.7% (2,581) | 10,694 (78%) | 61.2% (3,397) | 9,778 (72%) | 55.5% (3,820) | 9,290 (68%) | 1,239 of 2,837 (43.7%) |
| Model C, two-pass + swap step | 14,358 | 62.8% (2,542) | 11,444 (80%) | 60.7% (3,365) | 10,511 (73%) | 55.0% (3,789) | 10,027 (70%) | 1,247 of 2,837 (44.0%) |
| Model C, two-pass, repeated once + swap step | 14,551 | 64.2% (2,600) | 11,577 (80%) | 61.9% (3,431) | 10,639 (73%) | 56.3% (3,878) | 10,128 (70%) | 1,278 of 2,837 (45.0%) |
| Model C, two-pass + swap step scored by Model C | 14,419 | 62.7% (2,541) | 11,501 (80%) | 60.7% (3,368) | 10,564 (73%) | 55.1% (3,793) | 10,079 (70%) | 1,252 of 2,837 (44.1%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart), against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +2.4 | +3.0 | +2.3 | 4 of 5; 4 of 5 | –; – | gain → gain |
| Model B, same training points as C (control), against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.7 | +0.5 | +0.5 | 4 of 5; 3 of 5 | +0.1 ± 0.5; +0.1 ± 0.5 | unclear → unclear |
| Model C, two-pass, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.3 | −1.2 | −1.1 | 3 of 5; 2 of 5 | −0.1 ± 1.3; −0.4 ± 1.0 | unclear → unclear |
| Model C, two-pass, against Model B, same training points as C (control) | −1.7 | −1.5 | −1.4 | 0 of 5; 0 of 5 | −0.2 ± 1.5; −0.5 ± 1.5 | unclear → unclear |
| Model C, two-pass, repeated once, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.1 | −0.3 | −0.1 | 4 of 5; 3 of 5 | +0.0 ± 0.9; −0.3 ± 0.8 | unclear → unclear |
| Model C, two-pass, repeated once, against Model B, same training points as C (control) | −0.6 | −0.6 | −0.4 | 2 of 5; 2 of 5 | +0.0 ± 1.3; −0.3 ± 1.3 | unclear → unclear |
| Model C, one water at a time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.3 | −0.5 | −0.6 | 3 of 5; 2 of 5 | –; – | unclear → unclear |
| Model C, one water at a time, against Model B, same training points as C (control) | −0.7 | −0.7 | −0.8 | 2 of 5; 0 of 5 | –; – | unclear → unclear |
| Model C trained on crystal-water context, two-pass, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −2.8 | −2.8 | −2.3 | 1 of 5; 0 of 5 | −2.2 ± 0.8; −2.3 ± 0.5 | loss → loss |
| Model C trained on crystal-water context, two-pass, against Model B, same training points as C (control) | −3.0 | −3.0 | −2.5 | 0 of 5; 0 of 5 | −2.1 ± 0.5; −2.1 ± 0.8 | loss → loss |
| Model C trained on crystal-water context, repeated once, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −2.1 | −2.0 | −1.9 | 0 of 5; 0 of 5 | −1.5 ± 0.8; −1.4 ± 0.4 | loss → loss |
| Model C trained on crystal-water context, repeated once, against Model B, same training points as C (control) | −2.4 | −2.2 | −2.0 | 0 of 5; 0 of 5 | −1.5 ± 0.5; −1.3 ± 0.8 | loss → loss |
| Model C trained on crystal-water context, repeated twice, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −2.7 | −2.7 | −2.7 | 0 of 5; 0 of 5 | −2.1 ± 0.8; −2.1 ± 0.6 | loss → loss |
| Model C trained on crystal-water context, repeated twice, against Model B, same training points as C (control) | −3.2 | −3.0 | −3.0 | 0 of 5; 0 of 5 | −1.9 ± 0.5; −2.0 ± 0.8 | loss → loss |
| Model C trained on crystal-water context, one water at a time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −3.6 | −3.6 | −3.3 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model C trained on crystal-water context, one water at a time, against Model B, same training points as C (control) | −4.1 | −3.9 | −3.5 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Oracle: crystal waters as context at test time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +7.4 | +5.4 | +5.1 | 5 of 5; 5 of 5 | +7.3 ± 1.6; +4.3 ± 1.7 | gain → gain |
| Strict check: Model C, two-pass, training context from X-ray-only first-pass models, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.4 | −1.7 | −1.3 | 1 of 5; 1 of 5 | −0.7 ± 1.4; −0.8 ± 1.2 | unclear → unclear |
| Strict check: Model C, two-pass, training context from X-ray-only first-pass models, against Model B, same training points as C (control) | −1.8 | −1.9 | −1.5 | 0 of 5; 0 of 5 | −0.8 ± 1.7; −0.9 ± 1.6 | unclear → unclear |
| Strict check: the same, repeated once, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.2 | −1.2 | −0.9 | 2 of 5; 2 of 5 | −0.9 ± 1.2; −0.9 ± 1.0 | unclear → unclear |
| Strict check: the same, repeated once, against Model B, same training points as C (control) | −1.7 | −1.6 | −1.2 | 0 of 5; 0 of 5 | −1.0 ± 1.4; −0.9 ± 1.3 | unclear → unclear |
| Model B + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.6 | −0.6 | −0.6 | 0 of 5; 0 of 5 | –; – | unclear → unclear |
| Model B (control) + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.1 | −0.2 | −0.1 | 3 of 5; 1 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.7 | −1.6 | −1.4 | 1 of 5; 1 of 5 | –; – | loss → loss |
| Model C, two-pass + swap step, against Model B, same training points as C (control) | −2.2 | −1.9 | −1.8 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model C, two-pass, repeated once + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.3 | −0.5 | −0.3 | 3 of 5; 2 of 5 | –; – | unclear → unclear |
| Model C, two-pass, repeated once + swap step, against Model B, same training points as C (control) | −0.8 | −0.8 | −0.6 | 2 of 5; 1 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step scored by Model C, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.7 | −1.6 | −1.5 | 1 of 5; 1 of 5 | –; – | loss → loss |
| Model C, two-pass + swap step scored by Model C, against Model B, same training points as C (control) | −2.2 | −1.9 | −1.7 | 0 of 5; 0 of 5 | –; – | loss → loss |

**Negatives mined from the pipeline's own mistakes**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B retrained with placed blockers | 12,570 | 60.0% (2,428) | 9,820 (78%) | 58.2% (3,226) | 8,935 (71%) | 52.7% (3,631) | 8,482 (67%) | 1,203 of 2,837 (42.4%) |
| Model B retrained with high-score near misses | 9,288 | 52.4% (2,121) | 6,850 (74%) | 50.2% (2,786) | 6,090 (66%) | 45.1% (3,106) | 5,714 (62%) | 985 of 2,837 (34.7%) |
| Model B retrained with blockers + high-score near misses | 9,644 | 54.1% (2,192) | 7,182 (74%) | 51.7% (2,868) | 6,431 (67%) | 46.1% (3,173) | 6,085 (63%) | 981 of 2,837 (34.6%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B retrained with placed blockers, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −2.3 | −1.9 | −1.4 | 1 of 5; 1 of 5 | −3.9 ± 0.9; −3.5 ± 1.3 | loss → unclear |
| Model B retrained with high-score near misses, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −3.2 | −3.0 | −2.4 | 0 of 5; 1 of 5 | −1.9 ± 1.3; −1.6 ± 1.3 | loss → unclear |
| Model B retrained with blockers + high-score near misses, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −2.6 | −2.6 | −2.6 | 0 of 5; 0 of 5 | −3.0 ± 2.0; −2.7 ± 2.1 | unclear → unclear |

**Second stage that re-orders the placed waters**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| second stage, one fit | 13,718 | 69.7% (2,822) | 10,516 (77%) | 66.9% (3,709) | 9,530 (69%) | 60.5% (4,166) | 9,002 (66%) | 1,344 of 2,837 (47.4%) |
| second stage, one fit, every placed water | 13,718 | 69.7% (2,822) | 10,516 (77%) | 66.9% (3,709) | 9,530 (69%) | 60.5% (4,166) | 9,002 (66%) | 1,344 of 2,837 (47.4%) |
| second stage, mean of five fits | 13,781 | 71.2% (2,882) | 10,508 (76%) | 68.3% (3,788) | 9,502 (69%) | 61.8% (4,253) | 8,964 (65%) | 1,371 of 2,837 (48.3%) |
| second stage trained on shuffled labels (control) | 13,304 | 58.4% (2,365) | 10,603 (80%) | 56.0% (3,109) | 9,772 (73%) | 50.9% (3,506) | 9,324 (70%) | 1,141 of 2,837 (40.2%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| second stage, one fit, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +6.4 | +5.9 | +5.5 | 5 of 5; 5 of 5 | +6.6 ± 0.6; +5.8 ± 0.4 | gain → gain |
| second stage, one fit, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +8.8 | +8.9 | +7.7 | 5 of 5; 5 of 5 | +8.9 ± 0.6; +7.9 ± 0.4 | gain → gain |
| second stage, one fit, every placed water, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +6.4 | +5.9 | +5.5 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage, mean of five fits, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +8.0 | +7.4 | +6.9 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage, mean of five fits, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +10.3 | +10.4 | +9.0 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage trained on shuffled labels (control), against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −5.0 | −5.4 | −4.7 | 0 of 5; 0 of 5 | –; – | loss → loss |

The second stage's thresholds were set to match the reference pipeline's false count; by this tally its lists end at or below it (false waters, deposited: second stage, one fit 10,516; second stage, mean of five fits 10,508; reference pipeline 10,604).

**Tied scores: the same pipelines with the ensemble averaged in double precision**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart, ensemble in double precision | 14,422 | 57.1% (2,313) | 11,792 (82%) | 55.0% (3,050) | 10,959 (76%) | 50.6% (3,487) | 10,462 (73%) | 1,174 of 2,837 (41.4%) |
| reference pipeline, ensemble in double precision | 13,563 | 63.4% (2,569) | 10,605 (78%) | 61.2% (3,395) | 9,674 (71%) | 55.4% (3,814) | 9,190 (68%) | 1,245 of 2,837 (43.9%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart, ensemble in double precision, against Model B, original training set, 2.8 Å apart (the published pipeline) | −0.2 | −0.0 | −0.0 | 0 of 5; 2 of 5 | –; – | unclear → unclear |
| Model B, original training set, 2.8 Å apart, ensemble in double precision, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −2.0 | −2.2 | −1.9 | 0 of 5; 0 of 5 | –; – | loss → loss |
| reference pipeline, ensemble in double precision, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.0 | +0.0 | −0.0 | 0 of 5; 0 of 5 | –; – | unclear → unclear |
| reference pipeline, ensemble in double precision, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +2.4 | +3.0 | +2.3 | 4 of 5; 4 of 5 | –; – | gain → gain |

The energy baseline's scores were stored in single precision, where every point with an energy below about −17 has p = 1 exactly, and tied points were placed in the order of the grid. Ordered by the energy, energy alone recovers 60.2% instead of 58.4% at 2.8 Å (15,330 against 15,413 false); with the ties in random order, 58.6–59.6% (10 draws). Network ensembles tie as well, because the mean of five single-precision probabilities takes few distinct values near 1. Model B, original training set, 2.8 Å apart (the published pipeline): 205,760 of 702,338 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,322 → 2,313 and false 11,774 → 11,792 (−0.22 points at the same false count); reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): 10,636 of 382,346 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,569 → 2,569 and false 10,604 → 10,605 (+0.00 points at the same false count). Differences below 1 point are not read as gains or losses.

**Random points, tallied the same way** (mean of 10 draws, lowest–highest draw in brackets; points more than 2.4 Å apart)

| Points | placed | recovered, deposited | false, deposited | false, all five | false waters that all five explains | missing waters found |
|---|---|---|---|---|---|---|
| the reference pipeline | 13,562 | 63.4% (2,569) | 10,604 (78%) | 9,189 (68%) | 1,415 (13.3% of the false) | 1,245 of 2,837 (43.9%) |
| random candidate points, as many per structure as the reference pipeline places | 13,562 | 13.4% (542) | 12,975 (96%) | 12,623 (93%) | 352 (2.7% of the false) | 324 of 2,837 (11.4%; 295–354) |
| random points with the reference pipeline's surroundings: as many on a deposited water, beside one and isolated | 13,562 | 67.0% (2,715) | 10,604 (78%) | 10,293 (76%) | 311 (2.9% of the false) | 288 of 2,837 (10.2%; 269–316) |

The reference pipeline's placed waters: 2,958 within 1 Å of a deposited water, 2,646 beside one (1–2.4 Å), 7,958 isolated.

**Carried waters are placed with some error: the same recovery within 1.5 Å**

| Pipeline | deposited internal waters, within 1 Å | within 1.5 Å | missing waters, within 1 Å | within 1.5 Å |
|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart (the published pipeline) | 57.3% (2,322) | 80.0% (3,238) | 41.1% (1,167) | 64.8% (1,838) |
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | 63.4% (2,569) | 86.5% (3,505) | 43.9% (1,245) | 67.0% (1,900) |
| second stage, mean of five fits | 71.2% (2,882) | 89.7% (3,631) | 48.3% (1,371) | 69.9% (1,983) |
| random candidate points | 13.4% (542) | 34.7% (1,406) | 11.4% (324) | 30.1% (854) |
| random points with the reference pipeline's surroundings | 67.0% (2,715) | 78.8% (3,191) | 10.2% (288) | 27.2% (772) |

**The reference pipeline, structure by structure**

| Structure | placed | recovered, deposited | false, deposited | recovered, all five | false, all five | false waters that all five explains | missing waters found |
|---|---|---|---|---|---|---|---|
| 8OM1 | 2,825 | 61.4% (949) | 1,719 (61%) | 59.1% (984) | 1,680 (59%) | 39 (2.3% of the false) | 35 of 119 (29.4%) |
| 7O71 | 2,806 | 66.3% (606) | 2,135 (76%) | 55.1% (747) | 1,974 (70%) | 161 (7.5% of the false) | 141 of 441 (32.0%) |
| 7R44 | 2,515 | 75.7% (405) | 2,032 (81%) | 59.1% (798) | 1,586 (63%) | 446 (21.9% of the false) | 393 of 816 (48.2%) |
| 7ZMB | 2,630 | 58.0% (512) | 2,053 (78%) | 52.9% (643) | 1,898 (72%) | 155 (7.5% of the false) | 131 of 333 (39.3%) |
| 6YJ4 | 2,786 | 55.7% (97) | 2,665 (96%) | 49.3% (642) | 2,051 (74%) | 614 (23.0% of the false) | 545 of 1,128 (48.3%) |

**Readings: 76 of 82 comparisons read the same against the deposited waters and against all five (53 of the 55 read as a gain or a loss keep that reading); 0 turn from a gain into a loss or back.** The ones that change: Model B, 4-2, 2.4 Å apart against Dowser energy alone, ties ordered by the energy, 2.4 Å apart: unclear → loss (−1.3 → −1.3 points); Model B, 64-32-2, 2.8 Å apart against Dowser energy alone (E ≤ 0), 2.8 Å apart: unclear → loss (−0.8 → −1.2 points); Model A, 64-32-2, 30 atoms, 2.8 Å apart against Model A, 64-32-2, 2.8 Å apart: unclear → loss (−2.0 → −1.9 points); Model B, + hard negatives, 64-32-2, 2.8 Å apart against Model B, original training set, 64-32-2, 2.8 Å apart: unclear → loss (−2.1 → −1.7 points); Model B retrained with placed blockers against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): loss → unclear (−2.3 → −1.4 points); Model B retrained with high-score near misses against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): loss → unclear (−3.2 → −2.4 points).

#### Complex I, leave-one-structure-out

53 of 53 pipelines give their published numbers again (placed, recovered and false against the deposited waters; where published, the mean and spread over seeds and the same-false gain). Second-stage rows may differ by one water: their stored scores are single precision and one water sits on the threshold. No earlier number exists for: Dowser energy alone, ties ordered by the energy, 2.8 Å apart; Dowser energy alone, ties ordered by the energy, 2.4 Å apart; Model B, original training set, 2.8 Å apart, ensemble in double precision; reference pipeline, ensemble in double precision. Not rebuilt: Strict check: Model C, two-pass, training context from X-ray-only first-pass models (no stored scores for this split); Strict check: the same, repeated once (no stored scores for this split).

**Physics inputs: Model A (70 inputs) against Model B (75 inputs)**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Dowser energy alone (E ≤ 0), 2.8 Å apart | 18,119 | 58.4% (2,367) | 15,413 (85%) | 56.6% (3,139) | 14,549 (80%) | 52.7% (3,631) | 13,998 (77%) | 1,264 of 2,837 (44.6%) |
| Dowser energy alone, ties ordered by the energy, 2.8 Å apart | 18,107 | 60.2% (2,440) | 15,330 (85%) | 58.2% (3,228) | 14,449 (80%) | 54.2% (3,730) | 13,894 (77%) | 1,290 of 2,837 (45.5%) |
| Dowser energy alone (E ≤ 0), 2.4 Å apart | 22,335 | 66.3% (2,686) | 19,293 (86%) | 64.1% (3,554) | 18,329 (82%) | 59.6% (4,104) | 17,712 (79%) | 1,418 of 2,837 (50.0%) |
| Dowser energy alone, ties ordered by the energy, 2.4 Å apart | 22,316 | 67.1% (2,719) | 19,233 (86%) | 64.8% (3,596) | 18,259 (82%) | 60.3% (4,153) | 17,640 (79%) | 1,434 of 2,837 (50.5%) |
| Model A, 4-2, 2.8 Å apart | 18,292 | 50.4% (2,043) | 16,011 (88%) | 48.7% (2,702) | 15,291 (84%) | 45.3% (3,123) | 14,825 (81%) | 1,080 of 2,837 (38.1%) |
| Model A, 4-2, 2.4 Å apart | 22,008 | 56.8% (2,300) | 19,450 (88%) | 54.9% (3,044) | 18,637 (85%) | 51.2% (3,524) | 18,102 (82%) | 1,224 of 2,837 (43.1%) |
| Model B, 4-2, 2.8 Å apart (the published pipeline) | 13,344 | 61.9% (2,506) | 10,514 (79%) | 59.9% (3,325) | 9,613 (72%) | 54.8% (3,774) | 9,108 (68%) | 1,268 of 2,837 (44.7%) |
| Model B, 4-2, 2.4 Å apart | 15,915 | 67.5% (2,732) | 12,839 (81%) | 65.8% (3,648) | 11,828 (74%) | 60.2% (4,149) | 11,266 (71%) | 1,417 of 2,837 (49.9%) |
| Model A, 64-32-2, 2.8 Å apart | 18,202 | 51.3% (2,076) | 15,905 (87%) | 49.4% (2,742) | 15,180 (83%) | 45.9% (3,164) | 14,710 (81%) | 1,088 of 2,837 (38.4%) |
| Model A, 64-32-2, 2.4 Å apart | 21,795 | 56.8% (2,301) | 19,236 (88%) | 55.2% (3,063) | 18,414 (84%) | 51.5% (3,549) | 17,869 (82%) | 1,248 of 2,837 (44.0%) |
| Model B, 64-32-2, 2.8 Å apart | 13,401 | 60.9% (2,466) | 10,625 (79%) | 58.7% (3,257) | 9,751 (73%) | 53.9% (3,714) | 9,247 (69%) | 1,248 of 2,837 (44.0%) |
| Model B, 64-32-2, 2.4 Å apart | 16,022 | 66.7% (2,702) | 12,985 (81%) | 64.5% (3,579) | 12,015 (75%) | 59.3% (4,085) | 11,454 (71%) | 1,383 of 2,837 (48.7%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Dowser energy alone, ties ordered by the energy, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | +1.8 | +1.6 | +1.5 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Dowser energy alone, ties ordered by the energy, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | +0.8 | +0.8 | +0.7 | 5 of 5; 5 of 5 | –; – | unclear → unclear |
| Model A, 4-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | −8.1 | −8.0 | −7.7 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −9.9 | −9.6 | −9.1 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −9.5 | −9.2 | −8.5 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 4-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −10.3 | −10.0 | −9.3 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Model A, 4-2, 2.8 Å apart | +16.3 | +16.8 | +15.6 | 5 of 5; 5 of 5 | +16.3 ± 0.3; +15.2 ± 0.7 | gain → gain |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Dowser energy alone (E ≤ 0), 2.8 Å apart | +5.3 | +5.4 | +5.0 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 4-2, 2.8 Å apart (the published pipeline), against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | +3.4 | +3.5 | +3.3 | 4 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 4-2, 2.4 Å apart, against Model A, 4-2, 2.4 Å apart | +15.9 | +16.8 | +15.5 | 5 of 5; 5 of 5 | +16.4 ± 0.9; +15.4 ± 0.5 | gain → gain |
| Model B, 4-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | +3.6 | +4.6 | +4.2 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 4-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +2.9 | +3.9 | +3.5 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model A, 64-32-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | −7.3 | −7.3 | −7.0 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | −9.1 | −8.9 | −8.5 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | −9.5 | −8.9 | −8.1 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model A, 64-32-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | −10.3 | −9.6 | −8.8 | 0 of 5; 0 of 5 | –; – | loss → loss |
| Model B, 64-32-2, 2.8 Å apart, against Model A, 64-32-2, 2.8 Å apart | +14.0 | +14.0 | +13.2 | 5 of 5; 5 of 5 | +13.9 ± 0.9; +13.3 ± 0.7 | gain → gain |
| Model B, 64-32-2, 2.8 Å apart, against Dowser energy alone (E ≤ 0), 2.8 Å apart | +4.3 | +4.0 | +3.9 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 64-32-2, 2.8 Å apart, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | +2.4 | +2.2 | +2.3 | 4 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 64-32-2, 2.4 Å apart, against Model A, 64-32-2, 2.4 Å apart | +14.6 | +14.7 | +13.5 | 5 of 5; 5 of 5 | +14.5 ± 0.5; +13.8 ± 0.3 | gain → gain |
| Model B, 64-32-2, 2.4 Å apart, against Dowser energy alone (E ≤ 0), 2.4 Å apart | +2.7 | +3.2 | +3.2 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, 64-32-2, 2.4 Å apart, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +2.0 | +2.6 | +2.5 | 4 of 5; 5 of 5 | –; – | gain → gain |

**Thirty nearest atoms instead of ten**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model A, 4-2, 30 atoms, 2.8 Å apart | 17,052 | 48.1% (1,949) | 14,890 (87%) | 46.8% (2,596) | 14,183 (83%) | 43.9% (3,023) | 13,713 (80%) | 1,074 of 2,837 (37.9%) |
| Model B, 4-2, 30 atoms, 2.8 Å apart | 13,746 | 59.6% (2,414) | 11,014 (80%) | 57.5% (3,191) | 10,152 (74%) | 52.9% (3,641) | 9,643 (70%) | 1,227 of 2,837 (43.2%) |
| Model A, 64-32-2, 30 atoms, 2.8 Å apart | 16,948 | 49.1% (1,988) | 14,733 (87%) | 47.9% (2,657) | 14,007 (83%) | 44.6% (3,070) | 13,554 (80%) | 1,082 of 2,837 (38.1%) |
| Model B, 64-32-2, 30 atoms, 2.8 Å apart | 13,500 | 58.0% (2,349) | 10,870 (81%) | 56.2% (3,118) | 10,019 (74%) | 52.1% (3,591) | 9,505 (70%) | 1,242 of 2,837 (43.8%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model A, 4-2, 30 atoms, 2.8 Å apart, against Model A, 4-2, 2.8 Å apart | −1.8 | −1.2 | −0.7 | 1 of 5; 2 of 5 | −1.4 ± 0.9; −1.3 ± 0.8 | unclear → unclear |
| Model B, 4-2, 30 atoms, 2.8 Å apart, against Model B, 4-2, 2.8 Å apart (the published pipeline) | −2.6 | −2.8 | −2.4 | 0 of 5; 1 of 5 | −2.9 ± 0.8; −2.8 ± 0.5 | loss → loss |
| Model A, 64-32-2, 30 atoms, 2.8 Å apart, against Model A, 64-32-2, 2.8 Å apart | −1.5 | −0.8 | −0.6 | 2 of 5; 2 of 5 | −0.3 ± 0.9; +0.2 ± 0.4 | unclear → unclear |
| Model B, 64-32-2, 30 atoms, 2.8 Å apart, against Model B, 64-32-2, 2.8 Å apart | −3.0 | −2.7 | −1.9 | 0 of 5; 1 of 5 | −2.2 ± 0.7; −1.9 ± 0.5 | loss → loss |

**Training set and placement rule of Model B (4-2)**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart (the published pipeline) | 13,344 | 61.9% (2,506) | 10,514 (79%) | 59.9% (3,325) | 9,613 (72%) | 54.8% (3,774) | 9,108 (68%) | 1,268 of 2,837 (44.7%) |
| Model B, original training set, 2.4 Å apart | 15,915 | 67.5% (2,732) | 12,839 (81%) | 65.8% (3,648) | 11,828 (74%) | 60.2% (4,149) | 11,266 (71%) | 1,417 of 2,837 (49.9%) |
| Model B, original training set, moved to the centre of its region | 12,900 | 63.4% (2,567) | 10,027 (78%) | 61.4% (3,404) | 9,117 (71%) | 55.9% (3,851) | 8,621 (67%) | 1,284 of 2,837 (45.3%) |
| Model B, + hard negatives, 2.8 Å apart | 11,279 | 60.0% (2,428) | 8,539 (76%) | 57.8% (3,205) | 7,681 (68%) | 52.1% (3,586) | 7,252 (64%) | 1,158 of 2,837 (40.8%) |
| Model B, + hard negatives, 2.4 Å apart | 13,488 | 65.8% (2,664) | 10,480 (78%) | 63.6% (3,530) | 9,515 (71%) | 57.7% (3,976) | 9,019 (67%) | 1,312 of 2,837 (46.2%) |
| Model B, + hard negatives, moved to the centre of its region | 10,925 | 61.5% (2,492) | 8,136 (74%) | 59.0% (3,271) | 7,279 (67%) | 53.1% (3,657) | 6,854 (63%) | 1,165 of 2,837 (41.1%) |
| Model B, + near-miss negatives, 2.8 Å apart | 13,033 | 61.2% (2,478) | 10,238 (79%) | 59.4% (3,293) | 9,338 (72%) | 54.1% (3,727) | 8,853 (68%) | 1,249 of 2,837 (44.0%) |
| Model B, + near-miss negatives, 2.4 Å apart | 15,234 | 67.1% (2,718) | 12,166 (80%) | 64.9% (3,601) | 11,189 (73%) | 59.0% (4,063) | 10,671 (70%) | 1,345 of 2,837 (47.4%) |
| Model B, + near-miss negatives, moved to the centre of its region | 12,595 | 63.3% (2,562) | 9,731 (77%) | 61.2% (3,394) | 8,818 (70%) | 55.8% (3,841) | 8,331 (66%) | 1,279 of 2,837 (45.1%) |
| Model B, + near-miss and hard negatives, 2.8 Å apart | 11,203 | 60.2% (2,437) | 8,438 (75%) | 58.1% (3,221) | 7,571 (68%) | 52.5% (3,616) | 7,131 (64%) | 1,179 of 2,837 (41.6%) |
| Model B, + near-miss and hard negatives, 2.4 Å apart (the reference pipeline) | 13,323 | 66.1% (2,679) | 10,280 (77%) | 63.6% (3,529) | 9,337 (70%) | 57.6% (3,967) | 8,847 (66%) | 1,288 of 2,837 (45.4%) |
| Model B, + near-miss and hard negatives, moved to the centre of its region | 10,825 | 62.2% (2,521) | 8,007 (74%) | 59.8% (3,318) | 7,133 (66%) | 53.9% (3,715) | 6,696 (62%) | 1,194 of 2,837 (42.1%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, original training set, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +4.3 | +4.6 | +3.8 | 5 of 5; 5 of 5 | +4.8 ± 0.3; +4.0 ± 0.4 | gain → gain |
| Model B, original training set, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +1.9 | +1.8 | +1.5 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model B, + hard negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +0.1 | −0.0 | −0.4 | 4 of 5; 1 of 5 | +0.4 ± 0.5; −0.1 ± 0.8 | unclear → unclear |
| Model B, + hard negatives, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +3.9 | +3.7 | +2.9 | 5 of 5; 5 of 5 | +4.4 ± 0.7; +3.2 ± 0.9 | gain → gain |
| Model B, + hard negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +2.4 | +1.9 | +1.5 | 4 of 5; 4 of 5 | –; – | gain → gain |
| Model B, + near-miss negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | −0.5 | −0.4 | −0.5 | 2 of 5; 2 of 5 | +0.6 ± 1.3; +0.3 ± 0.5 | unclear → unclear |
| Model B, + near-miss negatives, 2.4 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +4.3 | +4.0 | +2.9 | 4 of 5; 5 of 5 | +4.7 ± 0.8; +3.8 ± 0.1 | gain → gain |
| Model B, + near-miss negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +2.1 | +2.0 | +1.8 | 4 of 5; 4 of 5 | –; – | gain → gain |
| Model B, + near-miss and hard negatives, 2.8 Å apart, against Model B, original training set, 2.8 Å apart (the published pipeline) | +0.4 | +0.4 | +0.2 | 3 of 5; 4 of 5 | +1.1 ± 0.3; +0.8 ± 0.7 | unclear → unclear |
| Model B, + near-miss and hard negatives, 2.4 Å apart (the reference pipeline), against Model B, original training set, 2.8 Å apart (the published pipeline) | +4.4 | +3.9 | +2.9 | 5 of 5; 5 of 5 | +5.0 ± 0.4; +3.8 ± 0.4 | gain → gain |
| Model B, + near-miss and hard negatives, moved to the centre of its region, against Model B, original training set, 2.8 Å apart (the published pipeline) | +3.3 | +3.0 | +2.6 | 5 of 5; 5 of 5 | –; – | gain → gain |

**Training set of Model B, 64-32-2 network**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 64-32-2, 2.8 Å apart | 13,401 | 60.9% (2,466) | 10,625 (79%) | 58.7% (3,257) | 9,751 (73%) | 53.9% (3,714) | 9,247 (69%) | 1,248 of 2,837 (44.0%) |
| Model B, + hard negatives, 64-32-2, 2.8 Å apart | 11,397 | 59.8% (2,420) | 8,685 (76%) | 57.4% (3,183) | 7,840 (69%) | 51.9% (3,576) | 7,401 (65%) | 1,156 of 2,837 (40.7%) |
| Model B, + near-miss negatives, 64-32-2, 2.8 Å apart | 13,177 | 60.4% (2,448) | 10,421 (79%) | 58.4% (3,238) | 9,543 (72%) | 53.3% (3,671) | 9,065 (69%) | 1,223 of 2,837 (43.1%) |
| Model B, + near-miss and hard negatives, 64-32-2, 2.8 Å apart | 11,387 | 61.1% (2,473) | 8,594 (75%) | 59.1% (3,279) | 7,706 (68%) | 52.9% (3,646) | 7,291 (64%) | 1,173 of 2,837 (41.3%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, + hard negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | +0.8 | +0.7 | +0.3 | 4 of 5; 4 of 5 | +0.6 ± 0.8; +0.1 ± 0.8 | unclear → unclear |
| Model B, + near-miss negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | −0.2 | −0.1 | −0.4 | 2 of 5; 2 of 5 | +1.3 ± 0.6; +1.2 ± 0.4 | unclear → unclear |
| Model B, + near-miss and hard negatives, 64-32-2, 2.8 Å apart, against Model B, original training set, 64-32-2, 2.8 Å apart | +2.3 | +2.8 | +1.6 | 4 of 5; 4 of 5 | +2.3 ± 0.5; +1.5 ± 0.5 | gain → gain |

**Neighbouring waters as an input (Model C) and the swap step**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | 13,323 | 66.1% (2,679) | 10,280 (77%) | 63.6% (3,529) | 9,337 (70%) | 57.6% (3,967) | 8,847 (66%) | 1,288 of 2,837 (45.4%) |
| Model B, same training points as C (control) | 13,263 | 65.8% (2,663) | 10,239 (77%) | 63.3% (3,514) | 9,295 (70%) | 57.5% (3,959) | 8,801 (66%) | 1,296 of 2,837 (45.7%) |
| Model C, two-pass | 13,793 | 66.3% (2,684) | 10,753 (78%) | 63.9% (3,546) | 9,798 (71%) | 58.1% (3,999) | 9,299 (67%) | 1,315 of 2,837 (46.4%) |
| Model C, two-pass, repeated once | 13,983 | 66.7% (2,703) | 10,921 (78%) | 64.4% (3,570) | 9,958 (71%) | 58.6% (4,035) | 9,447 (68%) | 1,332 of 2,837 (47.0%) |
| Model C, one water at a time | 13,988 | 67.7% (2,741) | 10,893 (78%) | 65.1% (3,611) | 9,929 (71%) | 59.3% (4,083) | 9,408 (67%) | 1,342 of 2,837 (47.3%) |
| Model C trained on crystal-water context, two-pass | 15,156 | 66.2% (2,680) | 12,123 (80%) | 64.3% (3,566) | 11,141 (74%) | 58.5% (4,027) | 10,629 (70%) | 1,347 of 2,837 (47.5%) |
| Model C trained on crystal-water context, repeated once | 15,704 | 66.6% (2,696) | 12,662 (81%) | 64.8% (3,593) | 11,676 (74%) | 59.1% (4,067) | 11,149 (71%) | 1,371 of 2,837 (48.3%) |
| Model C trained on crystal-water context, repeated twice | 15,920 | 66.2% (2,683) | 12,890 (81%) | 64.4% (3,572) | 11,904 (75%) | 58.7% (4,043) | 11,379 (71%) | 1,360 of 2,837 (47.9%) |
| Model C trained on crystal-water context, one water at a time | 15,892 | 66.8% (2,706) | 12,852 (81%) | 65.0% (3,604) | 11,847 (75%) | 59.5% (4,099) | 11,301 (71%) | 1,393 of 2,837 (49.1%) |
| Oracle: crystal waters as context at test time | 12,478 | 72.6% (2,941) | 9,186 (74%) | 68.0% (3,773) | 8,260 (66%) | 61.1% (4,207) | 7,782 (62%) | 1,266 of 2,837 (44.6%) |
| Model B + swap step | 13,581 | 66.6% (2,698) | 10,516 (77%) | 64.0% (3,550) | 9,573 (70%) | 57.9% (3,990) | 9,081 (67%) | 1,292 of 2,837 (45.5%) |
| Model B (control) + swap step | 13,516 | 66.0% (2,675) | 10,475 (78%) | 63.5% (3,525) | 9,531 (71%) | 57.7% (3,976) | 9,030 (67%) | 1,301 of 2,837 (45.9%) |
| Model C, two-pass + swap step | 14,025 | 66.5% (2,693) | 10,972 (78%) | 64.2% (3,559) | 10,014 (71%) | 58.3% (4,016) | 9,513 (68%) | 1,323 of 2,837 (46.6%) |
| Model C, two-pass, repeated once + swap step | 14,212 | 67.1% (2,718) | 11,130 (78%) | 64.6% (3,586) | 10,167 (72%) | 58.9% (4,054) | 9,655 (68%) | 1,336 of 2,837 (47.1%) |
| Model C, two-pass + swap step scored by Model C | 14,134 | 66.6% (2,698) | 11,073 (78%) | 64.1% (3,558) | 10,121 (72%) | 58.3% (4,013) | 9,622 (68%) | 1,315 of 2,837 (46.4%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart), against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +5.6 | +5.9 | +5.1 | 4 of 5; 5 of 5 | –; – | gain → gain |
| Model B, same training points as C (control), against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.4 | −0.3 | −0.1 | 2 of 5; 1 of 5 | +0.0 ± 0.9; +0.2 ± 0.4 | unclear → unclear |
| Model C, two-pass, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.4 | −0.2 | −0.0 | 2 of 5; 2 of 5 | +0.1 ± 0.2; +0.1 ± 0.5 | unclear → unclear |
| Model C, two-pass, against Model B, same training points as C (control) | +0.1 | +0.2 | +0.1 | 1 of 5; 3 of 5 | +0.0 ± 0.8; −0.1 ± 0.7 | unclear → unclear |
| Model C, two-pass, repeated once, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.0 | +0.1 | +0.3 | 3 of 5; 3 of 5 | +0.0 ± 0.5; +0.0 ± 0.5 | unclear → unclear |
| Model C, two-pass, repeated once, against Model B, same training points as C (control) | +0.5 | +0.4 | +0.5 | 5 of 5; 5 of 5 | −0.0 ± 0.6; −0.2 ± 0.4 | unclear → unclear |
| Model C, one water at a time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.9 | +0.9 | +1.1 | 4 of 5; 5 of 5 | –; – | unclear → gain |
| Model C, one water at a time, against Model B, same training points as C (control) | +1.5 | +1.2 | +1.3 | 5 of 5; 5 of 5 | –; – | gain → gain |
| Model C trained on crystal-water context, two-pass, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.4 | −0.9 | −1.0 | 0 of 5; 0 of 5 | −1.0 ± 0.3; −0.9 ± 0.5 | loss → loss |
| Model C trained on crystal-water context, two-pass, against Model B, same training points as C (control) | −0.9 | −0.6 | −0.9 | 2 of 5; 0 of 5 | −1.0 ± 0.9; −1.1 ± 0.6 | unclear → unclear |
| Model C trained on crystal-water context, repeated once, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.4 | −0.7 | −0.9 | 0 of 5; 1 of 5 | −1.2 ± 0.3; −0.9 ± 0.4 | loss → unclear |
| Model C trained on crystal-water context, repeated once, against Model B, same training points as C (control) | −0.9 | −0.5 | −0.8 | 1 of 5; 1 of 5 | −1.1 ± 1.1; −1.0 ± 0.8 | unclear → unclear |
| Model C trained on crystal-water context, repeated twice, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.8 | −1.2 | −1.4 | 0 of 5; 0 of 5 | −1.1 ± 0.3; −1.0 ± 0.4 | loss → loss |
| Model C trained on crystal-water context, repeated twice, against Model B, same training points as C (control) | −1.4 | −1.0 | −1.3 | 0 of 5; 0 of 5 | −1.0 ± 1.0; −1.2 ± 0.7 | unclear → unclear |
| Model C trained on crystal-water context, one water at a time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.2 | −0.6 | −0.5 | 1 of 5; 2 of 5 | –; – | loss → unclear |
| Model C trained on crystal-water context, one water at a time, against Model B, same training points as C (control) | −0.7 | −0.4 | −0.4 | 2 of 5; 2 of 5 | –; – | unclear → unclear |
| Oracle: crystal waters as context at test time, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +8.0 | +6.0 | +5.1 | 4 of 5; 5 of 5 | +8.6 ± 0.3; +5.1 ± 0.4 | gain → gain |
| Model B + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.2 | +0.1 | +0.1 | 2 of 5; 2 of 5 | –; – | unclear → unclear |
| Model B (control) + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.3 | −0.3 | −0.1 | 2 of 5; 1 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.3 | −0.1 | +0.0 | 1 of 5; 2 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step, against Model B, same training points as C (control) | +0.2 | +0.2 | +0.2 | 3 of 5; 3 of 5 | –; – | unclear → unclear |
| Model C, two-pass, repeated once + swap step, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.2 | +0.2 | +0.4 | 3 of 5; 4 of 5 | –; – | unclear → unclear |
| Model C, two-pass, repeated once + swap step, against Model B, same training points as C (control) | +0.8 | +0.6 | +0.6 | 5 of 5; 3 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step scored by Model C, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −0.2 | −0.3 | −0.1 | 2 of 5; 2 of 5 | –; – | unclear → unclear |
| Model C, two-pass + swap step scored by Model C, against Model B, same training points as C (control) | +0.3 | +0.2 | −0.0 | 3 of 5; 2 of 5 | –; – | unclear → unclear |

**Negatives mined from the pipeline's own mistakes**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B retrained with placed blockers | 12,216 | 56.7% (2,295) | 9,663 (79%) | 54.2% (3,007) | 8,884 (73%) | 49.0% (3,376) | 8,481 (69%) | 1,081 of 2,837 (38.1%) |
| Model B retrained with high-score near misses | 11,628 | 62.6% (2,535) | 8,740 (75%) | 60.7% (3,367) | 7,819 (67%) | 54.9% (3,778) | 7,362 (63%) | 1,243 of 2,837 (43.8%) |
| Model B retrained with blockers + high-score near misses | 11,933 | 57.8% (2,339) | 9,335 (78%) | 55.2% (3,063) | 8,547 (72%) | 50.1% (3,449) | 8,126 (68%) | 1,110 of 2,837 (39.1%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B retrained with placed blockers, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −8.9 | −8.8 | −8.0 | 0 of 5; 0 of 5 | −8.8 ± 0.4; −8.2 ± 0.8 | loss → loss |
| Model B retrained with high-score near misses, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −1.6 | −0.7 | −0.5 | 2 of 5; 2 of 5 | −1.5 ± 0.9; −1.3 ± 0.8 | unclear → unclear |
| Model B retrained with blockers + high-score near misses, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −7.2 | −7.4 | −6.6 | 0 of 5; 0 of 5 | −9.2 ± 1.1; −8.5 ± 1.3 | loss → loss |

**Second stage that re-orders the placed waters**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| second stage, one fit | 13,292 | 70.9% (2,870) | 10,062 (76%) | 67.7% (3,753) | 9,077 (68%) | 61.3% (4,225) | 8,552 (64%) | 1,355 of 2,837 (47.8%) |
| second stage, one fit, every placed water | 13,293 | 70.9% (2,870) | 10,063 (76%) | 67.7% (3,753) | 9,078 (68%) | 61.3% (4,225) | 8,553 (64%) | 1,355 of 2,837 (47.8%) |
| second stage, mean of five fits | 13,283 | 71.4% (2,892) | 10,023 (75%) | 68.5% (3,802) | 9,015 (68%) | 62.1% (4,279) | 8,486 (64%) | 1,387 of 2,837 (48.9%) |
| second stage trained on shuffled labels (control) | 13,058 | 60.4% (2,445) | 10,279 (79%) | 58.2% (3,227) | 9,414 (72%) | 52.8% (3,638) | 8,950 (69%) | 1,193 of 2,837 (42.1%) |
| second stage also trained on the other four structures | 13,354 | 70.9% (2,870) | 10,130 (76%) | 67.9% (3,767) | 9,132 (68%) | 61.6% (4,244) | 8,598 (64%) | 1,374 of 2,837 (48.4%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| second stage, one fit, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +4.9 | +4.4 | +4.2 | 5 of 5; 5 of 5 | +5.0 ± 0.7; +4.4 ± 0.5 | gain → gain |
| second stage, one fit, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +10.7 | +10.5 | +9.4 | 5 of 5; 5 of 5 | +10.8 ± 0.7; +9.6 ± 0.5 | gain → gain |
| second stage, one fit, every placed water, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +4.9 | +4.4 | +4.2 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage, mean of five fits, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +5.5 | +5.4 | +5.1 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage, mean of five fits, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +11.3 | +11.5 | +10.3 | 5 of 5; 5 of 5 | –; – | gain → gain |
| second stage trained on shuffled labels (control), against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | −5.8 | −5.5 | −4.9 | 0 of 5; 0 of 5 | –; – | loss → loss |
| second stage also trained on the other four structures, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +4.8 | +4.5 | +4.4 | 5 of 5; 5 of 5 | –; – | gain → gain |

The second stage's thresholds were set to match the reference pipeline's false count; by this tally its lists end at or below it (false waters, deposited: second stage, one fit 10,062; second stage, mean of five fits 10,023; reference pipeline 10,280).

**Tied scores: the same pipelines with the ensemble averaged in double precision**

| Pipeline | placed | recovered, deposited | false, deposited | recovered, + related | false, + related | recovered, all five | false, all five | missing waters found |
|---|---|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart, ensemble in double precision | 13,345 | 61.9% (2,506) | 10,515 (79%) | 59.9% (3,325) | 9,614 (72%) | 54.8% (3,774) | 9,109 (68%) | 1,268 of 2,837 (44.7%) |
| reference pipeline, ensemble in double precision | 13,323 | 66.1% (2,679) | 10,280 (77%) | 63.6% (3,529) | 9,337 (70%) | 57.6% (3,967) | 8,847 (66%) | 1,288 of 2,837 (45.4%) |

| Pipeline, against | same-false gain: deposited | + related | all five | structures with a gain (deposited; all five) | over seeds or refits (deposited; all five) | reading: deposited → all five |
|---|---|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart, ensemble in double precision, against Model B, original training set, 2.8 Å apart (the published pipeline) | +0.0 | +0.0 | +0.0 | 0 of 5; 0 of 5 | –; – | unclear → unclear |
| Model B, original training set, 2.8 Å apart, ensemble in double precision, against Dowser energy alone, ties ordered by the energy, 2.8 Å apart | +3.4 | +3.5 | +3.3 | 4 of 5; 5 of 5 | –; – | gain → gain |
| reference pipeline, ensemble in double precision, against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | +0.0 | +0.0 | +0.0 | 0 of 5; 0 of 5 | –; – | unclear → unclear |
| reference pipeline, ensemble in double precision, against Dowser energy alone, ties ordered by the energy, 2.4 Å apart | +5.6 | +5.9 | +5.1 | 4 of 5; 5 of 5 | –; – | gain → gain |

The energy baseline's scores were stored in single precision, where every point with an energy below about −17 has p = 1 exactly, and tied points were placed in the order of the grid. Ordered by the energy, energy alone recovers 60.2% instead of 58.4% at 2.8 Å (15,330 against 15,413 false); with the ties in random order, 58.6–59.6% (10 draws). Network ensembles tie as well, because the mean of five single-precision probabilities takes few distinct values near 1. Model B, original training set, 2.8 Å apart (the published pipeline): 42,795 of 488,167 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,506 → 2,506 and false 10,514 → 10,515 (+0.00 points at the same false count); reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): 7,824 of 323,124 points with p ≥ 0.5 share their score with another point (0 in double precision); with the ensemble in double precision, recovered 2,679 → 2,679 and false 10,280 → 10,280 (+0.00 points at the same false count). Differences below 1 point are not read as gains or losses.

**Random points, tallied the same way** (mean of 10 draws, lowest–highest draw in brackets; points more than 2.4 Å apart)

| Points | placed | recovered, deposited | false, deposited | false, all five | false waters that all five explains | missing waters found |
|---|---|---|---|---|---|---|
| the reference pipeline | 13,323 | 66.1% (2,679) | 10,280 (77%) | 8,847 (66%) | 1,433 (13.9% of the false) | 1,288 of 2,837 (45.4%) |
| random candidate points, as many per structure as the reference pipeline places | 13,323 | 13.4% (541) | 12,742 (96%) | 12,377 (93%) | 365 (2.9% of the false) | 333 of 2,837 (11.7%; 304–358) |
| random points with the reference pipeline's surroundings: as many on a deposited water, beside one and isolated | 13,323 | 69.1% (2,797) | 10,280 (77%) | 9,985 (75%) | 295 (2.9% of the false) | 271 of 2,837 (9.6%; 252–291) |

The reference pipeline's placed waters: 3,043 within 1 Å of a deposited water, 2,448 beside one (1–2.4 Å), 7,832 isolated.

**Carried waters are placed with some error: the same recovery within 1.5 Å**

| Pipeline | deposited internal waters, within 1 Å | within 1.5 Å | missing waters, within 1 Å | within 1.5 Å |
|---|---|---|---|---|
| Model B, original training set, 2.8 Å apart (the published pipeline) | 61.9% (2,506) | 81.0% (3,279) | 44.7% (1,268) | 65.5% (1,857) |
| reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart) | 66.1% (2,679) | 87.0% (3,523) | 45.4% (1,288) | 68.3% (1,939) |
| second stage, mean of five fits | 71.4% (2,892) | 88.9% (3,599) | 48.9% (1,387) | 68.9% (1,956) |
| random candidate points | 13.4% (541) | 34.3% (1,390) | 11.7% (333) | 30.2% (856) |
| random points with the reference pipeline's surroundings | 69.1% (2,797) | 80.0% (3,238) | 9.6% (271) | 26.1% (742) |

**The reference pipeline, structure by structure**

| Structure | placed | recovered, deposited | false, deposited | recovered, all five | false, all five | false waters that all five explains | missing waters found |
|---|---|---|---|---|---|---|---|
| 8OM1 | 2,706 | 63.4% (980) | 1,579 (58%) | 61.1% (1,016) | 1,538 (57%) | 41 (2.6% of the false) | 36 of 119 (30.3%) |
| 7O71 | 2,730 | 68.8% (629) | 2,038 (75%) | 57.0% (772) | 1,883 (69%) | 155 (7.6% of the false) | 143 of 441 (32.4%) |
| 7R44 | 2,516 | 77.6% (415) | 2,029 (81%) | 59.8% (808) | 1,587 (63%) | 442 (21.8% of the false) | 393 of 816 (48.2%) |
| 7ZMB | 2,638 | 63.4% (559) | 2,019 (77%) | 57.8% (702) | 1,855 (70%) | 164 (8.1% of the false) | 143 of 333 (42.9%) |
| 6YJ4 | 2,733 | 55.2% (96) | 2,615 (96%) | 51.4% (669) | 1,984 (73%) | 631 (24.1% of the false) | 573 of 1,128 (50.8%) |

**Readings: 76 of 79 comparisons read the same against the deposited waters and against all five (48 of the 50 read as a gain or a loss keep that reading); 0 turn from a gain into a loss or back.** The ones that change: Model C, one water at a time against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): unclear → gain (+0.9 → +1.1 points); Model C trained on crystal-water context, repeated once against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): loss → unclear (−1.4 → −0.9 points); Model C trained on crystal-water context, one water at a time against reference pipeline (Model B, near-miss + hard negatives, 2.4 Å apart): loss → unclear (−1.2 → −0.5 points).

A difference is called a gain or a loss when the pooled difference is at least 1 point, at least four of the five structures move that way and, where single-seed models or refits exist, at least four of the five move that way and the pooled difference is larger than twice their standard deviation (n − 1); otherwise it is called unclear. Same-false gain = recovery minus the baseline's recovery when the baseline's list is cut at the same number of false waters, in percentage points of the set's internal waters. Seeds: the pipeline from each single-seed network against the baseline from the same seed; for the second stage, its five refits against the baseline's ensemble. "Dowser energy alone, ties ordered by the energy" is the energy baseline every network pipeline is also compared with; it has no seeds.

#### How many isolated false waters behave like real waters

xstruct.py placed the isolated false waters between two rates of being found in another structure: random isolated points (none are real) and the structure's own waters (all are real). Three yardsticks are added here. **Known-missing waters**: the related structure's waters at sites where this structure has none, and how often the remaining three structures have them. **Known-missing waters the pipeline recovers** (like for like): the same waters, kept only where the pipeline itself places a water within 1 Å. The pipeline places waters at well-conserved sites, so the known-missing waters it recovers are found elsewhere more often than the ones it misses; a false water was placed by the pipeline, so it is compared with real waters the pipeline places. **Own waters, same targets**: the earlier yardstick with the related structure left out of the structures searched, because shares with different target structures cannot be compared. 7ZMB has no related structure and is left out of those columns.

The range in brackets is the middle 95% of the share when every rate is drawn again from a binomial of its own counts (20,000 draws). It treats waters as independent of each other, so it is too narrow where neighbouring waters are found together. "Two structures" keeps the structures with at least 100 known-missing waters to compare; the others carry too few to give a share alone. Every share describes the isolated false waters that can be compared in at least one target structure.

**Complex I, trained on X-ray proteins only** (share of isolated false waters that behave like real waters, weighted by each structure's isolated false waters)

| Pipeline | radius | five structures: own waters, four targets (as published) | four structures: the same | four structures: own waters, same targets | four structures: known-missing | four structures: known-missing, carried twice | two structures: own waters, same targets | two structures: known-missing | two structures: known-missing the pipeline recovers (like for like) |
|---|---|---|---|---|---|---|---|---|---|
| published | 1.0 Å | 20% (18–22%) | 21% | 22% | 37% (31–55%) | 41% | 27% (23–33%) | 38% (32–46%) | 33% (28–40%) |
| published | 1.5 Å | 23% (21–25%) | 23% | 25% | 38% (33–53%) | 39% | 30% (26–35%) | 41% (35–48%) | 38% (32–45%) |
| reference | 1.0 Å | 28% (26–30%) | 28% | 29% | 48% (40–65%) | 53% | 35% (30–42%) | 47% (40–55%) | 39% (33–46%) |
| reference | 1.5 Å | 33% (30–35%) | 33% | 36% | 54% (47–68%) | 55% | 40% (35–46%) | 53% (47–61%) | 46% (41–53%) |
| second stage | 1.0 Å | 30% (28–33%) | 30% | 31% | 52% (43–68%) | 58% | 36% (31–43%) | 48% (42–57%) | 41% (35–48%) |
| second stage | 1.5 Å | 33% (31–35%) | 33% | 34% | 52% (45–67%) | 52% | 39% (34–45%) | 52% (46–59%) | 46% (41–53%) |

The two structures: 7R44, 6YJ4. Too few known-missing waters to carry a share alone: 8OM1 (14), 7O71 (39). What the yardstick is made of differs by structure (known-missing waters to compare; own waters of the related structure to compare): 8OM1: 14; 7R44 428; 7O71: 39; 6YJ4 142; 7R44: 393; 8OM1 1,001; 6YJ4: 591; 7O71 740. Where the two numbers are close, the structure lacks most of its relative's waters and the yardstick is nearly the relative's own-water rate.

Reference pipeline, 1.0 Å, found in at least one of the three unrelated structures (found of comparable):

| Structure | isolated false waters | of them comparable | own waters | known-missing waters | known-missing the pipeline recovers | known-missing it does not recover | isolated false waters found | random isolated points | share: own waters; known-missing; like for like |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 811 | 301 | 420 of 1,001 (42.0%) | 2 of 14 (14.3%) | 1 of 11 (9.1%) | 1 of 3 (33.3%) | 20 of 301 (6.6%) | 23 of 1,002 (2.3%) | 11%; 36%; 64% |
| 7O71 | 1,568 | 1,106 | 440 of 740 (59.5%) | 10 of 39 (25.6%) | 5 of 21 (23.8%) | 5 of 18 (27.8%) | 183 of 1,106 (16.5%) | 52 of 1,466 (3.5%) | 23%; 59%; 64% |
| 7R44 | 1,763 | 933 | 267 of 428 (62.4%) | 107 of 393 (27.2%) | 74 of 220 (33.6%) | 33 of 173 (19.1%) | 164 of 933 (17.6%) | 48 of 1,174 (4.1%) | 23%; 58%; 46% |
| 6YJ4 | 2,458 | 1,787 | 73 of 142 (51.4%) | 334 of 591 (56.5%) | 214 of 340 (62.9%) | 120 of 251 (47.8%) | 469 of 1,787 (26.2%) | 106 of 1,474 (7.2%) | 43%; 39%; 34% |

Direct count, reference pipeline, 1.0 Å: isolated false waters with a water of the related structure within 1 Å (of all, comparable or not), and of the others, how many are found in the three unrelated structures (found of comparable):

| Structure | isolated false waters: water of the related structure within 1 Å | random isolated points: the same | the others: found in the unrelated structures | random points, the others |
|---|---|---|---|---|
| 8OM1 | 23 of 811 (2.8%) | 6 of 2,000 (0.3%) | 19 of 291 (6.5%) | 23 of 1,000 (2.3%) |
| 7O71 | 27 of 1,568 (1.7%) | 5 of 2,000 (0.2%) | 174 of 1,083 (16.1%) | 51 of 1,461 (3.5%) |
| 7R44 | 436 of 1,763 (24.7%) | 104 of 2,000 (5.2%) | 76 of 652 (11.7%) | 35 of 1,097 (3.2%) |
| 6YJ4 | 477 of 2,458 (19.4%) | 77 of 2,000 (3.9%) | 246 of 1,405 (17.5%) | 77 of 1,408 (5.5%) |

**Complex I, leave-one-structure-out** (share of isolated false waters that behave like real waters, weighted by each structure's isolated false waters)

| Pipeline | radius | five structures: own waters, four targets (as published) | four structures: the same | four structures: own waters, same targets | four structures: known-missing | four structures: known-missing, carried twice | two structures: own waters, same targets | two structures: known-missing | two structures: known-missing the pipeline recovers (like for like) |
|---|---|---|---|---|---|---|---|---|---|
| published | 1.0 Å | 25% (23–27%) | 26% | 26% | 44% (36–62%) | 48% | 33% (28–39%) | 44% (38–52%) | 39% (33–46%) |
| published | 1.5 Å | 26% (24–28%) | 27% | 28% | 43% (36–57%) | 43% | 33% (28–38%) | 44% (38–50%) | 41% (35–47%) |
| reference | 1.0 Å | 29% (27–32%) | 30% | 30% | 50% (41–66%) | 55% | 35% (30–42%) | 48% (41–56%) | 41% (35–49%) |
| reference | 1.5 Å | 33% (31–35%) | 34% | 34% | 53% (45–66%) | 53% | 38% (33–44%) | 51% (45–59%) | 46% (40–53%) |
| second stage | 1.0 Å | 32% (29–34%) | 33% | 33% | 56% (46–69%) | 60% | 38% (32–45%) | 50% (43–58%) | 42% (37–50%) |
| second stage | 1.5 Å | 34% (32–37%) | 35% | 36% | 54% (47–68%) | 55% | 41% (36–47%) | 54% (48–61%) | 49% (43–57%) |

The two structures: 7R44, 6YJ4. Too few known-missing waters to carry a share alone: 8OM1 (14), 7O71 (39). What the yardstick is made of differs by structure (known-missing waters to compare; own waters of the related structure to compare): 8OM1: 14; 7R44 428; 7O71: 39; 6YJ4 142; 7R44: 393; 8OM1 1,001; 6YJ4: 591; 7O71 740. Where the two numbers are close, the structure lacks most of its relative's waters and the yardstick is nearly the relative's own-water rate.

Reference pipeline, 1.0 Å, found in at least one of the three unrelated structures (found of comparable):

| Structure | isolated false waters | of them comparable | own waters | known-missing waters | known-missing the pipeline recovers | known-missing it does not recover | isolated false waters found | random isolated points | share: own waters; known-missing; like for like |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 774 | 312 | 420 of 1,001 (42.0%) | 2 of 14 (14.3%) | 1 of 9 (11.1%) | 1 of 5 (20.0%) | 22 of 312 (7.1%) | 23 of 1,002 (2.3%) | 12%; 40%; 54% |
| 7O71 | 1,506 | 1,057 | 440 of 740 (59.5%) | 10 of 39 (25.6%) | 6 of 19 (31.6%) | 4 of 20 (20.0%) | 179 of 1,057 (16.9%) | 52 of 1,466 (3.5%) | 24%; 61%; 48% |
| 7R44 | 1,761 | 957 | 267 of 428 (62.4%) | 107 of 393 (27.2%) | 72 of 219 (32.9%) | 35 of 174 (20.1%) | 171 of 957 (17.9%) | 48 of 1,174 (4.1%) | 24%; 60%; 48% |
| 6YJ4 | 2,398 | 1,774 | 73 of 142 (51.4%) | 334 of 591 (56.5%) | 224 of 366 (61.2%) | 110 of 225 (48.9%) | 472 of 1,774 (26.6%) | 106 of 1,474 (7.2%) | 44%; 39%; 36% |

Direct count, reference pipeline, 1.0 Å: isolated false waters with a water of the related structure within 1 Å (of all, comparable or not), and of the others, how many are found in the three unrelated structures (found of comparable):

| Structure | isolated false waters: water of the related structure within 1 Å | random isolated points: the same | the others: found in the unrelated structures | random points, the others |
|---|---|---|---|---|
| 8OM1 | 22 of 774 (2.8%) | 6 of 2,000 (0.3%) | 21 of 303 (6.9%) | 23 of 1,000 (2.3%) |
| 7O71 | 27 of 1,506 (1.8%) | 5 of 2,000 (0.2%) | 174 of 1,036 (16.8%) | 51 of 1,461 (3.5%) |
| 7R44 | 444 of 1,761 (25.2%) | 104 of 2,000 (5.2%) | 77 of 677 (11.4%) | 35 of 1,097 (3.2%) |
| 6YJ4 | 485 of 2,398 (20.2%) | 77 of 2,000 (3.9%) | 238 of 1,377 (17.3%) | 77 of 1,408 (5.5%) |

The published estimate is reproduced: Complex I, trained on X-ray proteins only, 1.0 Å: 27.9% here, 27.9% published; Complex I, trained on X-ray proteins only, 1.5 Å: 32.6% here, 32.6% published; Complex I, leave-one-structure-out, 1.0 Å: 29.2% here, 29.2% published; Complex I, leave-one-structure-out, 1.5 Å: 32.9% here, 32.9% published.

What pushes the shares, and which way:

- Selection: the pipeline recovers the better-conserved known-missing waters, so the yardstick of all known-missing waters is too low and its share too high. The like-for-like column removes the part of this that can be measured.
- The yardstick waters are modelled in one other structure, so they are better ordered than a typical unmodelled water: too high a yardstick, share too low.
- Some of them are missing here because the site differs between the two structures; such waters are found less often elsewhere: too low a yardstick, share too high.
- Placed waters sit on grid points, up to about 1 Å from a site, and yardstick waters on refined positions: share too low at 1.0 Å, less so at 1.5 Å.
- Random points are less water-like than points a model picks; a wrong placement may still land on another structure's water more often than a random point: share too high.
- The related structure is left out of the structures searched, so every rate is lower than in the published estimate and the shares are not comparable with it; the own-water share on the same targets is the one to compare with.
- Two structures carry the estimate; the other two with a related structure have too few known-missing waters, and 7ZMB has none.

The inputs push both ways, so every column is an estimate, not a bound.

#### Limits

- All five is still incomplete: a water that none of the five models has cannot count, which leaves the false count too high.
- Carried waters come from other species and are placed with the error of the local fit; a real water of another structure need not exist in this one, which pushes the false count the other way. The false count under all five is an estimate, not a limit.
- The 30-atom, Model A and Dowser-energy rows are placed from stored network weights by a second implementation of the forward pass; the gate (published numbers reproduced) is their check.
- Seeds measure the spread of training, not of the five structures; with five structures the per-structure count is the more cautious guide.
