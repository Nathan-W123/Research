### Neighbouring waters as an input (4-2 network, 5-seed ensemble, waters at least 2.4 Å apart)

Recovered = internal crystal water with a placed water within 1 Å. False = placed water with no crystal water within 1 Å, per 100 internal crystal waters. Gain = recovery above the reference with only its threshold changed to give the same false count. The last three columns are at the threshold where the pipeline places as many false waters as the reference does at p ≥ 0.5.

| split | pipeline | % recovered at p ≥ 0.5 | false per 100 | gain (points) | % recovered at the reference's false count | difference from the reference (X-ray: 95% interval from resampling proteins; proteins better / worse) | of which waters with 0 / 1 / 2+ water neighbours | per seed: % recovered; false per 100 |
|---|---|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | Model B, near-miss + hard negatives (best so far) | 79.9 | 70 | +0.0 | 79.9 | | 92 / 82 / 59 | 79.3 ± 0.4; 73 ± 1 |
| X-ray, 5-fold by protein | Model B, same training points as C (control) | 79.9 | 69 | +0.1 | 79.9 | +0.1 (-0.6 to +0.7; 35 / 30) | 92 / 82 / 60 | 79.3 ± 0.5; 73 ± 1 |
| X-ray, 5-fold by protein | Model C, two-pass | 80.6 | 69 | +0.8 | 80.7 | +0.8 (-0.2 to +1.7; 56 / 41) | 92 / 82 / 62 | 79.9 ± 0.3; 71 ± 1 |
| X-ray, 5-fold by protein | Model C, two-pass, repeated once | 80.9 | 69 | +1.1 | 80.9 | +1.1 (+0.1 to +2.0; 55 / 34) | 92 / 82 / 63 | 79.8 ± 0.5; 72 ± 1 |
| X-ray, 5-fold by protein | Model C, one water at a time | 80.8 | 68 | +1.1 | 80.9 | +1.1 (+0.1 to +2.0; 61 / 44) | 92 / 82 / 63 |  |
| X-ray, 5-fold by protein | Model C trained on crystal-water context, two-pass | 81.1 | 76 | +0.6 | 80.4 | +0.6 (-0.5 to +1.7; 59 / 58) | 90 / 82 / 64 | 80.6 ± 0.3; 79 ± 1 |
| X-ray, 5-fold by protein | Model C trained on crystal-water context, repeated once | 80.6 | 79 | +0.0 | 80.0 | +0.2 (-0.9 to +1.2; 56 / 63) | 90 / 81 / 64 | 80.8 ± 0.3; 81 ± 1 |
| X-ray, 5-fold by protein | Model C trained on crystal-water context, repeated twice | 80.3 | 80 | -0.3 | 79.5 | -0.3 (-1.4 to +0.8; 55 / 70) | 89 / 81 / 63 | 80.5 ± 0.1; 82 ± 1 |
| X-ray, 5-fold by protein | Model C trained on crystal-water context, one water at a time | 79.0 | 80 | -1.6 | 78.3 | -1.5 (-2.8 to -0.4; 46 / 86) | 90 / 79 / 60 |  |
| X-ray, 5-fold by protein | Oracle: crystal waters as context at test time | 86.8 | 62 | +7.4 | 87.2 | +7.3 (+5.8 to +8.8; 119 / 29) | 91 / 89 / 79 | 85.9 ± 0.3; 65 ± 1 |
| X-ray, 5-fold by protein | Model B + swap step | 81.3 | 71 | +1.2 | 81.2 | +1.3 (+0.7 to +1.9; 44 / 15) | 92 / 84 / 62 | 80.6 ± 0.5; 75 ± 1 |
| X-ray, 5-fold by protein | Model B (control) + swap step | 81.1 | 71 | +1.0 | 80.9 | +1.1 (+0.2 to +2.0; 58 / 38) | 92 / 83 / 62 | 80.7 ± 0.4; 75 ± 1 |
| X-ray, 5-fold by protein | Model C, two-pass + swap step | 81.4 | 70 | +1.4 | 81.4 | +1.5 (+0.5 to +2.5; 64 / 39) | 92 / 83 / 64 | 81.0 ± 0.4; 73 ± 1 |
| X-ray, 5-fold by protein | Model C, two-pass, repeated once + swap step | 81.7 | 71 | +1.6 | 81.6 | +1.8 (+0.8 to +2.7; 69 / 32) | 92 / 83 / 65 | 81.0 ± 0.5; 74 ± 1 |
| X-ray, 5-fold by protein | Model C, two-pass + swap step scored by Model C | 81.6 | 71 | +1.5 | 81.5 | +1.7 (+0.6 to +2.7; 70 / 39) | 92 / 83 / 64 | 81.1 ± 0.3; 75 ± 1 |
| X-ray folds f0-f1 (used to choose) | Model B, near-miss + hard negatives (best so far) | 80.3 | 68 | +0.0 | 80.3 | | 91 / 83 / 60 |  |
| X-ray folds f0-f1 (used to choose) | Model B, same training points as C (control) | 79.9 | 68 | -0.5 | 79.9 | -0.4 (-1.8 to +0.8; 14 / 14) | 91 / 81 / 60 |  |
| X-ray folds f0-f1 (used to choose) | Model C, two-pass | 80.7 | 66 | +0.5 | 80.9 | +0.5 (-0.8 to +1.8; 17 / 13) | 91 / 82 / 64 |  |
| X-ray folds f0-f1 (used to choose) | Model C, two-pass, repeated once | 80.5 | 67 | +0.3 | 80.6 | +0.3 (-0.9 to +1.4; 17 / 13) | 91 / 82 / 63 |  |
| X-ray folds f0-f1 (used to choose) | Model C, one water at a time | 81.1 | 65 | +1.0 | 81.3 | +0.9 (-0.6 to +2.3; 23 / 17) | 92 / 82 / 64 |  |
| X-ray folds f0-f1 (used to choose) | Model C trained on crystal-water context, two-pass | 81.4 | 73 | +0.6 | 80.9 | +0.5 (-1.0 to +1.9; 26 / 28) | 90 / 83 / 64 |  |
| X-ray folds f0-f1 (used to choose) | Model C trained on crystal-water context, repeated once | 81.2 | 77 | +0.1 | 80.7 | +0.3 (-1.3 to +1.9; 26 / 29) | 89 / 82 / 65 |  |
| X-ray folds f0-f1 (used to choose) | Model C trained on crystal-water context, repeated twice | 80.6 | 78 | -0.5 | 80.1 | -0.2 (-1.9 to +1.5; 25 / 32) | 89 / 82 / 64 |  |
| X-ray folds f0-f1 (used to choose) | Model C trained on crystal-water context, one water at a time | 79.1 | 78 | -2.0 | 78.5 | -1.8 (-3.5 to -0.1; 17 / 36) | 90 / 79 / 60 |  |
| X-ray folds f0-f1 (used to choose) | Oracle: crystal waters as context at test time | 87.1 | 61 | +7.3 | 87.3 | +7.0 (+4.5 to +9.5; 45 / 12) | 91 / 89 / 80 |  |
| X-ray folds f0-f1 (used to choose) | Model B + swap step | 82.3 | 70 | +1.8 | 82.1 | +1.8 (+0.7 to +2.9; 19 / 8) | 91 / 85 / 63 |  |
| X-ray folds f0-f1 (used to choose) | Model B (control) + swap step | 81.7 | 70 | +1.2 | 81.5 | +1.1 (-0.7 to +2.8; 22 / 19) | 91 / 84 / 63 |  |
| X-ray folds f0-f1 (used to choose) | Model C, two-pass + swap step | 81.5 | 68 | +1.1 | 81.5 | +1.1 (-0.4 to +2.6; 21 / 13) | 91 / 82 / 65 |  |
| X-ray folds f0-f1 (used to choose) | Model C, two-pass, repeated once + swap step | 81.6 | 68 | +1.3 | 81.5 | +1.2 (-0.3 to +2.5; 25 / 11) | 91 / 83 / 65 |  |
| X-ray folds f0-f1 (used to choose) | Model C, two-pass + swap step scored by Model C | 82.0 | 69 | +1.6 | 81.8 | +1.5 (-0.2 to +3.1; 23 / 13) | 91 / 83 / 66 |  |
| X-ray folds f2-f4 | Model B, near-miss + hard negatives (best so far) | 79.5 | 71 | +0.0 | 79.5 | | 92 / 81 / 59 |  |
| X-ray folds f2-f4 | Model B, same training points as C (control) | 79.9 | 70 | +0.4 | 79.9 | +0.4 (-0.3 to +1.0; 21 / 16) | 92 / 82 / 61 |  |
| X-ray folds f2-f4 | Model C, two-pass | 80.6 | 70 | +1.1 | 80.6 | +1.0 (-0.2 to +2.2; 38 / 28) | 93 / 82 / 62 |  |
| X-ray folds f2-f4 | Model C, two-pass, repeated once | 81.1 | 71 | +1.6 | 81.1 | +1.6 (+0.3 to +2.8; 37 / 21) | 93 / 82 / 63 |  |
| X-ray folds f2-f4 | Model C, one water at a time | 80.6 | 70 | +1.1 | 80.7 | +1.1 (-0.2 to +2.5; 38 / 29) | 92 / 82 / 62 |  |
| X-ray folds f2-f4 | Model C trained on crystal-water context, two-pass | 80.8 | 78 | +0.6 | 80.1 | +0.6 (-0.9 to +2.1; 34 / 31) | 90 / 82 / 64 |  |
| X-ray folds f2-f4 | Model C trained on crystal-water context, repeated once | 80.2 | 81 | -0.0 | 79.5 | -0.1 (-1.5 to +1.4; 30 / 35) | 90 / 81 / 63 |  |
| X-ray folds f2-f4 | Model C trained on crystal-water context, repeated twice | 80.1 | 82 | -0.2 | 79.2 | -0.4 (-1.8 to +1.0; 30 / 38) | 89 / 81 / 63 |  |
| X-ray folds f2-f4 | Model C trained on crystal-water context, one water at a time | 78.9 | 81 | -1.4 | 78.3 | -1.3 (-3.0 to +0.2; 29 / 50) | 90 / 80 / 60 |  |
| X-ray folds f2-f4 | Oracle: crystal waters as context at test time | 86.7 | 63 | +7.6 | 87.1 | +7.5 (+5.7 to +9.3; 74 / 17) | 91 / 90 / 78 |  |
| X-ray folds f2-f4 | Model B + swap step | 80.7 | 72 | +0.8 | 80.6 | +1.0 (+0.4 to +1.7; 25 / 7) | 92 / 83 / 61 |  |
| X-ray folds f2-f4 | Model B (control) + swap step | 80.8 | 72 | +0.9 | 80.6 | +1.0 (+0.2 to +1.9; 36 / 19) | 92 / 82 / 62 |  |
| X-ray folds f2-f4 | Model C, two-pass + swap step | 81.3 | 72 | +1.5 | 81.4 | +1.8 (+0.4 to +3.1; 44 / 26) | 93 / 83 / 64 |  |
| X-ray folds f2-f4 | Model C, two-pass, repeated once + swap step | 81.7 | 72 | +1.9 | 81.8 | +2.2 (+0.9 to +3.5; 44 / 21) | 93 / 83 / 65 |  |
| X-ray folds f2-f4 | Model C, two-pass + swap step scored by Model C | 81.4 | 72 | +1.6 | 81.4 | +1.9 (+0.5 to +3.2; 47 / 26) | 93 / 83 / 64 |  |
| Complex I, trained on X-ray only | Model B, near-miss + hard negatives (best so far) | 63.4 | 262 | +0.0 | 63.4 | | 72 / 65 / 52 | 62.3 ± 0.6; 273 ± 6 |
| Complex I, trained on X-ray only | Model B, same training points as C (control) | 63.7 | 256 | +0.7 | 64.0 | +0.6 (per structure: +0.3, -0.1, +0.9, +1.1, +3.4) | 73 / 66 / 52 | 62.1 ± 0.6; 267 ± 7 |
| Complex I, trained on X-ray only | Model C, two-pass | 62.9 | 276 | -1.3 | 62.3 | -1.1 (per structure: -1.4, -3.0, +0.2, +0.1, +0.6) | 71 / 64 / 50 | 62.7 ± 0.8; 282 ± 10 |
| Complex I, trained on X-ray only | Model C, two-pass, repeated once | 64.2 | 280 | -0.1 | 63.6 | +0.1 (per structure: +0.7, -2.5, +1.7, +0.6, +1.7) | 71 / 65 / 53 | 62.9 ± 0.9; 285 ± 9 |
| Complex I, trained on X-ray only | Model C, one water at a time | 64.0 | 278 | -0.3 | 63.2 | -0.2 (per structure: -0.9, -1.8, +2.1, +0.6, +3.4) | 72 / 65 / 52 |  |
| Complex I, trained on X-ray only | Model C trained on crystal-water context, two-pass | 62.1 | 296 | -2.8 | 60.7 | -2.8 (per structure: -2.2, -3.6, -4.5, -2.6, +1.1) | 66 / 63 / 51 | 61.3 ± 0.5; 303 ± 6 |
| Complex I, trained on X-ray only | Model C trained on crystal-water context, repeated once | 63.0 | 307 | -2.1 | 61.1 | -2.3 (per structure: -1.4, -3.5, -4.7, -1.1, -2.9) | 66 / 63 / 54 | 62.3 ± 0.4; 314 ± 7 |
| Complex I, trained on X-ray only | Model C trained on crystal-water context, repeated twice | 62.5 | 316 | -2.7 | 59.4 | -4.0 (per structure: -3.1, -4.0, -8.6, -3.3, -1.1) | 63 / 62 / 52 | 62.0 ± 0.5; 322 ± 5 |
| Complex I, trained on X-ray only | Model C trained on crystal-water context, one water at a time | 61.6 | 316 | -3.6 | 59.0 | -4.4 (per structure: -4.0, -5.9, -5.2, -3.5, -1.7) | 66 / 61 / 49 |  |
| Complex I, trained on X-ray only | Oracle: crystal waters as context at test time | 68.6 | 228 | +7.4 | 70.3 | +6.9 (per structure: +6.6, +7.1, +7.5, +6.9, +6.3) | 72 / 71 / 68 | 68.1 ± 0.5; 242 ± 13 |
| Complex I, trained on X-ray only | Strict check: Model C, two-pass, training context from X-ray-only first-pass models | 62.9 | 277 | -1.4 | 62.4 | -1.0 (per structure: -1.2, -3.0, +0.0, +0.7, -1.7) | 71 / 64 / 51 | 62.1 ± 0.7; 285 ± 10 |
| Complex I, trained on X-ray only | Strict check: the same, repeated once | 63.2 | 282 | -1.2 | 62.3 | -1.1 (per structure: -0.9, -4.0, +0.9, +0.0, +0.6) | 71 / 64 / 51 | 62.1 ± 0.5; 289 ± 11 |
| Complex I, trained on X-ray only | Model B + swap step | 63.2 | 269 | -0.6 | 62.8 | -0.7 (per structure: -0.2, -0.5, -1.9, -0.6, -2.3) | 70 / 65 / 52 | 62.6 ± 0.8; 285 ± 8 |
| Complex I, trained on X-ray only | Model B (control) + swap step | 63.7 | 264 | +0.1 | 63.6 | +0.1 (per structure: -0.2, +0.0, -0.7, +0.8, +2.9) | 71 / 66 / 53 | 62.5 ± 0.8; 281 ± 9 |
| Complex I, trained on X-ray only | Model C, two-pass + swap step | 62.8 | 283 | -1.7 | 62.0 | -1.5 (per structure: -1.6, -2.8, -0.2, -0.9, +0.6) | 70 / 64 / 51 | 62.8 ± 0.8; 293 ± 11 |
| Complex I, trained on X-ray only | Model C, two-pass, repeated once + swap step | 64.2 | 286 | -0.3 | 63.1 | -0.3 (per structure: +0.2, -2.2, +0.6, -0.5, +2.3) | 70 / 65 / 53 | 63.2 ± 0.9; 296 ± 11 |
| Complex I, trained on X-ray only | Model C, two-pass + swap step scored by Model C | 62.7 | 284 | -1.7 | 61.9 | -1.5 (per structure: -1.9, -2.6, -0.9, -0.7, +1.1) | 70 / 64 / 51 | 62.9 ± 0.8; 298 ± 10 |
| Complex I, leave-one-structure-out | Model B, near-miss + hard negatives (best so far) | 66.1 | 254 | +0.0 | 66.1 | | 75 / 68 / 54 | 65.3 ± 0.4; 264 ± 2 |
| Complex I, leave-one-structure-out | Model B, same training points as C (control) | 65.8 | 253 | -0.4 | 65.8 | -0.3 (per structure: +0.3, -1.2, -1.7, +0.6, -1.1) | 75 / 67 / 54 | 65.3 ± 0.8; 262 ± 4 |
| Complex I, leave-one-structure-out | Model C, two-pass | 66.3 | 266 | -0.4 | 65.7 | -0.5 (per structure: +0.2, -1.2, -2.8, +0.6, -1.1) | 74 / 68 / 55 | 65.7 ± 0.4; 272 ± 3 |
| Complex I, leave-one-structure-out | Model C, two-pass, repeated once | 66.7 | 270 | +0.0 | 65.9 | -0.3 (per structure: +0.3, -1.4, -1.9, +0.8, +0.6) | 73 / 68 / 56 | 65.8 ± 0.7; 275 ± 2 |
| Complex I, leave-one-structure-out | Model C, one water at a time | 67.7 | 269 | +0.9 | 66.9 | +0.7 (per structure: +1.0, +0.9, -0.9, +0.8, +1.7) | 75 / 69 / 55 |  |
| Complex I, leave-one-structure-out | Model C trained on crystal-water context, two-pass | 66.2 | 299 | -1.4 | 64.2 | -2.0 (per structure: -1.9, -1.2, -1.9, -2.6, -3.4) | 72 / 65 / 54 | 65.6 ± 0.5; 303 ± 3 |
| Complex I, leave-one-structure-out | Model C trained on crystal-water context, repeated once | 66.6 | 313 | -1.4 | 64.1 | -2.0 (per structure: -1.6, -2.7, -2.6, -1.8, -1.7) | 71 / 65 / 55 | 65.7 ± 0.4; 316 ± 3 |
| Complex I, leave-one-structure-out | Model C trained on crystal-water context, repeated twice | 66.2 | 318 | -1.8 | 63.5 | -2.7 (per structure: -2.3, -3.0, -2.8, -2.7, -3.4) | 69 / 65 / 56 | 65.9 ± 0.2; 322 ± 3 |
| Complex I, leave-one-structure-out | Model C trained on crystal-water context, one water at a time | 66.8 | 317 | -1.2 | 64.5 | -1.6 (per structure: -0.1, -3.7, -3.0, -1.2, -1.7) | 72 / 65 / 56 |  |
| Complex I, leave-one-structure-out | Oracle: crystal waters as context at test time | 72.6 | 227 | +8.0 | 73.6 | +7.5 (per structure: +10.0, +6.5, +5.8, +6.3, +0.6) | 75 / 76 / 69 | 72.4 ± 0.2; 234 ± 3 |
| Complex I, leave-one-structure-out | Model B + swap step | 66.6 | 260 | +0.2 | 66.3 | +0.2 (per structure: +0.3, +0.0, +0.4, +0.2, -0.6) | 74 / 69 / 55 | 65.9 ± 0.4; 271 ± 3 |
| Complex I, leave-one-structure-out | Model B (control) + swap step | 66.0 | 259 | -0.3 | 65.8 | -0.4 (per structure: -0.1, -1.3, -0.7, +0.6, -1.7) | 74 / 68 / 54 | 65.7 ± 0.8; 270 ± 5 |
| Complex I, leave-one-structure-out | Model C, two-pass + swap step | 66.5 | 271 | -0.3 | 65.6 | -0.5 (per structure: +0.1, -0.8, -2.8, -0.2, +0.0) | 73 / 68 / 55 | 66.0 ± 0.5; 280 ± 4 |
| Complex I, leave-one-structure-out | Model C, two-pass, repeated once + swap step | 67.1 | 275 | +0.2 | 66.1 | +0.0 (per structure: +0.3, -0.3, -1.3, +0.3, +1.1) | 73 / 69 / 56 | 66.0 ± 0.6; 284 ± 3 |
| Complex I, leave-one-structure-out | Model C, two-pass + swap step scored by Model C | 66.6 | 273 | -0.2 | 65.6 | -0.5 (per structure: +0.2, -1.1, -2.6, -0.2, +0.6) | 73 / 68 / 55 | 66.2 ± 0.4; 285 ± 4 |
