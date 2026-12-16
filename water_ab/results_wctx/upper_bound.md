### What separates the oracle from the method

Model C trained on crystal-water context, scored with different sets of neighbouring waters as input (5-seed ensemble, 2.4 Å spacing). Each cell: points of recovery gained over the reference at the same number of false waters (the measure of wctx.md); % recovered there; of waters with 2+ water neighbours. This model never saw a wrong neighbour in training, so part of its loss with faulty neighbours is that mismatch.

| neighbouring waters given to the model | X-ray, 5-fold by protein | Complex I, trained on X-ray only | Complex I, leave-one-structure-out |
|---|---|---|---|
| all internal crystal waters, exact positions (the oracle) | +7.3; 87.2%; 79% | +6.9; 70.3%; 68% | +7.5; 73.6%; 69% |
| only the crystal waters the first pass found, exact positions | +3.1; 83.0%; 69% | +3.1; 66.5%; 60% | +3.1; 69.2%; 63% |
| the same waters, at the positions the first pass placed them | +2.0; 81.8%; 66% | +1.3; 64.8%; 54% | +2.8; 68.9%; 61% |
| all internal crystal waters + the first pass's false waters | +4.5; 84.3%; 73% | +0.0; 63.5%; 59% | +1.5; 67.7%; 62% |
| everything the first pass placed (the two-pass method) | +0.6; 80.4%; 64% | -2.8; 60.7%; 51% | -2.0; 64.2%; 54% |
