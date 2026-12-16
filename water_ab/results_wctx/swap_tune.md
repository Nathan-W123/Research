### Choosing the swap step's setting (X-ray folds f0-f1 only)

A placed water is replaced by two points it alone was blocking when p_a + p_b − p_placed is above the setting. "Scored by Model C": each of the two new waters is scored with the other one present. Gain is against Model B without a swap step at the same false count.

| scores | swap step | setting | threshold | % recovered | false per 100 | gain (points) | recovered with 0 / 1 / 2+ water neighbours |
|---|---|---|---|---|---|---|---|
| Model B (near-miss + hard) | none |  | p ≥ 0.5 | 80.3 | 68.1 | +0.0 | 91 / 83 / 60 |
| Model B (near-miss + hard) | swap, no setting (largest summed p − t) |  | p ≥ 0.5 | 80.7 | 91.7 | -1.1 | 88 / 83 / 65 |
| Model B (near-miss + hard) | swap | 0.9 | p ≥ 0.5 | 82.2 | 76.7 | +1.1 | 90 / 84 / 67 |
| Model B (near-miss + hard) | swap | 0.95 | p ≥ 0.5 | 82.1 | 72.9 | +1.3 | 91 / 84 / 66 |
| Model B (near-miss + hard) | swap | 0.98 | p ≥ 0.5 | 82.3 | 69.5 | +1.8 | 91 / 85 / 64 |
| Model B (near-miss + hard) | swap | 0.99 | p ≥ 0.5 | 81.5 | 68.8 | +1.1 | 91 / 85 / 62 |
| Model B (near-miss + hard) | swap | 0.995 | p ≥ 0.5 | 80.5 | 68.6 | +0.1 | 91 / 83 / 60 |
| Model B (near-miss + hard) | none |  | p ≥ 0.7 | 79.1 | 55.4 | +0.0 | 90 / 82 / 57 |
| Model B (near-miss + hard) | swap, no setting (largest summed p − t) |  | p ≥ 0.7 | 80.1 | 74.6 | -0.8 | 88 / 82 / 65 |
| Model B (near-miss + hard) | swap | 0.9 | p ≥ 0.7 | 81.2 | 65.2 | +1.1 | 89 / 84 / 64 |
| Model B (near-miss + hard) | swap | 0.95 | p ≥ 0.7 | 81.1 | 61.1 | +1.1 | 90 / 84 / 64 |
| Model B (near-miss + hard) | swap | 0.98 | p ≥ 0.7 | 81.2 | 57.3 | +1.7 | 90 / 85 / 62 |
| Model B (near-miss + hard) | swap | 0.99 | p ≥ 0.7 | 80.4 | 56.2 | +1.1 | 90 / 84 / 59 |
| Model B (near-miss + hard) | swap | 0.995 | p ≥ 0.7 | 79.4 | 55.8 | +0.3 | 90 / 83 / 58 |
| Model C, two-pass | none |  | p ≥ 0.5 | 80.7 | 66.0 | +0.5 | 91 / 81 / 63 |
| Model C, two-pass | swap scored by Model C | 0.8 | p ≥ 0.5 | 80.7 | 82.3 | -0.6 | 89 / 81 / 68 |
| Model C, two-pass | swap scored by Model C | 0.9 | p ≥ 0.5 | 82.0 | 75.8 | +1.0 | 91 / 82 / 68 |
| Model C, two-pass | swap scored by Model C | 0.95 | p ≥ 0.5 | 82.0 | 72.5 | +1.2 | 91 / 83 / 68 |
| Model C, two-pass | swap scored by Model C | 0.98 | p ≥ 0.5 | 82.0 | 69.0 | +1.6 | 91 / 83 / 66 |
| Model C, two-pass | none |  | p ≥ 0.7 | 79.7 | 54.6 | +0.6 | 91 / 81 / 61 |
| Model C, two-pass | swap scored by Model C | 0.8 | p ≥ 0.7 | 80.6 | 72.1 | -0.2 | 88 / 82 / 67 |
| Model C, two-pass | swap scored by Model C | 0.9 | p ≥ 0.7 | 81.4 | 65.5 | +1.3 | 90 / 82 / 67 |
| Model C, two-pass | swap scored by Model C | 0.95 | p ≥ 0.7 | 81.3 | 61.7 | +1.3 | 90 / 82 / 66 |
| Model C, two-pass | swap scored by Model C | 0.98 | p ≥ 0.7 | 81.3 | 58.0 | +1.8 | 91 / 83 / 64 |
| Model C trained on crystal-water context, two-pass | none |  | p ≥ 0.5 | 81.4 | 73.4 | +0.6 | 90 / 83 / 65 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.8 | p ≥ 0.5 | 78.5 | 99.5 | -3.4 | 85 / 81 / 65 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.9 | p ≥ 0.5 | 79.9 | 92.8 | -1.9 | 88 / 82 / 65 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.95 | p ≥ 0.5 | 81.1 | 87.6 | -0.5 | 89 / 82 / 67 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.98 | p ≥ 0.5 | 81.7 | 82.4 | +0.4 | 89 / 83 / 67 |
| Model C trained on crystal-water context, two-pass | none |  | p ≥ 0.7 | 80.5 | 62.6 | +0.4 | 89 / 83 / 63 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.8 | p ≥ 0.7 | 78.3 | 91.3 | -3.4 | 85 / 80 / 65 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.9 | p ≥ 0.7 | 79.5 | 84.8 | -1.8 | 87 / 81 / 65 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.95 | p ≥ 0.7 | 80.2 | 79.3 | -0.9 | 88 / 82 / 66 |
| Model C trained on crystal-water context, two-pass | swap scored by Model C | 0.98 | p ≥ 0.7 | 80.7 | 74.1 | -0.1 | 89 / 83 / 65 |

- Model B (near-miss + hard), swap: best setting 0.98 (mean gain over the two thresholds +1.78 points)
- Model C, two-pass, swap scored by Model C: best setting 0.98 (mean gain over the two thresholds +1.72 points)
- Model C trained on crystal-water context, two-pass, swap scored by Model C: best setting 0.98 (mean gain over the two thresholds +0.13 points)
