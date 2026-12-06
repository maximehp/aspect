# Directional sky screen · 4 December 2026

Rejected. Forest stills improved, but signed changes worsened on both pairs against each independent draw. The current player retains the previous sky treatment. No combined geometry trial used this discarded change.

The candidate kept full-camera layered [baseline](../benchmark/BASELINES.md) donor RGB. At each point of the current 32³ grid it traced the twelve normalized cyclic permutations of (0, ±1, ±φ), φ the golden ratio. For each signed axis it stored the cosine-weighted mean escape in field alpha. A miss contributed one. The first accepted level-zero cutout hit contributed its transmission fraction, with the existing 64-layer cap. Sampling and interpolation stayed unchanged. This omits onward sky return, directional glass transport and receiver-side visibility within a cell.

## Native comparison

M5 Pro, macOS 26.4, AC endpoints, 3840 × 2160. Each row runs one changing traversal at depth one, previous then candidate in separate launches. Means include first use and completion gaps, exclude startup, capture and presentation. Times are ms with late counts in parentheses. Ratios divide previous and external time by candidate time. [Godot 4.7.2 Metal Forward+ Fast](../../benchmarks/aspect-world/third-party/RESULTS.md) uses uniform ambient, different shadows and completion checks. Quality differs. Single runs cannot resolve small timing effects.

| Traversal | Previous | Candidate | Fast | Ratios | Candidate first = max / p95 / warm max |
|---|---:|---:|---:|---:|---:|
| Mixed forest 48 | 32.043 (48) | 32.152 (48) | 42.556 (48) | 1.00 / 1.32 | 80.90 / 34.02 / 53.64 |
| Grey & White 64 | 2.492 (1) | 2.643 (2) | 4.496 (30) | 0.94 / 1.70 | 19.78 / 3.64 / 4.24 |
| Kitchen 64 | 3.721 (2) | 3.753 (2) | 5.614 (64) | 0.99 / 1.50 | 23.23 / 3.71 / 4.50 |

Candidate launch through first completion took 2882 / 114 / 211 ms in row order. Mean GPU service was 30.00 / 2.30 / 3.31 ms. Mean host update plus encoding was 1.66 / 0.12 / 0.23 ms. Peak sampled Metal allocation stayed at 5551 / 143 / 336 MB. See [World results](../RESULTS.md) for retained builds and the external tables for separate startup clocks. Matched Godot GPU service is unavailable.

## Common physical check

Separate captures ran through index 32 in order. Each cell gives display RGB spatial / signed-change RMS against pooled linear Cycles 4.5.2 Metal draws, seeds 2031 and 2032. The last column gives half the seed difference, a noise indicator that excludes shared conversion and path bias. Use the [common comparison](../benchmark/README.md#comparison-protocol) with the extended forest adapter at 4 samples per seed and the original indoor conversion at 16. Mixed forest uses four-frame blocks starting at 137 times block number modulo 480, with 33 distinct states. Replay failures in [World](../OPEN.md) and Godot limit comparisons to these prefixes. Timed stores, convergence, presentation and latency remain unverified.

| Input and pair | Previous | Candidate | Fast | Half difference |
|---|---:|---:|---:|---:|
| Forest 0–1 | 37.97 / 41.50 | 32.83 / 43.26 | 38.04 / 45.13 | 11.28 / 15.47 |
| Forest 31–32 | 36.71 / 44.16 | 32.13 / 44.89 | 37.34 / 52.24 | 11.17 / 15.76 |
| Grey & White 0–1 | 15.18 / 12.48 | 18.17 / 13.31 | 24.50 / 15.43 | 5.97 / 5.77 |
| Grey & White 31–32 | 15.50 / 19.64 | 19.94 / 21.24 | 28.98 / 27.75 | 6.21 / 8.39 |
| Kitchen 0–1 | 16.98 / 14.82 | 26.97 / 14.95 | 35.61 / 16.73 | 8.27 / 7.25 |
| Kitchen 31–32 | 17.96 / 22.18 | 28.55 / 23.45 | 40.76 / 33.84 | 8.14 / 10.58 |

Forest mean signed bias fell from +20.49 to +4.98 and +19.24 to +3.66. Shaded leaves darkened toward the reference, but amplified residuals still show misplaced ground shadows. Change error rose in 505 and 368 of 576 native 120-pixel squares. Worst change RMS rose from 70.33 to 74.50 and 72.76 to 77.62 (Fast 80.02 and 99.24).

## Why motion likely worsened

Removing fill likely increased contrast where moving cutouts and projected shadows already disagree with Cycles. Mark pixels whose mean absolute RGB difference from any axial neighbor exceeds 30 codes in either baseline image. These cover 34% and 36% of the forest pairs but account for 71% and 117% of added change MSE. Nonedges improve on the jump. Edge change RMS for previous / candidate / Fast was 51.06 / 54.00 / 55.00 smooth and 51.46 / 53.48 / 57.70 jumping. Averaging signed residuals in 16 × 16 blocks reverses the jump ranking between Aspect variants (21.60 / 19.57 / 31.06), while smooth still regresses (14.91 / 15.42 / 16.68). This diagnostic shares the noisy draws above. Edge-specific uncertainty remains unmeasured.

Sky radiance stayed fixed. On the smooth step the camera moved 32 mm and turned, the key moved 8.5 mm and object translations changed by at most 1.4 mm. View shifts can expose different alpha coverage and mapped normals. Primary cutouts use texture footprints while escape uses level zero. Squared normal weights can vary rapidly even though trilinear interpolation smooths the field and can mix opposite sides of a blocker. Moving geometry can also shift grid bounds. These are possible contributors. The pairs do not isolate camera from lighting changes or prove probe flicker.

Both rooms became too dark, especially the Kitchen ceiling. Missing reflected fill is a plausible cause. Changing sky sampling alone has no clear way to recover missing indirect light and align moving edges. Keep the rejection. Next hold geometry and lights fixed during camera motion, then vary lights alone. Compare coverage, mapped normals and cell visibility separately before testing reflected sky return.
