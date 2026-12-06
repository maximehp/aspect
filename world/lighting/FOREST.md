# Forest lighting · 4 December 2026

Keep two primary-surface corrections. First, compare eye and lamp sides using the actual triangle plane. A smooth or mapped normal alone can admit reflection from behind a solid sheet. Second, orient the mapped normal of an ordinary opaque nonmetal using its unperturbed side. Previously an eye crossing the mapped tangent could invert the entire normal and paint dark slashes across a continuous path. The lamp and observer stayed on the same physical side.

Run `python3 world/lighting/check_side.py` after building. The old player returned red 116 through the analytic opaque sheet where zero is required. The new one passed both sides and preserved front light while crossing the perturbed tangent. No Godot run exists for this small analytic fixture. It needs the same tilted sheet and two camera sides. This check has no timing claim.

Secondary hits still lack a geometric plane in the point response. Metal and glass draws retain their previous normal orientation for launch. Check degenerate derivatives, grazing GGX, smooth silhouette faceting and downstream consistency. A physical side test alone does not repair lost indirect fill.

## Paired native screen

See [integrated results](../RESULTS.md) for final automatic versus previous and external clocks, adverse indoor patches, replay limits and reference uncertainty. Isolate the changes below with the prior specialized query route on M5 Pro, native 3840 × 2160. These are mixed trail display RGB RMS in codes, space / signed frame change. Compare pooled linear Blender 4.5.2 Cycles Metal draws, four samples each at seeds 2031 and 2032, through the same pose prefix. The [Godot 4.7.2 Forward+ rows](../../benchmarks/aspect-world/third-party/RESULTS.md) have different optics and separate captures. Aggregate closeness cannot establish equal quality.

| Change | Smooth 0–1 | Jump 31–32 |
|---|---:|---:|
| Previous specialized query | 37.89 / 41.43 | 36.64 / 44.09 |
| Triangle side only | 36.85 / 40.63 | 35.75 / 43.31 |
| Normal orientation only | 37.31 / 40.23 | 35.88 / 42.13 |
| Both | 36.69 / 39.86 | 35.38 / 41.82 |
| Godot Fast | 38.04 / 45.13 | 37.34 / 52.24 |
| Godot Indirect | 34.36 / 42.91 | 34.18 / 47.80 |
| Half reference disagreement | 11.28 / 15.47 | 11.17 / 15.76 |

Both individual draws agree on the combined improvement over previous. On 120-pixel squares, 47/576 smooth and 36/576 jump spatial scores still worsen. The worst jump change score grows from 72.80 to 74.26. Inspect the ground at (480,1620). Removing the slashes exposes excess fill where foliage shadows are absent. A smaller map bias improved totals further but worsened the combined jump change and risks self-shadowing. Reversing the green normal coefficient helps against the historical importer but changes the packet convention. Verify the reference basis before interpreting this sensitivity.

On AC, two opposite orders of the 48 mixed completions including first and gaps averaged 13.53 ms (73.9 FPS) previous query and 13.84 ms (72.2 FPS) with triangle side only. All missed the former deadline. Historical Fast took 42.56 ms (23.5 FPS), 3.07× the side-only time. Indirect took 76.07 ms (13.1 FPS), 5.49×. The small isolated slowdown is comparable to run variation. Normal-only clocks and Godot component clocks are missing. Compare the combined integrated route in [World](../RESULTS.md). Launch, preparation, recording and presentation are separate.

## What remains under foliage

All trail materials have zero transmission. Leaves either block or admit the ray through a 0.5 alpha cutoff. Real leaf transmission, diffusion and spectral filtering need authored inputs and their own external baseline. Inventing those effects would change this comparison.

At pose zero, render Cycles with black sky and no indirect bounces, then allow point returns, then restore the sky. Repeat the first draw with shadow casting disabled on masked geometry. Keep the camera and visible materials unchanged. Corresponding World taps isolate the same terms except the shadow removal control. A shaded solid is a World opaque hit whose Cycles mean direct RGB rises by over 30 codes without those blockers. Edges are both sides of a four-neighbour crossing of that threshold, including leaves. Threshold noise, subpixel registration and response differences count here.

Subtract successive **display** images after pooling each linear draw. This splits final error into direct, additional point returns, and the effect of adding sky including all sky returns. The fractions project each term onto total signed error and sum to one. They include covariance, depend on order and cannot predict the benefit of correcting a component in isolation. No Godot split or matched receiver masks exist. Add equivalent taps before a component comparison.

| Pose zero selection | Previous → corrected total RMS | Corrected RGB bias by term | Corrected squared error fractions |
|---|---:|---:|---:|
| All | 37.94 → 36.74 | +5.00 / +2.07 / +13.23 | 73% / 6% / 21% |
| Cutouts, 4.35M | 41.28 → 39.42 | +3.69 / +2.11 / +16.58 | 68% / 6% / 26% |
| Shaded solids, 1.25M | 48.33 → 48.80 | +25.24 / +2.62 / +9.75 | 88% / 3% / 9% |
| Shadow edges, 2.49M | 40.61 → 39.52 | +3.26 / +2.35 / +14.70 | 76% / 4% / 20% |

With either draw alone direct accounts for about 69% overall and 85% beneath cutouts. Excess sky dominates average brightness bias across the frame. Direct visibility and material response dominate squared error. The shaded-solid regression survives both separate draws. This screen precedes any later interpolation changes. It cannot isolate every blocker or prove per-pixel correctness.

## Positive control

Replace only the direct visibility route with alpha-aware lamp rays on the corrected implicit-gradient build. The primary hit-class masks agree at every pose-zero pixel. Rays still use a single offset path, level-zero opacity and a 64-layer cap. They omit physical footprint integration. This changes bias, filtering and depth resolution together. It cannot attribute all improvement to a single one.

* Across the same shaded solids direct RMS falls from 48.87 to 19.91, reducing squared direct error by 83%. Bias changes from +25.24 to −1.87. Total RMS falls from 48.80 to 29.23. Sky and point returns now account for about 45% and 29% of residual squared error there.
* Across shadow edges total RMS falls from 39.52 to 32.17. Across both mixed pairs spatial / change RMS reaches 29.12 / 30.63 and 27.89 / 32.60, better than both Godot tiers in the table. Separate seeds agree on the improvement over mapped visibility.
* The control costs **203.85 ms (4.91 FPS)** across 48 AC completions, 15.1× previous query time, 4.79× Fast and 2.68× Indirect. All missed. First / p95 / p99 were 298.97 / 252.32 / 282.00 ms. GPU mean was 202.99 ms. Metal allocation peaked at 5,538 MB sampled, RSS at 2,893 MB. Launch through first took 3,122 ms.

Keep rays as a diagnostic. Target shared, coverage-aware light visibility at cutouts including subtexel blockers even where neighbouring depth taps agree. Measure region discovery and repair cost. After correcting visibility, repeat the [sky experiment](SKY.md) with hidden reflected return and isolate camera-only from light-only motion.

## Reproduction

Use [common.py and disposable scratch](../benchmark/README.md#comparison-protocol) with the mixed trail packet named `mixed`. Set `W` to the absolute World directory and `S` to that packet. Generate the common draw once. Restore shared inputs only when needed. Delete the entire scratch directory after scoring.

```sh
P="$W/lighting/partition.py"
python3 "$W/benchmark/common.py" "$S" . draw --spp 4
python3 "$P" "$S" split
for mode in previous both current
do
  python3 "$P" "$S" "$mode" --capture "$W/engine" --mode "$mode"
  python3 "$P" "$S" split --score mixed0.npy "$mode/full" "$mode/direct" "$mode/point" "$mode/mask"
done
python3 "$P" "$S" rays --capture "$W/engine" --mode both --alpha-rays
python3 "$P" "$S" split --score mixed0.npy rays/full rays/direct rays/point rays/mask
python3 "$W/lighting/plate.py" previous/full/000000.png current/full/000000.png mixed0.npy plate.png rays/full/000000.png
```

For motion and timing, build in disposable storage. Run `python3 "$P" "$W/engine" NEW_SHADER --shader --mode previous` and replace only the scratch build's world.metal with NEW_SHADER. Repeat for `side`, `orientation` or `both`. All four compiled and ran one native pose. Previous and both reconstructed the screened shaders byte for byte when checked. The host remains current. Previous uses neither correction. All four controls use implicit gradients. For forest ordinary nonmetal draws the screened orientation-only and combined controls applied the same rule as the reconstruction. The current build uses [explicit gradients](../RESULTS.md).

Use `--reflect --normals --glass --specialize-camera --query-maps`, replacing query maps with `--layered --ray-donors --ray-direct --alpha-rays` for the ray control. Time 48 poses. Separately save 0, 1, 31 and 32 through their full prefix. For the demonstration, use the current automatic default, ordinary trail poses 0–47 and `workloads/compare.py` function `movie` with CRF 20. The 24 FPS playback is offline and lossy. Use uncompressed PNG pixels for scoring. The plate selects the greatest gain and loss among native 480 × 270 tiles by change in mean squared error against the pooled reference at pose zero.
