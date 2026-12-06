# How much does material specialization buy?

Keep [O1](../compiler/OPTICAL.md) as a practical control. On the adapted Truck Town packet, ordinary material specialization saved about 0.11–0.13 ms across three shadow resolutions. Every paired traversal was faster. This is useful engineering with little evidence of a distinctive algorithmic advantage. Both routes use World's existing optical approximations. An optimized conventional competitor can also specialize materials.

## Within the same host

Apple M5 Pro, macOS 26.4 (25E246), AC at endpoints, native 3840 × 2160 offscreen. Each of eight rounds runs both settings consecutively per shadow size. Alternate their order and rotate the starting size every two rounds. Each process completes all 64 states with depth one. Camera, geometry, material and lights all change at every transition. D uses the existing optimized World default, including camera specialization and automatic visibility selection. O adds only optical effort 1, selecting simpler fragment programs and binding per-draw terms. Public packet, compiler, shadow filtering and return transport are shared.

| Face | Route | Whole ms (FPS) | Traversal means ms | p95 / p99 ms | Mean GPU ms | First completion ms | RSS / Metal MB |
|---:|:---|---:|---:|---:|---:|---:|---:|
| 128 | D | 1.382 (723) | 1.319–1.520 | 1.829 / 10.685 | 1.104 | 117.5 | 52.9 / 97.0 |
| 128 | O | 1.275 (785) | 1.240–1.311 | 1.726 / 10.680 | 0.993 | 115.3 | 53.1 / 97.0 |
| 512 | D | 1.376 (727) | 1.359–1.396 | 1.823 / 10.907 | 1.105 | 79.0 | 52.7 / 108.9 |
| 512 | O | 1.269 (788) | 1.226–1.312 | 1.705 / 10.776 | 0.991 | 78.5 | 52.9 / 108.9 |
| 1024 | D | 1.417 (706) | 1.391–1.455 | 1.859 / 11.536 | 1.133 | 78.0 | 52.6 / 146.9 |
| 1024 | O | 1.286 (778) | 1.257–1.333 | 1.710 / 10.906 | 1.015 | 80.3 | 53.0 / 146.9 |

Whole spans first update through last completion, including first draw, host work and gaps. FPS uses all 512 completions per row. Tails use pooled intervals and NumPy higher. Mean GPU service excludes host gaps. First completion averages the internal startup clock including load. Memory reports separate decimal peaks that can overlap. Excludes common offline packet creation, build, outer launch, presentation, input latency and capture.

| Face | D/O whole, paired range | D/O with startup, 64 frames | D/O projected with startup, 14,400 frames |
|---:|---:|---:|---:|
| 128 | 1.084× [1.035, 1.179] | 1.047× | 1.093× |
| 512 | 1.085× [1.036, 1.132] | 1.047× | 1.093× |
| 1024 | 1.102× [1.044, 1.120] | 1.037× | 1.110× |

Divide pooled D time by O. Including setup, charge first completion once then N−1 times the measured mean remaining interval. Even at 64 all 24 paired ratios still exceed one. At 1024 the extra mean startup takes roughly 19 subsequent frames to repay. The long estimate assumes stationary costs, unchanged material dependencies and no reload. First-position effects, clock drift, cache state and correlated repeats preclude treating observed ranges as confidence intervals.

[Previous four runs](HARDWARE.md) gave D512 1.435 ms (697 FPS) and O512 1.356 (738), with overlapping ranges. Earlier O128 was fastest at 1.230 (813), O1024 took 1.258 (795). No earlier D128 or D1024. The older and newer runs share source and input. Do not pool unlike ordering or infer an optimum shadow size from the timing reversal.

## External context

Reuse [same packet and machine](town.csv). Godot 4.7.2 Forward+ Fast took 3.575 ms (280 FPS), Quality 5.309 (188), Indirect 9.947 (101). Fast/O by ascending map size is 2.80×, 2.82× and 2.78×. Even Fast/D is 2.59×, 2.60× and 2.52×. Most of this gap already exists without O1. These clocks include different host paths, filtering, lighting, materials and indirect approximations. No live game or matched external accuracy claim.

[Physical screen](HARDWARE.md) uses two pairs, smooth 0→1 and cut 31→32. Against noisy Cycles, O variants span 8.38–8.65 / 10.19–10.27 display codes spatial RMS versus Fast 15.82 / 16.08. [Mean FLIP](town_flip.csv) spans .104–.105 / .113–.115 versus .205 / .197. Yet worst cut change tile RMS is 46.58–47.40 versus Fast 38.67 and Indirect 32.69. Split-reference spatial RMS noise estimates are 2.15 / 2.52. These settings sample a narrow accuracy range. Keep the [external frontier](FRONTIER.md) and [acceptance protocol](../benchmark/README.md#equivalent-accuracy) separate.

## How closely did each control match?

Separate captures compare D and O for all 64 native states and all 63 adjacent signed RGB changes, including cuts. Counts are unequal pixel locations summed over time. RMS uses all display-code channels. Tile limits are maxima over individual aligned 120² tiles and states. Each pair of values gives spatial then change error. The FLIP column gives the largest single-frame mean **between** D and O on the four Cycles poses, using LDR-FLIP 1.7 at 67 pixels/degree.

| Face | Unequal pixels | Pooled RMS | Max frame RMS | Max tile RMS | Max mean FLIP |
|---:|---:|---:|---:|---:|---:|
| 128 | 1,489 / 2,930 | .000967 / .001367 | .001203 / .001566 | .006805 / .008334 | 5.53e−7 |
| 512 | 1,524 / 3,007 | .000978 / .001385 | .001186 / .001604 | .006805 / .008334 | 4.15e−7 |
| 1024 | 1,511 / 2,970 | .000974 / .001376 | .001236 / .001666 | .008334 / .009623 | 5.45e−7 |

Every spatial and change discrepancy was at most one code per channel. The largest change tile ends at pose 62, upper left (960,960), at 1024. Across the twelve perceptual comparisons the peak pixel FLIP was .01315 and peak tile mean below .000036. Starting a fresh process at poses 0, 1, 31, 32 and 63 exactly reproduced each route's corresponding image in all 30 checks. Other edits, drivers, histories and unquantized radiance remain untested.

Each O reference-pose RGB hash matched the original physical screen. For any fixed reference, the reverse triangle inequality limits the D versus O difference in RMS error to their mutual RMS. Thus the maximum frame and tile columns (rounded upward) also bound shifts of the corresponding pooled pair RMS and worst tile errors against **the same Cycles draws**, including signed changes. This preserves the observed broad spatial advantage and local motion loss against Godot on these samples. It supplies no convergence bound. FLIP is nonlinear. Do not copy O's reference FLIP to D. D512 already has a measured reference row. The other D settings lack it. Blinded playback, linear transport, broader edits, an independent machine and the full matched external frontier remain open.

## Reproduction

Use the [Town setup](HARDWARE.md#reproduction) with the public packet, Apple build tools and the listed Python packages. No new Godot or Cycles run is needed. Run timing on an idle machine. Temporary files disappear automatically.

```sh
python3 -B world/strategy/calibrate.py time
OMP_NUM_THREADS=2 python3 -B world/strategy/calibrate.py images --flip
```

Expected engine and input prefixes are `6a07aa1b453018f9` and `bfeb50a6347dc156`. The [script](calibrate.py) prints compact O fingerprints for checking reuse. Hash the concatenated binary SHA-256 digests of row-major uint8 RGB at poses 0, 1, 31 and 32 with SHA-256. Expected prefixes in ascending face size are `37b99534bdd02845`, `d8065151ffdfbe5c` and `f5a97aea039cf428`. On mismatch repeat reference scoring before transferring any bound.
