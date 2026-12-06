# Shadow geometry compilation on two external interiors

**Keep the compiler experimental.** The larger Kitchen rewards reducing shadow geometry, but preparation takes hundreds of milliseconds and the fastest approximation moves visible edges. Grey & White provides no convincing advantage over grouping by common motion. These workloads leave most camera evaluation unchanged.

## Reproduce

Use the [sweep instructions](../benchmark/README.md#adaptive-scene-compiler), optionally adding `--lifetimes 64 1000 --limit 0 --max-code 0 --plate new.png`. See [compiler assumptions](README.md). The results below use separate calls to the same reference, capture, timing and scoring operations in disposable storage. We repeated clocks after overlapping development builds ended, retaining the uncontended series only. The combined command and lifetime filter were assembled during this study. The lifetime model was checked on the measured rows. [Lightweight checks](../benchmark/test_compiler.py) passed for selection, worker arguments and cleanup on subprocess failure. Repeat the complete command in a clean checkout.

4 December 2026, M5 Pro, macOS 26.4 build 25E246, AC at traversal endpoints. World engine source digest starts `3af1956c036c75b1` under [the benchmark hash](../benchmark/run.py). Apple Clang release build, Python 3.12.9, NumPy 2.5.5, Pillow 13. Native 3840 × 2160. No reconstruction or generated frames. Each cell runs four fresh processes in alternating forward/reverse order. Each requests the same first 64 poses of the [external packets](../benchmark/BASELINES.md). Camera, object translations, tint and lights all change at every step. This sequence includes jumps. It does not deform meshes or invalidate the compiled groups. See [adaptations](../../benchmarks/aspect-world/assets/README.md).

Mean time includes first use and gaps through serial completion. Loading, setup, verification captures and display are separate. P95 and misses pool all 256 intervals. Every configuration misses the former 25/6 ms deadline. Split GPU map time averages 63 post-first requests in a separate traversal with added waits. It includes acceleration preparation and residual draws. Original triangles can share a draw with simplified ones. Their isolated cost cannot be inferred. Whole clocks include culling, uploads, dispatch and fallback. No incremental compiler rebuild is needed for these rigid groups. The zero rebuild counter is structural. Pose updates remain timed.

## Complete frames and tradeoffs

Default uses World automatic selection, which chose conventional layered raster for both rooms. Query switches to native ray-built point maps. Merge groups opaque draws with common motion, preserving all triangles. It still welds positions and rebuilds submission chunks. A tuned batching-only implementation could avoid this construction. E1 and E2 increase search and grouping scope. The number after @ limits geometric displacement in packet units. Even zero can change raster rounding. Peak is the largest absolute display channel change from default across four native captures. Build is compiler-only. Extra MB counts retained plan and GPU indices. G/W divides the reused Godot mean by this row's complete mean. Values above one favor World. Optics and synchronization differ.

### Grey & White

| Route | ms (FPS) | G/W | p95 / max ms | Late | Map ms | Build ms | Extra MB | Peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| default | 2.126 (470.4) | 2.11 | 2.39 / 22.96 | 4 | 0.163 | 0.0 | 0.00 | 0 |
| query | 3.135 (319.0) | 1.43 | 3.24 / 22.76 | 4 | 1.261 | 0.0 | 0.00 | 73 |
| merge | 2.051 (487.5) | 2.19 | 2.33 / 22.40 | 4 | 0.171 | 6.9 | 0.90 | 0 |
| E1@0 | 2.063 (484.7) | 2.18 | 2.32 / 22.53 | 4 | 0.197 | 17.8 | 0.09 | 5 |
| E1@0.0005 | 2.073 (482.5) | 2.17 | 2.33 / 22.15 | 4 | 0.228 | 17.4 | 0.89 | 16 |
| E1@0.005 | 2.083 (480.1) | 2.16 | 2.33 / 23.46 | 4 | 0.210 | 13.9 | 1.01 | 70 |
| E2@0 | 2.069 (483.2) | 2.17 | 2.33 / 22.02 | 4 | 0.246 | 56.8 | 0.90 | 5 |
| E2@0.0005 | 2.086 (479.4) | 2.16 | 2.32 / 22.44 | 4 | 0.194 | 51.0 | 1.42 | 44 |
| E2@0.005 | 2.104 (475.4) | 2.14 | 2.35 / 29.26 | 4 | 0.231 | 34.2 | 0.86 | 70 |

### Kitchen

| Route | ms (FPS) | G/W | p95 / max ms | Late | Map ms | Build ms | Extra MB | Peak |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| default | 3.499 (285.8) | 1.60 | 3.53 / 22.90 | 4 | 0.484 | 0.0 | 0.00 | 0 |
| query | 4.153 (240.8) | 1.35 | 3.98 / 24.44 | 8 | 1.376 | 0.0 | 0.00 | 111 |
| merge | 3.505 (285.3) | 1.60 | 3.54 / 23.86 | 4 | 0.503 | 154.8 | 14.66 | 0 |
| E1@0 | 3.507 (285.1) | 1.60 | 3.62 / 23.55 | 5 | 0.501 | 181.0 | 2.69 | 6 |
| E1@0.0005 | 3.430 (291.6) | 1.64 | 3.38 / 22.56 | 4 | 0.437 | 145.8 | 12.48 | 50 |
| E1@0.005 | 3.405 (293.7) | 1.65 | 3.34 / 22.52 | 6 | 0.422 | 137.6 | 12.50 | 62 |
| E2@0 | 3.432 (291.4) | 1.64 | 3.40 / 21.41 | 4 | 0.496 | 589.2 | 13.88 | 12 |
| E2@0.0005 | 3.317 (301.5) | 1.69 | 3.21 / 21.60 | 5 | 0.362 | 414.1 | 9.32 | 42 |
| E2@0.005 | 3.220 (310.6) | 1.74 | 3.24 / 22.67 | 5 | 0.280 | 297.0 | 5.46 | 213 |

### Previous and external controls

Reuse the [matched packet clocks](../benchmark/BASELINES.md) and [external settings](../../benchmarks/aspect-world/third-party/RESULTS.md#current-indoor-checks). Packet manifests, count, OS, device and power checks passed. Official Godot 4.7.2 Forward+ Metal Fast uses different filtering, shadow bias, constant ambient instead of donor transport and a separate device drain. Its adapter and executable digests matched the recorded versions. Historical means below are ms (FPS), one traversal or earlier aggregates. Cache conditions differ.

| Room | Previous automatic | Earlier fast | Last standalone expanded input | Godot Fast | Godot late |
|---|---:|---:|---:|---:|---:|
| Grey | 1.98 (505.1) | 1.8304 (546.3) | 2.18 (458.5) | 4.496 (222.4) | 30/64 |
| Kitchen | 3.54 (282.5) | 3.2099 (311.5) | 3.58 (279.1) | 5.614 (178.1) | 64/64 |

See [World history](../RESULTS.md) for version and optical changes. No new cell beats the earlier fast implementation outright. No quality-matched general speed claim follows.

## What changed

* **Grey.** E2@0.005 reduces 143,163 shadow triangles to 72,975, including 28,343 retained originals. Mean submissions after face selection fall from 383,080 to 272,671. Grouping alone submits 427,618 because combined bounds can weaken culling. Default split map work occupies just 0.163 ms beside 1.289 ms camera. Clocks vary even on unchanged camera work. Default and merge complete means range over 2.033–2.284 and 2.007–2.078 ms across repeats. No compiler cell beats merge on pooled mean or mean warm time.
* **Kitchen.** E2@0.005 reduces 1,443,509 shadow triangles to 449,927, including 21,950 originals. Mean submissions drop from 3.287M to 1.224M and map draws from 412 to 119. Original geometry stays resident. Mean pose update moves from 0.031 to 0.029 ms, encoding from 0.197 to 0.141 ms and unsplit GPU service from 3.061 to 2.838 ms. The split camera still costs 2.423 ms. E2@0.005 beats both controls on warm cost in all four orders. Its complete means range 3.198–3.238 ms versus default 3.457–3.575. The visible error precludes declaring equivalent quality.
* **Memory and first use.** Grey default → E2@0.005 internal start through first completion rises 115 → 154 ms, sampled Metal allocation 142 → 143 MB and peak process RSS 72 → 87 MB. Kitchen rises 203 → 503 ms, 335 → 341 MB and 160 → 279 MB. Counters overlap. No pipeline depth, window delivery or input latency inference.

### When construction pays

Divide extra compiler cost by post-first mean savings, assuming unchanged lifetime costs. Grey E1@0 would repay in 293 poses vs default and never vs grouping. Kitchen E2@0 needs about 11,161 / 7,898 poses vs default / grouping. At 0.0005 this falls to 2,408 / 1,489. At 0.005 it falls to 1,091 / 518. Even the latter costs more over this short playback. Rebuilding on deformation could erase all savings.

The optional lifetime diagnostic charges all observed startup. Requiring zero geometric and sampled image changes leaves only default and merge. Default wins at 64 poses in both rooms and at 1,000 in Kitchen. Grey merge projects 1,863 versus 1,924 ms at 1,000, but won only two of four warm comparisons. Keep default. This retrospective check uses observed outcomes. The current compiler's submission heuristic lacks lifetime, actual face coverage and image error.

## Independent fidelity

Regenerated native captures including Godot from the same prefix. World cold starts at 31 matched 31–32 prefix stores for every tested cell. Timed outputs have no independent pixel audit. Blender 4.5.2 LTS Cycles Metal used two 16-sample draws per pose, seeds 2031/2032, six bounces, pooled linear radiance before display. Scores are spatial / signed frame-change RGB RMS in display codes. Half disagreement estimates sampling noise. Shared translation, truncation and display bias remain.

| Route | Grey 0–1 | Grey 31–32 | Kitchen 0–1 | Kitchen 31–32 |
|---|---:|---:|---:|---:|
| Previous automatic | 15.18/12.47 | 15.49/19.63 | 16.98/14.82 | 17.97/22.18 |
| Default and merge | 15.18/12.47 | 15.49/19.63 | 16.98/14.82 | 17.97/22.18 |
| E2@0.005 | 15.18/12.47 | 15.49/19.63 | 16.99/14.84 | 17.97/22.19 |
| Godot Fast | 24.50/15.43 | 28.98/27.75 | 35.61/16.73 | 40.76/33.84 |
| Half disagreement | 5.97/5.77 | 6.21/8.39 | 8.27/7.25 | 8.14/10.58 |

Almost unchanged averages conceal localized defects. In Kitchen E2@0.005 changed 219,174 pixel observations across the four images. The worst increase in 120-square change error was 1.36 codes. Even E2@0.0005 moved some channels by 42. The inspection plate selects largest single-image tile change vs default. Grey shows a thin shifted line (E1@0.005, frame 1, x1080 y1200). Kitchen shows a displaced diagonal shadow (E2@0.005, frame 0, x720 y1680). The noisier physical images expose substantial shared lighting error. Default's worst jump change tiles score 66.63 and 68.22. Godot scores 104.79 and 140.38.

Keep motion acceptance open. Require more external workloads, longer unpredictable playback, converged local references, independent translation and normal-exposure review. Compare cheaper batching and established mesh reduction at matched local quality. Prioritize sharing expensive camera work and protecting optically sensitive boundaries before expanding the search.
