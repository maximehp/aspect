# Compiling material response and diffuse reads

**Test O1 further. Keep the extra skips experimental.** The useful reduction in these interiors came from binding a smaller material law before shading. Eliminating millions of individual optical operations then slowed that law down. Ordinary GPU specialization explains much of the gain over a generic shader. This is an implementation result on one device. No unique mathematical advantage or matched-quality lead over Godot is established.

[Reproduce](../benchmark/README.md#optical-operations) · [Native comparison history](RESULTS.md) · [External clocks](../benchmark/BASELINES.md)

## Controlled comparison

4 December 2026, Apple M5 Pro, macOS 26.4 (25E246), AC at traversal endpoints, source digest prefix `530d2a0586838812`. Native 3840 × 2160 without reconstruction. Four fresh processes per route, alternating forward and reverse order, each completing the same 64 dynamic poses of the external interiors. Every adjacent pair changes camera, translations, material tint and lights. Topology and admissible material families remain stable. Clocks include first use and host gaps through serialized completion. Startup before drawing, presentation and capture are separate. All routes missed at least one historical 4.167 ms threshold.

* Generic disables ordinary camera specialization. Default already specializes by material features. O1 additionally binds an opaque dielectric law, reuses terms and supplies dynamic tint and roughness factors per draw. Other materials follow their existing paths.
* O2@0 also drops zero contributions from blocked GGX and axis-weighted indirect reads. Positive budgets permit some nonzero omissions after a display-space test. These versions have extra bound construction and evaluation. The @ value applies only to that omission.
* Geometry uses the previous zero-displacement shadow compiler at effort two. Combined adds O2@0. Geometry can change discrete depth tests.
* G/W is Godot Fast time divided by the World row. Larger means higher World throughput. Reused official Godot 4.7.2 Forward+ Metal clocks on the same inputs, hardware and native resolution. Ambient, shadows, glass and synchronization differ. Use these ratios for context only.

| Room | Previous default ms (FPS) | Earlier fast ms (FPS) | Godot Fast ms (FPS) |
|---|---:|---:|---:|
| Grey & White | 2.126 (470.4) | 1.8304 (546.3) | 4.496 (222.4) |
| Kitchen | 3.499 (285.8) | 3.2099 (311.5) | 5.614 (178.1) |

The earlier fast configuration has different optical evaluation. The preceding Kitchen geometry approximation also reached 3.220 ms (310.6 FPS) with much larger local errors. Neither supplies an equal-quality speed comparison.

Times in ms. Late counts cover 256 intervals. GPU is mean unsplit service. Camera uses a separate forced-wait traversal after first use. Launch measures internal entry through first completion. Peak process RSS and sampled Metal MB overlap.

| Room and route | Mean (FPS) | G/W | p50/95/99/max | Late | GPU/camera | Launch | RSS/Metal |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey default | 2.046 (488.8) | 2.20 | 1.69/2.33/16.68/17.34 | 4 | 1.706/1.310 | 182.5 | 73/143 |
| Grey generic | 2.514 (397.7) | 1.79 | 2.18/2.83/16.70/17.54 | 4 | 2.180/1.815 | 109.4 | 73/143 |
| Grey O1@0 | 1.890 (529.1) | 2.38 | 1.52/2.39/16.67/17.73 | 4 | 1.535/1.113 | 232.6 | 73/143 |
| Grey O2@0 | 1.963 (509.4) | 2.29 | 1.56/2.37/16.02/19.88 | 5 | 1.602/1.234 | 228.9 | 73/143 |
| Grey O2@1 | 2.054 (486.8) | 2.19 | 1.68/2.63/16.01/17.39 | 5 | 1.701/1.349 | 230.5 | 73/143 |
| Grey O2@4 | 1.975 (506.4) | 2.28 | 1.65/2.29/16.18/16.59 | 4 | 1.624/1.272 | 107.0 | 73/143 |
| Grey geometry | 2.019 (495.3) | 2.23 | 1.69/2.33/16.10/16.82 | 4 | 1.656/1.321 | 161.5 | 83/143 |
| Grey combined | 1.869 (534.9) | 2.41 | 1.53/2.18/16.22/16.91 | 4 | 1.496/1.147 | 163.1 | 83/143 |
| Kitchen default | 3.514 (284.6) | 1.60 | 3.18/3.90/18.71/21.42 | 6 | 3.064/2.380 | 201.3 | 160/336 |
| Kitchen generic | 3.986 (250.8) | 1.41 | 3.63/4.33/19.15/23.13 | 26 | 3.549/2.821 | 204.7 | 160/336 |
| Kitchen O1@0 | 3.328 (300.5) | 1.69 | 2.99/3.69/18.69/20.67 | 4 | 2.861/2.157 | 202.4 | 161/336 |
| Kitchen O2@0 | 3.403 (293.9) | 1.65 | 3.05/3.74/18.60/22.24 | 5 | 2.954/2.261 | 207.3 | 161/336 |
| Kitchen O2@1 | 3.491 (286.5) | 1.61 | 3.15/3.81/19.04/21.38 | 6 | 3.043/2.316 | 207.5 | 161/336 |
| Kitchen O2@4 | 3.499 (285.8) | 1.60 | 3.13/3.92/19.30/23.04 | 7 | 3.048/2.310 | 205.7 | 161/336 |
| Kitchen geometry | 3.554 (281.4) | 1.58 | 3.20/3.95/19.60/22.22 | 6 | 3.130/2.367 | 808.0 | 295/350 |
| Kitchen combined | 3.260 (306.8) | 1.72 | 2.93/3.54/18.76/21.53 | 4 | 2.859/2.193 | 823.3 | 296/350 |

## What changed the work

Ordinary feature specialization already speeds the generic camera by 1.23× in Grey and 1.13× in Kitchen. O1 then improves default throughput by 8.2% and 5.6%, winning all four warm comparisons in each room. It eliminates general material work on 54 of 65 and 218 of 295 draws. Fallback stays in every timing. The CPU plans retain 15,896 and 71,480 bytes excluding pipeline objects. Dynamic binding averages 0.5 and 1.8 microseconds within total pose updates of 11.6 and 35.5 microseconds. No tested edit requires structural invalidation.

Separate instrumented runs count source-level operations in specialized fragments, millions per frame.

| Room | Specialized / all calls | Indirect reads O1 → O2@0 → O2@1 → O2@4 | Fully shadowed GGX skipped by O2 |
|---|---:|---:|---:|
| Grey | 15.90 / 16.67 | 47.70 → 24.90 → 20.54 → 19.06 | 14.56 |
| Kitchen | 34.36 / 36.08 | 103.08 → 42.06 → 37.21 → 36.58 | 46.84 |

O2@0 eliminates 48% and 59% of these indirect reads yet loses to O1 on mean frame cost in both rooms. Bounds and residual branches save more reads without a net advantage. Atomics can change early depth rejection. These are neither hardware instruction nor memory traffic counters. Divergence, extra predicates and texture caching are possible explanations. Test coherent draw-wide reductions that remove instructions at compilation, and compare hardware counters before claiming a cause.

## Pairing and lifetime

A follow-up added the missing O1 plus geometry control. Same frozen executable, four more traversals per cell in alternating order. Compare within each series. Variation is large enough to reverse the ranking of the more complicated combinations.

| Route | Grey ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| Default | 2.129 (469.8) | 3.632 (275.3) |
| O1 | 1.888 (529.8) | 3.370 (296.7) |
| O2@0 | 1.951 (512.6) | 3.328 (300.5) |
| O1 plus geometry | 1.916 (521.9) | 3.302 (302.9) |
| O2@0 plus geometry | 1.940 (515.5) | 3.365 (297.2) |

O1 wins against default on warm time in all eight orders per room. In the follow-up, geometry helps O1 in one of four Grey traversals and all four Kitchen traversals. Adding O2 to that combination wins only once in Grey and never in Kitchen. Against the same Godot clocks, follow-up O1 throughput is 2.38× and 1.67× with the optical differences above.

Charge startup before choosing. The isolated O1 plan counter averages 9.87/0.28 ms in the first series and 0.24/0.31 in the follow-up (Grey/Kitchen). It omits shared library and pipeline preparation. Observed internal launch through first completion in the first follow-up process per cell was 394/209 ms default and 398/229 ms O1. Subsequent ranges were 107–117/202–204 ms default and 109–111/204–207 ms O1. Independent processes can share driver caches. No forced cold-cache estimate.

Using each series' mean total startup and warm savings, O1 catches default after 316/8 frames in the first and 1/26 in the follow-up. At 240 frames Grey ranges from a 12 ms loss to 58 ms saved. Kitchen saves 43–57 ms. Over 14,400 frames, an illustrative reuse horizon, the projections save 2.25–3.46 s and 2.67–3.79 s. In the follow-up, adding geometry to O1 pays after roughly 8,721 frames in Kitchen and never in Grey. These estimates assume continued reuse under the observed mix. Repeated structural changes, new material variants, deformation and changing fallback coverage require new measurements.

## Image checks

Fresh native captures through pose 32. Blender Cycles 4.5.2 LTS, two independent 16-sample draws (2031/2032), pooled in linear space before display. Display RGB RMS / signed adjacent-change RMS in 8-bit codes. Smooth is 0→1 and jump is 31→32. Half split estimates sampling disagreement. Shared translation and optical-model errors remain.

| Room and pair | Default, O1 and O2@0 | O2@4 | Godot Fast | Half split |
|---|---:|---:|---:|---:|
| Grey smooth | 15.18 / 12.47 | 15.17 / 12.46 | 24.50 / 15.43 | 5.97 / 5.77 |
| Grey jump | 15.49 / 19.63 | 15.48 / 19.63 | 28.98 / 27.75 | 6.21 / 8.39 |
| Kitchen smooth | 16.98 / 14.82 | 16.99 / 14.82 | 35.61 / 16.73 | 8.27 / 7.25 |
| Kitchen jump | 17.97 / 22.18 | 17.97 / 22.19 | 40.76 / 33.84 | 8.14 / 10.58 |

On these four images O1 changes only 136 Grey and 109 Kitchen pixel observations. Both spatial and change RMS agree with default within 0.0001 code. Geometry combinations still shift isolated codes by up to 5 and 12. Across nonoverlapping native 120-square regions O2@4 raises temporal error by up to 0.262 and 0.142 codes. Independent reference noise exceeds many observed shifts. No optical route demonstrates better absolute realism.

### One edge defeats the short checks

**Follow-up.** [Ordered landing checks](ORDERED.md) identify the pose-62 switch and test an opt-in correction. The following original route remains vulnerable. Use ordered visibility in both arms of new omission checks.

Across all 64 native displays per room (530,841,600 pixel observations and 522,547,200 adjacent-change observations), the first O1/default comparison changed 2,013 Grey and 1,968 Kitchen pixels. Peak differences were one code in space and change. The two replayed jump endpoints matched in each main route.

Relative to O2@0, O2@1 stayed within one code on both sequences. O2@4 reached two codes in Grey. **Kitchen failed the four-code comparison** on one pixel observation and two adjacent changes. Peaks reached 42 in both. Attribution remains unresolved.

Kitchen frame 62, zero-based (617,1143), changed from RGB (97,115,108) to (58,73,72) between default and O2@0. Replaying the identical 0–62 prefix four times independently gave both values even within default, and both within O1. Do not attribute the outlier to the omission or claim a universal one-code match. Trace ownership, depth ties, ray landings and ordering at that edge. Stabilize the reference path and repeat the comparison. A single successful replay cannot close it.

### Scope and reproducibility

The benchmark now includes the follow-up cell, direct O1/default comparison and a frame-62 replay. The measured study ran reference generation, the main sweep, paired follow-up, outlier checks and lifetime analysis in stages. The original main sweep finished acquisition and flagged a concurrent change to the working checkout at its final identity check. Independent checks confirmed both isolated builds, including executable bytes, still matched the original manifests and both input digests held. Only the frozen revision owns these clocks. The harness now checks the actual frozen build and separately warns on checkout drift. A subsequent build (`253201165f317e8f`) matched all 32 native RGB hashes at the four physical poses across default, O1, O2@0 and O2@4. This limited replay does not transfer the clocks or resolve frame 62. Repeat the final combined command from a clean checkout before independent release.

Keep O1 selectable. Require larger and less uniform external scenes, animated material invalidation, finite boundary stability, host overhead, independent hardware and normal-view motion checks before any promotion. Keep O2 experimental. A more promising test would compile coherent surface regions to unconditional reduced laws while preserving exact work around uncertain discontinuities.
