# A different geometry for binary hard rays

**Production decision.** Keep the original geometry and specialize binary traversal for eligible opaque packets. Both alternative hierarchies changed visibility. See [promotion and external comparison](#promotion-and-external-comparison) for the paired control, limits and replay options.

The complete renderer needs the original material and first landing for reflections, refraction and diffuse donors. A point-light shadow segment only asks whether any admitted blocker exists. [World](../engine/shadow_mesh.h) can compile a second triangle hierarchy for this one question, shared by direct evaluations at primary and secondary receivers. The original acceleration structure remains resident. No lighting map supplies an answer.

* Use `--hard-rays` for ordinary hardware traversal. Add `--shadow-group` to concatenate index spans once per moving translation group. This conventional control removes draw boundaries without changing triangle coordinates.
* Instead add `--shadow-charts` to weld common coordinates, forget optical attributes and remove admissible internal vertices using the existing [chart compiler](../compiler/README.md) at zero geometric tolerance. Each accepted retriangulation preserves closed opaque support in real arithmetic. GPU edge ownership, rounding, degenerate cases and near/far admission can still change. Visibility answers need independent checking.
* Both experimental routes rebuild the additional top hierarchy from the same current translations. Rigid motion, colour edits and camera changes reuse its local geometry. A shape or coverage edit requires fresh compilation. Only flat opaque packets with point lights and ordinary return qualify. Masks, live deformation, native curves, finite lamps and other unsupported combinations reject the request. Omit the experimental switch to use original traversal. Glass is an opaque blocker under this shadow model. Neither variant models light transmitted through a transparent blocker.

## Reproduction

Use the [public prerequisites](../benchmark/README.md). Run `python3 -B world/benchmark/shadow_geometry.py` on an idle Metal Mac. The [script](../benchmark/shadow_geometry.py) prints aggregate measurements and discards outputs. Compare contracts separately with `--contract` where applicable. The CLI checks a moving narrow slit, verifies rejection of masked geometry, audits binary decisions against the original during actual shading, compares complete native stores and replays identical coherent and shuffled batches. Binary hashes are sampled evidence. A different hash identifies disagreement and cannot quantify visual severity by itself.

## What changed under identical requests

Apple M5 Pro, macOS 26.4, battery at each timed process endpoint. The first build `25d01d9ae25cc274` explicitly used `--ceiling-landings` in every column. Four independent 64-state native 3840 × 2160 traversals per setting alternate forward and reverse order. Camera, rigid groups, lights and tint change. Full mean time spans first update to final serial completion, including first draw and gaps. No presentation, loading or latency. p95/p99 are averages of per-run interval quantiles. Device and RSS can overlap. The compiled and grouped schedules also statically erase mask rejection. See the follow-up control below before attributing a gain.

| Scene and geometry | Whole ms (FPS) | Mean range | p95/p99 ms | GPU ms | Metal / RSS MB |
|---|---:|---:|---:|---:|---:|
| Town original | 5.175 (193.2) | 5.137–5.271 | 5.11/27.84 | 4.864 | 96 / 54 |
| Town group | 3.539 (282.5) | 3.526–3.548 | 3.55/22.90 | 3.222 | 100 / 54 |
| Town charts | 3.538 (282.7) | 3.496–3.574 | 3.51/23.31 | 3.213 | 100 / 56 |
| Kitchen original | 9.397 (106.4) | 9.390–9.404 | 9.73/36.30 | 9.003 | 323 / 162 |
| Kitchen group | 7.693 (130.0) | 7.664–7.722 | 7.93/35.02 | 7.304 | 480 / 218 |
| Kitchen charts | 7.706 (129.8) | 7.684–7.719 | 7.98/35.42 | 7.306 | 473 / 302 |

**Preparation and complete binary operation.** Extra setup includes compiling the secondary index streams and building their additional Metal hierarchy. Top refresh measures all acceleration updates per pose on the separate split GPU clock. Replay 1,048,576 [real surface segments](RESIDUAL.md) in coherent and shuffled order. Exclude pose zero, endpoint production, CPU hashing and presentation. Batch service includes input and answer traffic. The last column sums refresh with one batch as an estimate. These command timings include forced separation and cannot predict fragment throughput or the whole frame by addition. Town batch runs were especially variable.

| Scene and geometry | Binary triangles | Extra setup ms | Refresh ms | Batch ms, coherent / shuffled | Refresh + batch ms |
|---|---:|---:|---:|---:|---:|
| Town original | 30,477 | 0 | .066 | .470 / .796 | .536 / .862 |
| Town group | 30,477 | 2.25 | .083 | .420 / .665 | .502 / .748 |
| Town charts | 30,473 | 8.17 | .080 | .398 / .632 | .479 / .713 |
| Kitchen original | 1,443,509 | 0 | .063 | .551 / .945 | .614 / 1.008 |
| Kitchen group | 1,443,509 | 22.89 | .063 | .297 / .823 | .360 / .886 |
| Kitchen charts | 1,375,445 | 599.73 | .062 | .295 / .815 | .357 / .878 |

Kitchen compilation alone costs 574 ms against 3.72 for grouping. Spreading the extra 577 ms of total setup across 64 poses adds 9.01 ms per frame relative to grouping. Across 14,400 poses it still adds .040 ms. Neither room has a credible whole-frame saving over grouping to pay for that cost. Independently, Kitchen's .0027 ms nominal coherent batch saving would require over 210,000 such batches before changing topology, even if repeat uncertainty and changed answers were ignored.

## Why the apparent geometry gain disappears

The first experiment changed two things. It replaced the acceleration structure and compiled out cutout lookup and rejection from the binary traversal shader. For the stronger conventional control, **bind the original tree again in the binary slot**. A second binding requires no second tree. Compile exactly the same statically opaque query used by the transformed meshes. The compiler can now remove the conditional texture and candidate path completely. Hardware counters have not isolated the instruction, cache or register cause.

Build `65d6a3e267cbe5eb`, two reversed orders on the same full trajectories. All use the same ceiling owner policy. Whole ms (FPS).

| Scene | Dynamic mask | Static opaque only | Group | Charts |
|---|---:|---:|---:|---:|
| Town | 5.232 (191) | 3.556 (281) | 3.546 (282) | 3.571 (280) |
| Kitchen | 9.457 (106) | 7.533 (133) | 7.681 (130) | 7.711 (130) |

Keeping original geometry also helps the interval service. Two reversed split repeats of the same coherent / shuffled million-segment experiment gave these means. All static-only batch hashes agreed. One Town static repeat took .285 / .477 ms and the other .444 / .705 ms. Distinguish this uncertainty from full-frame repeatability.

| Scene and visibility | Refresh ms | Batch ms | Refresh + batch ms |
|---|---:|---:|---:|
| Town dynamic | .064 | .453 / .767 | .518 / .831 |
| Town static only | .078 | .365 / .591 | .442 / .668 |
| Kitchen dynamic | .063 | .553 / .953 | .615 / 1.016 |
| Kitchen static only | .065 | .296 / .819 | .361 / .884 |

There is no extra structural build in the static route. Compile the mask class from immutable packet metadata once. A general renderer would invalidate the specialization whenever opacity eligibility, shader coverage, deformation policy or visibility semantics change. This implementation also changes the binding seen by the compiler, so exact causal attribution to branch removal alone remains unverified.

**Different ownership control.** With `--hardware-landings`, the mixed query and native nearest route admits unspecified ties. Dynamic → explicit static took 5.515 (181) → 5.381 (186) in Town and 8.960 (112) → 8.931 (112) in Kitchen. The binary code for this policy already delegates opaque acceptance to Metal. Do not assume equivalent nearest answers or extrapolate the static benefit to every implementation.

## Failure of exact visibility under regrouping

The moving slit fixture showed zero differences in 13,107,200 tested primary decisions. It also checked refusal of a masked substitution. The real scenes provide counterexamples. Compare each segment twice in a separately instrumented shader, once on each hierarchy. Separately hash all completed native BGRA stores in both ordinary builds, using identical camera and motion sequences.

| Scene and schedule | Primary disagreements | Secondary disagreements | Changed frames / 64 |
|---|---:|---:|---:|
| Town group | 260 / 1,606,901,853 | No secondary segments | 61 |
| Town charts | 385 / 1,606,901,853 | No secondary segments | 63 |
| Kitchen group | 6 / 4,575,824,587 | 0 / 117,166,510 | 1 |
| Kitchen charts | 9 / 4,575,824,587 | 3 / 117,166,510 | 1 |

Rerendering the first four differing Town frames found up to 61 display codes of difference. Kitchen frame four differed at one pixel by 43 codes for both policies. The separate binary batches agreed in Town but differed on 17 and 25 of 64 Kitchen poses. Regrouping alone changes finite traversal even when coordinates stay unchanged. The mismatches disprove exact implementation parity. Independent geometry checks must identify which result is physically closer. Replay actual disagreeing segments against independent robust intersections before considering an approximation. Keep the two mesh options experimental.

## Promotion and external comparison

**Use static opaque specialization on eligible packets.** This is ordinary partial evaluation. It demonstrates an integrated implementation improvement. No distinctive mathematical acceleration or portable advantage over an equally specialized conventional renderer has been established. Exact implementation equality under regrouping is disproven. The geometry compiler's broader economics remain inconclusive. Test geometry-heavy assets admitting much stronger reductions, only after resolving boundary handling and accounting for second-tree residency and reuse. Keep closest-owner materials independent.

Build `6be592be1611946a` now applies the no-copy specialization automatically to the normal ceiling schedule for wholly opaque, rigid, unplaced triangle point packets with ordinary return and no glass interface extension. Other schedules retain their controls. Both bare and `--hard-rays` invocations chose the same result. Every native BGRA store in both 64-frame sequences matched the previous ceiling renderer. All 6,299,892,950 separately audited primary and secondary decisions matched. This leaves underlying first-contact ambiguity, grid leakage, physical errors and wider verification open.

Two opposite orders after promotion, same Mac and battery. Previous and current isolate this last change in the cycle. GPU service changed from 4.906 to 3.236 ms and 9.010 to 7.168 ms. Metal / RSS stayed around 96 / 54 and 323 / 162 MB respectively. Mean launch through first completion was 252 → 241 ms and 225 → 219 ms, sensitive to warm compilation.

| Scene | Previous ms (FPS) | Current ms (FPS) | Whole gain | Current p95 / p99 ms | Godot Fast ms (FPS) |
|---|---:|---:|---:|---:|---:|
| Town | 5.219 (192) | 3.576 (280) | 1.46× | 3.90 / 22.83 | 3.588 (279) |
| Kitchen | 9.397 (106) | 7.546 (133) | 1.25× | 7.83 / 34.41 | 5.655 (177) |

Reuse [Godot 4.7.2 Fast Metal](RESIDUAL.md#external-controls) on the same hardware, power and trajectories. Town clocks are effectively tied. Godot is 1.33× faster in Kitchen. Filtering, indirect return, shadows, material treatment and host synchronization differ. Earlier hard rays with exhaustive ordering took 5.354 ms (187 FPS) and 11.432 ms (87 FPS). The historical mapped alternatives at 1.230 (813) and 3.210 (312) on AC use different optics. Neither historical comparison isolates this change. Earlier noisy independent Cycles smooth-pair display RMS was 8.32 vs 15.82 for hard vs Godot in [Town](FRONTIER.md), and 16.82 vs 35.61 in [Kitchen](RAYS.md#external-context-and-physical-error). Town lost the worst jump-change tile, 47.13 vs 38.67. Cross-release image identity to those physical comparisons, convergence, perceptual motion checks and another GPU remain unverified.

### Replay variants

`--dynamic-mask` disables automatic opaque specialization while keeping automatic ownership. Explicit `--ceiling-landings` retains its historical dynamic code unless paired with `--shadow-opaque`, `--shadow-group` or `--shadow-charts`. The launcher reports `binary_visibility`. The no-copy option requires qualifying opaque geometry. All these routes use binary rays and preserve the lamp model.

Run these variants of the script above. The initial four-order trial used the initial three-arm comparison without the later opaque-only arm. The script now includes all four. Without `--ceiling` or `--auto`, the experiment pins the older exhaustive owner to keep changes in binary traversal separate. The automatic audit additionally verifies the bare executable.

```sh
python3 -B world/benchmark/shadow_geometry.py --ceiling
python3 -B world/benchmark/shadow_geometry.py --ceiling --opaque-only --actions service audit --rounds 2
python3 -B world/benchmark/shadow_geometry.py --hardware --opaque-only --actions time --rounds 2
python3 -B world/benchmark/shadow_geometry.py --auto --actions time audit --rounds 2
```
