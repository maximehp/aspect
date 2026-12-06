# World hard rays

See the [combined review](RAY_REVIEW.md) and [new opaque specialization](RAY_GEOMETRY.md). The Kitchen production and external ratio rows below predate that promotion. Use `--dynamic-mask` to reproduce them. The current paired Kitchen time is 7.546 ms (133 FPS) against earlier dynamic 9.397 (106) and Godot Fast 5.655 (177), a 1.33× external timing loss under different optics. The linked historical Cycles screen favors World spatially. Cross-build physical parity remains open.

World now opens imported packets and the three continuous players on hard rays. The raw executable, `--default` and `--hard-rays` agree. The live game has a separate adapter and contract. `--mapped-o1` keeps the earlier comparison. `--legacy-packet` opts into low-level historical controls. Do not combine profiles.

## What the result means

* One native primary raster sample resolves the nearest covered surface. For ordinary flat packets with alpha tests a depth and primitive ID pass resolves ownership before expensive shading. Both conventional and experimental rays get that schedule. Use `--no-camera-owner` to measure its cost. Mask presence is a heuristic. Test opaque overdraw, sparse foliage and instancing before generalizing.
* Direct visibility uses finite biased lamp-to-receiver segments, binary alpha at texture level zero, Metal any-hit and a candidate scan if a proposed blocker fails coverage. Glass still blocks lamp visibility. Hard points do not integrate a finite emitter. Startup checks that this path needs no depth maps and reports map draws separately. A shadow size in the generic allocation summary does not establish a map render.
* Metal triangle candidates supply nearest admitted materials for traced paths. Exhaustive replay leaves all candidates available, refines exactly equal reported depths by plane residual and resolves remaining ties by source IDs. For ordinary flat triangle packets with hard point lighting the default now keeps the original lower bound, seeds with a native nearest carrier and limits the ordered scan from above as described below. Request `--ordered-landings` for exhaustive replay. The earlier launch statement `--hard-rays` alone selected exhaustive contacts before this promotion. Both choices can still be physically wrong. See [the close-plane counterexample](../compiler/SELECTIVE.md). The automatic ceiling excludes placed geometry, continuous shapes, sampled rough response, receiver bounce, extended lamps, mixed opacity, binary geometry variants and shared beam tests. Use explicit ceiling where tested. Placed packets preserve transforms. Native solids use bounding volumes, actual radial intersections and their own committing contact policy, without the flat ordered tie guarantee. Analytic ellipse masks bound covered support.
* Reuse the earlier optical material specialization. The default traces sharp metal hits and at most two dielectric interfaces. [More interfaces](GLASS_PATH.md) and [sphere sources](FINITE.md) are separate controls. These are limited path families. There is no full glass shadow transport, general recursive caustic solution or converged rough response.
* Default return traces donor hits, then interpolates a six-lobe 32³ field from 96 directions per light. It can cross blockers and leak light. It supplies approximate incident light even when the direct and reflected segments are correct. On supported triangle packets `--surface-bounce 16 --donor-sky` tests receiver visibility with sampled paths. Keep it a distinct estimator. Neither certifies physical convergence.

## Conventional controls and attribution

| Route in [hard.py](../benchmark/hard.py) | Operation |
|---|---|
| prior, native | Same exhaustive ray contract. Prior disables ownership prepass. Native pins exhaustive replay and is the conventional ordered control. |
| walk | Traverse alpha candidates directly on masked scenes. Skip the first opaque proposal and possible restart. |
| mixed | Mark opacity on immutable BLAS submeshes and include that distinction in sharing keys. Hardware accepts opaque blockers. Shader checks masked candidates only. Keep exhaustive material landings. |
| hardware | Also let hardware commit the closest opaque or accepted masked material. Fast conventional floor with unspecified ownership at ties. |
| contract | Use that committed depth as an upper bound. Reopen the original interval through one representable step beyond it, reranking all covered contacts. |
| window, ceiling (production default for these inputs) | Seed with a native closest carrier. If it fails coverage, scan the entire original interval. Otherwise retain it and reopen a ±1-step window, or only trim the far end in ceiling. Both depend on agreement across traversal modes. |
| partial, prefix | [Shared partial witnesses and empty prefixes](RESIDUAL.md) at 32 per face, including preparation and fallback. Same camera and exhaustive ordering as native. |
| mapped | Previous automatic mapped O1. Changes shadow filtering and landing policy. |

Hardware opacity, depth ordering, early coverage and depth clipping are broadly available execution strategies. Their savings improve the conventional comparator too. The transferable candidate in this comparison is the shared geometric certificate before a ray. The ceiling and window are available to a competent conventional renderer. Count neither as an original advantage. The certificate’s value depends on enough queries per constructed relation, cheaply determining the answer and avoiding similar overhead on partial cases. The previous large preparation reduction is historical. It cannot be multiplied by a ratio measured here.

## Reproduce

Use the [benchmark dependencies](../benchmark/README.md) including Pillow, NumPy, Apple Metal, Blender and GODOT pointing to the pinned Godot executable. Run from the project root.

```sh
python3 -B world/benchmark/hard.py
# Individual diagnostics, or export a small visual comparison on demand
python3 -B world/benchmark/hard.py --actions contacts owners --rooms second sponza vase
python3 -B world/benchmark/hard.py --actions physical --rooms vase --plate /tmp/inspection.jpg
world/Launch.command benchmarks/aspect-world/assets/second/scene.json --default --exercise
```

The script uses a disposable build, packets and measurements. Keep only selected aggregates. Use `--build` with a frozen engine directory and `--prepared` with the two imported public packets to share temporary setup across calls. Remove both after the study. The optional inspection plate contains reduced pose-zero overviews and native centre crops. Metrics precede JPEG encoding.

Kitchen and [Sponza](RESIDUAL.md) reuse the public animated trajectories. The added external development asset is [Glass Vase with Flowers](https://github.com/KhronosGroup/glTF-Sample-Assets/tree/e124e8d8d7330a5372bc2b4d00d39a4a9d7997ea/Models/GlassVaseFlowers), pinned by revision and source digest. Use the authored transmitting specimen and flowers, omitting the separate alpha-blend imitation. The source glTF names Eric Chadwick for the vase and Rico Cilliers for the flowers and declares CC0. Recheck upstream rights before distribution. The World importer supplies common camera, tint, rigid offsets and two point lights. Retain scalar transmission and IOR. Volume, tangent reconstruction, filtering, sidedness and material models differ. Godot Fast does not implement this packet's dielectric bend. This is a small secondary-ray stress case. It is no substitute for a full game.

Native 3840 × 2160 on Apple M5 Pro, macOS 26.4. Two opposing orders of 64 independently updated states per route on battery. Whole means include first update through last serial completion, including gaps. Startup through first completion, peak allocated Metal bytes and RSS are separate. Memory figures can overlap. GPU stage diagnostics force waits, discard one warmup and use nine selected states. They cannot reconstruct the uninterrupted clock. No rates here measure display, user latency or sustained gameplay.

## Decision and numerical limits

Adopt the far ceiling on the tested class. It keeps the full near interval. Where a shared prefix independently clips the interval, seed from that same supplied near endpoint. Coverage rejection at the seed reopens the original query without stepping over possible co-depth owners. This is a conditional reduction of work under consistent native intersection ordering. One representable step beyond a covered seed protects endpoint inclusion under consistent rounding. It cannot bound arbitrary hierarchy, intersection or shading error. Keep exhaustive fallback and check each backend. Narrow window is also competitive here. Moving both endpoints needs a stronger consistency assumption for little measured gain. Prefer the less restrictive ceiling.

* Default, ceiling and narrow window screen against exhaustive via whole native BGRA SHA-256 including alpha. Report the tested sequences only. The instrumented `owners` and `extended` actions separately duplicate exhaustive contact reduction on the exact shader ray and compare hit existence, primitive identity and reconstructed hit position before shading. Extended also checks donor queries. The counters can include overdraw. Instrumentation changes compilation. Treat these as diagnostics.
* Ceiling and narrow window each matched all 192 full stores. At 0, 1, 31, 32, 47, 48, 62 and 63 all 13,775,456 Kitchen, 32,386,699 Sponza and 17,259,468 Vase instrumented contacts agreed per policy, including the cuts, moving cutouts and donor paths. Coplanar masked and opaque interiors passed in both draw orders. Kitchen 62 retained RGB 97/115/108 at the disputed reflected contact even with reversed draw and primitive order. Nearby distinct true depths can still invert. No physical proof follows from replay.
* The mixed descriptors actually admitted 1,443,509 / 0 Kitchen, 227,327 / 34,940 Sponza and 3,200 / 3,818 Vase hardware opaque / shader alpha triangles respectively. Neither mixed nor contract matched any full frame. Native hardware closest changed 11/64 Kitchen, 64/64 Sponza and 64/64 Vase. On Kitchen it matched poses 0 and 1 yet changed one pixel by 55 codes at 10. Two poses alone miss failures.
* The discrepancy includes visibility. On Kitchen, comparing mixed automatic opacity against forced candidate scanning on the same ray in the paired shader found 160,946 disagreements among 152,374,170 binary calls at 0 and 1. All were clear in mixed, blocked in the scan. The ordinary native opaque intersector agreed with the scan there. On Sponza and Vase the corresponding disagreement counts were 5,822 and 13,486, also clear in mixed. These comparisons do not identify the physically correct answer. Mixed alone retained ordered landing identities in the same-ray diagnostic. Contract changed hit existence on 2,382 / 34 / 6,101 calls respectively. Hardware nearest changed both hit existence (2,262 / 45 / 5,523) and primitive selection on common hits (11,021 / 15,578 / 3,874). Counter values vary with instrumentation. Reconstruct representative segments independently before trusting a committed opaque result near a finite endpoint.
* The two-pose native display differences below measure departures from exhaustive. Each cell gives spatial / signed-change RGB RMS, peak absolute spatial channel change and count of pixels with an absolute signed-change discrepancy over 32 in any channel. A small mean can hide a visible flash.

| Route | Kitchen | Sponza | Vase |
|---|---:|---:|---:|
| Mixed | .295 / .417, 247, 51 | .860 / 1.217, 226, 940 | .294 / .414, 85, 812 |
| Contract | .319 / .450, 234, 356 | .758 / 1.072, 230, 710 | 1.354 / 1.909, 137, 3642 |
| Hardware | 0 / 0, 0, 0 | .705 / .997, 230, 692 | .445 / .629, 129, 549 |

The placed slab test exercised two bends, a moving blocker and cutout reflection. A separate analytic solid crossed the lamp ray outside the camera ray. The receiver centre changed from 0 to 212 and stayed at 212 when only the bounding box touched, with both whole and band bounds. World Kitchen and all three continuous launchers completed their scripted window edits. These are functional checks. Presentation speed, host latency and physical accuracy remain open.

## Measured costs and selection

Whole cells are mean ms (completed FPS). These are paired implementation controls in World. No row demonstrates an original advantage merely by using hardware better.

| Same-build change | Kitchen | Sponza | Vase |
|---|---:|---:|---:|
| Earlier ordered without camera ownership | 11.378 (87.9) | 197.023 (5.1) | 5.266 (189.9) |
| Ordered with automatic schedule | 11.339 (88.2) | 71.483 (14.0) | 4.426 (226.0) |
| Walk alpha candidates | 11.056 (90.4) | 72.317 (13.8) | 5.311 (188.3) |
| Mixed, changed output | 11.546 (86.6) | 71.503 (14.0) | 4.502 (222.1) |
| Contract, changed output | 10.494 (95.3) | 56.856 (17.6) | 4.392 (227.7) |
| Narrow window, matched stores | 9.386 (106.5) | 56.492 (17.7) | 3.984 (251.0) |
| Partial, exhaustive | 12.117 (82.5) | 70.358 (14.2) | 4.445 (225.0) |
| Prefix, exhaustive | 13.323 (75.1) | 72.711 (13.8) | 4.573 (218.7) |
| Previous mapped O1 policy | 3.351 (298.4) | 38.945 (25.7) | 1.890 (529.2) |

Kitchen and Sponza in this table use freeze `f7fd6fa4ec83f016`. Vase uses the clean complete matrix on `5ec72206ce7b60cb`. Discard its first timing series because window checks overlapped the start. Kitchen has no cutouts, so prior and automatic use the same schedule. The prepass promotes the [existing coverage result](COVERAGE.md) to ordinary masked packets. The paired 2.76× Sponza and 1.19× Vase gains are available to conventional shading. They are not new mathematics. The strongest prior Sponza mapped route already used this pass at 18.377 ms (54.4 FPS), versus previous hard with the pass at 71.462 ms (14.0 FPS). Earlier Kitchen hard was 11.432 ms (87.5 FPS), mapped 3.326 (300.6), with other optical settings reaching 3.210 (311.5) on AC. No earlier release measured Vase.

### Increment specifically from depth clipping

Paired freeze `5ec72206ce7b60cb`. Both sides use identical primary scheduling. Hardware nearest supplies a separate aggressive conventional control. It changes ownership and binary behavior, so its apparent speed is ineligible at matched visibility. The fastest replay-compatible conventional policy is whichever of window and ceiling wins locally, with uncertainty when comparing different runs. Both are available to competitors.

| Route | Kitchen | Sponza | Vase |
|---|---:|---:|---:|
| Exhaustive | 11.367 (88.0) | 70.688 (14.1) | 4.440 (225.2) |
| Ceiling | 9.567 (104.5) | 57.814 (17.3) | 3.985 (251.0) |
| Hardware nearest | 9.110 (109.8) | 49.384 (20.2) | 3.290 (304.0) |

Ceiling wins both orders against exhaustive by a pooled 1.19× / 1.22× / 1.11×. Split final shading drops from 10.44 / 69.56 / 3.61 to 8.54 / 59.12 / 3.23 ms. Preparation changes little at .06 ms each. Window is slightly cheaper in the first screen. Final ceiling rates below are slightly faster than those window observations. Do not rank such close cross-build differences as a reliable gain. The final decision favors preserving the entire near interval. Hardware nearest reaches 3.257 ms (307.0 FPS) on the separate full Vase sweep. Mixed alpha alone supplies no reliable improvement over the ordinary any-hit plus fallback. Exhaustive scan remains the strict replay control where platform agreement is unknown.

### Ceiling promotion and shared visibility

Freeze `f548c2edc6cd0bf0` enabled the conditional default and allowed explicit ceiling with inherited intervals. Reproduce that historical policy with `--actions time split audit --routes dynamic partial_fast prefix_fast`. The present production route also [specializes opaque binary visibility](RAY_GEOMETRY.md) on eligible packets. The final three routes each matched exhaustive in all 192 complete native stores. No shadow maps were submitted. Kitchen launch through the promoted player reported ceiling and no pending callbacks after nine edits. See the [combined checks and remaining limits](RAY_REVIEW.md).

| Route | Whole ms (FPS) | Two means | p95 / p99 | GPU | Prep / return / shade | First | Metal / RSS MB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Kitchen production | 9.377 (106.6) | 9.37 / 9.39 | 9.9 / 36.4 | 8.99 | .063 / .106 / 8.70 | 1429 / 213 | 323 / 163 |
| Kitchen partial | 9.860 (101.4) | 9.87 / 9.85 | 10.4 / 36.9 | 9.47 | .087 / .106 / 8.90 | 1470 / 215 | 322 / 163 |
| Kitchen prefix | 11.406 (87.7) | 11.44 / 11.38 | 11.8 / 36.8 | 10.98 | 2.223 / .108 / 8.41 | 1456 / 217 | 321 / 163 |
| Sponza production | 55.573 (18.0) | 55.65 / 55.49 | 67.1 / 74.4 | 55.18 | .060 / .230 / 54.81 | 1967 / 359 | 516 / 333 |
| Sponza partial | 57.084 (17.5) | 57.21 / 56.96 | 66.8 / 75.6 | 56.68 | .090 / .227 / 56.35 | 2007 / 358 | 517 / 333 |
| Sponza prefix | 58.538 (17.1) | 58.52 / 58.55 | 69.8 / 77.4 | 58.13 | 2.201 / .232 / 55.56 | 2031 / 355 | 516 / 334 |
| Vase production | 3.976 (251.5) | 3.95 / 4.00 | 4.3 / 25.8 | 3.66 | .059 / .106 / 3.15 | 213 / 105 | 131 / 55 |
| Vase partial | 4.027 (248.3) | 4.05 / 4.00 | 4.2 / 26.8 | 3.71 | .070 / .103 / 3.29 | 216 / 105 | 136 / 55 |
| Vase prefix | 4.117 (242.9) | 4.14 / 4.09 | 4.3 / 25.2 | 3.79 | .060 / .105 / 3.28 | 220 / 106 | 136 / 55 |

Tail columns take the higher of the two run percentiles, rounding rank upward. They include first draw. First gives internal start through first completion in both runs with uncontrolled pipeline caching. GPU includes all work on the uninterrupted stream. Split prep includes acceleration updates. Split shade excludes the separate primary ownership prepass where active. Its individual time was missed in this run. The updated script collects that field on the next split. Charge it via whole GPU and elapsed times above. Across all three inputs shared visibility loses on the pooled complete clock. Kitchen prefix saves .29 ms of split shading yet adds 2.16 ms preparation. Even cheap partial discovery fails to recover its evaluation overhead here. The broad impossibility claim is inconclusive. Next test sharing only if it can eliminate costly secondary work before traversal, including material access. Preserve these controls when changing the representation.

### External context and physical error

Godot 4.7.2 Forward+ Fast Metal, player digest c4bdda1379a904f7, same Mac, battery and serial native trajectory. Reuse [Kitchen and Sponza](RESIDUAL.md#external-controls). New Vase packet fingerprint 62d3c082a3618f18, two means 2.453 and 2.573 ms, higher p95 / p99 2.95 / 16.04 ms, launch through first 420–427 ms plus 30–37 ms packing, 294 MB device / 306 MB RSS. The clocks include different host synchronization. Godot uses different filtering, material, return, reflection and shadow behavior. All apparent gaps below are **unmatched**.

| Environment | Godot ms (FPS) | Fast speed relative to final | World ms needed for 3× / 5× at higher accuracy if this were the relevant control |
|---|---:|---:|---:|
| Kitchen | 5.655 (176.8) | 1.66× faster | 1.885 / 1.131 |
| Sponza | 6.688 (149.5) | 8.31× faster | 2.229 / 1.338 |
| Vase | 2.513 (398.0) | 1.58× faster | .838 / .503 |

* Earlier [Kitchen Cycles](../compiler/BEAMS.md#independent-images) smooth spatial RMS was 16.82 hard vs 35.61 Godot. [Sponza](RESIDUAL.md#independent-optical-check) poses 0–1 spatial / change were 17.38 / 17.45 hard, 19.36 / 20.18 maps and 20.85 / 23.75 Godot. Its half-split noise proxy was 9.22 / 9.87. These are historical context on the same intended optics. Independent cross-release replay and convergence are missing.
* New Vase Blender 4.5.2 Cycles comparison uses two independent eight-path draws per pixel at poses 0 and 1, combined in linear light. Spatial / change display RMS was 22.74 / 11.20 for both exhaustive and ceiling, 22.74 / 11.20 maps and 32.33 / 8.89 Godot. Worst 120-square change RMS was 57.48 in both World models and 44.61 in Godot. Half-split noise RMS was 2.01 / 1.83 globally. Hardware nearest gives 22.74 / 11.21 and contract 22.71 / 11.33. Small differences are unresolved. The plate generated from exhaustive shows stems through glass but severe darkening relative to Cycles. Godot renders the vessel opaque. Following only two interfaces is particularly suspect where a shell needs four or more. Test actual interface continuation separately from volume absorption, transmitted shadowing and return. Pose-zero exhaustive and ceiling matched in native replay.
* No matched physical or perceptual advantage over external rendering is established. No measured original technique beats tuned conventional rays here. These controls use the same World materials and estimators, which is useful for isolating traversal but cannot establish leadership across implementations. Compare independent optimized ray pipelines, more games, actual gameplay, other hardware, longer trajectories and converged references including blind motion checks. Retain unresolved return leakage, finite light quality, masked subpixel instability, grazing and coincident contacts, optical omissions and dynamic scaling. Keep commercial originality and general SDK adoption unverified.
