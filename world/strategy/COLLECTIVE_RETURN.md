# Can one return integral serve neighbouring receivers?

Keep ordinary hardware first contact as the accuracy control. The useful acceleration here comes from specializing visibility and lowering the frequency of **indirect** evaluation on coherent primary surfaces. The new spatial integral resolves a cosine normalization error on open sky. It fails to recover changed support. A simpler constant response with selective full evaluation protects the largest local regressions much better. None earns a general accuracy guarantee, automatic promotion or SDK claim.

## What the compiler removes

[World](../engine/world.mm) can now bind `--shadow-opaque` to flat point-light `--surface-bounce` packets. It checks immutable opacity, reuses the original hardware tree, removes candidate coverage callbacks and takes a native any-hit path for lamp and donor sky. With ordered ownership it still inspects candidates and resolves ties. Ceiling confines that search empirically. Explicit hardware nearest uses the native intersector and permits unspecified depth ties. Keep those contracts separate. These are conventional implementation gains available to either estimator.

[Primary patch return](../engine/family.metal) optionally reduces a family of paths over four origins. A complete raster quad on one primitive with no helpers and closely aligned normals shares a centroid. Each lane generates one quarter of the cosine spiral. Native registers reduce the incoming response. Each pixel retains receiver texture, material and direct lighting. Incomplete quads, discontinuous normals and all secondary receivers keep ordinary full sampling. No history, extra texture, transfer graph or discovery pass. Every accepted 16-site quad generates 16 candidate directions instead of 64. It also avoids the corresponding positive emitter, lamp and visible donor sky evaluations at the other origins. No constituent first contacts are eliminated **within** the centroid quadrature. Only admitted directions launch rays. The price is approximate spatial support, including the possibility of a first contact seen by none of the actual receivers.

* `--return-patch 1` broadcasts the conventional centroid sum. This controls for shading frequency and execution layout.
* Mode 2 integrates the total normalized cosine mass over the intersection of hemispheres with oriented shading normal n and geometric normal g. The projected hemisphere is a unit disk. The boundary projects to a half ellipse with signed axis n·g, giving A = (1 + n·g)/2. Split A by normalized observed donor and escape weights. Unobserved escape contributes zero, even when all admitted sites hit. Zero sampled support gives zero. A fully open sky with at least one admitted site gets the exact angular factor. World still uses its approximate receiver BRDF.
* Mode 3 moves this law over the quad. At direction w and range r, a fixed first donor with oriented face b has projected kernel proportional to (n·w)(−b·w)/r². Displacing the receiver by dp and its normal by dn gives the logarithmic first variation

      dn·w/(n·w) + dp·[4w − n/(n·w) − b/(b·w)]/r.

  Escape retains just the normal term. Accumulate radiance, escape and support with the constant and both screen derivatives once. Evaluate the three moments per receiver, divide by local support and scale by A. Limit each affine weight to [0.5,1.5] at corners. This freezes visibility, donor outgoing radiance and clipped support. Moving specular response, aperture motion, rapid perspective and new donors are uncontrolled. The normalization is biased with sparse support. No continuous ownership proof follows from the centroid rays.
* Mode 4 instead keeps conventional broadcast away from high risk. Before sharing it rejects a sampling basis sign transition or absolute view cosine ≤ .08. After discovery, if a sampled first hit is within eight times the largest quad radius it discards that estimate and pays for ordinary per-pixel evaluation. These are heuristics. A hidden edge or narrow opening can still evade discovery. All shared modes require positive multiples of four directions and opaque coverage, point lamps and flat packet geometry. They are unsuitable for qualifying full-rate native accuracy without further evidence.

Related techniques include [Ward and Heckbert's irradiance gradients](https://radsite.lbl.gov/radiance/papers/erw92/paper.html) and [Keller and Heidrich's interleaved sampling](https://www.cs.ubc.ca/~heidrich/Projects/InterleavedSampling/). The implementation uses [Metal quad operations](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf). Another GPU needs reliable participation tests and equivalent subgroup exchange. Novelty remains unproved.

## Native complete costs

Public adapted Truck Town, M5 Pro, macOS 26.4, AC, 3840 × 2160. Same two 64-state traversals in opposite setting orders. Camera, lamp, tint and object translations change on each transition. Serial offscreen completion includes first draw, updates, fallback and gaps. Excludes launch, captures, presentation, host gameplay and input latency. All rows include the extra donor sky ray when eligible. No shadow maps. The return-only diagnostic renders the incoming RGB and sky weight directly into the ordinary target. Its isolated GPU pass still includes primary raster, overdraw, fallback and output. It excludes unrelated primary shading and runs with forced stage waits on states 1–15 after warming state 0. Never add this separate measurement to a whole-frame time.

| Path | Complete ms (FPS) | Two means ms | p95 / p99 ms | Whole GPU ms | Return-only GPU ms |
|---|---:|---:|---:|---:|---:|
| Previous ordered 16 | 75.374 (13.27) | 78.973 / 71.774 | 87.48 / 90.00 | 75.047 | 76.600 |
| Ordered 16, opaque | 72.833 (13.73) | 73.314 / 72.353 | 77.64 / 84.81 | 72.514 | 81.249 |
| Ceiling 16, opaque | 67.247 (14.87) | 67.386 / 67.107 | 71.27 / 82.54 | 66.918 | 72.889 |
| Native nearest 16 | 37.867 (26.41) | 38.294 / 37.439 | 39.97 / 51.55 | 37.539 | 37.892 |
| Native nearest 4 | 11.461 (87.25) | 11.465 / 11.457 | 11.76 / 26.22 | 11.162 | 10.796 |
| Native broadcast 16 | 18.369 (54.44) | 18.273 / 18.466 | 19.36 / 32.86 | 18.038 | 17.551 |
| Native mass 16 | 18.293 (54.67) | 18.291 / 18.294 | 19.34 / 32.15 | 17.985 | 17.733 |
| Native variation 16 | 19.919 (50.20) | 19.861 / 19.977 | 20.88 / 32.88 | 19.611 | 19.127 |
| Native guarded broadcast 16 | 20.400 (49.02) | 20.318 / 20.483 | 21.61 / 33.85 | 20.101 | 23.948 |
| Ordered guarded broadcast 16 | 42.782 (23.37) | 42.628 / 42.937 | 44.59 / 56.56 | 42.470 | 44.880 |

All except previous use opaque specialization. Replaced the initial previous run (80.439 ms, 12.43 FPS) with an isolated repeat because earlier image checks overlapped it. That row consequently uses the last two runs. Ordered specialization alone gives 1.03× complete with overlapping runs and loses on the one return-only sweep. No reliable standalone acceleration there. The earlier [battery result](RAY_PHYSICAL.md) was 77.775 ms (12.86 FPS). On the present build permitting native ties gives 1.92× over specialized ordered. Adding guarded sharing gives another 1.86× whole and 1.58× return-only against native nearest at the same nominal angular count. Keeping ordered traversal gives 1.70× whole and 1.81× return-only over specialized ordered. The apparent 3.69× from previous ordered to native guarded changes both tie policy and spatial accuracy.

Preparation on the diagnostic runs costs .062–.083 ms for the dynamic tree and below .002 ms for the skipped field. Patch discovery runs inside the shader and is charged there. Mean host update and encode were about .01 and .10 ms. Time through first completion depends on shader caching, roughly .10–1.1 s. Peaks 96.2–96.3 MB Metal allocation and about 54 MB process RSS may overlap. No new per-frame buffers. Two passes give ranges, no confidence interval. Separate stage clocks can exceed complete means.

Execution mattered. An earlier implementation with generic mixed-opacity any-hit queries took 54.044 ms (18.50 FPS) on native 16 and 31.072 ms (32.18 FPS) with the guard. Switching only that branch to a simple opaque intersector in the paired pilot reduced those to 44.078 ms (22.69 FPS) and 21.979 ms (45.50 FPS). Reproduce by allowing `MIXED_OPACITY` unconditionally in [beamBlocked](../engine/beams.metal). A 16-site permutation by stride five versus the ordinary spiral changed variation cost only from 30.868 ms (32.40 FPS) to 30.696 ms (32.58 FPS) in an earlier generic build. Broadcast actually slowed from 27.771 ms (36.01 FPS) to 28.270 ms (35.37 FPS). No direction ordering advantage established. Do not compound these pilot changes with final results.

[Godot 4.7.2 Forward+](HARDWARE.md) Fast on the same AC packet completes in 3.575 ms (280 FPS), 5.71× faster than native guarded. Indirect with SSIL and SSR takes 9.947 ms (101 FPS), 2.05× faster. The earlier mapped O1 small takes 1.230 ms (813 FPS). Different shadows, BRDF, indirect support and host work make these context only. No external engine here supplies an equivalent receiver bounce with donor sky.

## Physical and motion checks

The independent Cycles adapter averages two 16-path linear draws through six bounces before display. Compare a cut (31→32) and a later smooth pair (48→49) outside the original four reference states. The later pair shares the same road bend and is a development check after inspection. The separate pose 31 road crop uses two 128-path draws. Cells give spatial / signed frame-change RGB RMS in display codes. Worst motion means maximum over disjoint native 120 × 120 tiles. The half-split rows estimate reference uncertainty, with no statistical equivalence claim.

| Route | Cut | Later | Worst motion cut / later | Road |
|---|---:|---:|---:|---:|
| Godot Fast | 16.08 / 13.84 | — | 38.67 / — | 34.77 |
| Godot Indirect | 14.15 / 11.73 | — | 32.69 / — | 26.65 |
| Previous ordered, specialized ordered, ceiling and native 16 | 6.121 / 7.419 | 5.791 / 4.166 | 25.44 / 17.68 | 21.453 |
| Four | 7.140 / 9.101 | 6.467 / 4.445 | 37.27 / 18.35 | 25.175 |
| Broadcast | 6.139 / 7.444 | 5.806 / 4.185 | 25.42 / 17.67 | 21.461 |
| Mass | 6.156 / 7.449 | 5.819 / 4.185 | 25.53 / 17.70 | 21.553 |
| Variation | 6.156 / 7.449 | 5.819 / 4.185 | 25.53 / 17.70 | 21.553 |
| Guard, either traversal | 6.121 / 7.419 | 5.791 / 4.166 | 25.42 / 17.67 | 21.461 |
| Half split | 2.525 / 3.239 | 2.505 / 1.653 | — | 1.828 |

Ordered specialization and ceiling match all four original RGB frames. Native differs by one code in the later pair. This cannot certify ties elsewhere. Godot lacks the later pair. No matched gameplay, latency, physical or perceptual acceptance follows.

**Observed cost at joint error ceilings.** Take each row’s unrounded two-pair spatial and change RMS, worst spatial and change tiles and road RMS simultaneously. Within tested conventional hardware settings, permitting unspecified ties, the cheapest qualifying path for the four-direction target is four. For broadcast, mass and variation targets it is broadcast. For either guard target it is native guarded. For any full 16 target it is full native. Requiring exhaustive ties leaves specialized ordered for full and ordered guarded for its own target. No independent renderer attains these ceilings in a valid matched comparison. Missing intermediate sample counts, stronger spatial and temporal estimators and error uncertainty leave the intervening frontier unresolved. This diagnostic ranking is sensitive even to a one-code change.

Variation costs 8.4% more than equal-frequency broadcast and worsens both aggregate pairs. Mass costs 0.4% less with overlapping pass ranges and worse accuracy. At the native guard budget all three shared alternatives fit. Guard narrowly improves the joint error vector over them. Full native slightly improves cut and road and slightly worsens later motion. Four is cheaper with visibly weaker local support. There is no measured mathematical acceleration beyond the ordinary sharing control at verified equivalent quality.

**Local failures.** At tile (600,720) a grazing road bend develops dark spots under shared centroid evaluation. Compared to native nearest, the maximum increase in local spatial / change RMS is 2.02 / 2.57 on the cut and 3.29 / 2.99 later for broadcast. Variation leaves 2.05 / 2.60 and 3.30 / 2.98. Guard reduces these maxima anywhere to .022 / .047 and .027 / .049. Nevertheless guard changes 441 and 471 pixel observations by more than 32 codes versus native, down from 2,197 and 2,023. Signed motion changes still span −64 to +56 and −56 to +54. At positions where a reference channel changes by more than 64 codes, signed motion error against Cycles spans −197 to +211 and −190 to +177 for both native and guard. This mask includes lighting and camera changes and does not prove disocclusion. All routes retain the large dark road deficit. The [physical decomposition](RAY_PHYSICAL.md) points to missing or misweighted lamp return.

The untimed visible-lane audit finds 13.285 / 13.141 million shared pixel observations before guarding and 11.624 / 11.474 million afterward, on the cut / later pair. Guard sends 2.035 / 2.050 million directly to full rate and retraces another .035 / .030 million after discovery. Charging four generated directions per shared lane, sixteen per full lane and twenty per retrace removes about 63% versus full rate on visible primary surfaces. This estimate omits overdraw and geometric rejection and cannot count hardware traversals. The timings include both. The guard helps enough to retain as a competitive approximate comparator. Its worst residuals warrant checking changing support before extending smooth derivatives.

A central finite difference on a stationary donor area agrees with the unconstrained logarithmic derivative within 1e−9 in double precision. This checks the expression away from boundaries. The small isolated shutter test encloses the receiver with black sides. At its centre every route gives zero when closed and after closing again. With parallel normals half open gives 95 and fully open 139. A .02-wide slot five units away has strictly positive support and gives **zero** in every route. With n·g = .28 the analytic mass restores the fully open display code 114 instead of sampled 123. Half-open estimates change from 107 to 100. No claim of exact clipped visibility. This defeats general shortcut and quadrature accuracy guarantees. It leaves the economic potential of genuinely shared support inconclusive.

**Decision and open work.** Retain the optimized explicit opaque controls and experimental patch modes. The limited first variation is mathematically inadequate for changes in first-contact support. Its speed and quality here do not justify it over conventional sharing. No lower bound rules out a better implementation. Next test a support representation that detects openings **before** centroid sampling, charging discovery and fallback against guarded sharing. Require localized accuracy on independent motion, long and blind perceptual checks, ordered replay, verified ownership and downstream secondary consumers. More scenes, masked and instanced geometry, moving material boundaries, dense lights, glossy donors, additional bounces, competitive stochastic reuse, portability and external matched-quality engine evidence remain open. No 3–5× joint win or matched frontier claim.

## Reproduce

Use [World prerequisites](../benchmark/README.md), public Truck Town, Python 3.12 with NumPy and Pillow, and Blender 4.5.2. From repository root run

```sh
python3 -B world/strategy/collective_return.py time fixture images
```

An optional `--plate /absolute/path.jpg` writes one native crop comparison. Scratch is disposable. Frozen source fingerprint starts `19d847462d904973` and packet `bfeb50a6347dc156`. Later shared engine edits require fresh verification. The script contains the flags, exact dynamic order, stage isolation, visible coverage diagnostic and independent reference settings.
