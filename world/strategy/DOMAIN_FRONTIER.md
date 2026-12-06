# Reusable aperture visibility against adaptive and reservoir hardware rays

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

**Scope correction, 5 December.** Keep these measured results and gates historical. Every Kitchen World row below and in `domain_second.csv` uses diffuse bypass with metallic reflection still eligible. This includes the timing work, hardware-query counters and the dense World target. Cycles supplied direct illumination only. Its errors therefore mix return-model differences with errors in direct lighting. The same limitation applies to `domain_confirmation.csv`. Increasing reference samples cannot repair that mismatch. Town has no metallic inputs. See the [measured toggle](EXTERNAL_RAY.md#scope-correction-affecting-earlier-work), [explicit direct profile](MOMENT_SCOPE.md) and [remaining comparisons](../OPEN.md#strategic-tests). Retest adaptive, importance and temporal controls under that profile before making matched direct claims.

[Premeasurement protocol](DOMAIN_PROTOCOL.md) · [Runner](domain_frontier.py) · [Reservoir implementation](domain_reservoir.metal)

The frozen protocol digest is `941509dcd17a61edf6d2386330c53d031b68b55b509e9fdec777ea5cf92bc40d`. The two development workloads use independently authored geometry. Lighting and motion are adapted. Truck Town supplied the existing (960,1200) crop and informed the thresholds. The separate [Kitchen workload](DOMAIN_SCENE.md) selected (480,480) using geometry before candidate scores. Both use 240² native crops. No reserve was consulted.

## Comparators

All count current finite ray endpoints, camera ownership, full-resolution current visibility and the ordinary material response unless noted. Ordered nearest landing remains available on both sides. Spherical direct visibility is binary. These trials exclude diffuse redistribution. Never use their ratios to price the full externally authored optical environment. Extra comparison shaders install in scratch. No product defaults change.

* **S** uses the original precomputed uniform-solid-angle spiral and opaque hardware any-hit segments. **A** evaluates four coherent pilots. If all RGB ranges are at most 8% of each channel maximum, including all-dark, it concentrates effort elsewhere by reducing the local count to max(4, ceiling(N/8)). It then starts a full or short deterministic spiral, reusing the original angular table. False agreement can hide an opening. **F** repeats the earlier randomized growing-floor competitor, including a fixed pilot blend and coherent shifts. These controls increase minimum effort with precision.
* **I** uses fresh resampled importance sampling (RIS). Per light and nominal direction, choose one of two shifted quadrature candidates in proportion to unoccluded BRDF-times-cosine luminance plus 0.00001 in normalized chart units. A chosen site of weight b from weights a,b carries inverse density (a+b)/(2b). Query current visibility only there. Fresh strata share random shifts, so draws are correlated. Evaluate every retained direction at the current pose.
* **R** also reuses one reservoir per visible pixel and light. It adapts [Bitterli et al., spatiotemporal reservoir resampling](https://research.nvidia.com/publication/2020-07_spatiotemporal-reservoir-resampling-real-time-ray-tracing-dynamic-direct) to a few continuous spherical lights. We stratify over lights explicitly. The resampled coordinate is normalized source solid angle, so moving the light or receiver changes its physical interpretation. The chart measure is uniform on both sides and the new shading uses the current solid-angle multiplier. This avoids transporting stale radiance. Compare to implementations designed for large numbers of discrete lights separately.
* **P** is the [previous aperture](COLLECTIVE_LIGHT.md). **B, D, M, T** select domain implementations 20, 21, 22 and 23 respectively. B is retained for operation diagnosis. The main domain sweep uses T plus middle-budget D, M and O comparisons. O enables method 24 for partial retention on overflow. Nominal counts refer to individual light budgets and do not equate query counts. Importance and history controls include a low-cost R4 point. Additional adaptive spiral and raw-history variants are allowed ablations. No candidate-specific threshold changes.

### What the reuse implementation does

The reservoir replaces the camera lighting call. Secondary metallic response in Kitchen can still reach the ordinary source path. The history statistics below describe the primary reservoirs.

Translate the receiving primitive to its last position and reproject. Check generation and exact triangle identity there and at two randomized offsets three and five pixels away in that previous frame. Reset on camera cuts and large light, radius, tint or power changes. Each accepted reservoir supplies a candidate for **new** current visibility and material evaluation. Only previous-frame data are read. Spatial reuse uses the previous neighborhood, avoiding cross-pixel dependencies in the current draw. There is no temporal display filtering. This is one integrated ReSTIR-style competitor, without a production denoiser, a second current-frame spatial pass or a claim to reproduce an entire vendor pipeline.

For each candidate i use represented count m, weight W and current normalized visible RGB F. A fresh site uses m=1 and W from the pair above. Each reused site has capped m=N/8 and its previous reservoir W. Write the weighted sum of mWF divided by total count directly into shading. This analytically averages the final reservoir choice because every candidate has already been shaded. Simultaneously retain a candidate for the next frame with probability proportional to mWt, for positive target t. Its new W is sum(mWt)/(sum(m) times selected t). Conditional on the candidates, the expected retained W times any function equals the same weighted average of that function. This requires correct transfer, proposal support, no selection-dependent rejection and ideal randomness. It does not guarantee low variance, independent draws, unbiased finite implementation or physical accuracy.

**U** sets t to visible luminance plus 0.00001. Extremely low proposal mass can then give a rare, very large correction after an occlusion changes. **R** adds 0.001 plus 20% of unoccluded centre response luminance for a defensive floor. Both reuse variants use two fixed 24-byte-per-light ping-pong buffers per pixel (796.3 MB total for two lights). Disabled history allocates only placeholder bindings. Startup clears both buffers. Store no other historical data. This path assumes the flat two-sphere packets, translation tracks and the current hard-ray camera ownership pass.

## Measurement and reproduction

Use [World prerequisites](../benchmark/README.md), Apple hardware ray tracing, Blender 4.5.2, Python 3.12, NumPy 2.5.5 and Pillow 13. Set BLENDER to its executable if necessary. From `world/strategy` run

```sh
python3 -B domain_frontier.py time counts images --scene town --table /tmp/town.csv
python3 -B domain_frontier.py time counts images --scene second --table /tmp/second.csv
python3 -B domain_frontier.py review --table /tmp/town.csv
python3 -B domain_frontier.py review --table /tmp/second.csv
python3 -B domain_plot.py /tmp/curves.png /tmp/town.csv /tmp/second.csv
```

Optional `--plate /tmp/example.jpg` selects one normal-exposure crop pair. `smoke --modes "R4 S16 T16"` exercises selected paths without a full sweep. Only explicit summary outputs survive temporary cleanup. A runner must keep the renderer, inputs, method options, motion history and protocol fixed across separate phases. Do not use mixed-build summaries as exact replay evidence.

Time 16 Town states (0–7 then 25–32) or eight Kitchen states (0–7), twice reversing configuration order. Frame costs include first draw, updates, all GPU work through serial completion, waits and output. Startup and compilation are reported separately. Allocation is sampled Metal MB and process peak RSS MB, which can overlap. Use the compile column in ms for structural amortization over L frames by adding compile/L to the frame mean. Compilation is already charged inside first-use startup. Offscreen timings give no display latency or sustained interactive claim. Count actual finite-source hardware query calls on poses zero and one with a separate instrumented shader. Its atomics, potential code-generation differences and clocks never contribute to the timed path.

Use the [earlier split reference procedure](SOURCE_FRONTIER.md) with eight randomized 256-direction integrations accumulated in linear light for the World model, and independent Cycles with two 12-path full-image draws and two 256-path crop draws. The packet rendering model and its dense reference share geometric offsets, raster and shading approximations. Score in native display RGB codes. The split row gives half-difference diagnostics for both references, including their maximum crop component. Exceeding the reference's own precision prevents strong equivalence claims. The budget score is the largest ratio over all applicable errors and limits, including both crop peaks. No averaging between failed and passing metrics. The post-reset and warm crops, motion, worst tiles, gameplay gaps, known contact failures and absence of blind tests limit what a tier win means.

**Normalization stress.** Run `python3 -B domain_reservoir.py` to enumerate every outcome of a two-site toy proposal and previous reservoir. The only previously dark site becomes the only bright one. Old target floors 0.00001 and 0.2 give the same transferred expectation of 0.5. Their standard deviations are 111.8 and 0.913. This adversarial scalar example tests the weighting law. The renderer's defensive floor depends on the receiving material, so the numerical factor cannot transfer. These are isolated correctness diagnostics. Check measured U against R for realized effects on the two packets.

For serial resource scheduling one may run time alone, then counts and images with the same table and `--extend`. The runner checks the engine fingerprint and mode list. Keep Python transforms, inputs and environment unchanged too.

The table's cropSite and warmSite give the first maximum absolute channel discrepancy against Cycles as space-separated pose, x, y, channel, candidate and reference codes. Coordinates and channels start at zero. The oldContact column is the Town pose 31 RGB at (1668,1242). There is no corresponding Kitchen point. Columns rays0 and rays1 count dispatched hardware shadow queries across each full image, including proposal pilots and retraced reuse where applicable. They do not count traversal nodes or individual hardware ray cost.

To regenerate the normal-exposure plates pass `--plate` to the benchmark. Use `python3 -B domain_plot.py /tmp/frontier.html /tmp/town.csv /tmp/second.csv` for an offline interactive view with tier and amortization controls. The viewer lists raw startup-independent frame costs or adds the measured domain construction cost over a selected lifetime. A blank qualifying family stays blank. The chart includes selected families only. The tables are the complete comparison.

## Timed workload and construction

The first sweep ran 24 modes per packet under engine fingerprint `5076307cc7078dd9`. Both endpoints on every timing pass reported AC. This cannot establish clocks or uninterrupted power. Absolute spread of two run means divided by the pooled mean had median / maximum 0.62% / 6.44% in Town and 2.86% / 9.96% in Kitchen. Each row covers only 32 or 16 frames respectively. Especially interpret p99 as a tail diagnostic. Retain failures even where timing differences are small.

The [extension](DOMAIN_EXTENSION.md), hash `4476779151c896021efa8ba285d6edc1df35c4f4ccf7bc5a636f0dcf6750fc4a`, was recorded after seeing adaptive clocks but before scoring candidates. It adds C16, C64 and C256 in two new timing passes per scene. The geometry compiler is unchanged. For every unresolved receiver C uses the exact same pilot, threshold, fallback quadrature and quota as A. Admitted receivers keep T's approximations. Use `--modes` to time the original list excluding C, then `--extend --modes "C16 C64 C256"` with time alone, then `--extend` with counts and images to reproduce the acquisition order. The simpler command above includes the extension in a single pair of sweeps. There is no runtime selector or new default implied by this scratch experiment.

Mean complete ms (FPS) before structural amortization, nominal 64 per spherical source.

| Path | Truck Town | Country Kitchen |
|---|---:|---:|
| S hardware | 157.27 (6.36) | 287.71 (3.48) |
| A adaptive spiral | 64.47 (15.51) | 177.65 (5.63) |
| F adaptive shifted | 65.14 (15.35) | 170.68 (5.86) |
| I importance | 210.24 (4.76) | 382.52 (2.61) |
| R reuse | 221.72 (4.51) | 392.27 (2.55) |
| P previous aperture | 119.48 (8.37) | 279.53 (3.58) |
| D domain per receiver | 279.51 (3.58) | 520.17 (1.92) |
| M sampler | 279.38 (3.58) | 527.41 (1.90) |
| O partial overflow | 131.06 (7.63) | 239.27 (4.18) |
| T shared tiles | 116.20 (8.61) | 238.37 (4.20) |

Tiling buys 2.41× and 2.18× over D at this setting, but only 1.03× and 1.17× over P. These are same nominal count comparisons. The earlier 24-state Town study used a different trajectory and build. The new paired P is the applicable comparison. T64 p95 is 131.45 / 269.92 ms versus S64 175.18 / 314.18. T64 peak Metal allocation is 146.85 / 503.46 MB versus S64 130.12 / 357.42 MB. D64 already requires 133.37 / 489.93 MB. Spatial sharing therefore adds about 13.5 MB on each workload. R64 reaches 926.38 / 1,153.66 MB. Its extra memory and current visibility queries are significant with two lights and little light-selection uncertainty.

The T64 structural cost is 45.85 ms in Town, adding .72 or .013 ms over 64 or 3,600 frames. In Kitchen it is 2,465.51 ms. The corresponding amortized complete cost grows to 276.89 ms (3.61 FPS) or 239.05 ms (4.18 FPS). Break-even against P64 is around 60 Kitchen frames before other startup differences and quality checks. Scene lifetime and topology edits matter. Dynamic motion updates remain inside every measured frame.

[Godot context](DOMAIN_SCENE.md) is optically different. Forward+ Fast point lights complete the Kitchen workload in 8.519 ms (117.38 FPS) and the [historical Town track](COLLECTIVE_LIGHT.md) in 3.369 ms (297 FPS) on battery. Their clocks cannot price equivalent finite-source work. Recreate the Kitchen point pair with `domain_onward.godot` and optionally pass its capture directory as `--godot` when scoring.

## Frozen result

All 27 configurations per workload have clocks, early query counts, dense and independent scores. See [Town](domain_town.csv), [Kitchen](domain_second.csv), the [law and operation profile](DOMAIN_LAW.md) and [secondary readers](DOMAIN_SCENE.md). Masked Sponza fails the opaque compiler's input contract and remains a separate external negative case. Its measurements cannot fill a direct ranking cell.

Fastest measured whole frame in each family passing **every** ceiling for a row. Values are ms (FPS) with structural compilation reused. The last column is the later allocation experiment alone. A common threshold only describes a usable budget in this test. It cannot certify equivalent perceptual accuracy.

| Workload and reference | Conventional | Earlier aperture | New domains | Additional C |
|---|---:|---:|---:|---:|
| Town Cycles broad | A16 27.45 (36.44) | P16 31.19 (32.06) | T16 31.57 (31.68) | C16 25.10 (39.84) |
| Town Cycles working | S16 37.72 (26.51) | P16 31.19 (32.06) | T16 31.57 (31.68) | C64 57.59 (17.36) |
| Town World 4, 2 | S16 37.72 (26.51) | P16 31.19 (32.06) | T16 31.57 (31.68) | C64 57.59 (17.36) |
| Town World 1, .75 | S64 157.27 (6.36) | P64 119.48 (8.37) | T64 116.20 (8.61) | — |
| Town World .5, .35, .25 | S256 734.16 (1.36) | P256 600.43 (1.67) | T256 559.55 (1.79) | — |
| Kitchen World 4 | S64 287.71 (3.48) | P64 279.53 (3.58) | T64 238.37 (4.20) | — |
| Kitchen World 2 | S256 1345.46 (.743) | P256 1315.85 (.760) | T256 1132.63 (.883) | — |

All remaining rows are empty, including both close and strict Town physical tiers and **every Kitchen physical tier**. The winning method in each column and the overall ranking above survive charging measured compilation over either lifetime. Kitchen T64 and O64 overlap in both timing passes. So do Town P16 and T16 at the edge of their ranges. Small rankings need longer interleaved repeats. At 256, T reaches 1.31× / 1.19× S and 1.07× / 1.16× P for the tightest reached World tiers in Town / Kitchen. Model precision improves with angular budget on both sides. Physical misses persist. No evidence of a simultaneous 3–5× win.

At equal complete budgets, the following are the lowest **worst normalized** errors across all measured settings. Lower is better and 1 is the threshold. The review command prints per-family scores and empty budgets.

| Workload and target | 40 ms | 160 ms | 800 ms |
|---|---:|---:|---:|
| Town Cycles working | .771 | .771 | .771 |
| Town World 1 | 1.853 | .727 | .233 |
| Kitchen Cycles working | 3.307 | 1.891 | 1.714 |
| Kitchen World 1 | 26.893 | 9.399 | 3.968 |

The Town physical plateau comes from the same missed edge. At pose zero, (1194,1357), S, P and T return green 0 against 148. The early Cycles crop half-split maximum is 30.5. At the [known contact](COLLECTIVE_LIGHT.md) S64, P64 and T64 return 29/23/18 against 44/47/15. T256 returns 27/22/18. Shared errors still require a joint primary ownership and segment audit. Town C16 saves queries relative to A16 (128.37 vs 168.31 million per early frame) for 1.09× at broad quality. Adding construction over 64 frames leaves 25.79 ms (38.77 FPS). Its warm shadow motion RMS is 20.08. The native crop plates (poses 5 and 6 at ordinary exposure, lossy JPEG for inspection only) show a moving angular notch with adaptive sampling, grain with reuse and a smoother edge with T64.

### Why fewer queries did not buy equivalent accuracy

Mean millions of actual opaque shadow calls on the first two poses. Each controller includes its own failed discovery or retracing in the complete clock. See the operation profile for conditional work and admitted support. Counts do not measure all later poses.

| Nominal 64 | S | P | A | T | O | C |
|---|---:|---:|---:|---:|---:|---:|
| Town | 853.60 | 638.73 | 447.62 | 566.39 | 559.08 | 374.88 |
| Kitchen | 937.55 | 922.65 | 609.83 | 456.98 | 412.32 | 291.80 |

T cuts 33.6% / 51.3% relative to S. More aggressive overflow retention O saves additional calls, yet slows Town and overlaps T on Kitchen. Using adaptive fallback C gives Kitchen 133.70 ms (7.48 FPS) vs A64 177.65 (5.63) and F64 170.68 (5.86). Its warm pose 5 at (680,549) returns red 3 against 141, also missed by A64. Even C256 misses the loosest World ceiling on worst late change tile, 46.64 vs 32. The normal-exposure Kitchen pair shows a lit circular opening disappearing and strong bands with the adaptive routes. T64 retains it, but returns red 186 against 70 at (638,531) pose 1. T256 misses the other way by 113 at a nearby site. Dense reference half-splits and common material/visibility errors remain. Keep C disposable. The next useful allocator should spend extra effort where pilots cannot exclude a narrow exposed interval and preserve sampling support across all unresolved directions. Validate linear bias, local motion and difficult gaps before another selection.

### History control

The audit found temporal / spatial reuse on 169.05 / 167.66 million of 209.95 million eligible Town reservoir records, and 95.99 / 90.51 of 115.07 million in Kitchen. Spatial means at least one neighbor. Resets reject stale records, including Town poses 0, 25 and 32. Against I16 on the initial reset frame, both R16 and U16 differ by up to one code in Town and 19 in Kitchen despite no inherited samples. Code generation or arithmetic differences remain to isolate. On warm pose 6, R16 differs by over 32 on 856 / 72,330 pixels respectively. Reuse measurably changes the image.

Town I16 → R16 increases 49.96 ms (20.02 FPS) to 60.43 (16.55) while improving warm crop Cycles spatial / motion RMS from 12.24 / 17.22 to 10.53 / 14.75. In Kitchen it increases 82.34 (12.14) to 93.96 (10.64) for 9.62 / 13.23 → 9.24 / 12.69. U16 has lower warm means in both but raises Kitchen peak error from 139 to 198 early and 112 to 184 warm. This tuning helps some extrema. It cannot remove outliers or repair missing narrow paths. No history variant wins a qualifying tier. These results apply to this costly two-light, full-visibility implementation. Performance potential with many-light sampling, cheaper visibility reuse, more history, filtering or established production integrations is inconclusive.

### External application check

On the matched Kitchen early pair, Godot Fast point against the direct spherical Cycles reference scores 50.00 / 33.11 full spatial / motion and 41.31 / 10.21 on the crop, peak 148. T64 is 14.93 / 14.04 full, 4.01 / 4.67 crop, peak 116, effectively tied there with S64 and P64. The external point render is much faster but changes visibility, light response, rendering stack and clock. No equivalent application advantage follows. Keep the independent direct and six-bounce comparisons separate.

## Separate reference sensitivity check

The frozen Kitchen broad gate fails on just **one** criterion for T64 and T256. Late full spatial RMS reaches 15.423 and 15.186 against a limit of 15. The corresponding reference half-split is 11.695. We therefore added an exploratory check **after** observing failures. The original results above, CSVs and plots remain unchanged.

Run `python3 -B domain_confirm.py /tmp/second.csv /tmp/confirmation.csv` using the matching Kitchen sweep. The [diagnostic table](domain_confirmation.csv) replaces only the eight full-image scores in memory when checking tiers. All 27 candidates were rendered again on the frozen source. Both pairs use two new independent 48-path Cycles draws (seeds 5971 and 6047). Poses, crops, clocks and thresholds are unchanged. Late half-split falls to 5.565 and late T64 / T256 spatial errors fall to 9.841 / 9.410. This establishes reference sensitivity. Further convergence and independent motion remain necessary.

* Eighteen newly meet broad under this diagnostic. They are S16/64/256, A256, F256, I64, R64, U16, P16/64/256, D64, M64, O64, T16/64/256 and C256. No omissions and no formerly qualifying Kitchen rows to lose. The other nine still miss broad. Every route still misses working, close and strict. T256 comes nearest working, with early spatial 9.561 against 9.
* Broad now favors T16 at 57.60 ms (17.36 FPS), 1.11× S16 at 64.03 (15.62) and 1.28× P16 at 73.58 (13.59). Early shadow calls are 114.26 vs 234.40 and 230.68 million. The extra 2446.68 ms build takes about 381 frames to repay against S16. Over 64 frames T16 **loses** to both at 95.83 (10.43). Over 3600 frames it reaches 58.28 (17.16). C's only passing route costs 657.99 (1.52) before construction.
* Even the qualifying T16 returns crop peak errors 114 and 124. Reused broad scores cannot establish imperceptibility. Repeat with a predeclared reference precision criterion, higher-count edge checks and blinded native motion. Keep uncertainty separate from deterministic visibility or geometric errors.

## Decision

Retain T as an explicit opaque candidate for expensive angular work and long-lived geometry. Its measured execution gain is modest once fallback and the rest of rendering are charged. The tile implementation fixes repeated discovery overhead on these packets. Cost of remaining high-count fallback and the surviving edge discrepancies are the next bottlenecks. Neither originality nor an irreducible economic limit follows. Keep P and hardware available. More varied motion, independent renderer implementations, blind perception, production host overhead, portability and longer interleaved timings remain unverified. No release, holdout or SDK adoption claim.
