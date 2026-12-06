# Can a shared incoming direction replace repeated material evaluation?

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

This historical study predates [the integrated queue](COLLECTIVE.md), [workload coverage](REACH.md) and [the equal-input comparison](FAIR.md). Its statements about missing integration refer to that earlier source.

**Keep the exposed-arc moment as a candidate for high-precision partial illumination. Keep ordinary traversal available.** On two prepared native queues the same 64-ring SIMD algorithm executes 16.75× and 14.02× faster than a 4,096-site hardware spiral, with lower measured direct linear RMS and peak. An 8,192-site spiral is more accurate. The [operation report](MOMENT_OPERATION.md) separates the earlier advantage of finding openings from the additional material reduction, compares two other shifted Sobol controls and shows where the ranking changes. These are model results after admission. Only 0.081% / 0.189% of eligible calls enter this treatment in the two poses. The faster queue has not yet paid for discovery or reached a completed frame. The inline integral does reach real World output, but it is a different execution variant and does not establish a complete win.

The largest complete time reduction comes from pooling independent visibility across pixels. It creates verified false light. Keep those variants out of the default. Local material compression is useful at fixed support, but traversal remains expensive. No new route demonstrates a 3–5× whole-renderer advantage, equivalent perception or superior independent physical accuracy. The practical result is a narrow opportunity to sell or integrate a high-accuracy component **if** aperture discovery and handoff become inexpensive on a wider class of real inputs.

Use this alongside [external ray comparisons](EXTERNAL_RAY.md), [structural costs](CONTOUR_LAW.md), [earlier controls and hard sites](CONTOUR_FRONTIER.md) and the [ideal visibility replay](CONTOUR_ORACLE.md). This experiment prices opaque finite visibility, material and execution together on real receiving points. Read the [optical scope correction](MOMENT_SCOPE.md) before comparing the Kitchen results. It cannot establish savings for nearest-owner transport, transmission, cutouts, indirect light or a live host.

## What is shared?

On the exterior of a luminous sphere, the chart uses a uniform solid angle. Uniform q in [0,1] sets z = 1 − q cap where cap = 1 − cos θmax. Azimuth is uniform. World applies source power and solid angle outside this operation. Native visibility still uses the actual displaced segments and endpoint trims of method 36. Historical errors in primary coverage, slope tests and the underlying contour approximations remain possible.

The surface response is projected cosine times a three-channel coefficient T containing diffuse, Schlick Fresnel and GGX. Sum the visible unit directions with their weights into a first moment M. When the complete cap is above both horizons, N·M integrates the projected factor exactly on that support. Evaluate T at normalize(M) only once. Each receiving point retains its own material, position, camera vector and radiometry. Freezing the coefficient is an approximation. Empty support returns zero. A broad screen requires view cosine above .04 and cap below .11 times World’s squared GGX width times max(.06, 1 + V·centre). The screen is empirical. Glossy, grazing and horizon-crossing cases can stay on the original route.

**A narrower conditional bound.** [B](moment_bound.metal) encloses N·w and V·w on the whole spherical cap from their extremal angles, including extrema in its interior. These enclose N·H by (N·V + N·w)/sqrt(2+2V·w) and V·H by sqrt((1+V·w)/2). Monotonicity bounds the nonnegative distribution, masking, Fresnel and diffuse terms separately. Accept only where every channel's upper minus lower coefficient is at most 2% of its lower bound. The normalized first moment remains inside the cap, a convex cone. With fixed support and nonnegative weights the same relative bound then applies to the integrated response in real arithmetic. B retains method 36's sampled visibility and uses this test on unresolved calls. It gives no floating-point, visibility, display, other-branch or downstream error guarantee. The coefficient reduction and admission rule can be adopted independently. Spherical moments, range enclosures and centroid quadrature themselves are standard tools.

**Nearby native receivers.** On a complete live raster quad with consistent chart axes and a maximum launch displacement from the mean below .12 source radii, [the pooled experiment](moment.metal) traces every fourth spiral direction per point. Each lane owns a disjoint index class. All sites are traced across the four real origins. Interiors can therefore shade with a quarter of the independent local visibility sites. This is spatial reuse at native output, with a changed support estimate. A neighbor's hit cannot certify another launch. No history, image filtering, upscaling, repeated frames or precomputed answers enter the candidate clocks. The chart moment uses each sampling point's local polar angle and is rotated into each consumer's frame. Changes in cap width add another approximation compared with rebuilding all directions from the receiving chart. Ordinary roughness and footprint screens cannot rule out thin contact changes.

| Route | Computation including rejection |
|---|---|
| S | Full ordinary hardware spiral |
| N | Previous general openings (36), including hardware fallback. N in this report always means 36 |
| P | Native per-point first moment on eligible unresolved calls. Uses full hardware visibility there, including any previously suppressed residual sites |
| U | Conventional spatial reuse. Union disjoint visibility bits, reevaluate every surviving direction and material locally. Ordinary spiral elsewhere |
| V | Same sharing decision as U. Sum the normalized chart's directional moment instead of distributing masks |
| Q | Combine V on eligible unresolved calls with N for admission and remaining work |
| H | Like Q, request closest blockers on the pooled subset. Reject and retrace if any lane can shift an observed blocker projection by more than about .035 source radii. Uses footprint × max(0, distance − blocker distance) against .035 × radius × blocker distance. No information on unobserved occluders |
| [F](moment_fused.metal) | Conventional V with short and full traces in a single loop to reduce branch cost |
| D | Use F's sharing screen. On observed mixed quads finish all unseen local directions and retain the local quarter’s original shading. Uniform quads still share a moment |
| B | Fixed-support coefficient enclosure described above |
| A / E | Add continuous angular material integration to N on admitted partials, full / eight polar rings |
| W | Combine A and Q on disjoint call classes |

Pooling uses threadgroup-local lane operations, with no stored image or transfer buffer in production. A portable implementation needs well-defined active quad lanes or explicit local groups. Reevaluate helper behavior and register pressure on each GPU. The earlier [collective return](COLLECTIVE_RETURN.md) also shared directions. Here actual direct source visibility is separated from per-point material, with independent mask and local completion controls. Keep successful conventional rate sharing on both sides.

## Continuous open-arc reduction

[Implementation](moment_arc.metal). After N's existing analytic shortcuts, eligible nonconstant masks expose up to four moving halfspaces. At fixed polar radius each edge and each side of its empirical uncertainty band induces two angular events at most. Sort and evaluate the Boolean union once. Directions with any uncertain bit belong only to the existing full-support hardware band draw. Its weight is the total uncertain angular fraction. For a clear interval [a,b] in radians, transverse coordinates integrate to sin b − sin a and cos a − cos b. Multiply by the ring sine and divide by 2π. The axial coefficient is z(b−a)/(2π). Sum all disjoint visible intervals and rings before evaluating T. This removes individual clear-direction material calls. A representative check near an unstable predicate can instead use the existing weighted hardware response for that ring's clear mass. It does not certify every angle. The ordinary one- and two-side sampler lacked this general uncertainty band. Thus A also changes guarded support handling. Other material cases retain N.

Hoist projected edge directions, phase and offsets per origin outside the radial loop. At an event v·p=h on the unit circle with unit transverse normal v, p = h v ± sqrt(1−h²) perp(v). Carry these two components with the event and difference endpoints directly. Specialize short masks to halve maximum event storage. This trades trigonometry for more live state. The optimized dot expression also changes rounding at thin events. Tiny intervals, radial undersampling, an empirical uncertainty band and freezing T preclude an unbiasedness or precision claim. E changes radial resolution, even though surviving intervals are integrated continuously. There is no independent randomization in its eight rings. This implementation recomputes event data even under a common rigid translation. Only structural contour incidence and shader code persist.

See the [packed operation comparison](MOMENT_OPERATION.md) for an independent charge breakdown, paired SIMD execution, support, uncertainty and the higher-accuracy crossover.

## Complete native costs

Use [Town](moment_town.csv), [Kitchen with metallic returns](moment_second.csv), [Kitchen direct only](moment_direct.csv), the [96-path diagnostics](moment_confirmation.csv) and [their direct counterpart](moment_direct_confirmation.csv). Both public development packets run on the same M5 Pro at native 3840 × 2160 with two finite lamps and changing geometry, material, light and camera. The [prospective gates](MOMENT_PROTOCOL.md) adopt the preceding [trajectory, error and timing rules](DOMAIN_PROTOCOL.md). Read the [extension](MOMENT_EXTENSION.md) before interpreting additional controls. S/N/P/U/V/Q/H were timed before the extension. F/D/B/A/E/W use a separate pair of opposite-order sweeps. The later direct Kitchen sweep runs all routes in a fresh pair. All pay through serial offscreen completion, including the first draw, dynamic preparation, hardware fallback, output and host gaps. Two short runs and AC endpoints leave thermal, cache and scheduling uncertainty. No display, game, live input or sustained clock claim.

Tables give milliseconds and FPS over the same interval, pass means, p50/95/99, GPU service, host update, internal startup through first completion and sampled Metal / process MB (can overlap). Add the one-time structure compile field divided by lifetime to mean frame cost. Startup already contains compilation. J/K/L are separate companion scores for 44/45/46. See the [persistence study](PERSISTENT.md) for their clocks and later guard correction. They replay the full track including all intervening updates, starting empty. Base shader fingerprints include the disposable source transforms. The original non-persistence variants use `0cb28dbe8c86`. Original J/K/L use `8de637499cf6`. The revised direct variants and companions use `65921d670f10` with explicit `--no-reflect --no-glass`. Town j/k/l are its direct 44/45/46 and s/n its direct controls with [separate clocks](moment_town_direct.csv). Reruns use the explicit selectors of the current checkout. Record any drift.

Mean complete milliseconds (FPS), with one-time import charged separately below. Town has no metallic receiver, so historical and explicit direct controls there have the same measured images.

| Route | Town | Kitchen direct | Kitchen with metal |
|---|---:|---:|---:|
| S16 | 37.24 (26.85) | 59.12 (16.92) | 65.14 (15.35) |
| N16 | 33.44 (29.91) | 53.72 (18.61) | 58.02 (17.24) |
| V16 | 18.53 (53.97) | 49.01 (20.40) | 52.33 (19.11) |
| Q16 | 22.90 (43.67) | 46.79 (21.37) | 56.84 (17.59) |
| H16 | 27.93 (35.80) | 51.97 (19.24) | 55.61 (17.98) |
| S64 | 148.93 (6.71) | 265.72 (3.76) | 260.60 (3.84) |
| N64 | 110.86 (9.02) | 172.84 (5.79) | 195.51 (5.11) |
| P64 | 104.54 (9.57) | 162.40 (6.16) | 196.48 (5.09) |
| B64 | 115.38 (8.67) | 171.91 (5.82) | 214.66 (4.66) |
| U64 | 74.72 (13.38) | 209.99 (4.76) | 223.90 (4.47) |
| V64 | 67.42 (14.83) | 210.92 (4.74) | 218.00 (4.59) |
| F64 | 68.16 (14.67) | 190.04 (5.26) | 229.48 (4.36) |
| D64 | 93.02 (10.75) | 250.22 (4.00) | 276.86 (3.61) |
| Q64 | 66.52 (15.03) | 150.47 (6.65) | 167.20 (5.98) |
| H64 | 88.38 (11.31) | 165.25 (6.05) | 189.53 (5.28) |
| A64 | 123.68 (8.09) | 177.59 (5.63) | 215.63 (4.64) |
| E64 | 122.69 (8.15) | 184.00 (5.43) | 221.51 (4.51) |
| W64 | 74.55 (13.41) | 155.98 (6.41) | 208.29 (4.80) |
| a64 | — | 151.27 (6.61) | — |
| g64 | — | 219.45 (4.56) | — |

Most of the apparent 2.24× Town S64 → Q64 gain over full hardware comes from reducing independent angular launches. That is a conventional opportunity. At fixed pooling, U → V gives only 1.11× there and 1.00× in direct Kitchen. Adding the contour decision V → Q matters more in Kitchen (1.40×) than Town (1.01×). Against 36 the joint route gives 1.67× / 1.15×. Against a64 in direct Kitchen it is essentially tied. None of these timings buys equivalent support. P saves about 6% versus 36 in both direct workloads, while losing slightly in the mixed Kitchen workload. Narrowing the material criterion with B removes the consistent speed evidence. H and D buy back some accuracy. Changing execution alone in F gives no reliable cross-scene win. The A/E/W whole-frame routes show why accelerating an admitted integral cannot by itself deliver the desired gain.

Q64 frame p50 / p95 / p99 is 65.9 / 76.3 / 78.4 ms Town and 151.8 / 171.2 / 175.2 direct Kitchen. Sampled device / process peaks are 149.5 / 73.5 MB and 562.6 / 754.1 MB, against 130.1 / 54.4 and 357.4 / 162.7 for S64. Mean launch through first completion is 1.16 / 3.38 seconds for Q64 versus .24 / .43 for S64. Compilation cache state can strongly affect that first use.

Construction changes the order again. The one-time contour import is about 52 ms in Town and 2.8 seconds in Kitchen. Charging it over 64 frames raises Q64 to 67.33 ms (14.85 FPS) and 194.66 (5.14), P64 to 105.34 (9.49) and 206.18 (4.85). Direct Kitchen a64 has no such import. There 36 at 16 rises to 97.42 ms (10.26 FPS), losing to S16. The observed 16-site difference needs about 519 frames to repay that import alone. At 3,600 frames its charge drops below .78 ms. Compilation is only one part of first use. For complete application startup see the first-completion column. The review script reevaluates all supported tiers at both lifetimes.

**Scope check from actual work.** Bypass suppresses diffuse bounce, while the historical hard profile still allows metallic returns. Instrumentation counts actual landing requests, hits and onward sphere calls, independently of primary work. In the first two Kitchen states that averages 144,424.5 reflected launches and 143,767 hits per frame. On 36, 242,216 eligible secondary lamp calls issue 15.37 million shadow queries and 7.26 million material entries. These are included in the mixed totals. Town has zero metallic launches. Neither packet has enabled transmission. Explicit direct controls record zero onward work. The independent Cycles target always excludes secondary reflected returns. Scope and shader version change together across the historical and corrected Kitchen sweeps. Their timing delta cannot isolate reflection cost.

### Direct persistence comparison

On source `65921d670f10` with reflection and glass explicitly off, the same 16-site order gives the following. The rows combine separate clock sessions on the same hardware and motion. S16 and 36 use this study's full-track clocks. The [persistence study](PERSISTENT.md) supplies the 44–46 clocks, including suppression of unused secondary preparation. Errors are early spatial / motion RGB RMS against independent 24-path direct Cycles. Small score changes are below demonstrated physical certainty.

| Route | Town ms (FPS) | Error | Kitchen ms (FPS) | Error |
|---|---:|---:|---:|---:|
| S16 | 38.80 (25.77) | 6.8971 / 8.5407 | 59.12 (16.92) | 16.1564 / 16.3329 |
| 36 | 33.78 (29.61) | 6.8964 / 8.5418 | 53.72 (18.61) | 16.1449 / 16.3217 |
| 44 | 32.16 (31.10) | 6.8964 / 8.5418 | 51.70 (19.34) | 16.1384 / 16.3131 |
| 45 | 32.47 (30.80) | 6.8964 / 8.5420 | 52.14 (19.18) | 16.1385 / 16.3132 |
| 46 | 32.13 (31.12) | 6.8964 / 8.5420 | 51.07 (19.58) | 16.1387 / 16.3134 |

Relative to full hardware, 46 is 1.21× / 1.16×, and relative to 36 it is 1.05× / 1.05×. These modest differences mix implementation and scheduling changes with the estimator. Forcing both banks in 46 gives 34.50 (28.99) / 53.66 (18.64), erasing most apparent improvement over 36. None proves a speed benefit from history alone. The separate edit counterexample in the persistence study remains consequential.

All companions fall inside the paired numerical tolerances on these sampled poses. That leaves established common misses unresolved. Town 44 corrects neither the existing contact nor the edge, and retains the earlier recovered opening. Methods 45 and 46 each change one Town pixel by over 32 from 44, peak 33. In Kitchen 44 changes 197 such pixels from 36, peak 99, while 45 and 46 change 4 and 11 from 44, peak 42 in both. The transferred positive and event examples below improve in all three. All preserve previous Kitchen misses at the contact, opening and adjacent pixel. These changed counts agree on the earlier profile, where metallic returns increased early full spatial / motion error for 46 to 16.7513 / 16.8158. The revised guard and feature scope changed together for the companions. Use the separate paired guard checks for attribution.

**Comparable controls.** The previous 36 and ordinary full hardware are paired here. U keeps spatial reuse and restores full material work. Earlier [adaptive hardware, importance and temporal controls](DOMAIN_FRONTIER.md) and [contour refresh](CONTOUR_FRONTIER.md) retain their own builds, supplies and labels. Do not infer a same-build win by joining their clocks. In particular, the riskier conventional adaptive A64 in that earlier report cost 65.78 ms (15.20 FPS) in Town and 172.04 (5.81) in mixed Kitchen. Earlier adaptive compiler C64 cost 55.79 (17.93) and 143.93 (6.95). Both can miss isolated contributions. Their warm crop spatial / motion RMS rose to 7.87 / 9.36 and 14.66 / 16.88, respectively, by scene. Requiring some positive pilot channels in every draw made the historical conventional G64 slower at 121.81 (8.21) / 242.79 (4.12). Its compiled counterpart Z64 took 109.79 (9.11) / 203.75 (4.91). Both retained 5.10 / 6.97 and 3.31 / 4.98 on those crops. Kitchen previously allowed metallic returns. After the optical correction, two additional Kitchen direct controls rerun the same conventional adaptive estimators with labels a64 and g64. They use separate paired clocks and the same references. Importance and history still lack direct-only refreshes.

**External context.** Godot Forward+ Fast point cost 3.369 ms (297 FPS) and 8.519 (117.38) in the earlier application measurements. Town used a different track and battery. Kitchen's early native spatial / motion RMS against the sphere reference was 50.00 / 33.11. Different source shape, camera and timing contracts prevent a matched finite-light cost or speed ratio.

For a more recent external comparison use the [four-state ray study](EXTERNAL_RAY.md). Its Godot Fast point clocks were 8.31 ms (120.35 FPS) and 10.23 (97.78). Both missed every early finite tier. At eight paths, Cycles MetalRT cost 703.14 (1.42) and 960.02 (1.04). Only Town met working. The paired 16-site hardware cost 43.42 (23.03) / 63.15 (15.84), previous 36 cost 38.95 (25.67) / 57.05 (17.53), persistent 46 cost 38.91 (25.70) / 56.52 (17.69). Across 64 sites the paired 46 speedup over hardware was 1.40× / 1.35× there. Distinct motion length, reference counts, clocks, unused discovery work, emitter handling, camera integration and material response preclude inferring equal quality or an external speed ratio for the new approximations. That study also retains Grey and Sponza losses. The new moment variants still need those tests.

## How often did sharing lose support?

Actual ray calls and material entries come from a separate counter build at the first two poses. The counts can change under instrumentation and are absent on unmeasured rows. Eligible denotes source calls surviving the initial gross horizon check. Attempt and accepted count narrower moment or pooled branches, including U’s mask-only equivalent. Arc calls count entries into the new angular integral. Costly retraces stay charged.

The [diagnostic](moment_audit.metal) takes a deterministic origin-hash subset (nominal 1/64) of accepted pooled calls, P and B. Incomplete counts admitted pooled calls lacking four contributing lanes in the diagnostic. Counts from checked through material2 sum two poses. Material, eligible, attempt and accepted average them. Issue extra full current hardware spirals there and evaluate material on both the true discrete mask and the pooled mask. Extra queries and checks stay outside counts and timings. Checked/open mean audited calls / locally visible directions. Missed/added count directions. Lost/invented count whole previously nonempty calls made dark or vice versa. These are paired sampled discrepancies, with no statement about intervening continuous visibility. Material1/2/10 count accepted estimates differing by over 1% / 2% / 10% relative RGB L1 from full material on the same mask in the receiving chart. Total1/10 also change support to the local hardware mask. Use a denominator floor of 1e−6 in normalized response. These differences precede source power and display. Spatial correlation and hash selection preclude independent binomial uncertainty.

Mean millions of actual shadow queries / material entries per frame in the two-pose audit. An entry counts evaluating the source response, including centroid calls. Reflection landing queries are separate.

| Route | Town | Direct Kitchen |
|---|---:|---:|
| S64 | 853.60 / 572.14 | 922.17 / 629.34 |
| N64 | 565.31 / 291.51 | 424.30 / 514.01 |
| P64 | 565.63 / 62.23 | 424.68 / 441.94 |
| B64 | 565.31 / 242.65 | 424.30 / 455.96 |
| U64 | 340.63 / 572.14 | 648.74 / 629.34 |
| V64 | 340.63 / 72.51 | 648.74 / 419.39 |
| Q64 | 269.94 / 74.53 | 271.09 / 455.93 |
| H64 | 322.35 / 82.42 | 304.08 / 459.67 |
| F64 | 340.63 / 72.51 | 648.74 / 419.39 |
| D64 | 528.68 / 325.78 | 749.83 / 499.33 |
| A64 | 565.43 / 291.17 | 424.63 / 512.76 |
| E64 | 565.05 / 291.04 | 423.90 / 512.48 |
| W64 | 270.06 / 74.19 | 271.42 / 454.68 |
| a64 | — | 603.58 / 444.07 |
| g64 | — | 764.88 / 454.19 |

At fixed ordinary pooling, U → V removes 87% / 33% of material entries while preserving sampled masks. Its complete timing benefit is modest in Town and absent in direct Kitchen. P versus 36 eliminates about 79% / 14% of material entries yet slightly **increases** rays. P ignores retained partial rejections in its unresolved branch. B keeps them and tightens coefficient admission. A removes only about .34M / 1.25M entries from the previous totals. It also adds hardware band work. In this first pair only 17,270 / 46,769 calls enter the new angular integral across both poses. The packed report instead samples poses 0 and 6.

| Route | Packet | Checked | Missing / extra directions | Lost / invented calls | >10% material / total |
|---|---|---:|---:|---:|---:|
| P64 | Town | 210,293 | 0 / 0 | 0 / 0 | 0 / 0 |
| P64 | Kitchen | 114,820 | 0 / 0 | 0 / 0 | 3 / 3 |
| B64 | Town | 31,991 | 0 / 0 | 0 / 0 | 0 / 0 |
| B64 | Kitchen | 73,629 | 0 / 0 | 0 / 0 | 0 / 0 |
| U64 | Town | 332,441 | 7687 / 7389 | 71 / 167 | 0 / 2162 |
| U64 | Kitchen | 177,924 | 11430 / 11243 | 117 / 254 | 0 / 3997 |
| V64 | Town | 332,441 | 7687 / 7389 | 71 / 167 | 0 / 2162 |
| V64 | Kitchen | 177,924 | 11430 / 11243 | 117 / 254 | 2 / 3999 |
| Q64 | Town | 191,574 | 7018 / 6737 | 71 / 158 | 0 / 2049 |
| Q64 | Kitchen | 99,977 | 10480 / 10465 | 115 / 236 | 2 / 3866 |
| H64 | Town | 165,899 | 1569 / 1670 | 34 / 16 | 0 / 466 |
| H64 | Kitchen | 83,740 | 4841 / 4830 | 52 / 56 | 2 / 2210 |
| D64 | Town | 210,317 | 73 / 152 | 71 / 0 | 0 / 75 |
| D64 | Kitchen | 111,945 | 147 / 48 | 117 / 0 | 0 / 120 |

No incomplete contributing quads were counted. U confirms that much of the severe error is already present before substituting a material moment. The depth guard reduces accepted reuse from 6.16M / 3.20M to 5.34M / 2.68M calls per frame. It still loses and invents support. Local repair D avoids invented wholly positive calls in this audit but misses previously positive ones even after finishing observed mixed cases. An observed uniform mask can conceal thin support. On the native branch P, 23 / 310 sampled material responses exceed 2% error. None does on B, which admits only 1.03M / 2.37M of 13.70M / 14.50M eligible calls. This is conditional evidence on fixed sampled support. It does not validate floating-point bounds, unsampled light or the unchanged 36 shortcuts.

## Cost against idealized answers

Historical Kitchen aperture replay can capture a reflected landing before the camera point and then address it like a primary point. For the new replay, ideal answers and admitted-only operation we explicitly disable both return features in Kitchen. The [replay](moment.py) retains native 16² corners of 32² tiles at poses 0 and 6. Feed recorded material and launches to the same direct evaluation, mapping each four consecutive SIMD lanes to a native 2 × 2 footprint. A captured completeness bit limits reuse in this compute replay. Work order, fragment helpers and raster overdraw can differ from the integrated application. Average four service times after warm-up. Ready excludes current discovery. Rebuilt includes dynamic tile construction. Cells measures that construction separately. For ordinary hardware, ready is already the complete subset operation. None includes general camera work or host delivery. Bind records CPU updates in microseconds where present. Min and max are diagnostics. Never add the isolated stages together to claim frame savings.

Rerunning the [optimistic envelopes](CONTOUR_ORACLE.md) with the same lane order gives the following mean service times. The GPU oracle reads paid answers as if they were already available. Its hardware producer itself costs 36.75 / 41.81 ms, excluded from the counterfactual columns. The answer replay preserved all compared RGB exactly on this sampled population. The direct profiler's conventional repeat has identical active counts and red sums in both poses. Rebuilding also preserved those two aggregates for each measured route. These aggregate checks alone cannot prove pixel agreement.

| Counterfactual or actual 64-site GPU subset | Town ms | Direct Kitchen ms |
|---|---:|---:|
| Ordinary hardware in oracle | 38.43 | 47.33 |
| Uniform masks free | 15.40 | 21.63 |
| Also free near simple sampled contours | 8.26 | 10.59 |
| Every discrete visibility mask free, shade all sites | 5.20 | 5.58 |
| Already integrated RGB supplied free | .200 | .287 |
| Actual repeated hardware | 38.26 | 47.13 |

For each actual row below read **ready → rebuilt** milliseconds. The percentages estimate time removed relative to the oracle hardware baseline H, first against free masks M and then free integrated answers I. For measured rebuilt operation R use (H−R)/(H−M) and (H−R)/(H−I). No masks or preintegrated answers are supplied to the real candidates. An asterisk means no contour discovery, so the ready operation is complete at this scope. The mixed and corrected runs used the same machine on AC. Their precisions and motion remain separate. A single loose envelope can be misleading because approximations remove work by changing support.

| Route | Town | Fraction | Direct Kitchen | Fraction |
|---|---:|---:|---:|---:|
| N | 28.67 → 31.97 | 19% / 17% | 33.25 → 42.28 | 12% / 11% |
| P | 28.66 → 32.72 | 17% / 15% | 32.67 → 42.12 | 12% / 11% |
| B | 29.63 → 32.17 | 19% / 16% | 33.32 → 42.66 | 11% / 10% |
| U | 17.80* | 62% / 54% | 35.52* | 28% / 25% |
| V | 16.59* | 66% / 57% | 33.67* | 33% / 29% |
| Q | 15.21 → 18.48 | 60% / 52% | 24.19 → 32.52 | 35% / 31% |
| H | 19.85 → 22.72 | 47% / 41% | 24.25 → 33.36 | 33% / 30% |
| D | 27.12* | 34% / 30% | 42.70* | 11% / 10% |
| A | 29.02 → 32.09 | 19% / 17% | 29.75 → 37.91 | 23% / 20% |
| E | 27.58 → 31.41 | 21% / 18% | 28.94 → 37.84 | 23% / 20% |
| W | 15.16 → 18.52 | 60% / 52% | 22.16 → 30.33 | 41% / 36% |

Cell discovery alone costs 3.55 / 8.54 ms on N and 3.20 / 8.73 ms on Q. CPU rebind is around one microsecond per frame. In Town Q beats V with a prepared law but loses after rebuilding. In Kitchen it retains a small subset lead. Relative to previous N, Q captures about 50% / 27% of the remaining gap to free masks, but fails fidelity. P's full-frame improvements cannot be attributed entirely to a faster isolated optical calculation. In this replay it does not reliably beat N. A's Kitchen subset lead also fails to translate into a frame lead. Rare job admission, compiler effects on fallback code and distinct thread layouts prevent attributing the whole dispatch delta to the few admitted integrals. No exact counter decomposition is available.

## Physical checks and unresolved issues

Supplementary warmSSIMLoss and warmSSIMLoss99 give mean and 99th percentile 1−SSIM over disjoint 8² display-luma blocks in the warm pair, using the existing constants 2.55² and 7.65². These are descriptive. The primary metrics use independent Cycles direct on Metal (24 paths per full pixel and 512 on registered crops) and randomized World hardware (2,048 sites accumulated in linear light). Split rows estimate noise. Kitchen's separate 96-path full check preserves the original decision. Hard-site tests use existing higher-count physical results where available. The compact tables include native display spatial and signed-change errors, worst tiles and peak defects. The review script applies all paired tolerances, reports vetoes and retains failures. These checks cannot establish equal perception. No private holdout, independent motion corpus, indirect or ordered-material validation enters these results.

**Absolute ceilings and paired regressions.** Town's cheapest aggregate working result is V16 at 18.53 ms (53.97 FPS). It loses the recovered opening and fails the model tolerance. Q16 also fails the model tolerance. H16 at 27.93 (35.80) stays within the paired checks but changes 62 pixels by over 32 against 36. The earlier working winner P16 from the old domain study took 31.19 (32.06). Town has no close or strict physical result. Against dense World, Q64 leads the new rows at s=1 and H64 at .75. Nothing here reaches .5. The prior higher-count curve remains relevant there. The unexplained visible edge at (1194,1357) persists.

In direct Kitchen, Q64 is cheapest at both the broad physical tier and model s=4. It fails the paired model checks. P64 stays within them and passes broad, but has one >32 change against 36. See the later point check below. No working physical result or model s=2 here. The riskier conventional a64 fails both paired accuracy tests and vetoes on contact and the neighbor. The slower g64 stays within the paired tests. No mixed Kitchen route passes the original physical ceilings. The separate 96-path full comparison admits broad in both Kitchen workloads, with fastest aggregate V16 at 52.33 ms (19.11 FPS) mixed and Q16 at 46.79 (21.37) direct. Neither is a safe substitute. No paired decision changes. Kitchen mixed and direct used regenerated independent draws at the same seeds after a case-insensitive scratch naming collision interrupted the first paired attempt. Their split scores agree to displayed precision, with small arithmetic variation. Both dense World targets were rebuilt under their own feature flags.

The strongest **aggregate** physical working scores at fixed 40 / 160 / 800 ms among the new timed variants, after import, are .771 / .771 / .771 Town, absent / 1.656 / 1.653 direct Kitchen and absent / 1.891 / 1.713 mixed Kitchen. Below 1 meets the ceilings. Dense World s=1 scores are 1.853 / .719 / .719, absent / 3.934 / 3.934 and absent / 9.387 / 3.934. See the frontier command for per-family winners, ties, earlier competition and changes with amortization. Common floors, vetoes and the narrow ranges sampled preclude a demonstrated equivalent-accuracy advantage.

Noise and missed local failures matter here. Early Cycles spatial / motion half-splits are 2.815 / 2.200 Town and 11.424 / 10.238 Kitchen, falling to 5.200 / 4.709 in the Kitchen sensitivity run. Dense-model half-splits are .096 / .136 and .405 / .572. Moving from N64 to Q64 worsens early model motion RMS from .597 to 1.042 Town and 3.810 to 4.033 direct Kitchen. Yet the warm crop mean luma SSIM loss barely moves from .08603 to .08610 and .06955 to .06965. In both direct workloads P, H, D, B, A and E at 64 remain within the paired checks while U, V, F, Q and W fail. H64 still changes 9,279 direct Kitchen pixels by over 32, peak 134. D64 changes 5,258, peak 139. A64 moves at most one code. The checked tolerances are insufficient safeguards against local degradation.

**A costly false positive.** The largest Town Q64 change occurs at pose 32 (2193,1668), near a sharp contact. Both 36 and ordinary hardware return black. V and Q return RGB 151/84/20. Direct Cycles 512 gives 20/10/2, with half-split 15/7.5/1.5. The depth guard restores black there. The 240² crop RMS rises only from 13.031 to 13.075 under Q, concealing the severity at the boundary. At normal exposure the image still shows the shared staircase error against independently integrated coverage. The new angular integral alone changes Town by at most one code. The selected example at pose 32 (501,802) changes 54/44/33 to 54/44/34 against 53/43/33. Such a change does not establish a visible gain.

**Kitchen with metal.** The largest Q64 change is a false bright patch near a utensil at pose 7 (605,9). Ordinary hardware, 36, H and the dense model all give 3/3/4. Cycles 512 agrees, half-split .5 code. Both V and Q return 250/249/243. The 240² RMS moves from 12.539 to 12.899. No claim of a particular path cause follows from the image alone. The largest A64 change is one code. H and local completion D both also restore black at the selected Town peak, matching dense World there.

The same defect remains with both returns explicitly off. At the identical selected location 36, full hardware and H give 2/3/3, V and Q still 250/249/243. The direct-only crop RMS increases from 7.994 to 8.561. This error can arise in the direct estimator itself. The retained plate shows only that matched direct comparison. Town's selected contact also agrees with dense World black in both separate halves.

**Independent persistence witnesses.** Three additional CPU Cycles checks support the [persistence investigation](PERSISTENT.md). They use the same independent direct adapter and native box filter with 256 paths in each of two halves. At Kitchen pose 0 (2428,1536) they give RGB 91/72/56, halves 97/77/60 and 85/67/52. The event example 98/78/60 is substantially closer than 21/17/15. In the one-light shrink edit at (3059,1160) they give 125/73/39, halves 129/76/41 and 120/70/37. Warm 129/75/40 agrees locally while cold black fails. The supplemental event field retains the original lower-count full comparison. At Kitchen pose 0 (1910,1117), transferred depth support gives 86/48/27 instead of 10/8/6. Independent CPU halves give 91/52/30 and 81/45/25, pooled 86/48/27. The examples were selected after seeing renderer differences. None establishes a frequency, tolerance pass or general advantage.

**Two post-screen checks on the direct Kitchen exposure.** Recreate with the outlier command. At pose 7 (811,547), the sole >32-code P change versus N64, independent direct CPU Cycles gives 35/31/24 with 256-path halves 33/29/23 and 37/32/25. N64, B and H return 43/38/29. P and ordinary hardware return 3/3/4. This is a real loss under P even though its registered metrics passed. P changes support handling and shader execution alongside coefficient reduction. Establish which branch and launch arithmetic caused this difference before attributing it to the moment. At H's largest change, pose 5 (3246,698), Cycles gives 120/106/85 with halves 132/118/95 and 104/92/73. H gives 164/149/123. All four other controls give 30/34/39. H overshoots but is closer here. The two cases illustrate why magnitude alone cannot decide correctness.

## Transfer decision and remaining tests

* **Mathematically inadequate for exact support.** Neighbor agreement and the closest *observed* hit cannot certify an intervening opening. Keep the counterexamples and require a true displaced visibility test or a signed full-support correction before using this pooling in production. The current guards remain experimental. No broad rejection of spatial sharing is justified.
* **Insufficiently optimized as an integrated operation.** A compact first moment is useful where the projected coefficient is nearly constant. Hoisting orientation and specializing event arrays did not reliably reduce GPU time. One SIMD group per receiver is substantially better in the small prepared queues but has no integrated compactor or paid scatter. Test it only alongside measured queue formation, a wider admitted population and a strategy to retain narrow contributions across radial changes. Include conventional grouping and previous 36 on both sides. Treat the present performance limit as implementation and coverage evidence.
* **Inconclusive for transfer and originality.** The new combination of classified support, uncertain-band fallback and shared directional material reduction is a candidate. Spherical moments, angular sweeps, interleaving, group reduction and low-discrepancy sampling are established techniques. The previous aperture law supplies much of the measured gain. No standalone originality, legal, portability or acquisition claim follows. No approach here is shown fundamentally uneconomical.
* **Still missing.** Prove or decline uncertain support through independently moving blockers and emitters, more complex imports and unseen validation. Resolve persistent history, fixed camera coverage, missing glints, hard contacts and reflected and indirect failures. Test signed residuals, near-zero transport, onward changes, independent normal-view motion, higher-count physical convergence, competitive adaptive and temporal methods on corrected optics and another GPU. Verify startup, scaling, memory limits, latency and live delivery through an actual host before adoption. Keep the SDK unchanged pending those checks.

## Reproduce

See the [prior environment setup](DOMAIN_FRONTIER.md#measurement-and-reproduction). From `world/strategy` use a fresh temporary directory for aggregate outputs. Raw inputs, payloads, screenshots and builds are disposable. Select a different checkout to test source drift. The snapshots used during concurrent development were deleted. Use the checked-in aggregate tables by running `python3 -B moment_review.py` without an override.

Run with the benchmark Python environment active. Rerun the companion on the pre-guard shader using only a disposable source copy. Its restore check fails closed on further engine drift. The earlier 36 shader path remains selected by its own method number. To compare a future implementation separately, use its source directory for both arguments and record its changed fingerprint. Build ablations from their own disposable copies. No image directory is required after review.

```sh
set -eu
d=$(mktemp -d)
cleanup() { python3 -B -c 'import shutil,sys;shutil.rmtree(sys.argv[1])' "$d"; }
trap cleanup EXIT
export ASPECT_MOMENT_TABLES="$d"
python3 -B - "$d" <<'PYCODE'
import sys,persistent
from moment import run,Path,shutil
r=Path('../engine')
p=Path(sys.argv[1])/'companion'
p.mkdir()
for name in run.files(r):
    shutil.copy2(r/name,p/name)
persistent.restore(p)
PYCODE
for scene in town second
do
    t="$d/moment_$scene.csv"
    python3 -B moment.py time --scene "$scene" --table "$t" --modes 'S16 S64 N16 N64 P64 U64 V16 V64 Q16 Q64 H16 H64'
    python3 -B moment.py time --scene "$scene" --table "$t" --modes 'F64 D64 B64 A64 E64 W64'
    if test "$scene" = second
    then
        u="$d/moment_direct.csv"
        python3 -B moment.py time --scene second --direct --table "$u"
        python3 -B moment.py time --scene second --direct --table "$u" --modes 'a64 g64'
        python3 -B moment.py images --scene second --table "$t" --persistent "$d/companion" --direct-persistent ../engine --plate "$d/$scene.png" --sensitivity "$d/moment_confirmation.csv" --also-direct "$u"
        python3 -B moment.py audit --scene second --table "$t" --modes 'S64 N64 P64 U64 V64 Q64 H64 F64 D64 B64 A64 E64 W64'
        python3 -B moment.py audit --scene second --direct --table "$u" --modes 'a64 g64'
        set -- --direct
    else
        python3 -B moment.py time --scene town --direct --table "$d/moment_town_direct.csv" --modes 'S16 N16'
        python3 -B moment.py images --scene town --table "$t" --persistent "$d/companion" --direct-persistent ../engine --plate "$d/$scene.png"
        u="$t"
        set --
    fi
    python3 -B moment.py audit profile --scene "$scene" --table "$u" --modes 'S64 N64 P64 U64 V64 Q64 H64 F64 D64 B64 A64 E64 W64' "$@"
    python3 -B moment.py arcs --scene "$scene" --modes N64 --packed-table "$d/moment_packed.csv" "$@"
    python3 -B moment.py oracle --scene "$scene" "$@"
done
python3 -B moment_arc.py "$d/moment_packed.csv"
python3 -B moment.py outlier --scene second --direct --modes 'N64 P64 H64 B64 S64'
python3 -B moment.py shrink
python3 -B moment.py event
python3 -B moment.py transfer
python3 -B moment_review.py
python3 -B moment_review.py --confirm
python3 -B moment_review.py --frontier
python3 -B moment_review.py --frontier --confirm
python3 -B moment_chart.py "$d/summary.png"
python3 -B moment_packed_chart.py "$d/packed.png"
# Inspect the compact tables and plates here before leaving this shell.
```

The moment code is an integrated experimental source transformation of the reference renderer. Its disposable variants keep the same imported packets, primary coverage, native shading and frame output. No separate player or default SDK behavior changed. The row keys are local to this report. In the comparison command, prefix `domain.` or `contour.` identifies an earlier table with its own letters. Keep those earlier clock settings visible. The command ranks aggregate ceilings before local vetoes. A qualifying row can still contain visible failures. For all captured poses, changed32 and peakChange compare to N at the same count, except K/L compare to J and k/l compare to j. Hard-site fields contain current RGB then the available reference RGB from that pair. The review uses the higher-count references listed in [the preceding comparison](CONTOUR_FRONTIER.md) when they supersede noisy full-frame pixels. The later selected-maximum checks are separate. The visual plates and all measurements are for internal review. Preserve the [public development credits](../../benchmarks/aspect-world/assets/README.md) and derivative restrictions.
