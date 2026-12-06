# Spending discovery on incomplete apertures

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

[Protocol](POLICY_PROTOCOL.md) · [Previous 36 and integrated angular comparison](COLLECTIVE.md) · [Residual census](REACH.md) · [Independent controls](FAIR.md)

**Keep method 36 available unchanged.** Reusing the first required hardware contacts can suppress millions of later occlusion tests without an extra probe. This helps on Kitchen after enough reuse, while stronger grouping can also waste setup and GPU time. Rejoining the ordinary hardware loop restores one Kitchen contact lost by the split evaluation. Remaining local discrepancies block broad substitution. These timings identify candidates for further testing. No route demonstrates the simultaneous target or equivalent perceptual accuracy.

See [staged routing, edited frames and extra drift controls](VISIBILITY_CHECKS.md#staged-execution). Even a four-site ordinary fallback can change a contact when moved to a separate loop.

## What the receiver can use

The opt-in World packet flag `--optical-policy 1` requires the same opaque, primary-owner, finite hard-ray method 36. Earlier methods and the default remain available. To run M without speculative visibility discovery use the same direct packet flags and `--optical-policy 4`. To remove material changes and keep tile discovery use `--optical-policy 7`. Other opt-ins are 2 for Q, 3 for V, 5 for P and 6 for D. For example, on a prepared packet use

```sh
world --scene "$packet/scene.json" --frames "$packet/frames.json" --out "$out" --count 4 \
  --hard-rays --ordered-landings --camera-owner --bypass --no-reflect --no-glass \
  --emitter-opaque --emitter-aperture --emitter-method 36 --emitter-samples 64 --optical-policy 4
```

Dynamic boxes, lamp centers and radii, motion-group translations, camera and materials bind afresh. A proposal belongs only to that frame and lamp. No prior image, sample or secondary hit supplies visibility.

* Keep earlier integrated full-cap and single-edge or strip moments. A complete aperture that lacks a cheap material integral can still use conditioned sampling. With at least 64 directions and a broad, front-facing lobe, E selects the [conditional 32-ring rule](COLLECTIVE.md#the-strongest-ordinary-competitor-changes-the-interpretation). This may change sampling error.
* On a clear cap, integrate cosine exactly if the existing [coefficient envelope](../engine/collective.metal) admits a constant material coefficient. On incomplete support apply the same coefficient once to the sum of visible projected cosines. Keep full material evaluation otherwise. Require at least 16 directions, exterior and horizon and material checks. Q narrows the relative coefficient test from 2% to 0.25% and retains 36 on complete partials. These are local real-arithmetic material tests. They cannot bound the sampled support, float rounding, downstream error or display.
* Keep the ten-record prefix on overflow and admit one-sided dark conclusions. Never infer clear visibility from a failed compiler. From 32 directions up, try one additional hardware segment for the entire overflowing receiver box. It proposes a welded opaque blocker by primitive identity, conditional on disjoint aligned triangle spans. Compile only when launch order and all but at most two constraints resolve over the box. Revalidate surviving inequalities per actual receiver. Uncovered samples retain complete hardware traversal. The extra dispatch reserves 16 bytes per tile per provisioned light. Separate SIMD controls share one or two contacts across active lanes and test domination or complete union. E does no such per-wave probes.
* R adds the shared hierarchy walk. It can also prove clear support. Retain full fallback for ambiguous sectors. The two methods can overlap on dark answers. Count a segment once in delivery.

The proposal is only a key. For receiver origin O, ordered edge A→B, translated endpoint P and normal sign chosen toward the blocker, each side test is a signed triple product of A−O, B−A and P−O. A final depth inequality puts the trimmed end beyond the face. Bound every possible first emitter endpoint over the moving receiver box. For a sphere point Y relative to its center, |Y|=r, axis k from the unshifted receiver to the lamp center and distance d, k·Y ≤ −r²/d. Over a box centered at X enlarge this cap using the origin spread, launch offset and numerical padding. Maximize linear terms at the unconstrained pole if allowed and otherwise on the rim circle. The mixed origin/endpoint edge term needs an additional radius times box radius times edge-length allowance. Recheck shifted launches against the stored box. The padding is empirical. See [GPU code](../engine/policy.metal).

## Turning required hardware contacts into many decisions

The earlier [33](CONTOUR_LAW.md) projected one welded planar core repeatedly and changed order. The [chain trial](policy_bits.py) instead uses the first two **required** nominal sites in their original order. A blocked site can name an entire connected oriented sum of raw triangles sharing one translation. The compiler converts the actual boundary to bits once, before the remaining directions are generated. The mask changes neither nominal weights nor summation order. No additional probe ray is needed. Opaque binary exclusion has no nearest-owner, alpha, glass or emissive-hit guarantee.

At assembly, index equal positions within a translation group. Join across an unambiguous shared side, reversing a child orientation when needed. Cancel opposing directed sides and exact backtracks. Never replace a ring by its convex hull. Decline repeated boundary indices, more than twelve edges, degenerate input triangles and complicated joins. Unmatched seams remain. A hole can fragment the chain, so different pieces keep independent candidate identities. Reject large folds and favor long internal edges and near-convex projected outlines for economics. These heuristics prove nothing about visibility. Keep a box and an additional normal slab over **all** vertices, including removed interior vertices. Extra chain geometry and links live beside the unchanged 36 hierarchy. The [import code](policy_bits.h) operates once, with no camera, material or lamp baked in.

Project the oriented triangles along a candidate line. If all surviving edges turn strictly the same way around its projected point, their nonempty closed walk has nonzero winding. Opposite internal edges sum to zero. At least one projected triangle must cover that point, including the possibility of a shared interior seam. The real line therefore hits the original chain. Require an independent axial depth interval to put **every** possible contact beyond the launch trim and before the endpoint trim. The argument tolerates folds and overlap. A vanishing or mixed-sign result is inconclusive. Exact geometry does not guarantee identical finite-precision hardware edge ownership.

For an outside-cap direction let c be its axial cosine, t its first lamp intersection distance, d₀ a fixed 2D unit-disk site, and λ its transverse slope scale. The displaced segment is tc(k + λ(X,Y)d₀) − δN. For an oriented side or depth constraint n·segment > h, positivity of tc and λ reduces it to a 2D half-space with threshold

    ((h + δ n·N)/(tc) − n·k) / λ .

Take the larger endpoint at each interval division. Normalize the remaining 2D normal by its L1 length. Round it onto a diamond and increase the threshold by the Euclidean normal error plus padding. Round the threshold up. One entry in a 4 × 17 × 64 bank yields 64 inward-rounded sites, including partial contributions on disjoint directions. Intersect across sides and order, then union across candidates. The table costs 34,816 bytes. The [consumer](policy_bits.metal) keeps two words. It declines near contact or tangency when the positive denominators become unreliable. C requires eight active blocked lanes, rejects a small angular box proxy and buys a second compilation only after a useful first one or an earlier miss. F removes those cost gates. Both retain actual support tests. Each receiver still pays for mask construction, branches and divergence. A adds the E clear and conditioned reductions to C, retaining ordinary material on the unresolved residual. The fixed 64-site bank is a discrete operation. It supplies no continuous irradiance, no positive evidence for sites absent from the original rule and no improvement in angular resolution by itself.

Earlier work already exploits shadow coherence. Haines and Greenberg's [light buffer](https://erich.realtimerendering.com/LightBuffer.pdf) organizes candidates by direction. [Shadow volumes](https://developer.nvidia.com/gpugems/gpugems3/part-ii-light-and-shadows/chapter-11-efficient-and-robust-shadow-volumes-using) exploit shared edges and orientation. [Conservative rasterization](https://developer.nvidia.com/gpugems/gpugems2/part-v-image-oriented-computing/chapter-42-conservative-rasterization) addresses bounded coverage. [Visibility bitmasks](https://arxiv.org/abs/2301.11376) already encode disjoint directional support. None of these ingredients by itself establishes originality here.

The transferable candidate is their combination with a compiled directed chain, per-launch finite-segment ordering and an inward-rounded fixed-rule bank. A consumer needs a stable raw hit index, signed geometry, motion grouping, endpoint convention and quadrature. The method may translate to other fixed angular rules with regenerated bounds. No portable performance, novelty or SDK claim follows from this implementation.

## Complete native frames

S is ordinary hardware, G adaptive hardware, N previous 36, L persistent 46, W the earlier conditioned queue. P retains an incomplete prefix, M changes material choices, B tries a tile proposal and E combines their changes. Q is stricter. T and R extend B and E with a shared walk. O pays for chain assembly only. C uses gated chains, F forced lookups and A combines C with response changes. Suffixes are nominal directions per light. See the measurement contract below for additional controls.

Mean milliseconds (FPS) over two opposite orders, including the first draw. Battery endpoints throughout these new World clocks. Town uses 16 states, Kitchen eight and Sponza four. The table includes the older external four-state measurements in the last two rows.

| Route | Truck Town | Country Kitchen | Sponza |
|---|---|---|---|
| S16 | 38.70 (25.84) | 59.35 (16.85) | 62.91 (15.90) |
| N16 | 35.01 (28.57) | 52.20 (19.16) | 68.80 (14.54) |
| E16 | 39.88 (25.08) | 56.17 (17.80) | 72.52 (13.79) |
| S64 | 166.17 (6.02) | 264.06 (3.79) | 245.66 (4.07) |
| G64 | 126.40 (7.91) | 245.82 (4.07) | 247.97 (4.03) |
| N64 | 120.30 (8.31) | 178.89 (5.59) | 228.80 (4.37) |
| L64 | 119.50 (8.37) | 192.44 (5.20) | 247.44 (4.04) |
| W64 | 118.77 (8.42) | 185.08 (5.40) | 211.67 (4.72) |
| M64 | 116.14 (8.61) | 170.80 (5.85) | 224.16 (4.46) |
| P64 | 122.95 (8.13) | 179.50 (5.57) | 219.51 (4.56) |
| B64 | 126.88 (7.88) | 174.82 (5.72) | 224.27 (4.46) |
| E64 | 132.14 (7.57) | 161.58 (6.19) | 213.31 (4.69) |
| Q64 | 127.01 (7.87) | 178.07 (5.62) | 231.71 (4.32) |
| R64 | 168.61 (5.93) | 197.73 (5.06) | 274.95 (3.64) |
| T64 | 158.81 (6.30) | 196.90 (5.08) | 280.85 (3.56) |
| O64 | 117.08 (8.54) | 181.07 (5.52) | 225.67 (4.43) |
| C64 | 119.18 (8.39) | 162.47 (6.16) | 215.40 (4.64) |
| F64 | 124.21 (8.05) | 157.19 (6.36) | 227.30 (4.40) |
| A64 | 122.95 (8.13) | 166.85 (5.99) | 205.88 (4.86) |
| Godot 4.7.2 point | 8.31 (120.35) | 10.23 (97.78) | 9.18 (108.99) |
| Cycles 4.5.2 MetalRT 8 paths | 703.14 (1.42) | 960.02 (1.04) | 1414.66 (0.71) |

We reuse [external clocks](EXTERNAL_RAY.md) as context. Godot uses point sources and cube shadows. Cycles has different sampling, coverage and host/film accounting. Earlier AC results cannot price the operation on battery. No matched external ray rate follows. The same-renderer S and G controls are the conventional hardware comparisons. G can miss small dark features. W receives prepared support. Conditional sampling there is available to a conventional renderer given the same masks.

The [Town](policy_town.csv), [Kitchen](policy_second.csv) and [Sponza](policy_sponza.csv) tables include both order means, p50/p95/p99, GPU, CPU update, startup, allocation and source identity. Compare setup and residency separately. Across the following triples read N / M / C.

| Scene | Assembly ms | Metal MB | GPU ms | Completion p95 ms |
|---|---|---|---|---|
| Town | 51.67 / 52.66 / 93.22 | 149.50 / 149.52 / 150.86 | 119.86 / 115.69 / 118.71 | 139.98 / 135.78 / 132.16 |
| Kitchen | 2836.91 / 2809.30 / 6314.35 | 562.58 / 562.61 / 606.37 | 178.18 / 170.05 / 161.76 | 195.55 / 195.44 / 184.03 |
| Sponza | 431.37 / 429.45 / 907.79 | 456.80 / 456.84 / 467.29 | 227.90 / 223.22 / 214.42 | 261.87 / 245.05 / 247.55 |

## What the decisions remove

Instrumented direct requests on poses 0 and 6, Sponza 0 and 1. Millions unless marked. N, E, R and C counts include ordinary residual queries, conditioned support tests and additional proposals. Tiny segments can return without launching hardware. See [Town](policy_town_audit.csv), [Kitchen](policy_second_audit.csv) and [Sponza](policy_sponza_audit.csv).

| Diagnostic | Town | Kitchen | Sponza |
|---|---|---|---|
| Requests | 27.180 | 28.805 | 30.328 |
| N64 traversals | 1126.536 | 858.179 | 939.589 |
| E64 traversals | 1110.494 | 668.547 | 822.224 |
| R64 traversals | 998.710 | 630.039 | 794.628 |
| C64 traversals | 1096.987 | 669.983 | 798.187 |
| E tile proposals → admitted, count | 64,549 → 644 | 56,562 → 17,039 | 57,791 → 6,234 |
| E extra integrated clear / conditioned, count | 19 / 22,030 | 7,689,572 / 54,314 | 403,357 / 816,959 |
| E previous moments, clear / partial | 8.766 / 0.012 | 3.725 / 0.002 | 6.131 / 0.080 |
| E sampled clear / partial | 0.002 / 0.007 | 2.982 / 0.294 | 6.247 / 0.660 |
| E blocked / incomplete | 0.140 / 18.231 | 0.603 / 13.456 | 0.816 / 15.174 |
| E incomplete with bounded coefficient | 2.062 | 4.670 | 0.462 |
| R additional clear decisions | 109.879 | 19.621 | 27.212 |
| X64 individual omitted sites | 13.369 | 135.815 | 84.410 |
| H64 planar omitted sites | 13.384 | 182.580 | 89.734 |
| Y64 unrestricted omitted sites | 13.509 | 172.159 | 72.185 |
| C64 shape-aware omitted sites | 29.555 | 188.293 | 144.363 |
| F64 forced omitted sites | 32.144 | 203.205 | 158.258 |
| C included bent support | 29.155 | 26.684 | 132.298 |
| C compilation attempts | 9.478 | 9.615 | 9.338 |
| C empty masks after gates | 6.051 | 1.718 | 2.278 |
| C readers with a later bit set | 1.631 | 6.878 | 6.267 |

C counts actual eligible omitted sites and separately records overlap with prior darkness. Reader counts are scheduling diagnostics. They can include sites rejected by a later horizon check. Bent support overlaps other support. The raw X, planar H and bent C consumers use identical mask algebra. Y changes merge order and acceptance, holding the axial bound fixed.

In separate forced stage runs the following are GPU milliseconds. Read E / R / C. Residual-off retains classification and either proposals or two required sites, changing the remaining work and compiler scheduling. See [Town](policy_town_stages.csv), [Kitchen](policy_second_stages.csv) and [Sponza](policy_sponza_stages.csv).

| Scene | Discovery | Tile proposals | Shade + delivery | Residual-off shade |
|---|---|---|---|---|
| Town | 3.63 / 9.95 / 3.28 | 0.04 / 0.04 / 0.00 | 132.03 / 152.55 / 121.57 | 12.40 / 18.62 / 13.39 |
| Kitchen | 9.71 / 17.85 / 9.31 | 0.06 / 0.05 / 0.00 | 154.75 / 175.08 / 147.52 | 20.08 / 23.40 / 30.29 |
| Sponza | 6.28 / 13.96 / 6.34 | 0.05 / 0.04 / 0.00 | 197.46 / 250.34 / 216.84 | 66.58 / 68.79 / 66.32 |

## Accuracy

First native pair, display RGB RMS spatial / signed motion. Split is disagreement between independent halves. The Town and Kitchen protocol also tests late pairs, worst tiles, crops and named sites. Cycles and dense same-model targets are distinct.

| Route | Town vs Cycles | Kitchen vs Cycles | Town vs dense | Kitchen vs dense |
|---|---|---|---|---|
| S64 | 6.7309 / 8.3417 | 14.2280 / 13.4605 | 0.4334 / 0.6020 | 2.9512 / 3.8186 |
| G64 | 6.7302 / 8.3395 | 14.2288 / 13.4609 | 0.4600 / 0.6437 | 2.9520 / 3.8197 |
| N64 | 6.7305 / 8.3427 | 14.2263 / 13.4574 | 0.4295 / 0.5972 | 2.9459 / 3.8102 |
| M64 | 6.7305 / 8.3429 | 14.2263 / 13.4574 | 0.4293 / 0.5971 | 2.9458 / 3.8100 |
| E64 | 6.7305 / 8.3429 | 14.2263 / 13.4574 | 0.4293 / 0.5971 | 2.9458 / 3.8100 |
| R64 | 6.7305 / 8.3429 | 14.2263 / 13.4574 | 0.4293 / 0.5971 | 2.9458 / 3.8100 |
| C64 | 6.7305 / 8.3427 | 14.2263 / 13.4574 | 0.4295 / 0.5972 | 2.9459 / 3.8102 |
| A64 | 6.7305 / 8.3427 | 14.2263 / 13.4575 | 0.4295 / 0.5972 | 2.9458 / 3.8100 |
| split | 2.8152 / 2.1999 | 11.4237 / 10.2380 | 0.0959 / 0.1357 | 0.4047 / 0.5721 |

## Interpreting the controls

**Town.** C raises eligible omissions to 29.55 million from 13.37 million on individual triangles and 13.38 million on planar chains. Joining arbitrary neighbors yields only 13.51 million. Of the C total, 29.16 million involve a bent chain. This is a 2.21× reach increase over X and still only about 2.62% of N traversal count. Of 9.48 million actual candidate compilations, 1.73 million lose depth order and 6.05 million have empty masks after gates. A lookup closure on a single opaque region is rarely enough. F reaches 32.14 million sites but costs more than C. C versus N reverses by order and even the build-only O is cheaper. This fails to demonstrate an attributable complete timing advantage.

The tile pass itself costs only about .04 GPU ms. Just 644 of 64,549 extra hardware queries yield a tile certificate. E falls behind primarily in the reader. Even R, which consumes nearly 110 million extra certified clear decisions, spends 152.55 ms in shade versus 122.87 for N. The separate one- and two-proposal controls V and D cost 142.74 ms (7.01 FPS) and 141.72 ms (7.06 FPS). Earlier 33 costs 186.09 ms (5.37 FPS) with a different complete-mask rule. M is the lowest-cost measured 64-site choice in Town. It saves about 3.5% elapsed relative to N, at changed optical approximation and with overlapping uncertainty. Its 1.43× ratio against S includes earlier gains. E costs 13.8% more than M and R costs 45.2% more. None qualifies for a simultaneous advantage.

**Kitchen.** Both orders favor F and E over N. Relative to N the gains are 1.14× and 1.11×. Against G, a stronger conventional cost control here, F reaches 1.56×. The 1.68× ratio over S is cumulative. The gains cannot be attributed to bent chains alone. H costs 160.44 ms (6.23 FPS) against C at 162.47 ms (6.16). These compare planar and bent under the same gate. X costs 176.18 ms (5.68). F removes that gate. E has only 2.8% regret against F on elapsed cost, before quality and setup. Neither the extra R coverage nor combining both response and chain changes in A beats F.

The lifetime decision matters. F spends 6,314 ms on structure against N at 2,837 and E at 2,812. At these observed means F recovers the incremental assembly versus N on roughly frame 161. Including all pre-frame costs gives roughly 230 frames versus N and 1,140 versus E. Over 64 frames including startup, F costs 282.00 ms (3.55 FPS), N 225.99 (4.42), E 208.30 (4.80) and ordinary S 266.64 (3.75). At 3,600 frames F costs 159.41 ms (6.27), E 162.41 (6.16), N 179.73 (5.56). These assume one immutable topology for that lifetime. Rebuilding every edit can eliminate the gain. Cache state, power and uncertain small differences limit the precision of a crossover. Use expected reuse as an inexpensive necessary check on paying extra assembly.

**Sponza.** The combined A is 1.11× N and 1.19× S at different optical approximation. It beats C and W in both short orders. Relative to the cheaper W the gain is 1.03×. Charging launch costs over 64 states changes the lowest sampled cost to W at 221.93 ms (4.51 FPS), with A about 0.7% more expensive. The candidate C mask suppresses 144.36 million nominal sites versus 89.73 million planar H and 84.41 million raw X. F removes still more but costs more than C. R has 33.5% elapsed regret versus A. See the [independent checks](VISIBILITY_TRANSFER.md) for the separate image screen and local route labels. A lacks a complete Sponza physical comparison here. Count no matched-quality advantage.

The C, F and shared traversal audit variants recorded no contradictory nominal decisions on these two poses per scene. Count this as sampled consistency against the same hardware boolean predicate, including the measured overlap, direction generation and endpoint arithmetic. The independent algebra and line checks below test different inputs. Ordered ownership, continuum coverage and numerical robustness across devices remain unverified. The net change in recorded trace calls can differ from the omitted-site count. Extra sites may overlap earlier eliminations, policies can change the nominal rule, and different generated code can affect helper work and rounding. Compare the actual net counts for traversal attribution.

**Local accuracy fails to establish the objective.** In Town, N16 already meets the working physical ceiling, while a tighter same-model screen at 0.75 requires the tested 64-site choices. M64 is cheapest there. No tested choice passes the close physical ceiling. At the selected pose 1 point (1771,1105), N gives 0/0/0 and M 8/7/6 against CPU Cycles 39/51/15. At pose 5 (1866,1159), N gives 57/50/42 and C 55/49/41 against 26/23/19. The difference from the independent physical target exceeds the difference between implementations.

In Kitchen, the measured 64-site choices pass only the broad physical ceiling. At pose 7 (811,547), higher-sample CPU Cycles gives 35/31/24, halves 33/29/23 and 37/32/25. N and the chain-only variants give 43/38/29. E, M, P, B and R give 3/3/4, as do S and G. Peak error therefore grows from 8 to 32. The strict >32 veto does not fire. The local regression still fails the no-loss requirement. The earlier independent value 3/3/4 at (605,9) belongs to a different location. No individual new material choice or visibility proposal is needed to reproduce the failure. P has neither proposal nor material reduction. M has no new visibility classification.

The chain-only variants change 14 Town pixels versus N across six states, at most two codes, and 19 Kitchen pixels across five states, at most five codes. Equal peak sites and counts do not establish equal images. At the Kitchen chain peak, pose 1 (1651,96), F and C give 60/51/42 against N and CPU Cycles at 55/47/39, halves 53/46/38 and 56/48/40. Neither independent superiority nor exact arithmetic parity follows. Pronounced banding remains in the native Kitchen crops. Full-motion perception, independent convergence and corresponding external hardware-ray costs are still missing.

## Which change caused the Kitchen loss?

The [supplementary comparison](policy_second_forced.csv) isolates loop organization. Both lights enter M's ordinary unresolved hardware fallback at pose 7 (811,547). The diagnostic replaces only that unresolved return with distinct red and green sentinels. Both channels saturate. Separate per-light markers on M identify the ordinary branch for each light. The bounded coefficient, conditioned sampler and speculative blocker are unnecessary to reproduce the loss. Keep the split loop but disable all three changes and the pixel stays at 3/3/4. Remove only the return into the split loop, letting the previous combined loop handle these sites, and it returns to 43/38/29.

The two source loops use the same nominal sites, normal rejection and segment trims on this ordinary path. Different control flow changes the observed result. Markers themselves can affect compilation. This test does not identify the first differing bit in primary reconstruction, direction arithmetic or hardware traversal. Preserve the unsplit control. Next freeze launch values, trace the first disagreement in both compiled variants and replay ordered hits and contact trims against high precision. A local recovery cannot qualify a global fix. These sentinel runs contain no timings.

The [opt-in rejoin trial](policy_second_rejoin.csv) keeps both automatic material choices of M. Only incomplete support that actually uses the bounded coefficient remains in the split loop. Ordinary unresolved support returns to the previous loop. In five selected native Kitchen poses, r restores 43/38/29. At poses 6 and 7 it matches N throughout the surrounding 17 × 17 square. Across all five images, the maximum spatial discrepancy versus N drops from 40 to 9 codes. The peak signed difference of adjacent changes drops from 40 to 9 too. Still 387,075 pixel observations differ. The subsequent [independent peak check](VISIBILITY_CHECKS.md#independent-checks-of-two-maxima) at pose 1 (3367,1147) found r worse than N in both physical reference halves. The repeated eight-state r costs 175.91 ms (5.68 FPS) against 169.41 (5.90) for M, a 3.8% penalty. Neither this point repair nor agreement with N establishes general optical accuracy. This is an opt-in source transform. E, M and the earlier results are unchanged.

## What folds buy on Kitchen

Repeat with identical forced first-two lookup, pose order reversed between timing passes. Keep this postselected set separate from the main table. All three variants retain the two required sites and pay for the lookup table. A raw triangle may support later exclusions without any grouped geometry.

| Forced representation | Groups | Assembly ms | Metal MB | Mean ms (FPS) |
|---|---:|---:|---:|---:|
| x, raw | 1,443,289 | 2,899 | 707 | 166.51 (6.01) |
| h, planar | 1,179,420 | 7,327 | 685 | 172.84 (5.79) |
| F, folds allowed | 220,421 | 6,127 | 606 | 161.84 (6.18) |

F beats h in both orders by 1.068× on the pooled elapsed cost and reduces both import time and storage. Its 1.029× over raw x reverses by order. At these means it takes about 693 frames for F to recover its extra assembly over x, about 647 including measured pre-frame costs. The broader 1.14× gain against N in the main run includes advantages available without folds. This distinction matters for independent adoption.

Across poses 0, 1, 5, 6 and 7 all three forced outputs match every display code, including the known residual defect at (1651,96). For poses 0 and 6 the [supplementary audit](policy_second_forced_audit.csv) gives 151.69 million suppressed sites on raw x and 197.87 million on h, both with zero nominal contradictions. F gives 203.20 million on the main audit. Neither the increased coverage nor the faster timing establishes higher physical accuracy.

## Isolating response cost

In the separate [Town attribution run](policy_town_material.csv), i retains M's split residual loop without the new material substitutions, j enables only coefficient reduction, k only conditioned Warp32 and M both. The respective costs are 118.37 ms (8.45 FPS), 116.62 (8.57), 117.50 (8.51) and 117.26 (8.53). Order spreads overlap. These data support no robust attributable acceleration. The [M audit](policy_town_material_audit.csv) applies the extra clear shortcut 19 times and the incomplete coefficient 2.064 million times, with 22,030 conditioned launches. The same decisions in Kitchen apply 7.690 million, 4.732 million and 54,314 times. Treat both coefficient reduction and conditioning as changes of approximation. Neither can account for the full variation across compiled kernels.

## Reading the images

The optional Town and Kitchen plates show native crops at the same scale and exposure as earlier work. Read these as diagnostics. Rough bands and missing narrow contributions shared with the nominal hardware image are limitations of that rule. A pixel changing against N does not by itself identify either a visibility error or an improvement. The independent witnesses above are more discriminating. These stills cannot certify appearance in motion.

## What to keep

Keep the opt-ins for evaluation. Retain 36, the ordinary hardware controls and the previously strongest conditioned choices. No default or SDK change qualifies. A practical packaging decision can begin with **expected lifetime versus additional assembly**, then charge a sparse count of reused future sites per actual lookup in work already scheduled. Track the exposure of expensive residual segments as well as counts. Prefer the ordinary path when there is little reuse. The measured coverage split between Town and Kitchen motivates this signal. A selector trained on those packet names would supply no evidence. Calibration, overhead, invalidation and a test on independent workloads remain open. Cache static indexing and group membership across rebinding only while coincident vertices, membership and motion constraints still hold. Rebuild on topology, opacity or grouping changes. Current clocks already charge rebinding of translated geometry, light, camera and tint. They cannot price arbitrary deformation.

The chain needs a stable hardware identity and finite-segment semantics. It can be useful without a complete aperture. A blocked certificate alone is mathematically inadequate for nearest-hit ownership, positive illumination or recovering an opening with no nominal site. The economic result for the present implementation is mixed. Several controls remove more traversals and run slower. This indicates insufficient execution efficiency, especially where uncertain lookups produce empty masks. It establishes no fundamental lower bound. Test import reuse and a lower-cost first-contact record with the same order and precision controls. Broad equivalence, portability, superiority to external ray implementations and commercial originality remain inconclusive. Repeat with complete dynamic changes, independent reference uncertainty, close edges, shifted sites, held-out workloads, hidden and secondary consumers and a live adapter. Preserve the outstanding physical and perceptual criteria.

## Measurement contract and replay

Use the public [World environment](../benchmark/README.md) and [external packet dependencies](EXTERNAL_RAY.md#reproduction) on a ray-capable Mac. From `world/strategy`, set `out` to a writable directory for aggregates and selected crops. Set `BLENDER` to Blender 4.5.2. The external runner can reuse the public Sponza import via `--packet` or reconstruct it. The private reserve has no role.

All complete clocks cover native 3840 × 2160 serial offscreen completion on the M5 Pro. The denominator begins with frame zero and ends at the final completion, including host gaps. Use reciprocal mean for FPS. Separate pre-frame startup, CPU structural compilation, dynamic update, GPU service, peak sampled Metal and process RSS. Memory measures can overlap. Shader cache state is uncontrolled. Two orders expose spread, without confidence intervals or presentation claims. The public direct tracks change geometry translations, camera, two finite lights and material tint. Adaptations include opaque surfaces even on former Sponza cutouts. Disable return, reflection and glass. Include residual hardware, failed compilation, delivery and all per-frame rebuilds. No extrapolation to translucent, indirect, nearest-hit or gameplay equivalence.

S uses ordinary hardware spiral, G the positive-pilot adaptive hardware control, N previous 36 and L persistent 46. W adds [Warp32](COLLECTIVE.md#the-strongest-ordinary-competitor-changes-the-interpretation) to eligible 36 jobs through the previous full queue with a 524,288-job capacity. P uses incomplete prefix, M response alone, B tile visibility, V and D SIMD one or two proposals. D also selects response. T combines B with the shell walk. The letters here apply only to this study. Counts after the letter are nominal directions per light. Z uses historical 33, whose complete-mask estimator differs. X uses individual triangles, H only planar joins and Y an unrestricted merge heuristic. O builds the C structures but does no extra consumer work. Compare C to F for runtime selection cost and to H and X to isolate the value of grouping.

For independent references retain [the prior moving protocol](COLLECTIVE_PROTOCOL.md). Regenerate selected comparisons because aggregate differences cannot score a new image. Check split uncertainty and paired model and physical tolerances, individual held sites and selected worst differences. The paired model, independent reference and ordinary perception are distinct tests. Unmeasured or noisy evidence cannot establish equivalent appearance. Preserve prior adaptive, importance and temporal caveats.

The separate stage runs force GPU completions, use states 1 through 7 or 1 through 3 after dropping state zero and perturb scheduling. Discovery includes the current box and angular law. Proposal is an almost empty command when disabled. WithoutResidual replaces unresolved material and traces with a value depending on the decision or mask. This changes code generation. The difference estimates where time goes and cannot predict a speedup. Instrumented variants separately count admissions, recompiles and ordinary traversal. Compare every newly omitted nominal shadow opportunity in those variants with an unshortened hardware test using the same trimmed endpoint. The audit includes whole-shadow decisions. Its extra replay traffic does not enter the paid clocks. Counts can differ from optimized execution through helper lanes, floating arithmetic or scheduling. A chain bit can overlap prior darkness. Count this separately. Never infer higher accuracy from lower ray counts.

The independent double checks in `policy_checks.py` find 4,931,098 certified sites out of 8,332,237 individually positive half-space tests across 262,144 planes, without a false positive. The separate line test verifies all 206,768 admitted lines by individual triangle intersections, including 94,889 negative-winding certificates. These are algebra checks.

The isolated World correctness fixture forces unresolved support on eight moving states at each of 0°, 45° and 90°. It includes a folded ring with an opening, reversed faces, repeated seam positions, a disconnected overlapping flap, a degenerate face and near-trim geometry. Compare the compiled result with ordinary 64-site hardware on the same synthetic packet. The shape-aware version omitted 10,955,504 / 10,934,655 / 10,935,291 eligible segments. Every omitted segment replayed blocked. All displayed pixels matched on these tested states. The initial unrestricted build omitted 86,580 / 200,030 / zero, including a failure to exercise any exclusions at 90°. The revised build changes both assembly and axial bounds. The paired Y control isolates the grouping change on public scenes. The fixture checks consistency against a discrete rule, which can still miss light in a narrow opening. The presence of a difficult case does not prove its every tie or trim endpoint was exercised.

Run the following from this directory with the Python environment used by World. Each script creates disposable builds and clears scratch. The diagnostic plates show selected 1:1 static crops. Supply `--plate` for the postselected higher-sample CPU checks. Use fresh output filenames if local source differs. The review helper reads the shipped compact tables beside it.

```sh
python3 -B policy_checks.py
python3 -B policy.py check town --modes 'N64 C64'
for s in town second sponza; do
  clock='S16 N16 E16 S64 G64 N64 L64 W64 P64 M64 B64 E64 Q64 V64 R64 T64 X64 H64 Y64 O64 F64 C64 A64'
  image='S16 N16 E16 S64 G64 N64 W64 P64 M64 B64 E64 Q64 V64 R64 T64 X64 H64 Y64 F64 C64 A64'
  audit='N64 E64 R64 X64 H64 Y64 F64 C64 A64 V64'
  stages='N64 E64 R64 C64'
  if [ "$s" = town ]; then
    clock="$clock Z64 D64"
    image="$image Z64 D64"
    audit="$audit D64"
  fi
  if [ "$s" = sponza ]; then image=''; fi
  python3 -B policy.py time "$s" --walk shell --table "$out/policy_$s.csv" \
    --plate "$out/policy-$s.png" --modes "$clock" --also-images "$image" \
    --also-audit "$audit" --also-stages "$stages"
done
python3 -B policy.py time second --modes 'x64 h64 F64' --contact --pair F64 h64 \
  --also-audit 'x64 h64 M64' --table "$out/policy_second_forced.csv"
python3 -B policy.py time second --modes '' --pair F64 x64 --table "$out/policy_second_forced.csv"
python3 -B policy.py time second --modes 'M64 r64' --pair N64 r64 M64 \
  --table "$out/policy_second_rejoin.csv"
python3 -B policy.py time town --modes 'i64 j64 k64 M64' --also-audit M64 \
  --table "$out/policy_town_material.csv"
python3 -B policy.py still second --modes F64 --pose 6 --plate "$out/new-image.png"
python3 -B policy_review.py
```

The empty mode list adds only the image comparison. The replay now reports neighborhood and motion differences for the planar pair as well. The original planar aggregate stored only changed count and peak. Its zero pixel changes imply zero difference of changes on those images. Keep modes with case-only directory differences in separate commands on the default Mac filesystem. No raw captures are needed between commands.

The active engine fingerprint starts with `4c11174a`. The runner also checks each derived source fingerprint before extending an existing table. C and its ablations are disposable transforms of this same native renderer. They require the 64-site spiral. They are deliberately absent from the SDK and default selector. `persistent.prior_policy(path)` restores the earlier `55245898` source on a disposable copy. Rebuild the host afterward.
