# What each renderer still needs

The [external roster](../benchmark/roster.csv) still has no joint win. A faster frame can help the cumulative objective even when a local motion error prevents credit. Preserve the [full accuracy comparison](FRONTIER.md) independently. None of the times here establishes portability, novelty or equivalence across that frontier.

## Gaps on independent inputs

Apple M5 Pro, macOS 26.4, native 3840 × 2160. Times are mean ms (FPS). Ratios divide Godot by World time. At external cost E and World cost A the signed time gaps are A − E/3 and A − E/5. Positive means how many milliseconds the combined renderer must still save at that external price. Improving accuracy can change both prices. Recompute across matched tiers before claiming an advantage.

| Input and Aspect route | Previous Aspect | Current Aspect | Godot | Ratio | Budgets 3× / 5× | Gaps 3× / 5× |
|---|---:|---:|---:|---:|---:|---:|
| Truck Town O1 | 1.435 (697) | 1.294 (773) | 3.575 (280) | 2.76× | 1.192 / 0.715 | 0.102 / 0.579 |
| Grey & White O1 | 2.211 (452) | 1.942 (515) | 4.496 (222) | 2.32× | 1.499 / 0.899 | 0.443 / 1.042 |
| Country Kitchen O1 | 3.572 (280) | 3.360 (298) | 5.614 (178) | 1.67× | 1.871 / 1.123 | 1.489 / 2.237 |
| First Gems native | 29.131 (34.3) | 3.695 (270.7) | 3.320 (301.2) | 0.90× | 1.107 / 0.664 | 2.588 / 3.031 |
| [I Am Good](NOVEL.md) compatibility after first | 14.830 (67.43) | 15.411 (64.89) | 5.241 (190.79) | 0.34× | 1.747 / 1.048 | 13.664 / 14.363 |
| Same including first | 30.995 (32.26) | 32.522 (30.75) | 5.301 (188.65) | 0.16× | 1.767 / 1.060 | 30.755 / 31.462 |

Packet previous means paired World default. O1 is the practical control. These use 512² shadow faces, older [Godot Fast clocks](../benchmark/BASELINES.md) and [Town Fast](town.csv) with different lighting, sync, shadows, ambient and secondary effects. Faster earlier alternatives include Town small 1.230 (813), Grey 1.8304 (546), Kitchen 3.2099 (312), with other settings and runs. The [Town paired control](CALIBRATION.md) previously measured 1.269 (788) for the same O1 setting. Inter-run differences alone cannot establish a regression. The game rows use prior published and latest adapter measurements rather than this packet build.

The first three rows are adapted public packets, 64 states each including two inspected adjacent pairs. The remaining rows cover two live game replays with their own host clocks and different authored effects. Never pool their times. All exclude presentation. The games use the no-swap host completion checkpoint with HUD and simulation. Neither game runs the packet experiment below.

* **Grey & White.** Against Cycles, earlier O1 / Godot Fast smooth RGB and signed change RMS were 15.18,12.47 / 24.50,15.43. Independent halves disagree by 5.97,5.77. Test hidden bounce visibility and glass at local moving boundaries. Keep broad average gains while removing missed return.
* **Country Kitchen.** Corresponding errors 16.98,14.82 / 35.61,16.73 with split disagreement 8.27,7.25. Continue through invalid nearest contacts and fix reflected ownership. Compare with the [ordered replay and independent failures](../compiler/SELECTIVE.md). Both interiors need converged dynamic physical samples and normal-view tests. Treat [earlier scores](../compiler/OPTICAL_RESULTS.md) as historical without exact input and RGB identity.
* **Truck Town.** Against the same earlier noisy Cycles draws, O1 beats Fast on smooth spatial RMS 8.41 vs 15.82 (split disagreement 2.15) and mean FLIP .104 vs .205. Worst local change at a cut loses by 8.59 codes (47.26 vs 38.67). Improve first-bounce support on actual road receivers and moving shadow edges. No current path meets all opposing error limits.
* **[First Gems](../adapters/comparison/README.md).** Earlier copying cost 29.131 (34.3) versus native exchange 3.695 (270.7), a cumulative 7.88× integration improvement with the same checked RGB. Original Godot still wins by 1.11×. On one independent pair Aspect scores 7.03,5.69 vs original 9.46,7.84 (split 3.15,2.68), yet loses a tile 9.94 vs 3.66. Investigate marble boundaries, live GPU work and redundant waits. The measured 1.157 ms outside translation and bridge already exceeds the 3× budget.
* **[I Am Good](../adapters/games/README.md).** Keep compatibility as the speed and appearance control. Use the [new compatibility comparison](NOVEL.md) above. Including the first draw it loses by 6.13×. Earlier compatibility took 14.830 (67.43) after startup vs original 5.512 (181.44). On that earlier build the optional return path costs 15.422 (64.84) after initialization, 2.80× slower than Godot. Against a physical bulb-shell interpretation, compatibility / return / original flashlight RMS are 26.15 / 27.93 / 31.76 (split 10.78). Direct shadows improve to 16.40 but remove authored light, hurt some motion and cost 16.306 (61.33). Measure dirty host updates instead of full polling (3.44 ms translation), shared resources, calibrated finite lights and visible return. Including the initial draw across 296 game states changes the earlier compatibility clock to 30.995 (32.26) vs Godot 5.565 (179.69), a 5.57× loss. Preserve both clocks.

No matched World and Godot timing exists for [Classroom](STRESS.md). It is an eligibility screen outside the roster. Preserve separate external fidelity and adapter tests. Retired internally built triangle scenes and private unseen inputs contribute no evidence here.

## Combining partial evaluation and empty donor removal

The six diffuse return fields share a donor list rebuilt after each edit. A finite black flux contributes zero everywhere, regardless of receiver or normal. In [World](../engine/world.metal) compare two implementations of that same simplification. Each preserves surviving accumulation order and leaves all visibility discovery and final reads intact. Neither repairs the missing second-segment visibility of this estimator. No threshold removes dim nonzero flux.

* Branch (`--skip-dark`) tests all three channels inside the loop. Each SIMD group visits the same donor, so every lane agrees. Every receiver still scans every donor.
* Pack (`--pack-dark`) puts a stable prefix scan before transfer. One SIMD group reads batches, ranks nonblack entries and moves them left in place, with device barriers around writes. No later batch can be overwritten. The first unused rho.w holds the exact surviving count, at most 3,072. Zero count leaves six zero RGB sums. The next collect replaces the entire active prefix. The extra dispatch, barriers, live shader and worst-case serial batches count against savings. Ordinary transfer alone owns the list here. Unsupported consumers that use rho, donor indices or extra visibility keep their original paths.

For N inputs, K survivors and R=32³ nodes, both remove R(N−K) logical distance and six-direction updates. Branch still issues RN tests. Pack tests N and visits RK records after collection. Generalization requires a stable scan, finite values under target arithmetic, ordered buffer visibility and sufficient list lifetime. Preserve exact zero classification across backends including underflow behavior. Stable compaction and dead-term removal are conventional. Independent value would come from measured net benefit in another high-reuse consumer, accounting for discovery, synchronization and fallback.

## Native ablation

The two ways to exploit exact zeros are **inconclusive** as incremental optimizations. Keep both off by default. O1 beat default in all 18 paired comparisons. Neither extra method consistently improved O1. Their nominal best additions, packing Grey (1.018×) and branching Kitchen (1.005×), have paired ranges crossing one. A combined speedup over default cannot be attributed to each operation separately.

| World setting | Town ms (FPS) | Grey ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|---:|
| Default | 1.435 (697) | 2.211 (452) | 3.572 (280) |
| Branch | 1.400 (714) | 2.107 (475) | 3.603 (278) |
| Pack | 1.390 (719) | 2.107 (475) | 3.631 (275) |
| O1 | 1.294 (773) | 1.942 (515) | 3.360 (298) |
| O1 + branch | 1.301 (769) | 1.958 (511) | 3.344 (299) |
| O1 + pack | 1.318 (759) | 1.907 (524) | 3.377 (296) |

Across six rounds of six settings, the ordering balances position and immediate predecessor within rounds. Each setting spans 384 completions per packet, serial offscreen from first update through last wait including gaps. Geometry offsets, lights, tint and camera change at all 63 transitions per traversal. No reconstruction or reuse of past frames. Apple M5 Pro on AC at all timing endpoints. Build digest starts `cefecbd092c8cfd2`. Exclude setup, display, input latency and captures. Driver caches are uncontrolled.

* Ratios versus O1 for branch (O1 time / combined time), Town / Grey / Kitchen, were 0.994× [0.833,1.084], 0.992× [0.884,1.092], 1.005× [0.982,1.053]. Pack yielded 0.981× [0.833,1.039], 1.018× [0.991,1.039], 0.995× [0.960,1.025]. Ranges are six paired observations. Observed combined cost minus the sum of isolated changes applied to default was +.042 / +.121 / −.047 ms branch, +.069 / +.070 / −.041 pack. These residuals include noise.
* Mean whole GPU service was .953 / 1.581 / 2.917 ms O1, .989 / 1.581 / 2.891 branch with O1 and .985 / 1.546 / 2.913 pack with O1. O1 p95/p99 completed intervals were 1.78/11.23, 2.17/21.69 and 3.70/24.33 ms. With packing they were 1.77/11.34, 2.15/22.20 and 3.68/24.59. Peak RSS / sampled Metal were about 53/109, 74/143 and 161/336 MB across routes. These counters can overlap.
* Charging launch through first plus 63 remaining intervals, O1 cost 2.364 (423) / 3.388 (295) / 6.148 (163), versus packed O1 3.187 (314) / 3.313 (302) / 6.188 (162). This distinct internal lifetime clock lacks the same Godot start boundary. Never infer a component win from launch order.
* Three separate forced-wait stage runs, poses 1–63, gave median return GPU means O1 / branch with O1 / pack with O1 of .120/.146/.112 ms Town, .100/.155/.135 Grey and .102/.117/.104 Kitchen. These altered clocks include donor discovery. Town packing overlapped O1 (.112–.128 vs .094–.121). No independent component advantage established.
* Untimed **ordered** diagnostic readback found 4,085 / 572 / 190 black donors out of 12,288 each (33.2%, 4.7%, 1.5%). Multiplying by 32³ removes 133.9 / 18.7 / 6.2 million inner contributions per traversal relative to that estimator. Packed counts and ordered position, normal and flux digests matched the CPU-filtered list on every pose. Town also passed blackout, one active channel and reactivation. This uses shared diagnostic storage. Ordinary timed first hits may differ. Missing transport and nonblack occluded donors remain unresolved.
* A separate temporary reader hashed every complete native BGRA store. With [ordered landings](../compiler/ORDERED.md) throughout, all 192 frames matched O1 for each extra method. This implies identical adjacent display changes in those comparisons. Ordinary landings matched except Kitchen frame 62 on both. New ordinary replays differed by one RGB pixel, peak 42 codes. Three independent repeats through frame 62 found the known (617,1143) switch between (97,115,108) and (58,73,72) even within O1 and within the branch path. A comparison changed in either direction. Keep this correctness failure open. Ordered agreement cannot establish true ownership.
* Four-pose O1 RGB digest prefixes using the [calibration convention](CALIBRATION.md#reproduction), ordinary / ordered, were Town `d8065151ffdfbe5c` / same, Grey `494819368f1d8c10` / `c491f01452578a4d`, Kitchen `b9e07cc33405aaf4` / `1919be7cbc747b9d`. Town ordinary therefore matches the corresponding physical-screen inputs and its measured tradeoff applies here. The interiors lack that verified link. Refresh their reference comparisons. Branch and pack without O1 received timings only. Full convergence, precise physical order, motion beyond the replay, perceptual equivalence and portability remain unverified.

The measured economics depend on sparse support, list size, fixed dispatch costs and arithmetic scheduling. No unavoidable cost excludes this family. A useful next implementation test would fuse occupancy reporting into collection, use a denser external many-light workload, and compare a compact path against ordinary transfer and inline branching including update costs. Verify that an automatic selector pays for classification. In parallel prioritize dirty host updates and resolution of local physical defects above. Keep default behavior, source precision and the ordinary fallback available.

## Reproduce

Use [World dependencies](../benchmark/README.md), public packets, Apple build tools and Python with NumPy and Pillow. Run on an idle Metal Mac. The [script](integrated.py) builds a disposable player, checks motion and input hashes, reports aggregate measurements and automatically removes its temporary outputs. The image check stores SHA-256 hashes and temporary selected native images. The contact command repeats the Kitchen prefix test, whose outcome varies across launches. From the repository root run

```sh
python3 -B world/strategy/integrated.py time
python3 -B world/strategy/integrated.py census
python3 -B world/strategy/integrated.py images
python3 -B world/strategy/integrated.py contact
```

Use [Godot packet settings](../../benchmarks/aspect-world/third-party/RESULTS.md), [Town](HARDWARE.md) and the game-specific instructions above to refresh external comparisons if inputs or hardware change. Rates here reuse compatible measurements. The game and external constants in the script are historical context. Review hardware, OS, motion, software, power and capture clocks on any repeat.
