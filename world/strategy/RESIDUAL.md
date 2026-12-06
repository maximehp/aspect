# What an unresolved visibility test can still tell its readers

[Compiler and evaluator](../engine/beams.metal) · [GPU scheduling](../engine/beams.h) · [donor consumption](../engine/world.metal) · [replay](../benchmark/residual.py)

## Two different inherited constraints

* **Span → prefix.** The [projected compiler](../compiler/BEAMS.md) bounds the reciprocal axial depth of every potential contact from above, including masked carriers. Bilinear interpolation of corner maxima bounds each affine plane throughout the cell. At actual direction d with major component magnitude m after normalization and upper bound U, the interval before 1/(mU) is empty. Pass a padded lower endpoint to ordinary hardware traversal when neither clearance nor blockage was decided. Preserve origin, direction, upper endpoint, every possible later owner and level-zero alpha checks. Construction and table are unchanged.
* **Witness → partial.** A single [hardware nomination](EXPLOIT.md) cannot prove clearance or identify the winning material. It can still prove blockage for part of a cell. Retain three affine half-space tests and the reciprocal depth plane even when some corners miss. Test the actual direction with margins. An opaque hit strictly before the receiver suffices for binary blockage regardless of earlier owners. Whole coverage uses only the first vector. Masked nominees, uncertain edges, shallow depth and unsupported directions keep the full search. This version requires the nominee beyond the donor near plane. That loses some very near binary witnesses. Four float4s per cell replace one float.
* **Diffuse return.** Each lamp also launches 96 closest-owner queries whose flux drives the six diffuse fields in the actual frame. The launch is offset and rounded. Verify that both the offset direction and forward direction stay strictly in one convex cell. Use the largest of its four upper bounds to trim the start, or the whole opaque witness minimum to trim the end when the hit must be beyond launch. Keep exhaustive ordered traversal inside that interval, including competing equal-depth contacts and rejected masks. A partial binary witness alone cannot choose a donor. No bounds transfer between distinct lamp origins or arbitrary reflected directions. Reflected landings consume the same lamp constraints on their subsequent direct segments.

The geometric arguments apply to real coordinates. Float guards are empirical and the [underlying contact limitations](../compiler/SELECTIVE.md) remain. The implementation handles flat packets with translated groups, opaque surfaces and alpha tests. Glass blocks these particular shadow rays. It neither proves exact physical first contact nor repairs interpolation across occlusion. The optional flags leave default rendering unchanged.

## Reproduce

Use the [benchmark prerequisites](../benchmark/README.md), the pinned Godot 4.7.2 executable in GODOT, Blender 4.5.2 and an idle Metal Mac. From the project root run `python3 -B world/benchmark/residual.py`. Use `--actions` and `--rooms` to repeat subsets. Logs, downloaded source and output images use disposable directories. The default runs all 64 dynamic states. The following commands match this study’s main measurements, including its shorter diagnostic subset on expensive foliage. The exact stages ran separately with one frozen build and one downloaded source bundle. An independent clean replay remains open.

```sh
cd world/benchmark
python3 -B residual.py --rooms first --actions external
python3 -B residual.py --rooms town_view second --actions fixture external time audit images batch
python3 -B residual.py --rooms sponza --actions external time physical
python3 -B residual.py --rooms sponza --actions audit images batch attribute service --sample
```

The sample replays states 0, 1, 31, 32, 33, 47, 48 and 63. To export one JPEG of actual Sponza comparisons pass `--plate /absolute/new.jpg` to the physical action. It contains reduced overviews and native centre crops at ordinary exposure. Exact metrics precede JPEG conversion.

New public development input [Khronos Sponza at the pinned revision](https://github.com/KhronosGroup/glTF-Sample-Assets/tree/e124e8d8d7330a5372bc2b4d00d39a4a9d7997ea/Models/Sponza) includes Crytek geometry and Alexandre Pestana textures. Review upstream licensing before redistribution. No third-party assets ship here. Keep the 262,267 triangles and 25 materials, adapting to two-sided World shading, reconstructed tangents and common filtering. Add four independently varying point lights, tint, translation of masked draws and a camera moving between a plant close-up and wider courtyard. This is authored geometry with a benchmark trajectory. Compare also Truck Town (30,477 triangles) and Country Kitchen (1,443,509), each with two lights. These stress different scene properties. They do not isolate triangle count alone.

Of 34,940 Sponza masked triangles, candidate layers along a 320 × 180 diagnostic direction grid reach 8 at p95 and 15 maximum at pose 0. About 40% of directions meet at least one. Pose 32 has 4 at p95, 21 maximum and 15% support. This counts projected carriers beyond the near plane before alpha, opaque occlusion or deduplication. It demonstrates local overlap. A large forest with animated individual leaves remains untested.

## Clocks and controls

Native 3840 × 2160, 64 dynamic states. Two whole traversals in reverse configuration order. Include update, first draw, gaps and serial completion. Exclude startup, offline preparation, presentation and input latency. Split GPU intervals force waits and exclude pose zero. Preparation includes acceleration updates. Compare ray, span, prefix, witness and partial with the same O1 shading and ordered landings. All cell routes use 32 × 32 per lamp face. The hardware control uses native any-hit with a second unrestricted candidate query when alpha rejects the proposed blocker. Single tests direct candidate traversal on the masked scene. O1 maps and Godot Forward+ Fast differ in visibility, materials, indirect and host completion. Their rates supply external context only.

The separate operation test times one GPU batch of 1,048,576 binary segments from current lamps to actual mesh-domain positions, including hidden surfaces. Groups of 32 share a lamp and triangle and sample a short chord. A fixed bijection scrambles execution and the corresponding record reads and output stores. Both orders answer the same requests. Charge record reads, classification, all residual traversal, alpha and answer stores. Exclude endpoint generation, CPU hashing, submission and preparation from that GPU interval. Report the additional preparation separately before any adoption claim. These requests sample draws, without camera or alpha importance weighting. They measure coherence sensitivity including memory order. They cannot be multiplied by pixel counts to predict frame time.

## External controls

Godot 4.7.2 Forward+ Fast Metal, player c4bdda1379a904f7, Apple M5 Pro macOS 26.4. Two fresh 0–63 rate traversals per packet, battery at every external endpoint. Means cover first update through last synchronous completion. Use [external settings](../../benchmarks/aspect-world/third-party/RESULTS.md) and `--actions external --rooms town_view first second sponza`. Compare power separately. First is the Grey & White control for [O2](BOUNDS.md).

| Packet | Input hash prefix | Two means, ms | Pooled ms (FPS) |
|---|---|---:|---:|
| Town | bfeb50a63 | 3.608, 3.568 | 3.588 (278.7) |
| Grey | 723a5f7db | 4.407, 4.412 | 4.410 (226.8) |
| Kitchen | 33ecc1ca3 | 5.634, 5.677 | 5.655 (176.8) |
| Sponza | a5de459be | 6.741, 6.635 | 6.688 (149.5) |

Earlier matching AC Godot Fast on Town and Kitchen was 3.575 ms (279.7 FPS) and 5.614 ms (178.1). Earlier AC World ordinary O1 in [combined ablations](INTEGRATED.md) was 1.294 ms (773 FPS) and 3.360 ms (298). Smaller or altered settings reached 1.230 (813) and 3.210 (312). The [previous classifier study](EXPLOIT.md) compared span and witness up to side 128. Its 40–72× preparation result belongs to the previous cycle. Here the matched side-32 controls are rerun alongside both new implementations. Sponza has no earlier matched Aspect release.

## Complete frame results this cycle

Build 695908b5da14e650. Discard mixed-power initial Town and Kitchen timing series. Both full repeats and split diagnostics below used battery at every endpoint. Means below give ms (FPS), followed by individual 64-frame means. Later source changes on other tracks require a fresh combined replay.

| Route | Town | Two means ms | Kitchen | Two means ms |
|---|---:|---:|---:|---:|
| Native binary | 5.354 (186.8) | 5.527, 5.182 | 11.432 (87.5) | 11.389, 11.475 |
| Prior span | 6.048 (165.3) | 6.080, 6.016 | 13.677 (73.1) | 13.528, 13.827 |
| Span with prefix | 5.994 (166.8) | 5.990, 5.998 | 13.488 (74.1) | 13.492, 13.484 |
| Prior witness | 5.409 (184.9) | 5.423, 5.396 | 12.215 (81.9) | 12.869, 11.561 |
| Partial witness | 5.367 (186.3) | 5.333, 5.401 | 12.348 (81.0) | 13.047, 11.649 |
| Practical O1 map | 1.285 (778.4) | 1.304, 1.266 | 3.326 (300.6) | 3.318, 3.335 |

O1 maps run 2.79× and 1.70× faster than Fast under their different optics. Godot is 1.50× and 2.18× faster than partial. At matching hard visibility neither inherited path beats native on the pooled mean. Compared with the corresponding previous compiler, prefix takes 0.9% / 1.4% less complete time. Partial takes 0.8% less / 1.1% more. Town repeat spread exceeds the partial vs native difference. P95 / p99 complete intervals were 5.43 / 28.36 and 14.14 / 44.66 ms for partial, versus 5.65 / 26.66 and 12.39 / 40.92 for native.

Town GPU preparation in route order through partial was .061 / .613 / .612 / .081 / .080 ms. Kitchen was .063 / 2.519 / 2.511 / .090 / .097. Thus adopting prefix or partial changes little about preparation. For noisy physical context the previous hard / Fast smooth RGB RMS was 8.32 / 15.82 Town and 16.82 / 35.61 Kitchen. Town hard lost the worst cut-change tile 47.13 vs 38.67. See [prior caveats](EXPLOIT.md#external-checks-and-history). The current matching-ray checks below neither establish cross-release identity nor close convergence, leakage or contact-order defects.

### Sponza complete frames

Battery at every **whole** timing endpoint, 128 completions per route. P95 and p99 include first draw. Split rows use one other pass. B indicates battery, A AC. Discard the witness split because power changed during it. Memory is sampled Metal allocation / process peak RSS in decimal MB and may overlap.

| Route | Whole ms (FPS) | Two means ms | p95 / p99 ms | Split prep / return / camera ms | MB |
|---|---:|---:|---:|---:|---:|
| Native binary | 203.102 (4.92) | 189.42, 216.78 | 251.1 / 266.3 | B .064 / .259 / 198.58 | 482 / 332 |
| Single candidate walk | 206.928 (4.83) | 188.53, 225.33 | 264.3 / 271.3 | A .062 / .253 / 181.36 | 482 / 333 |
| Prior span | 208.563 (4.79) | 214.25, 202.87 | 248.4 / 253.7 | B 2.552 / .260 / 182.31 | 482 / 333 |
| Span with prefix | 224.973 (4.44) | 228.44, 221.50 | 262.5 / 281.8 | B 2.488 / .256 / 181.02 | 482 / 333 |
| Prior witness | 202.900 (4.93) | 205.52, 200.28 | 253.9 / 267.5 | discarded | 482 / 333 |
| Partial witness | 221.223 (4.52) | 202.52, 239.93 | 275.6 / 288.1 | A .095 / .253 / 193.52 | 483 / 333 |
| Practical O1 map | 48.600 (20.58) | 48.80, 48.40 | 64.6 / 66.8 | A .554 / .213 / 37.53 | 507 / 332 |

Godot Fast runs 7.27× faster than O1 and 33.08× faster than partial under different optics. Prefix and partial cost 7.9% and 9.0% more than the preceding implementations on pooled means. Run variability is large, particularly on partial. The camera dominates even the mapped control. Mean native ray GPU service in the first close interval (1–31), wide (32–47) and second close interval (48–63) was 199 / 160 / 197 ms in the first round, 218 / 185 / 245 in the second. O1 maps were 43 / 44 / 62 then 47 / 40 / 58. Camera changes also change the visible materials, so these are workload observations, not isolated foliage costs.

## What buys an image difference?

Eight selected Sponza states, two reversed orders, same battery endpoints. Table includes first update and completion. GPU excludes the first of each sequence in this diagnostic. Each row changes one or more semantics. Disabling reflections also drops all their subsequent shadow and shading work. Ordinary and ordered differ in contact policy and traversal. Keep rates separate from complete 64-state evidence.

| Direct shadows | Reflection policy | Whole ms (FPS) | GPU ms |
|---|---|---:|---:|
| Hard | Ordered | 229.990 (4.35) | 231.08 |
| Hard | Ordinary | 124.584 (8.03) | 120.72 |
| Hard | Off, donors ordered | 37.461 (26.69) | 34.62 |
| Maps | Ordered | 109.523 (9.13) | 107.26 |
| Maps | Ordinary O1 | 46.725 (21.40) | 43.63 |
| Maps | Off, donors ordered | 8.637 (115.83) | 5.38 |

Godot Fast on the same eight poses averaged 9.493 ms (105.3 FPS), from 10.166 and 8.819 ms. The two battery runs selected the original pose IDs. The script can equivalently renumber their frames. Fast is 4.92× faster than the O1 subset with different optics. The eight-state timing gives first use more weight than full traversals.

**Reflections and their descendants deserve direct attention.** Removing them saves about 192.5 ms with ordered hard shadows and 100.9 ms with ordered maps here. Faster ordinary contacts also move the result materially. The savings overlap. A cheap lamp classification alone leaves expensive secondary search and material work. These interventions establish potential cost, not a matched improvement.

## Independent optical check

The pinned Cycles adapter uses the packet camera and four moving point sources, including masked leaf geometry. It flips the normal map Y channel with the UV change and uses the same authored alpha threshold. World shadow and donor tests use level zero. Godot uses filtered discard. Cycles uses transparent-through-mask paths with its own filtering and box pixel sampling. Tangent reconstruction, material models, visibility bias, diffuse redistribution, reflections, environment and display approximations also differ. The reference uses six bounce limits, up to 32 transparent events, no denoising and two independent four-path draws per pixel. Compare each implementation to their linear average after common reference display conversion. Physical convergence, normal-view equivalence and a matched-quality external speed ratio remain unverified.

Display RGB RMS below covers spatial / signed change error. Local is the worst 120 × 120 change tile. Half the split difference is a noise proxy. The map and hard comparison also changes landing order. The hard route improves the averages but loses one worst change comparison against maps. Visually it recovers sharper leaf shadows while leaving shadow interiors bright. All three differ visibly from the reference.

| Route | 0 → 1 | Local | 31 → 32 | Local |
|---|---:|---:|---:|---:|
| Godot Fast | 20.85 / 23.75 | 62.86 | 22.04 / 31.24 | 74.47 |
| O1 maps | 19.36 / 20.18 | 48.53 | 21.51 / 27.70 | 54.02 |
| Ordered hard | 17.38 / 17.45 | 44.64 | 20.20 / 25.93 | 57.75 |
| Split proxy | 9.22 / 9.87 | — | 9.95 / 13.89 | — |

**Native details.** For the optional plate, independently trace two 128-path draws on each centre 400 × 320 crop at (1720,920), preserving the full projection and extra border margin. At pose 0, leaf crop RGB RMS for Godot / O1 / hard was 34.42 / 34.06 / 25.63 with split proxy 2.76. At 32 the relief reverses the ranking, 9.57 / 17.84 / 18.15 with split 1.08. Neither crop establishes whole-frame convergence.

**Hindsight reflection demand.** Disable metal reflection in otherwise identical O1 or ordered hard frames. On each fixed 8 × 8 tile require *all* RGB codes of both frames and their signed change to stay within tolerance relative to reflection enabled. Fractions passing at 1 / 4 codes respectively were 76.29% / 80.71% smooth and 70.52% / 77.40% cut for O1. Ordered hard gave 76.38% / 80.74% and 70.62% / 77.53%. Peak single-frame changes reach 245 codes. These are post hoc output fractions. They say nothing about early rejection cost, nonuniform per-tile work, future visibility, perceptual equivalence or downstream use.

Removing O1 reflection moves whole smooth spatial / change errors against Cycles to 19.03 / 19.61. Cut becomes 21.46 / 27.77. Hard becomes 17.00 / 16.71 and 20.16 / 25.99. At the largest omitted O1 change in each pair, RMS against Cycles **improves** on omission from 29.82 to 6.82 at (1448,1920), pose 1, and from 36.14 to 18.85 at (2112,848), pose 31. Coordinates denote tile origins. Split proxies there are 4.75 and 7.84. The higher-sample centre crops change little on omission, O1 to 34.06 / 17.85, hard to 25.64 / 18.17. Reflected work here deserves both a better physical model and early scheduling. Blanket deletion can erase important real returns. Verify high-contribution locations independently through motion.

## Which queries inherited useful information?

Audit counts are executed fragment requests including overdraw. Secondary includes lamp queries at reflected or transmitted landings. Town has none. Each pair below is primary / secondary. Kitchen and Town cover all 64 states. Sponza covers the eight selected. Classified means no binary ray is needed. Prefix does not change the fraction classified by span. Both legacy and new routes use the same 32-side discretization.

| Input | Million requests/frame | Span classified | Of unresolved, prefix exceeds half the segment | Previous witness classified | Partial classified | Donor intervals shortened, prefix / witness |
|---|---:|---:|---:|---:|---:|---:|
| Town | 25.11 / — | 12.18% / — | 50.62% / — | 5.01% / — | 14.85% / — | 8,216 / 2,723 of 12,288 |
| Kitchen | 71.50 / 1.83 | 31.13% / 13.90% | 44.17% / 37.24% | 11.41% / 0.75% | 29.17% / 10.44% | 12,035 / 9,458 of 12,288 |
| Sponza | 204.36 / 64.56 | 46.97% / 29.73% | 31.64% / 28.05% | 10.53% / 5.62% | 30.83% / 21.06% | 3,008 / 874 of 3,072 |

At least 99.97% of unresolved segment classes inherited *some* prefix across the measured classes. All audited classifications and clipped binary answers matched full segments. Clipped diffuse donor hit state, ordered owner, position, normal and diffuse response matched their untrimmed queries. All routes also matched decoded native RGB hashes on Town and Kitchen 0, 1, 31 and 32 and on all eight Sponza sample poses. The isolated moving mask, coincident sheet and lamp/camera fixture passed. These checks preserve the reference algorithm’s own errors. Defensive angle and depth guards have no full finite-precision proof.

Sponza’s primary count alone implies at least 6.16 shaded sites per output pixel in the audit, even allowing four contributing lamps at every site. Atomics can change early fragment rejection, so verify ordinary overdraw independently. Prioritize alpha-aware camera ownership before lengthy reflection and shading. Resolve ties and holes before reusing ownership. Separately compare cheaper ordered reflection traversal and contribution bounds.

## Matched binary operation

One batch per order per frame, mean GPU milliseconds excluding first pose and all preparation. Native is hardware any-hit plus unrestricted alpha fallback on rejection. The alternative single candidate walk costs .966 / 1.691 ms on Sponza. All output hashes agree between execution orders and with the native control. These are sampled 64-bit fingerprints. Battery at diagnostic endpoints. Each pair gives coherent / shuffled execution on identical records.

| Input | Native | Prior span | Prefix | Prior witness | Partial |
|---|---:|---:|---:|---:|---:|
| Town | .443 / .766 | .492 / .817 | .456 / .785 | .457 / .761 | .459 / .814 |
| Kitchen | .562 / .981 | .597 / 1.017 | .582 / .992 | .562 / .965 | .567 / 1.038 |
| Sponza | .731 / 1.381 | .721 / 1.219 | .762 / 1.250 | .762 / 1.333 | .667 / 1.197 |

Shuffling costs roughly 1.7–1.9× for native segments. Triangle count alone predicts cost poorly. Kitchen has over five times as many triangles as Sponza but its native segments cost less. Mask rejection, illuminated volume, geometry distribution, overdraw and changing camera coverage differ. Removing a long empty distance can leave nearly all hierarchy work. Additional positives can still share lanes with costly fallback. Neither explanation is a measured hardware counter.

### Replication reverses the promising Sponza point

Run `python3 -B world/benchmark/residual.py --rooms sponza --sample --actions service`. Four alternating rounds on battery with the same input and answers. Exclude first pose. Time GPU preparation (including acceleration update) and the isolated operation separately. Their sum charges a fresh table per batch. It estimates device service, excludes host and barriers between measurements and permits intervening camera work to affect caches. A standalone buyer must also charge resource adaptation and actual dispatch. Table memory at four lights is 98,304 bytes for witness and 1,572,864 for partial.

| Route | Prep ms | Coherent ms | Shuffled ms | Prep + coherent ms | Prep + shuffled ms |
|---|---:|---:|---:|---:|---:|
| Native | .06558 | .68918 | 1.31672 | .75476 | 1.38230 |
| Witness | .11307 | .69535 | 1.34507 | .80842 | 1.45815 |
| Partial | .11350 | .70588 | 1.35151 | .81938 | 1.46501 |

Native divided by partial is .921× coherent and .944× shuffled including preparation. Paired ranges are .845–1.002 and .833–1.072. They represent repeat spread only. The first evaluation-only result did **not** replicate. Under these means even infinite reuse leaves evaluation slower. For another workload divide extra preparation by positive measured evaluation savings to estimate batches required before a changed key. These moving poses invalidate every frame. Do not extrapolate the estimates through arbitrary cache behavior.

**Insufficiently optimized** describes using the recovered work. A smaller proof table could encode the common whole-cell answer inline and store extra equations only for edge cells. First count mixed residual lanes after camera ownership, then compare inline tests against compacted queries and an equally compacted conventional control. **Inconclusive** describes transferable economics. Neither measured loss gives an implementation-independent lower bound. Keep these options experimental. Per-triangle tests, conservative shadow bounds and restricted traversal intervals have established precedents [discussed with the original compiler](../compiler/BEAMS.md). Novelty and applicability beyond these inputs remain unverified.

Preserve exact first-contact checks at ties and masks. Extend the operation beyond the first diffuse donor and point visibility at secondary landings. The current classifier never restricts arbitrary camera reflection traversal to a certified set of owners. A promising next test is a conservative nearest-depth interval for actual reflected bundles including prior misses and every competing owner. Compare generation, fallback, occupancy, edited support, operation and complete frame against optimized alpha-aware hardware including custom intersection functions. Test broader light counts, independently increased geometry complexity, genuinely animated dense foliage, a second consumer and hardware, convergence and ordinary motion before claiming portability or visual equivalence.
