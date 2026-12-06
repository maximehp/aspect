# A visibility compiler with an external consumer

> **Historical lamp correction.** The finite Cycles comparisons here used the Blender default receiver-facing disk. World and the independent geometric sphere checks retain their own stated geometry. Treat any sphere-equivalence reading of these scores as withdrawn. See [the branch check](SPHERE_LIGHTS.md) and [the corrected host study](CYCLES_POSITIVE.md).

[Prospective scope](VISIBILITY_PROTOCOL.md) · [World bridge](visibility_transfer.py) · [standalone reader](visibility_consumer.cpp) · [native comparison](visibility_screen.py)

**Keep this as an experimental operation.** A second reader consumed the same compiled visibility with its own sampling, angular response and contact policy. Shell raised independently answered segments from 50.87% to 57.77% but cost more than 36 in both complete GPU comparisons and still needed every thin overflow contribution traced. Preserve ordinary and 36 routes. Investigate a cheaper way to locate positive residual support before packaging.

## Native evidence

Use the paired [Grey](visibility_first.csv) and [Sponza](visibility_sponza.csv) direct tables with [policy](POLICY.md) and [shared traversal](SHARED.md). These are development data. Two order means and short tails identify tradeoffs. They cannot qualify a throughput or visual frontier. See the external table below for Godot and Cycles context in every comparison.

Battery, Apple M5 Pro, native 3840 × 2160, 64 nominal sites, source `4c11174ae76a` and marked disposable variants. Entries are mean ms (FPS), p95 ms and Metal MB. Sponza † reuses the [other battery order pair](policy_sponza.csv) after matching build hashes and trajectory. Use its controls at right when comparing † rows. Pre-frame setup and display are separate from these frame means.

| Configuration | Grey | Sponza |
|---|---:|---:|
| Ordinary | 218.54 (4.58), 246.85, 164.2 | 248.47 (4.02), 260.83, 402.6 |
| Previous 36 | 111.79 (8.95), 122.33, 200.9 | 231.66 (4.32), 256.53, 456.8 |
| Near side (shell) | 133.13 (7.51), 139.93, 201.2 | 246.17 (4.06), 270.41, 457.1 |
| Ordinary † | — | 245.66 (4.07), 261.98, 402.6 |
| Previous 36 † | — | 228.80 (4.37), 261.87, 456.8 |
| Persistent 46 | 123.87 (8.07), 134.10, 231.8 | 247.44 (4.04), 253.84, 487.6 † |
| Automatic | 119.52 (8.37), 137.47, 202.6 | 213.31 (4.69), 225.65, 458.9 † |
| Gated chain | 109.55 (9.13), 125.37, 205.7 | 215.40 (4.64), 247.55, 467.3 † |
| Forced chain | 110.21 (9.07), 116.28, 205.7 | 227.30 (4.40), 259.89, 467.3 † |
| Chain + material | 111.90 (8.94), 126.65, 205.7 | 205.88 (4.86), 238.06, 467.3 † |
| Material only | 104.67 (9.55), 111.84, 201.0 | 224.16 (4.46), 245.05, 456.8 † |
| Shell + automatic | 131.75 (7.59), 135.47, 202.9 | 274.95 (3.64), 296.93, 459.2 † |

At 64 nominal sites in Grey, the earlier compiler gained **1.95×** against same-build ordinary hardware. The forced chain added only 1.014×, with the ordering reversing once. The gated chain added 1.020×. Including setup over 64 frames reverses the latter too, from 117.51 ms (8.51 FPS) for 36 to 121.99 (8.20). With stable measured means the extra launch cost would take about 192 frames to recover. The shell implementation lost 19% in time despite preserving both initial images, as did all earlier shared variants here. A cheaper previous 16-site route already passed the same broad and working gates, so these 64-site comparisons isolate mechanisms.

Grey material reduction alone was fastest at this count and gave a **1.07×** incremental speedup. Its 276,037 changed pixels differ by at most two codes. At the automatic maximum (pose 1, 480,1524) both CPU draws and 36 give black. Automatic gives (2,2,1). No designated site veto fired. All variants still miss close quality. The fixed crop shows stair-stepped window bars against Cycles. The larger issue here is shared by ordinary, previous and new paths. Separate camera coverage from illumination before claiming the exact cause. The crop peaks at 147 codes against 13.5 split noise.

In Sponza every shared traversal variant again matches the two previous images. None beats 36 in complete mean here. The gated and forced chains each change two pixels by one code. In the policy timing pair the gated chain gains 1.06× on 36. The combined chain and material variant gains 1.11× on 36 and 1.19× on hardware, versus the earlier paid queue at 211.67 ms (4.72 FPS). It changes 104,822 pixels by one code. These small changes do not fix the existing failure. The worst native tile (2040,0) remains 65.18 versus the broad ceiling 65. Hardware reaches 64.76. Split tile noise is 11.80, so retain the failure and obtain a more converged reference. No designated local veto fired. Ordinary 16-site hardware is much cheaper here at 62.91 ms (15.90 FPS) in the policy run. Its historical early comparison passed broad.

| Native physical comparison | Full spatial / motion | Worst tile spatial / motion | Fixed crop spatial / motion |
|---|---:|---:|---:|
| Grey 36 and shell | 7.40 / 9.34 | 26.45 / 36.65 | 8.10 / 11.38 |
| Grey reference split | 1.90 / 2.42 | 11.55 / 14.61 | .34 / .47 |
| Sponza hardware | 4.48 / 5.44 | 64.76 / 78.48 | 2.01 / 2.85 |
| Sponza 36 and shell | 4.49 / 5.46 | 65.18 / 79.18 | 1.99 / 2.82 |
| Sponza reference split | 1.96 / 2.23 | 11.80 / 14.44 | .44 / .62 |

No candidate establishes higher physical accuracy and 3× speed, equivalent perceptual quality or general advantage. Against the historical Godot point route, even the quicker compiled 64-site examples above cost about 11× (Grey material) and 22× (Sponza chain + material) more time. Cycles 8 costs about 8× and 7× as long respectively but passes stricter tiers. These differences describe applications with distinct optical and execution costs.

**Omissions in Grey.** A separate two-pose [policy audit](policy_audit.py) counted 597,982,686 ordinary queries for 36. Gated and forced chains issued 508,016,337 and 503,672,857 in that counter. Their chain tests marked 90,010,440 and 94,389,593 blocked sites respectively, including 28,467,216 and 30,372,683 from bent chains. Counted sites can overlap prior blockages. No recorded nominal omission conflicts in N/E/R/C/F, including 36,160,350 known open sites for R. The forced route paid 4,098,361 lookups versus 3,441,642 gated. This controls nominal opaque sites only. Preserve Kitchen's separate contact failure.

**Post hoc Sponza check.** At the largest hardware versus 36 difference, pose 1 (2104,60), CPU Cycles gives (55,44,41) from two 256-path draws, blue differing by one between splits. Ordinary gives (178,165,159), 36 and shell (235,229,226). The approximation moves farther from the reference at a site already badly wrong in hardware. Recheck centre coverage, material response and visibility separately. Do not attribute the full discrepancy to the compiler. To repeat use the Sponza packet in `visibility_screen.pictures` and inspect `x.cycles(d,256,False,(1984,2),True,poses=(1,))[0,:,58,120]`.

## Independent decisions

**A host can use the compiled information without adopting the material model. Keep normal traversal for narrow openings, ordered hits and unaddressed launches.** Export [previous 36](visibility_previous.csv), [two deferred faces](visibility_cpu.csv) and [shell](visibility_followup.csv). The standalone CPU consumer selected its own directions and angular weights. For 36 and shell, sorted launch hashes match including multiplicities, source offsets, radii and phases across the eight primary poses. The initial two-face run used the same inputs, selection rule and counts before adding this digest. Across the sampled queries no wrong clear or blocked decisions, final owner disagreements or weighted sum errors were observed. These tests establish neither proof over continuous directions nor ownership equivalence to hardware arithmetic.

| Public packet | Launches | Answered %, 36 → two → shell | CPU any hit ms, ordinary → 36 support → shell | CPU nearest ms, ordinary → 36 support → shell |
|---|---:|---:|---:|---:|
| Grey | 3,669 | 66.64 → 70.44 → 70.91 | 170.83 → 63.78 → 59.21 | 184.50 → 76.39 → 72.28 |
| Town | 3,336 | 31.92 → 37.50 → 41.05 | 96.40 → 65.71 → 55.67 | 114.52 → 83.52 → 73.59 |
| Kitchen | 3,588 | 53.83 → 60.20 → 61.76 | 226.97 → 129.51 → 110.51 | 276.11 → 180.89 → 177.06 |
| Sponza | 3,713 | 49.43 → 55.51 → 55.97 | 256.86 → 133.98 → 122.62 | 317.86 → 199.23 → 195.50 |

Prepared query batches only, mean per pose, ordinary controls from the shell run. Battery at 47% for matched exports and 80% for initial two-face export. Atomic output order can vary. Equal-weight any-hit loop means of 187.76 → 98.24 → 87.00 ms give **2.16× cumulative, 1.13× incremental**. For nearest, 223.25 → 135.01 → 129.61 ms gives **1.72× cumulative, 1.04× incremental**. Most benefit predates sector lookup. Suppressing only the final sector vote on shell took 93.31 ms, keeping prior closures and deferred faces. No GPU or matched external kernel advantage follows.

* **Capacity.** Of 1,831,168 segments, 36 answered 50.87%, two deferred 56.31% and shell 57.77%. Overflow affected 6,045 launches and 773,760 directions. Shell answered 126,450 (16.34% versus 12.89% for two deferred). The sector vote alone supplied 57,671 clear and 11,958 blocked. The remaining 56,821 answers came from other blockage tests. No positive contribution follows from blockage.
* **Overlap.** Geometry recorded multiple intersections on 407,329 segments. Shell certified 90,662 binary decisions there. Every ordered request still needed traversal on those segments. No multiplicity entered the binary integral.
* **Narrow contributions.** Only 5 of 468 genuinely open sites on thin sampled apertures were positively certified by shell. On overflow all three readers needed fallback for **all 417**. The final weighted sums survived because fallback sampled the whole unknown support. Restricting sampling to known clear regions would lose this light.
* **Hidden receivers.** The extra Kitchen return tests reached 437 onward launches including 73 with intervening eye geometry. Neither shell nor the two-face reader had usable information on any of 55,936 directions, even allowing accidental containment. Fallback preserved 11 lit sites in seven thin cases. Test receiver-space addressing separately.
* **Adoption cost.** Shell host translation, reading and building the validation tree cost 15.73, 3.52 and 98.38 ms per primary pose. Mean instrumented process time was 2,056.28 ms (0.49 single-frame launches/s), including 197.63 ms GPU and 0.42 ms file write. Previous process time was 1,848.60 ms (0.54 launches/s). Startup varied sharply. This bridge loses decisively if paid for one such batch. Exporting 128 bytes for two lamps at every native pixel would use 2.12 GB. Keep records resident per domain and bind at use.

## Transfer decision

Keep the compact predicate consumer as a verification target. Defer SDK packaging. Ordinary blocker bounds, bit sets, early exit and deferred exact tests are established ideas. The candidate contribution is a composable, launch-dependent support description combining one-sided signed predicates with residual finite-source restrictions discovered in one traversal. Its reusable interface works experimentally across shading laws. Independent execution cost, novelty and adoption value remain inconclusive. A mature GPU implementation in another renderer must compete with its own optimized hardware path and ordinary packet or mask alternatives, at matched endpoint and tie semantics.

The current schedule is insufficiently optimized where post-overflow discovery increases complete cost. Price an opt-in based on expected unresolved work, setup lifetime, receiver reuse and downstream demand. Compare to forced and ordinary controls including misses and selection. For positive transport target *where the remaining opening is*, while retaining complete fallback. Preserve closer-than-epsilon contacts, cutouts, hidden and newly occupied domains, abrupt edits, secondary ordering and narrow-site motion as unresolved. Require stronger reference convergence, longer native tracks, independent perceptual review and a second device before broader claims.

## Proposed boundary between host and compiler

Propose opaque segment transmittance first. The host owns native buffers, material and light response, random sequences, ordering, traversal and output. No public SDK or portable GPU ABI yet.

| Operation | Host supplies | Compiler returns |
|---|---|---|
| Inspect and size | Device capabilities, coordinate convention, triangle/instance views, opaque groups, edit classes, expected readers, tolerances, memory and time budgets | Supported scope, representation options, persistent, temporary and concurrent snapshot bytes, estimated setup and evaluation cost |
| Prepare and update | Immutable geometry snapshot, current transforms and edit ranges, conservative receiver bounds, full emitter extent, native command encoder and host buffers | Versioned immutable support pages, actual extents, dependencies, error status, counters and completion token |
| Bind a launch | Snapshot token, actual displaced origin, source and receiver identifiers, opacity/side mask, admissible physical endpoints and distance tolerances | Constant answer, local signs and Boolean rule, remaining undecided support and optional direction/area transforms |
| Query a batch | Exact finite segments, required semantics, caller-selected batch width and output storage | Separate open, blocked and unknown masks with stability status. Optional compact indices of unresolved segments for the host's ordinary tracer |
| Optional integration | Valid support and caller-defined source measure, material or weight evaluator, accuracy request | Additive contribution on disjoint verified regions, measure, residual obligation and numerical status. Only if the host requested and priced this consumer |

Inline a backend reader or consume masks in ordinary queues. Return support and measure explicitly. Preserve every undecided segment. Count overlapping support once. Any uncertain approximation needs correction of both signs, with nonzero sampling probability and the correct Jacobian wherever error is possible. Exact consumers must decline empirical predicates. A binary clear result excludes any opaque contact. Blocked and unknown both require ordinary ordered traversal for the nearest owner. Alpha, transmission, participating media and shadow links need separate contracts.

Agree on world units, axes, precision, displaced launches, source extent, endpoint intervals, side masks and ties. Keep radiometric weights, density and angular units distinct. A screen coordinate can suggest a page. Verify the actual domain on every read, including hidden ones. Retain immutable generations through the last reader fence. Budget concurrent storage and scratch. Encode producer, consumer and residual hazards explicitly. Return unknown on stale dependencies, failed budgets or unsupported semantics.

After edits, rebind both ends and test previously absent geometry against the affected volume. Reuse shared motion only under a verified enclosure. Rebuild on topology, opacity, scale, origin or emitter changes unless dependencies prove continued validity. Radiometry can change independently if visibility semantics and launches stay fixed.

## Executable interoperation check

The bridge flattens *launch-specific* GPU records. No material, camera projection or source intensity is needed by the reader. A verification camera labels intervening eye geometry, which cannot establish on-screen status. File boundaries and current geometry identify a generation. Each little-endian record uses 128 bytes in packet world units.

| Byte offset | Contents |
|---|---|
| 0 | Three float32 components of displaced origin and float32 radius |
| 16 | Three float32 components of emitter centre minus displaced origin, uint32 base class |
| 32 | Four aligned float32 signed normal triples, each followed by four unused bytes |
| 96 | Four uint32 values giving valid sign count, 16-bit blocked truth table, unknown sectors, fully blocked sectors |
| 112 | Four uint32 diagnostic and routing fields giving overflow, indirect launch, lamp index and hash |

Base states 1/3 mean clear/blocked. Otherwise dot endpoint minus launch into each active normal. Defer within two microradians. Nonnegative signs index the blocked truth table. State 2 is complete, so the complement is clear. On overflow, locate the endpoint relative to emitter centre by octant and which axis magnitude exceeds the other two combined (or none). Full sectors block, unknown sectors defer, the rest clear. Also defer near sector ties, outside the near sphere cap or on short segments. The near-cap condition implies the shell guard. For centre displacement D, endpoint segment v and q = v − D, q·D = q·v − |q|². A front hit has q·v < 0. An assertion checks the resulting guarded inequality.

Reference geometry uses translated float32 triangles, double two-sided intersections, distance .0002 through endpoint length minus .0004, lowest packet ID on exact ties. A separate all-hit walk of the same median-split tree checks ordinary early exit and nearest ordering. Count duplicate intersections in overlap diagnostics. This is numerical evidence. The precision and coverage of the actual hardware still require separate checks.

Use 128 equal-solid-angle spiral sites around the source as seen from the displaced origin. Phase comes from the launch hash. Integrate unit radiance against a separate two-sided angular detector `(.25 + .75 w_y²)(.7 + .3 w_x)`. A thin case has one to four lit samples. Smaller openings can be missed. This integral is independent of World material response and distinct from the physical RGB test below.

## Reproduction and comparison scope

Use a Metal ray-capable Mac, Xcode command-line tools, C++17, Python 3.11+, NumPy, Pillow and [the public World packets and external prerequisites](EXTERNAL_RAY.md#reproduction). Set `BLENDER` to the Blender 4.5.2 executable if outside the default macOS application directory. The [public staging list](check_signed.py) supplies the local files. The programs invoke [the pinned Sponza fetch and adaptation](../benchmark/residual.py) inside scratch when no `--packet` is given. A locally restored adapted Sponza directory can be passed to either program via that switch. Set `results` to an empty writable results directory and run from `world/strategy`.

```sh
python3 -B policy.py audit first --walk shell --modes "N64 E64 R64 C64 F64"
python3 -B visibility_transfer.py all --hidden --table "$results/cpu.csv"
python3 -B visibility_transfer.py all --walk previous --table "$results/previous.csv"
python3 -B visibility_transfer.py all --walk shell --hidden --table "$results/followup.csv"
python3 -B visibility_screen.py first --table "$results/grey.csv" --plate "$results/grey.png"
python3 -B visibility_screen.py sponza --clock SNVWHAKCF --table "$results/sponza.csv" --plate "$results/sponza.png"
```

Omit `--plate` for aggregate-only checks. Each plate alternates two native crops held for one second with a reduced overview. A separate site sheet inspects maximum changes. Full captures and builds are temporary. References must be regenerated for new per-pixel comparisons.

Use [the public adapted packets](EXTERNAL_PROTOCOL.md), moving cameras, translations, tint and spherical sources, black ambient, no normal maps and forced opaque cards including 34,940 Sponza triangles. No transmission or original cutout claim. Hash outside-emitter origin/light calls at 1/8,192 primary and 1/131,072 onward. Check the current source and deliberately reject a false caller validity flag and a far endpoint. A wrong host token remains a risk. Kitchen's extra return pose samples four source and four return directions. Count potential onward support separately while forcing external fallback.

CPU times cover prepared endpoints, all required traversal and response, including ID-dependent return for nearest. Use one thread, two opposite orders. Exclude geometry and site preparation, verification and export. The file bridge also pays translation, reading, tree build, site generation and the complete World export. Export includes startup, World shading, readback and file write. Native external adoption must measure build, binding, hazards, updates and residuals.

For the complete GPU comparison, S uses World conventional ordered hardware, N uses previous 36 and L uses persistent 46. E/Q use the automatic policy and its stricter control. V/M isolate visibility and material. T selects tile visibility. P tests retained restrictions. W/H/A run the shared traversal with immediate overflow summarization, two and eight deferred references respectively, on restored source. K adds conservative pruning during traversal. C clips remaining support to live sectors. F also restricts tests to near-side emitter endpoints. R combines F with policy 1. Y/Z/D are the chain visibility, automatic and forced variants (C/A/F in the policy study). These clocks include **all** native rendering and fallback, including first draw, through offscreen completion. The compact tables give mean, FPS, frame p50/95/99, GPU service, host updates, both order means and power endpoints, each over four distinct frames, plus startup and peak Metal allocation and process RSS (decimal MB, overlapping). Startup is time to first begin. First is time through first completion. Compile is structural assembly within setup when reported. Launch columns add startup once over a hypothetical 64 or 3,600 frames at the same measured mean. These are extrapolations. No display or input-latency result.

Use two full Cycles MetalRT draws of 16 paths each, separate CPU draws of 64 per fixed crop, and 256 per draw at the largest changed site for each designated candidate. These are native 4K coordinates. Average in linear light before display. Split half-differences estimate noise. Full-frame metrics compare signed change as well as spatial error, the worst 120-square tile and the fixed crop. Box-filtered physical references differ from World centre coverage, BRDF, shading normals and contact conventions. The split row’s tier is diagnostic only. The local veto checks the measured maximum-change site only. No absence of a veto establishes a bounded pixel error. The inherited optical and temporal failures remain open.

Reuse the [external direct screen](EXTERNAL_RAY.md) for application context, Apple M5 Pro, same adapted inputs and native dimensions. Prior AC runs used Godot Forward+ Fast with point lighting and persistent Cycles 4.5.2 MetalRT with eight camera paths, including host work to linear film. Their clocks, sampling, optical and power conditions differ from these new measurements. Point shading cannot price finite spherical visibility. Offline synchronization cannot isolate an intrinsic GPU advantage. No matched external equivalent exists for the standalone visibility contract.

| Public scene | Godot point ms (FPS) | Cycles 8 ms (FPS) | Best early physical tier, Godot / Cycles |
|---|---:|---:|---|
| Grey | 9.43 (106.08) | 832.47 (1.20) | none / strict |
| Town | 8.31 (120.35) | 703.14 (1.42) | none / working |
| Kitchen | 10.23 (97.78) | 960.02 (1.04) | none / none |
| Sponza | 9.18 (108.99) | 1414.66 (0.71) | none / strict |

Use [the preceding native results](EXTERNAL_CURRENT.md) and [collective controls](QUEUE_CHECKS.md) separately. Preserve cheaper ordinary, 16-site and earlier matched 64-site alternatives wherever they win. Equal nominal sample counts do not prove equal physical quality.
