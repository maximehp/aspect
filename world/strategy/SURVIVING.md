# Subtracting guaranteed obstruction from continuous light

**Reference correction.** The historical Cycles commands here set radius but leave Blender 4.5.2’s soft-falloff default enabled. These physical images and their scores use receiver-facing disks. World uses spheres. Keep the old numbers as mismatched controls. See [explicit spherical repeats](POSITIVE.md#explicit-sphere-references), including the transmitted crop. The World hardware comparisons above and below do not depend on Cycles lamp geometry.

[Prospective screen](SURVIVING_PROTOCOL.md) · [guarded H and prior art](PROGRESSIVE.md) · [hardware and application context](EXTERNAL_RAY.md)

**Keep the existing renderer.** Kitchen shows a 1.19× high-quota complete win over the same shifted schedule. That advantage reverses at 64 and does not transfer to Town. The continuous compiler improves discovery of weak contributions in one external room. It still loses the physical motion comparison. Removing more angular support can increase the number of expensive positive material evaluations. The most useful runtime change was sharing one observed face across several polar strata and scaling the remaining quota. Start with [physical readback](#physical-readback), [execution alternatives](#execution-experiments) and [reproduction](#reproduction). Compare the complementary [fixed-site compiler](SURVIVOR.md), whose codes have different meanings.

### Native dynamic direct frames

Mean complete milliseconds / FPS. Same M5 Pro, native 3840 × 2160. Only the internal rows share the paired timing run and exact optical inputs.

| Same run or reused external context | Town | Kitchen | Sponza |
|---|---:|---:|---:|
| Conventional hardware S64 | 174.05 / 5.75 | 277.78 / 3.60 | 239.56 / 4.17 |
| Previous 36 N64 | 129.18 / 7.74 | 172.97 / 5.78 | 220.93 / 4.53 |
| Guarded H64 | 131.48 / 7.61 | 154.80 / 6.46 | 237.91 / 4.20 |
| Ordinary shifted r64 | 146.47 / 6.83 | 206.42 / 4.84 | 285.34 / 3.50 |
| Shared rings g64 | 162.29 / 6.16 | 189.62 / 5.27 | 285.46 / 3.50 |
| Shared bands y64 | 166.35 / 6.01 | 195.43 / 5.12 | 310.17 / 3.22 |
| Godot point | 8.31 / 120.35 | 10.23 / 97.78 | 9.18 / 108.99 |
| Cycles 8 | 703.14 / 1.42 | 960.02 / 1.04 | 1414.66 / 0.71 |

Reuse [external measurements](EXTERNAL_RAY.md). Godot 4.7.2 Forward+ uses points and cube shadows. Cycles 4.5.2 MetalRT uses eight paths, different sampling, coverage and host work. Their earlier four-state selections and power conditions can differ. Neither times this precise operation at equivalent appearance. Sponza here is the public opaque adaptation, including 34,940 previously masked triangles. Other previously competitive routes and application-level differences remain in [Progressive](PROGRESSIVE.md), [the fixed-site comparison](SURVIVOR.md) and the [external ray review](EXTERNAL_RAY.md). No independent real-time matched-operation ratio is established here.

At nominal 64, y costs 27% more than H in Town and 26% more in Kitchen. In both, the previous 36 or H also beats the other continuous schedules. The larger cumulative gap from S to H includes earlier shortcuts. It cannot be credited to this work. Structural assembly remains about 52 ms in Town and 2.82 s in Kitchen for H and y. At 64 frames per launch including measured pre-frame time, Kitchen H costs 201.86 ms / 4.95 FPS and y costs 242.26 / 4.13. Pre-frame time includes variable shader cache effects.

In separated moving states, discovery costs 3.62 → 3.80 ms in Town and 8.03 → 8.21 in Kitchen (H → y). Delivery rises 145.18 → 168.41 and 147.95 → 178.20 ms. Unsplit mean GPU service rises 130.50 → 165.46 and 153.70 → 194.28 ms. Peak requested Metal allocation changes by less than 0.04 MB around 152 and 571 MB respectively. Complete p95 rises 149.90 → 181.19 and 171.23 → 226.04 ms. Most cost is still at the consumer.

The dedicated lowerings do matter. In Town, rounding the dead set inward and replacing endpoint sorting with bitwise truth evaluation moves a64 from 239.30 / 4.18 to b64 at 170.96 / 5.85, a 1.40× frame improvement with slightly weaker support. Packing the after-every-hit schedule moves j64 from 330.67 / 3.02 to k64 at 234.81 / 4.26. Kitchen j → k moves 373.78 / 2.68 to 276.75 / 3.61. Both lose accuracy. Deferring inverse angles to the two active roots does **not** pay here. Town d → u moves 157.51 / 6.35 to 166.41 / 6.01 and Kitchen 170.86 / 5.85 to 184.16 / 5.43. The roots produce nearly identical sampled support, with occasional floating boundary differences. Fewer transcendental evaluations alone did not simplify the complete kernel enough.

### Does higher accuracy change the result?

Mean ms / FPS followed by linear single-source RGB RMS for the changed operation. S varies the entire conventional rule. Other routes vary only incomplete eligible calls and still charge H64’s unchanged complete paths. The sample budget is per incomplete call before scaling and extra probes. These columns cannot establish a full-image equal-quality ratio.

| Changed quota | S whole rule | r shifted | g rings | y bands |
|---|---:|---:|---:|---:|
| Town 16 | 45.30 / 22.08 | 50.87 / 19.66 · 0.01447 | 62.47 / 16.01 · 0.00795 | 65.51 / 15.27 · 0.01401 |
| Town 64 | 174.05 / 5.75 | 146.47 / 6.83 · 0.00306 | 162.29 / 6.16 · 0.00409 | 166.35 / 6.01 · 0.00301 |
| Town 256 | 812.13 / 1.23 | 672.56 / 1.49 · 0.00124 | 644.12 / 1.55 · 0.00377 | 649.03 / 1.54 · 0.00112 |
| Kitchen 16 | 63.62 / 15.72 | 71.25 / 14.04 · 0.09768 | 84.02 / 11.90 · 0.06817 | 85.46 / 11.70 · 0.09071 |
| Kitchen 64 | 277.78 / 3.60 | 206.42 / 4.84 · 0.02739 | 189.62 / 5.27 · 0.03561 | 195.43 / 5.12 · 0.02581 |
| Kitchen 256 | 1198.17 / 0.83 | 872.03 / 1.15 · 0.01011 | 730.07 / 1.37 · 0.03314 | 740.17 / 1.35 · 0.00976 |

The low-count Town improvement in g comes mainly from its quadrature. Without contacts, n16 already gives .00803 at 45.95 / 21.76. At high count its four shared latitudes leave substantial radial error. The continuous y schedule keeps sampling the polar coordinate. Its apparent high-count advantage over r must be compared with z, which retains the same batch coordinates but disables discovery. Likewise n is g’s no-contact ring control. The controls’ first-state rows share the same launch set. Later history differences can change the population.

In Town, y256 looks 1.04× faster than r256. Removing discovery on the same schedule reaches 635.77 ms / 1.57 FPS, **faster** than y. At 64 the same no-discovery z takes 145.13 / 6.89 versus y’s 166.35 / 6.01. At 256, n takes 615.82 / 1.62 versus g’s 644.12 / 1.55. The apparent timing advantage disappears against a more appropriate control.

In Sponza, y64 cuts incomplete hardware requests from 910.6M to 828.8M relative to r64 and improves sampled linear RMS from .000894 to .000846 (reference split proxy .000060). Complete time rises 8.7%. Of 536 sparse trials, 409 miss with y against 411 with r. No new Sponza physical image or matched motion win follows.

**One limited crossover survives the control.** Kitchen y64 costs 195.43 / 5.12 against z64 at 185.94 / 5.38. In the separate opposed high-quota pair, y256 costs **668.77 / 1.50 against z256 at 795.17 / 1.26**, a 1.19× complete improvement. The two orders give 671.34 versus 781.29 and 666.19 versus 809.06 ms. The main sweep’s y256 time of 740.17 illustrates between-run variation. Use only the paired runs for attribution. No confidence interval or universal threshold follows from two orders.

This is a quota of 256 on the changed operation. It is not a common actual ray count. On the audited first pair y issues 2.670 billion rays versus z’s 3.441 billion, including paid discovery. Both retain the earlier H64 complete-response shortcuts. The same 1,644 eligible cold launch checks give y linear operation RMS .00843 against z .00876, with .00217 split proxy. Both miss 62 of 152 sparse trials. Across both states the sampled populations differ. RMS is .00976 against .00993. Such small local changes need stronger references before inferring physical superiority.

The ring version g256 also wins this separate Kitchen timing comparison (647.76 / 1.54 against n256 at 759.55 / 1.32). Its two-state operation RMS is .03314 against .03289. With n, even the dense angular estimate on four sampled latitudes differs from full-cap truth by .03659 RMS on the first estimator shift. Angular error is only .00391 on that shift. Refining the same rings further cannot fix that discrepancy.

### Ordered transport and actual secondary readers

Keep H on primary. In the separate Kitchen secondary tracks the changed operation runs **after** a true ordered landing, on a new opaque finite-light shadow segment. Reflection enables World’s metallic return. Indirect enables one sampled diffuse donor per receiver, donor sky visibility and no reflection. Only the admitted secondary responses change. Transmission stays disabled. Start with no inherited secondary mask, never publish a secondary proposal into camera history, keep H’s complete shortcuts, and change only incomplete binary work at these landings. No cached proof identifies the next material.

Mean ms / FPS and local RGB lamp RMS for the changed operation where audited.

| Kitchen | Guarded H | Ordinary shifted r | Shared rings g | Shared bands y |
|---|---:|---:|---:|---:|
| Reflected only | 174.72 / 5.72 | 181.21 / 5.52 · .00575 | 177.23 / 5.64 · .00742 | 170.25 / 5.87 · .00572 |
| Diffuse donor | 429.94 / 2.33 | 425.36 / 2.35 · .12379 | 380.85 / 2.63 · .11573 | 382.07 / 2.62 · .12759 |

The indirect g result improves complete time by 1.13× versus H and 1.12× versus r. Its pooled lamp RMS is lower than r’s, but cold RMS rises from .0918 to .1012. Across both states, error on partially lit sites rises from .0410 to .0785 and sparse error from .0108 to .0148. High-energy outliers dominate the pooled number. This fails the local-quality condition.

The [paid image deltas](surviving_delta.csv) compare native states 0–1 against H and repeat the last g capture. In the post hoc repeat track the first mode is h. Adjacent duplicate modes always compare against the preceding run. The lamp error above is measured locally before downstream throughput. No independent reflected or multibounce full-image truth is available for these exact schedules. Godot’s point lights and the reused direct-only Cycles rows cannot price them.

For reflected landings, g served 484,324 incomplete requests over the early pair. It cut binary rays from 30.75M in r to 24.85M and removed 68,806 of 272,384 dense ring checks without an observed open exclusion. In the additional landing diagnostic, 800 of 1,121 successful sampled opaque any-hit witnesses were more than .001 world units farther than the ordered result. Another three had different IDs. For actual indirect receivers g served 26.53M calls and reduced binary rays from 1.667B to 1.074B. Of 61,612 sampled successful donor landings, 28,539 arbitrary witnesses were more than .001 farther. The weaker contract could have supplied a wrong material even where the binary answer agreed. Preserve ordinary ordered traversal there.

**Repeat and audit failure.** Two fresh ordinary reflected g launches differ at 103 pixels of the pair, peak 44 codes at state 1 (1326,292). The corresponding indirect pair repeated exactly in this run. Instrumentation also changes first-state results. Reflected and indirect g differ from ordinary execution at 38 and 679 pixels respectively, peak 13 in each. Even direct Kitchen g and y differ at 47 and 573 pixels, peaks 7 and 17. Town direct checks matched on that state. Zero sampled missed openings in the audit cannot certify the different delivered shader.

A focused follow-up changed only the two exploratory requests to ask for the nearest opaque witness (h). Both h and H repeated exactly once. Ordinary g again differed at 102 pixels, with the same 44-code peak at (1326,292), state 1, from RGB 58/50/40 to 14/16/18. This implicates witness-sensitive scheduling. Two valid binary hits may imply different masks and hence different quadrature. Compiler changes, ties and other traversal differences remain possible. The change is diagnostic only. Price deterministic proposals and repeat over motion, launches and hardware before adopting them.


## What one hit buys

For the new lowercase routes only the incompletely described outside-sphere response of World’s opaque hard-ray path changes here. Import, convex welds, the current translation atlas, learned IDs, nominal H64 complete-domain shortcuts, owner rasterization and output remain in the measured renderer. Unsupported inputs retain its normal path. A hit may be any opaque witness. Its triangle ID resolves to a current convex support. Unknown, exhausted capacity and stale suggestions have no authority to infer clear space or the nearest material. All surviving directions still require hardware or another valid decision. The learned history ranks proposals only. Re-evaluate them at the new launch and state. Reassemble and reset on changed topology, opacity, indexing or relative motion inside a welded group.

Let d and r be center distance and source radius, k the center direction, and X,Y orthonormal transverse axes. Normalize the visible source solid angle to one. Its independent coordinates are q uniform on [0,1−sqrt(1−r²/d²)] and azimuth φ uniform on [0,2π). Set z=1−q, s=sqrt(1−z²), w=z k+s(X cosφ+Y sinφ), t=d z−sqrt(r²−d²s²). World traces from a launch displaced by b=0.0003 N toward the endpoint vector tw−b, trimming another 0.0002 and 0.0004 at its two ends. Preserve this displacement when transforming every boundary.

**Whole polar bands.** The inherited four-halfspace truth table and a convex contact’s conjunction are monotone predicates for guaranteed blockage. Compose by Boolean union, so coincident shadows have no double weight. Drop unsupported clauses on capacity. At one inward edge e the dead condition requires

    (e·X) cosφ + (e·Y) sinφ > (h/t − z e·k)/s,

where h=e·b plus numerical slack. To remove a whole polar band, maximize the right side. For D=d²−r² and x=r cotθ/sqrt(D), it becomes

    sqrt(D)/r [−A x + B sqrt(x²−1)],
    A=e·k−h d/D, B=h r/D.

The endpoints and at most one interior maximum suffice. The axis needs a separate limiting test. A signed cyclic endpoint sweep composes the guaranteed dead arcs. Extra retained directions from separately enclosing each predicate are harmless. An alternative rounds each dead arc inward to 32 wholly covered azimuth bins and evaluates the truth table on all bins in parallel. Popcount rank selects a bin, preserving the continuous fractional coordinate inside it. Thus the approximation spends extra rays at edges. It never intentionally quantizes a narrow opening away.

**One latitude.** At fixed q even the endpoint depth restriction becomes angular. For a face normal n oriented to positive depth h from the launch, require h above the near trim and

    n·(tw−b) > h (t−|b|)/(t−|b|−0.0004).

This uses the smallest possible segment length to bound the far trim. Together with each oriented polygon edge it defines cyclic cosine inequalities. Around the actual hit, keep only the nearest invalid angle on each side across these inequalities. The connected interval between them is guaranteed dead. It need not be the only such interval. Repeated subtraction stores up to eight disjoint linear pieces or one packed mask. Overflow conservatively retains extra support. These proofs expire away from the sampled latitude. No continuous two-dimensional area bound follows from a set of zero-measure rings.

## Estimator and its limits

Let S be the survivor, m its fraction of azimuth. Sample uniformly by inverse cumulative arc length. The conditional density relative to original azimuth is 1/m on S. Multiply the observed contribution by m. For m=0 the answer is zero. Under exact masks and independent uniform draws the expectation equals the original integral, even when previous observations selected S. A prior contact is weighted under its **old** law. No observation edits its own probability. Band updates occur only after a complete shifted batch or a separately paid pilot. On a single ring each progressive azimuth uses a fresh variate and the next draw inherits the new complement. Average equally across equal-area polar strata. The finite implementation uses World’s existing MurmurHash3 finalizer by Austin Appleby for deterministic 24-bit hash shifts and single precision. Exact independent randomness, directed rounding, welded model equivalence and universal hardware agreement are unproved.

The signed variant integrates a constant RGB coefficient times N·w over the surviving rectangles, using endpoint sines and cosines for azimuth and the stable polar primitive Δθ/2−cos(θ₀+θ₁) sin(Δθ)/2. The coefficient matches the central response when incidence stays safely front-facing. Add sampled truth minus that model **even on blocked unknowns**. Both signs matter. Negative finite estimates may clip downstream. The audit also evaluates a real-arithmetic full-source upper envelope. Enclose N·w and V·w over each polar cone, upper-bound the GGX peak through N·normalize(V+w), lower-bound its masking denominator and use Fresnel ≤1 channelwise. Multiply by surviving band mass and average. On a ring-only proof the continuous cap retains its full azimuth factor. No stopping rule relies on this floating-point diagnostic.

Cyclic clipping, solid-angle sampling, conditional Monte Carlo, control variates and bit masks have broad precedent. The candidate transferable operation is their specific composition with paid contacts, depth-aware finite support and a progressive consumer. Independent adoption, comparative novelty, intellectual property and commercial advantage remain unestablished. Keep this strategy inside World.

## Execution experiments

| Code | Incomplete operation | What it tests |
|---|---|---|
| S, N, H | Full conventional sphere rule, prior 36 and guarded learned response | Complete controls. S and N use all their original settings |
| z | Same two-dimensional batch schedule as y without discovery | Isolate actual compilation benefit |
| r, t | Four independent polar bands, full shifted lattice, then actual-point rejection | Plain changed-work control and masking without conditioning |
| a, b | Whole-band conditioning by sorted real endpoints or packed dead cells | Composition and conservative rounding |
| c, e | Signed integral on a, or two extra directed probes | Material predictor and discovery cost |
| l, f | Two probes before all bands, then a or b with scaled quotas | Pay fewer visits when mass shrinks |
| i, j, k | Four randomized latitudes. Random azimuth, progressive real intervals or progressive packed complements | j and k attempt subtraction **after every paid hit** |
| n, d, u | Shifted stratified angular tail on those latitudes, with no proposals or up to two per latitude | d and u store at most two cyclic pieces. d takes angles per edge. u compares homogeneous roots by semicircle and orientation before converting just the limiting pair |
| v | u over continuous polar bands | Extend the same two compact cuts to finite latitude ranges using their worst thresholds |
| g, x, y | Broadcast two, six or two information contacts across all four strata | g and x use sampled rings. y encloses whole continuous bands |

A contact can supply more than the local connected component. g/x/y intersect the **complete** inward-rounded dead set for each inequality, then union all discovered obstructions. The two roots of p·u=h on the unit circle, up to positive scale, are hp ± sqrt(|p|²−h²) perp(p). Folding by octant and comparing to three fixed slopes finds both root bins without inverse trigonometry. Omit each uncertain root bin, including the case where both roots are in it. A single face load feeds four independent polar tests. The 16 bytes of live masks are local logical state. No persistent list per pixel or claim about register allocation follows. The last sampled operation still traverses hardware. The inherited history buffer and structural atlas remain charged.

The scaled schedules allocate ceil(n m) independent-shift sites to surviving support of mass m, where n is the nominal quota per stratum. This seeks comparable absolute precision while spending fewer rays. For IID Bernoulli visibility with surviving probability m and lit fraction p, the variance at m n samples becomes p(1−p/m)/n. This calculation does not predict the variance of a shifted lattice over varying GGX, nor the radial variance of sharing one latitude. More azimuth samples alone cannot drive the latter to zero.

The design-only probes in d/u/v bisect the surviving cyclic interval or test the other side after a miss. g/x/y choose a spread of azimuth ranks inside the current packed survivors, alternating polar strata and redirecting from empty ones. Their observations select support only and are fully charged. These bounded schedules intentionally stop learning before the final residual batch. In a/b/c/e/l/f a cancellation vote selects at most one paid hit for each following batch. This leaves opportunities unresolved when the vote misses a useful minority. Discarding a restriction must only grow the remaining domain.

## Reading the measurements

The [clock table](surviving_clock.csv) is native 3840 × 2160, opaque finite sources, M5 Pro on AC, macOS 26.4. Each order launches a fresh offscreen process per mode and consumes four states including the first. Reverse the order for the second pass. Town and Kitchen use 0, 1, 5, 6. Sponza uses 0–3. No repeats or generated frames count. These short engineering screens include ordered command completion, assembly measured separately in setup, actual per-state updates and output. They do not establish sustained presentation or input latency. For a lifetime L frames, setup amortization adds pre/L ms to mean. Compile is inside pre. First includes the first frame. Metal and RSS are maxima in overlapping decimal MB. The [separated stages](surviving_stages.csv) insert command boundaries. Discovery is the GPU cell build. Delivery includes the residual fragment operation, material response, publication and output. Do not subtract clocks across builds to price a single multiply or a single hit.

The [audit](surviving_audit.csv) uses separate, deliberately expensive native shaders over 0–1. All counts refer to the changed incomplete branch. Rays include probes and exclude diagnostic replays. Mass4096 sums per-launch masses truncated at 12 fractional bits. Empty, thinBands and split count empty strata, positive strata with under 1/16 mass, and disconnected strata (up to floating seam handling). In j/k these are **final** supports after prior rays already executed. A reduction there cannot retroactively remove those rays. Hit order and publication scores can change later histories. The first-prefixed fields isolate common cold inputs.

A launch hash selects approximately 1/4096 of those calls. Reference is independent **sampling** with two 1,024-point full-cap shifted lattices through the same hardware and material contract. It is not independent geometry. Record returned single-source RGB including radiant intensity and solid angle, before display, subsequent throughput or summation over lamps. RMS pools eight test shifts against the mean reference. Floor is half the reference split RMS. Sigma is pooled within-launch sample deviation. Shift averages signed channel error. SE treats sampled launches as independent and is descriptive because neighboring sites and repeated states can correlate. MeanError is the RMS after averaging all eight shifts. Positive and negative sum the first-shift red correction separately for the band estimators. Thin counts sampled launches with 1–16 front-facing open probes of 2,048. Miss counts all-zero or nonpositive RGB estimates over their eight shifts, including finite sample failures with no excluded open direction.

For bands, test the exact support used for that batch. For sampled rings, independently probe the **final** monotone surviving set at the actual latitude, separately from the full-cap quality reference. RingRadial compares dense estimated ring truth with full-cap truth. RingAngular compares the first estimate with ring truth. Their errors can correlate. FalseDead tests even backfacing omitted directions against opaque hardware. Across all exported rows there were 451,035,136 reference probes including repeats, with no open direction found among 44,080,180 excluded probes and no observed local envelope violation. These are correlated and often duplicated checks, **not** independent evidence at that sample size. They cannot rule out an unsampled gap. Mean agreement is also unresolved. Town y64 has signed shift +.000040 against descriptive SE .000014. Its matched no-discovery z gives nearly the same shift. Repeat with new shift families, more independent references and fixed launch cohorts before attributing it to the transformation. Viol checks sampled response against the local coefficient envelope. VerifyChanged and VerifyPeak compare the first rendered state of instrumented versus ordinary execution where present. These are diagnostic audits. Missing probes and any unexplained discrepancy preclude an exactness claim.

The [physical crops](surviving_image.csv) compare uninstrumented direct-only output against independent Cycles CPU, two 256-path halves, no later bounces, fixed 240 × 240 regions on native states 0 and 1. Split is half the display difference between halves. Crop and motion are RGB code RMS and consecutive difference RMS. Site gives state and full-frame coordinates of the worst crop discrepancy. RGB gives tested, pooled reference and both halves. Delta fields describe entire native images versus the first listed mode in each run, without an independent full-image truth claim. Sampling, coverage, material filtering and endpoint conventions differ from Cycles. No blind normal-speed motion acceptance follows.

## Physical readback

![Kitchen native crop across two states](surviving_kitchen.png)

[Country Kitchen by Jay-Artist](../../benchmarks/aspect-world/assets/second/LICENSE.txt), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/), via the [adapted Mitsuba packet and modification notes](../../benchmarks/aspect-world/assets/README.md). This derivative uses changed geometry coverage, materials, lights and camera. The panel shows two cropped states with labels and slowed playback.

The retained panel is the post hoc high-quota check requested after the paired timing result. z256 → y256 improves the **point estimates** of spatial / temporal error from 2.597 / 3.454 to 2.571 / 3.409 display codes. This difference is small relative to the reference split. Both still miss one silhouette by 117 codes (red 187 versus pooled 70). Over the complete native pair y differs from z by up to 199 codes with motion differences also reaching 199. Whole-frame physical truth and the significance of those differences are unresolved. Most improvement over H comes from the higher-quota shifted foundation. Crediting that improvement to discovery would be misleading.

At nominal 64, H has visible bands. Independent shifts break up those patterns and add conspicuous grain. Both tested packed candidates regress the measured motion score against H. On Kitchen, H’s spatial / temporal RGB RMS against Cycles is 4.01 / 4.67 display codes. S is also 4.01 / 4.67. g rises to 4.61 / 6.35 and y to 4.20 / 5.74. The independent split proxy is 1.07 / 1.41. Even the continuous a gives 4.06 / 5.59. The fully progressive j gives 5.95 / 8.24. A common large silhouette discrepancy survives. Near (638,531), state 1, H returns red 186 against pooled 70 and g returns 183. Across the full state pair, y differs from H by up to 246 codes and by up to 262 in the change between states. These differences alone cannot assign which pixel is closer to truth.

Town H and S give 5.89 / 7.74, g 6.18 / 8.17, y 5.98 / 7.87, j 7.20 / 9.73 and the reference split 0.67 / 0.94. All miss a local edge by 148. The independent checks do not justify a higher-fidelity claim. The ordinary shifted control r also regresses both rooms. A substantial share of the visual loss is sampling organization. A narrow aperture retained mathematically may still receive no draw.

## Reproduction

Use the World dependencies and public inputs in [Progressive](PROGRESSIVE.md) and [External Ray](EXTERNAL_RAY.md). The original Town/Kitchen engine input fingerprint was `4c11174ae76a0ce768ec5ceb7f762022de2b6cb7eba9815fd69b5bb722d53a40`. The measured setup used Python 3.12.9, NumPy 2.5.5, Pillow 13, Xcode command-line tools and Blender 4.5.2. No private workload enters these tests. Run from this directory. The full script fetches public Sponza as in the existing external recipe. An already imported public packet may be supplied with `--packet PATH` on its Sponza command. It writes scalar tables to a new directory. Discard duplicate reruns. Source patches, logs, packet copies and native images are temporary. To regenerate just the displayed lossless two-state crop, use the image command below. The case name second denotes Country Kitchen.

```sh
python surviving_test.py
python surviving.py town --audit 'g64 y64' --verify g64 --audit-frames 1
python surviving.py second --images 'z256 H64 y256' --plate /tmp/inspect-kitchen.png
sh surviving_screen.sh /tmp/aspect-survival-tables
```

The host checks enumerate a two-draw conditioned estimator with both residual signs. They also cover two separated gaps with combined width 0.0000024 turns, overlap, the weighted inverse map, conservative bins, 120,000 octant inequalities, 100,000 randomized band thresholds and independent quadrature of the transverse first moment. They are isolated correctness checks. They do not measure scene performance. All strategy additions are project code using the existing World and benchmark dependencies. The Kitchen crop inherits the [scene distribution constraints](../../sdk/PROVENANCE.md).

## How lost area becomes paid work

Kitchen, states 0–1 combined, nominal 64. The rays, material and extra-probe columns count millions of actual operations inside incomplete readers, including probes. Each route has about 13.2 million such calls. The surviving fraction comes from the hashed sample, after the last discovery in each stratum. Error is linear RGB RMS against dense hardware. A ring fraction describes its sampled latitudes only.

| Route | Survives | Rays | Material evaluations | Extra probes | Error |
|---|---:|---:|---:|---:|---:|
| r, full | 100% | 831.9 | 308.1 | 0 | .02739 |
| a, continuous bands | 77.1% | 798.1 | 360.0 | 0 | .02531 |
| j, update after each hit | 42.4% | 753.8 | 445.7 | 0 | .06651 |
| k, packed after each hit | 50.6% | 758.3 | 398.5 | 0 | .06935 |
| u, two per ring | 67.8% | 686.2 | 313.4 | 102.4 | .03506 |
| g, two shared | 73.6% | 651.3 | 310.4 | 26.1 | .03561 |
| x, six shared | 57.6% | 570.4 | 311.5 | 76.0 | .03567 |
| y, two over whole bands | 78.8% | 693.0 | 309.8 | 26.1 | .02581 |

Three distinct costs explain the gap. First, j has already paid for much of the evidence by the time it can exploit it. Even its largest final area reduction saves only 9.4% of r’s rays. Second, forcing a fixed count onto survivors redirects failed probes toward expensive positive material evaluations. j raises those by 45%. Third, dropping ring detail to cut work can leave precision limited by the four latitudes. j encountered split support in 30.2 million strata and positive surviving mass below 1/16 in 6.4 million. A single coarse interval would discard real opportunities for conditional sampling. Yet the noise and total work make this implementation unsuitable.

There is useful narrow-support evidence. In 42 Kitchen sparse launches, r64 misses 267 of 336 trials and has .00734 RMS. a64 misses 199 and reduces RMS to .00391. j64 misses 194 but errors rise to .00578. y64 misses 269 at .00886. This is a sampled subset. At 256, y improves to 132 misses against r’s 142, RMS .00230 versus .00274. Town shows no uniform gain. At 256, y misses 107 versus 116 but has **higher** sparse RMS (.0000712 versus .0000631).

The integral is a useful correctness exercise, with little measured benefit under this predictor. Kitchen c64 applies both red signs (+28.38 and −1,313.02 summed across sampled first estimates). Its pooled RMS .02528 barely changes from a’s .02531. Its lower count of 101 sparse misses is misleading. The model can return a positive result without sampling actual light. On launches with no positive dense reference, c has RMS .00133 versus .000102 for a. There are 1,941 estimates with at least one negative channel. Clipping those before the next consumer would change the mean. The conservative scalar signal is also too loose for a general stop. Kitchen’s mean upper envelope falls from 30.54 in r to 21.70 in y and 20.68 in a, against received means near .28. A grazing glossy upper bound can dominate a small surviving area.

In Town, j removes 22.1% at sampled rings versus g’s 2.8%. Six shared contacts x reach just 5.6% and use more rays than the ordinary shifted rule. The same schedule that reduces exploration in Kitchen therefore adds work here. The [audit table](surviving_audit.csv) includes failed support and the count of declined updates. The decline category includes repeated witnesses, capacity, near or far trim, angle uncertainty and no incremental removal, depending on schedule.

## Decisions and open work

* **Failed appearance gate.** Keep guarded H, ordinary hardware and [discrete contact schedules](SURVIVOR.md) available. A different quadrature pattern changes noise even without discovery. The next continuous test should retain the original two-dimensional stratification and its known temporal behavior while restricting only local corrections. Measure local error, support and complete cost on the same rule with discovery on and off.
* **Mathematically inadequate for arbitrary accuracy.** Increasing only azimuth count on four randomized rings converges to the four-latitude answer conditional on that draw. A radial discontinuity can remain entirely between the sampled latitudes. This defeats a general per-frame convergence guarantee. The expectation across genuinely independent latitude shifts is a separate property. Refine radial intervals near observed support changes while keeping an independently sampled complement.
* **Insufficiently optimized.** Re-reading face geometry, roots and reallocating support inside the fragment loop can erase real savings. The measured compact and shared routes isolate implementation opportunities. A useful next lowering would convert each contact once into a cheap restriction shared by neighboring receiver evaluations with explicit validity under edits. Charge construction and validation before claiming independent component value. No unavoidable cost floor or fundamental economic rejection follows.
* **Unverified visibility and ordering.** Numerical margins do not certify adversarial grazing, coincident, cutout, curved, deforming, transparent or refracting geometry. Reconcile audit versus delivered differences with ordered geometric replay. Keep actual first contacts for lit material, absorption, hidden donors, reflection and transmission. A blocker along a shadow ray cannot identify the surface that sends radiance back. The exit test below covers new opaque shadow connections after ordered refraction. Extend delivery to light paths through glass and converged independent multibounce references.
* **Inconclusive frontier and transfer.** Tighten the GGX envelope before using it to stop work. Check signed means across fresh randomizations, downstream clipping and exposure. Resolve missed sparse energy, temporal errors, full-image convergence, history dependence, abrupt edits, long-run resources and perceptual comparisons. Repeat with tuned adaptive, importance and temporal competitors, an external equivalent hardware-ray consumer, additional public workloads and another GPU. The paired Kitchen source-radius operation screen below fills the initial sensitivity gap here. Extend it to matched physical images, motion and other source shapes. Keep the complementary discrete study separate. No standalone or cumulative 3–5× acceptance, portability, originality or SDK release follows here.

## Compatibility follow-up and prospective decisions

These additional checks do not reopen the failed appearance gate. Freeze Kitchen states 0 and 1, native 3840 × 2160, and the existing 240 × 240 region at (480,480) before testing. Insert only the authored transmitting vessel from the external [Khronos packet](GLASS_PATH.md) by translation. Its original companion flowers have 3,818 cutout triangles and the remaining 3,200 triangles are all glass. World’s opaque finite-source compiler must reject the cutouts. The composite retains the entire Kitchen and changes neither mesh scale nor optical properties. Keep both asset licences with any reproduction. See [Kitchen provenance](DOMAIN_SCENE.md) and [Vase import](../benchmark/hard.py). This deliberately adapted compatibility test does not count as another independently authored environment.

Require a real ordered entry, exit and opaque landing with nonzero path weight. Admit only unresolved direct connections whose whole bundle separates from glass. Count paid delivery changes against previous H64 and matched z64. Test for unexpected changes outside routed pixels, repeated output drift, failed exclusions, and weighted error against dense hardware. Compare native local display and consecutive change against two independent Cycles seeds. Nonzero actual delivery establishes only compatibility. A competitive result would additionally require both timing orders to win, no worsened measured errors, no unsupported changes or missed support and independent validation. Stop after this small pair regardless of outcome.

Separately scale both Kitchen lamp radii by 0.5 and 2 at unchanged radiant intensity settings. Keep the prior z256 and y256 schedules, states 0, 1, 5, 6 and opposed timing orders. Use two states for the dense operation audit. Reuse the nominal study. Check whether residual work and changed-frame cost still fall and whether physical-operation error worsens. This sensitivity screen cannot establish matched image fidelity.

### Ordered refraction feeding opaque shadow integration

[Executable](surviving_exit.py). Eric Chadwick’s [original CC0 vessel](RAYS.md) is 14.106 cm tall. Translate its bounding-box centre onto the Kitchen ray through (600,600), 0.72 m in forward depth. This is a placement for seeing transmitted light, without a new room, handcrafted apertures or a claim about furnishing. A separating-axis check against every Kitchen triangle box at both states rejects interpenetrating placements. The vessel stays fixed. Ordinary independent camera, lighting, material and Kitchen motion continue.

Use the original ordered eight-interface World model, including its side checks, Fresnel weights, medium changes, primary mirror and total internal reflection. Keep ordinary ordered queries through entry, exit and all earlier walls. After at least two steps, successful refraction back into air, positive throughput and an actual opaque landing, test the **new direct connection**. The old shadow answer never identifies the landing.

Use the entire current finite sphere and displaced origin. If their coordinate ranges lie strictly on one side of the glass bounds with 2 mm clearance on any axis, their convex hull also separates. This sufficient test is cheap and conservative. Acquire the extrema at assembly and embed them in this diagnostic shader. Reject moving glass in this build. A production implementation would rebind after motion and include all transmissive owners. Retain H’s ordinary complete shortcuts and leave all uncertain bundles on World’s existing path. The original finite-light leg is binary and thus omits illumination through intervening glass, including refracted caustics. The test preserves this limitation and cannot certify those paths. Neither a transparent contact nor an unordered buried hit substitutes for ordered transport.

Across the two states the instrumented path follows 742,448 transmissions and 225,406 total internal reflections. There are 198,292 positive-throughput opaque landings after exits, including 170,259 at step index three or later. At the hook after earlier shortcuts, 281,441 of 376,359 bundles separate from glass. All remaining 94,918 stay conventional. The admitted operation reaches 95,085 and 88,826 output locations. z64 traces 17,973,254 segments. y64 traces 16,773,849 including the hardware work from 558,851 probe attempts, leaves 24,548 empty strata and increases response evaluations slightly from 8,610,483 to 8,629,427.

The same 4,384 sampled launches test 8,978,432 dense directions. All 912,367 discarded checks were dark. No sampled envelope violation appeared. Weighted single-source linear RGB RMS **worsens** from .007434 to .007567 (split proxy .000582). Eleven sparse launches give 69 → 76 misses over 88 shifted trials. Signed mean differences from dense are −.0000224 / +.0000048 with descriptive launch errors .000038 / .000038. These are lamp responses before camera throughput. Sampling and finite-precision caveats above still apply.

**Paid result, M5 Pro, native 4K, AC 100% at both endpoints.** Each route runs states 0–1 twice in opposite route orders. Complete means cover active native frames after setup, including dynamic updates and completion gaps. Four frames per route make tail and cache estimates weak. No claims about display, sustained throughput or latency.

| Route | Mean ms / FPS | First / reverse mean ms | Median / p95 ms | GPU ms | Initial domain compilation / first completion ms |
|---|---:|---:|---:|---:|---:|
| Previous guarded H64 | 222.33 / 4.50 | 234.19 / 210.46 | 226.60 / 242.04 | 220.63 | 2,808 / 5,973 |
| Ordered exits with ordinary shifted z64 | 234.11 / 4.27 | 232.68 / 235.55 | 235.55 / 256.48 | 232.28 | 2,813 / 3,251 |
| Same with progressive y64 | 262.05 / 3.82 | 261.84 / 262.26 | 262.26 / 286.90 | 260.45 | 2,827 / 3,292 |

The 1.20M net ray reduction over two states accompanies a **1.12× slowdown** against z and 1.18× against H. It is a whole-shader comparison. Additional code can affect unrelated rays through execution state. Do not assign that entire cost to the changed calls. Frame updates averaged .043–.045 ms, sampled Metal allocation 571.6 MB and peak RSS 775.7–775.9 MB (may overlap). First completion includes initial domain work and variable compiler startup. Source build, public download, packet assembly and the extra static glass bounds calculation (~60 µs) are outside frame and launch clocks. The diagnostic mask and audit buffer are absent from timing.

**Actual delivery confirmed.** The instrumented z and y routing masks match. Against z, y changes 50,915 and 46,126 pixels, all on routed sites. The largest difference in this run is +55/+50/+35 codes at state 0, (513,625). An independent double-precision nearest-intersection and Snell replay selected retrospectively there traverses four glass interfaces (zero-based triangle IDs 1444551, 1444535, 1443733, 1443752), then opaque 1222499 at about (−1.6551,.5748,−.2429). This confirms the path type at one extreme. It cannot establish bitwise agreement with hardware through every event.

**Repeatability fails.** Two ordinary y launches differ at five pixels across both frames, peak five codes. z audit differs from ordinary at three pixels, peak three. y audit matched the first ordinary pair but also differed from an earlier ordinary state 0 at four pixels, peak five. Resolve ordered path disagreement and witness-dependent reallocation before relying on exact replay.

![Native crop, two consecutive states held for inspection](surviving_exit.png)

Each column shows the same unscaled 240 × 240 crop of the native film, animated slowly. Credits and adaptations above. Compared with H’s bands, both shifted controls show grain. The vessel bottom and transmitted detail remain visibly different from Cycles, which is itself noisy. The separate Blender 4.5.2 CPU reference uses the same packet lights with finite radii, two independent 64-path splits combined before display, eight transmission and total events, one glossy and zero diffuse bounces. Its material, branching, filtering, subpixel sampling and treatment of further light paths differ. This is a limited physical check. Its cropped CPU work supplies no external speed comparison.

| Display RGB RMS in code values | Both frames / consecutive change | Routed subset / change on common routed pixels |
|---|---:|---:|
| Previous H64 | 30.734 / 28.067 | 32.017 / 28.467 |
| z64 | 30.367 / 28.135 | 31.587 / 28.550 |
| y64 | 30.354 / 28.119 | 31.572 / 28.532 |
| Cycles half-split proxy | 11.447 / 14.041 | 12.266 / 15.089 |

Keep the earlier ordered renderer. The screen establishes actual delivery after transmission and fails the speed, repeat and local weighted-error gates. Comparable visual accuracy remains unresolved. Next test would need a converged transmitted reference, direct reconciliation of disputed paths, separation of coverage noise and material error, and a route that bounds and schedules work without slowing unrelated shading. Light-side refraction, moving transmissive bounds and arbitrary ordered ownership remain open.

The compatibility gate concerns actual use only. These shadow decisions cannot accelerate finding the glass interfaces. Previous Godot 4.7.2 results on this Mac cover the separate opaque point-lit [Vase](GLASS_PATH.md) at 2.770 ms / 361 FPS and [Kitchen](EXTERNAL_RAY.md) under the different lights above. There is no matched external timing for the composite. A competitive claim would require the same glass, finite sources, ordered transport and output in an independent renderer. Classify optical equivalence and commercial value as inconclusive.

### Source radius changes how much a contact explains

Kitchen direct-only. Each entry is z256 → y256. Radius scales **both** spherical emitters. Two-state totals include discovery. Later histories can change which calls remain unresolved. Only the first-state RMS and sparse columns use a common cold population. RMS is linear per-lamp error over eight shifts against dense hardware, with half-split reference proxy in parentheses. Sparse counts are missed positive trials. Material counts include only the incomplete operation.

| Radius | Incomplete calls M | Rays B | Material evaluations B | y remaining mass | First RMS | Sparse misses |
|---|---:|---:|---:|---:|---:|---:|
| ½ | 11.560 → 11.162 | 2.946 → 1.922 | .9783 → .9736 | .669 | .004999 → .004741 (.001352) | 112 → 115 / 304 |
| Original | 13.617 → 13.233 | 3.441 → 2.670 | 1.2359 → 1.2323 | .793 | .008757 → .008432 (.002172) | 62 → 62 / 152 |
| 2 | 17.831 → 17.584 | 4.512 → 4.021 | 2.22155 → 2.22156 | .897 | .014148 → .013948 (.002667) | 63 → 57 / 176 |

All three paired speed differences hold in both orders, with nominal clocks reused. Eight completed native dynamic frames per route, same AC hardware as above. Again z → y. These are whole-frame gains on different quadrature, with unresolved matched image quality. Compared with the earlier nominal H64 in the opening table, high-accuracy schedules remain much more expensive.

| Radius | Complete ms / FPS | Ratio | GPU ms | p95 completion ms | Domain compilation / first completion ms |
|---|---:|---:|---:|---:|---:|
| ½ | 799.08 / 1.25 → 593.68 / 1.68 | 1.35× | 798.04 → 592.69 | 818.71 → 623.15 | 2,829 / 3,815 → 2,806 / 3,581 |
| Original | 795.17 / 1.26 → 668.77 / 1.50 | 1.19× | 794.13 → 667.67 | 855.62 → 731.58 | 2,785 / 5,402 → 2,796 / 3,620 |
| 2 | 1,001.65 / 0.998 → 924.90 / 1.08 | 1.08× | 1,000.62 → 923.68 | 1,035.61 → 959.25 | 2,830 / 4,034 → 2,849 / 3,943 |

Frame updates stayed under .05 ms on average, sampled Metal allocation near 571 MB and peak RSS 773–775 MB. At half radius the two route orders gave means of 810.32 → 601.93 and 787.85 → 585.42 ms. At double radius they gave 1,004.40 → 928.26 and 998.90 → 921.54 ms.

The common cold checks cover 1,408 / 1,644 / 2,177 launches. Across both states there were no sampled false exclusions or envelope violations. y excludes 1,856,847 / 1,371,864 / 937,084 checks out of 5,453,824 / 6,475,776 / 8,693,760. One encountered face explains progressively less of a larger emitter. Even with a small source, material evaluation barely changes. The modest RMS differences and mixed missed-energy counts cannot establish equal physical appearance. Godot’s point lights cannot sweep this operation. Keep the external context above separate.

### Reproducing both extensions

Use the same dependencies and power conditions as above. The first command also requires network access for the pinned public Vase import, or an existing `hard.glass` packet passed with `--vase`. The image check uses Blender 4.5.2 and the same two-state native camera. Use a disposable destination instead of the optional panel if you do not need the illustration.

```sh
cd world/strategy
python surviving_exit.py --clock --audit --images --plate surviving_exit.png
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for r in 0.5 2; do
    python surviving.py second --radius "$r" --modes 'z256 y256' --audit 'z256 y256' --table "$out/$r.csv"
    cat "$out/$r.csv" "$out/${r}_audit.csv"
done
```

Clocks and audits may run as separate invocations. Keep the exit audit and images together for the pixel mask comparison. The scripts delete temporary compilations, full images, masks and reference buffers on exit. Do not retain downloaded assets or logs as research evidence.
