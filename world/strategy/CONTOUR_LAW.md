# From connected surfaces to exposed apertures

**Scope correction.** Historical `--bypass` disabled diffuse bounce but left metallic returns active. Town has no metallic draws. In Kitchen the sparse GPU recorder can capture a reflected landing before the camera receiver. Replay can then address that input through a primary slot, subject to the ordinary containment check. These measurements cannot isolate primary-only work. Keep the original command for reproduction. See [the corrected comparison](PERSISTENT.md) for explicit direct-only controls.

[World geometry compiler](../engine/contour.h) · [GPU contour law](../engine/contour.metal) · [Reader](../engine/domain.metal) · [Diagnostics](contour_law.py) · [Complete comparison](CONTOUR_FRONTIER.md) · [Independent complexity survey](CONTOUR_ORACLE.md)

**Result.** [Method 36](#retain-the-certain-part-of-a-ring) recovers 151 of 160 sampled narrow misses in the admitted general class. Most mixed calls still never reach that class. Relative to the preceding contour law, the eight-pose time is nearly unchanged in Town and rises about 4% in Kitchen. No joint speed and physical-quality win.

This experiment asks whether an entire group of surfaces can disappear, block the source, or become a few moving boundaries **before** it consumes an entry per blocker. The consumer is actual finite direct lighting. Keep all variants experimental. The [previous law](DOMAIN_LAW.md) gives the packet, bias, cone bound and material contract. The comparisons below use its two public moving configurations with two luminous spheres each. Glass blocks these binary segments. Ordered material hits, transmission and alpha need different support.

## Structure and validity

* At import keep World triangles for hardware fallback. Weld convex opaque patches as before. Group spatial subtrees of up to 16 patches sharing translation. Store paired incidences by exact endpoint coordinates. This works across material batches, folded surfaces and holes, including multiple disconnected pieces in a group. Edges crossing groups and T junctions remain. Storage and construction stay linear and approximately T log T respectively in triangle count T. Reuse the same list at every angular accuracy.
* Each frame rebind translations and refit the small top tree. Camera, light and opaque shading edits preserve the structure. Changed positions within a group, topology, opacity or independent motions inside a group require recompilation. There is no dynamic deformation compiler here. Screen methods 30–33 rebuild box laws each frame. See the [occupied receiver investigation](OCCUPIED.md) for camera-independent placement, invalidation and indirect use.
* Descend only nodes intersecting a conservative common-depth bundle from a receiver box to the **whole sphere**. Endpoint tests run both ways. A contour group must lie between the complete origin and endpoint sets on one axis with launch and termination margins. Decline uncertain projected face orientation anywhere in the box. This is stronger than necessary. Failure descends into ordinary child bounds and patch tests.
* Orient every projected face to contribute positive coverage. Across a common physical edge subtract the two incidences after this orientation. Equal and opposite contributions cancel even on noncoplanar folds. On silhouettes they can add to ±2. Block where the signed layer count is positive. A closed shell can cover twice and an open sheet once. Parity would incorrectly open holes. The operation counts binary support once regardless of overlapping depth. It cannot identify the nearest owner.
* Method 30 computes layer count by signed horizontal crossings in perspective. The transverse endpoint comparisons and the oriented line tests are moving predicates bounded over the entire bundle. An auxiliary crossing can vary even where the true finite side is irrelevant.
* Method 31 instead counts layers once through a generic interior anchor. Each remaining oriented side AB changes this count only at a zero of `((A−O) × (B−O)) · (Q−O)` for receiver O and endpoint Q. The [box bound](DOMAIN_LAW.md) eliminates constant signs. On a zero, the projected endpoint lies on the supporting line. Use the two transverse coordinates to test whether it is on the finite segment there. Endpoint signs strictly to the same side on one axis exclude it. Strictly opposite signs on one axis include it. Descend on ambiguity. Over this connected domain the count at any query equals the anchor count plus the signed changes of those retained indicators. This replaces projected polygon reconstruction and variable auxiliary crossings.
* Reduce positive count to a truth mask, remove irrelevant inputs, and union at the reader after rebinding edge planes at its actual position. Four variable tests per local expression, ten records per box, four final tests and a walk cap limit reach. Overflow can still retain one-sided exclusions where complete terms survived at the reader. Trace the unresolved complement in hardware. A failure to build a complete box generally loses those exclusions. Integer layer algebra is exact away from boundaries under the above conditions. Coplanarity, visibility margins and near-grazing signs in this implementation remain numerical. Hardware comparisons sample those risks.

## A reusable opening and its residual

A mask is a local visibility function. For a smooth cap, one exposed edge or a separated pair, reuse [projected moments](DOMAIN_LAW.md) and one representative material response. This approximates the shifted launch and material variation. On remaining one-edge or two-edge union cases method 31 slices the actual near-endpoint circle at each polar cosine, intersects the surviving arcs and maps a uniform variate through their **combined** length CDF. Multiply the returned response by that length divided by 2π. This preserves angular mass when a fixed azimuth would miss an opening. It cannot rescue unsampled radial support. General masks test the same finite spiral as hardware. These quadratures have deterministic error. Neither the aperture nor its sampling map needs the original triangle list after binding. They currently live inside the World shader.

Method 32 adds an adaptive fallback. On unresolved calls above eight sites it spends four pilot rays. Reduce the remaining count to max(4, ceil(N/8)) only when some channel stays strictly positive and all ranges are within 8% of peak. Otherwise use all N. Charge pilots separately. Missing thin dark structure is still possible. Method 33 uses full nominal sites. Reorder unresolved ones in Morton order on the disk. A hardware blocker identifies an opaque core via an imported primitive-to-welded-patch link. Reuse the **entire patch** to prove full or partial blockage with both endpoint margins, including subsequent rays landing on different original triangles. Change that local exclusion on later hits. This is an inscribed exact opaque surface, with other geometry as residual. It does not fit solid interior proxies or reconstruct concealed openings. It requires disjoint aligned index spans.

Related foundations include [the visibility skeleton](https://www-sop.inria.fr/reves/Basilic/1997/DDP97a/DurandDrettakisPuechSig97.pdf) and [incremental backprojections](https://www-sop.inria.fr/reves/Basilic/1997/LD97/LoscosDrettakis97.pdf). Directed edge cancellation, winding count, conditioning and spatial ordering are established techniques. A candidate transferable operation is compiling the finite segment jumps over a moving origin domain into one small mask shared by an integral, sampler and fallback. Prior art, practical advantage and independent adoption remain open. Keep this out of the SDK until it competes under actual edit lifetimes.

## What reached production lighting?

Frozen World `f74f409443e21aa8` on Apple M5 Pro. The audit samples one hash stratum in sixteen of [native primary records](DOMAIN_LAW.md), first eight states, both lamps. The replay keeps the first 16² pixels of each 32² block and excludes 32 final slots for counters. Counts weight receiving calls, not distinct boxes. Nominal 16 sites. Mixed means the hardware spiral actually observed both open and blocked eligible directions.

| Reader | Town mixed admitted / 489,075 | Kitchen mixed admitted / 508,429 |
|---|---:|---:|
| Previous patch law 23 | 1,711 | 5,416 |
| Projected crossings 30 | 1,967 | 9,841 |
| Finite jumps 31 | 2,107 | 15,226 |

The jump law reaches 1.23× / 2.81× as many observed mixed calls, yet only 0.43% / 2.99% of them. Projected crossings are especially misleading in Town. They produce 276,585 nonconstant truth tables but admit only 1,967 sampled mixed calls. Many abstract sign combinations are unreachable.

On every admitted partial, also trace a distinct 256-site spiral with shifted phase through hardware. Call it narrow if 1–32 sites return clear above both horizons. This is a diagnostic proxy. It includes horizon clipping and can miss true support. “Contour” means an outline added a previously absent truth bit somewhere during assembly. It may later be redundant. Record positive actual material output before multiplying by source power. Each pair below is Town / Kitchen.

| Method 31 consumer | Calls | Observed narrow | Narrow missed by hardware 16 | Positive among those misses |
|---|---:|---:|---:|---:|
| Contour moment | 327 / 49 | 7 / 0 | 2 / 0 | 2 / 0 |
| Contour arc | 67 / 12,425 | 9 / 144 | 4 / 17 | 4 / 17 |
| Contour general | 235 / 5,424 | 31 / 132 | 17 / 45 | 0 / 0 |
| Other moment | 474 / 27 | 3 / 9 | 1 / 4 | 1 / 4 |
| Other arc | 678 / 236 | 11 / 15 | 1 / 4 | 1 / 4 |
| Other general | 1,115 / 1,714 | 144 / 134 | 63 / 35 | 0 / 0 |

Every listed narrow moment or arc returned positive. In Kitchen, five arc calls returned positive despite no open extra site. They need finer reference before calling them real light or leakage. Extending the arc transform to general truth tables could help up to 80 observed narrow misses in each packet. Only 1,350 / 7,138 calls of about 1.70 / 1.81 million would use it today. It addresses a real local quality failure but has little immediate performance reach. Method 23 recovered one / zero misses among its own admitted partials. Admitted sets differ.

For unresolved calls the retained complete terms alone suppress 8,359 / 196,459 eligible segments in 31. In 33 remembered cores suppress a further 433,418 / 3,823,969. The diagnostic substitutes an always-dark core for early whole-shadow return, checks that no previous nonzero sum was erased, and replays covered directions. No conflict or hardware binary difference was observed on those suppressed sites. It does not count other work saved after early return, such as rejected horizon tests. This is separate from disagreements on the complete partial masks below.

### Moving opening correctness

Two independently moving **sealed tapered shutters** leave a known front gap. Their back edges recede enough to be buried from the central receiver. A 262,144-stratum independent integration uses the actual near-sphere endpoint, launch offset, azimuth extent and on-axis material. Its display codes across five openings are [99, 11, 0, 131, 0]. The second gap is 0.003 scene units. The third overlaps and the last lies outside the cap.

At separately compiled orientations of 0°, 45° and 90° the ordinary 16-site spiral and 23 both give respectively [85, 0, 0, 127, 0], [104, 32, 0, 131, 0] and [92, 0, 0, 131, 0]. Methods 31 and 32 reproduce the reference codes at every orientation. Dividing each side into eight strips preserves the 0° result. Blackening outline reads makes all those cases black, confirming actual use. Disabling smooth moments to exercise the conditional sampler gives [98, 12, 0, 131, 0]. These are correctness fixtures only. Adding a buried third independently moving shutter breaks the reduction. Both methods fall back to the original 0° values and lose the narrow contribution.

### Where discovery fails

Among 486,968 / 493,203 unresolved mixed calls in 31, 486,018 / 463,113 hit a full ten-entry box. Count each earlier rejection reason once per affected caller. Categories overlap and early exits censor later failures.

| Event encountered before giving up | Town | Kitchen |
|---|---:|---:|
| No common axis certifies both endpoint margins | 354,310 | 344,978 |
| Uncertain orientation on a face | 110,138 | 261,466 |
| Anchor too near an edge | 1,339 | 914 |
| Cannot establish finite projected extent at an edge zero | 410,408 | 306,094 |
| Fifth group predicate | 0 | 24,403 |
| Reduced group would exceed remaining box records | 3 | 67,194 |
| Reader encounters a four-test capacity failure | 498 | 25,538 |

Increasing four bits alone cannot repair the dominant earlier failures. This does not predict the eventual capacity needed once those failures are removed. The [oracle](CONTOUR_ORACLE.md) estimates actual exposed complexity without these compiler constraints.


## GPU cost and implementation alternatives

Single AC sweep on the frozen host. Native 3840 × 2160 records as above, this time every selected block position, both lights, nominal 64. First four moving states for compact implementation ablations, excluding state zero from GPU means. No repeat or ranking confidence from three short timings. Prepared measures evaluation with materials and fallback. Rebuilt includes the entire native domain grid construction even though only one quarter of primary positions consume it. Grid cost also has its own dispatch clock. Do not add it to rebuilt. Hardware has no such grid. The [complete paired frames](CONTOUR_FRONTIER.md) include camera work, service gaps and independent Cycles quality and are the relevant product comparison.

The [earlier direct study](DOMAIN_FRONTIER.md) is historical context. Its 64-site Town / Kitchen complete times were 116.20 / 238.37 ms (8.61 / 4.20 FPS) for method 23 and 157.27 / 287.71 ms (6.36 / 3.48 FPS) for ordinary hardware. Its aggressive adaptive hardware was 64.47 / 177.65 ms (15.51 / 5.63 FPS), with different errors. Godot Forward+ Fast point was 3.369 / 8.519 ms (297 / 117.38 FPS). The Town Godot run used a different track and battery. Those point lights, materials and clocks cannot price this finite operation or its accuracy. An established external engine running equivalent spherical lighting on the same sequence remains missing.

| Operation | Town grid / prepared / rebuilt ms | Kitchen grid / prepared / rebuilt ms |
|---|---:|---:|
| Hardware spiral | — / 37.66 / 37.66 | — / 47.97 / 47.97 |
| Previous 23 | 0.64 / 28.56 / 28.95 | 1.10 / 32.27 / 33.21 |
| Crossings 30 | 2.92 / 29.51 / 32.30 | 5.76 / 31.97 / 37.74 |
| Jumps 31 | 3.50 / 28.42 / 32.01 | 9.14 / 32.19 / 40.88 |
| Positive pilot 32 | 3.45 / 28.15 / 31.66 | 9.15 / 30.65 / 40.41 |
| Remembered core 33 | 3.45 / 40.44 / 43.96 | 8.78 / 28.72 / 37.52 |
| Scratch additive jumps | 3.47 / 29.17 / 32.27 | 8.88 / 31.51 / 40.61 |
| Scratch component grouping | 3.47 / 28.74 / 32.13 | 8.40 / 31.31 / 39.77 |
| Scratch frustum peeling | 5.13 / 29.10 / 33.92 | 11.53 / 31.32 / 42.74 |
| Scratch general arc | 3.45 / 26.91 / 29.92 | 9.06 / 26.32 / 35.36 |

At equal nominal sites, method 31 costs 11% / 23% more than 23 on the rebuilt subset, while achieving 1.18× / 1.17× the full hardware throughput. Its grid discovers more useful structure without materially cheapening remaining evaluation. Against 31 the extra core logic in 33 reduces prepared Kitchen cost by 11% but raises Town by 42%. The two rooms have very different repeated blocker coverage. These comparisons include optical and execution differences. A tiny change in work on sparse paths can accompany larger shader scheduling changes. Separate each with repeated clocks and occupancy counters before attribution.

| One-time host compiler | Town ms / requested atlas MB | Kitchen ms / requested atlas MB |
|---|---:|---:|
| Previous 23 | 46.07 / 16.63 | 2479.50 / 145.84 |
| Jumps 31 | 51.09 / 18.08 | 2777.11 / 206.64 |
| Remembered core 33 | 52.78 / 18.20 | 2790.53 / 212.41 |

These single assembly samples include allocation and copy. The atlas includes mutable grid storage. The extra contour incidence costs about 1.46 / 60.80 MB and core links another 0.12 / 5.77 MB. CPU binding on 31 took 0.61 / 0.67 μs per update. Add 0.80 / 43.39 ms to 31 at 64 uses, or 0.014 / 0.77 ms at 3,600 uses from this sample. A new packet restarts that lifetime. Use the independent full sweep’s own import samples for its amortization.

### Grouping and execution

All scratch rows start separately from method 31 and run in a disposable build. The additive variant carries one integer per moving side, tests constant upper and lower layer sums, then expands surviving predicates into the truth table. This removes the sixteen simultaneous layer accumulators in the inner loop. Its unchanged optical algebra and nearly unchanged paid cost argue against optimizing that arithmetic in isolation.

Group the **post-weld** faces by shared exact edges within each motion group. Town has 227 components and Kitchen 1,633. Only 17 / 206 have every edge paired exactly twice with opposing orientation (16,890 of 27,730 / 281,299 of 1,174,067 faces). These are shell candidates. The test does not certify a simple solid or count envelopes hidden inside other geometry. Singleton sides number 1,875 / 35,109 and sides with more than two incidences 84 / 550. Geometrically closed surfaces can fail at split edges. A solid-only compiler would need extensive residual support.

Drop all material labels and orientation. Subtract the component minimum in double and compare sorted face vertex sets at stored precision. Exactly repeated translated component signatures would remove at most 0 / 626 faces (0 / 152 redundant components) from unique template storage on this test. Placements and differing illumination still cost work. This test says little about rotated, scaled, nearly translated or differently tessellated objects or repeated substructure within a component.

The component variant orders splits by component box centre before individual face positions. It still enforces the subtree size cap, so large components straddle many clusters. At most 41,922 / 1,770,328 incidence pairs exist globally. Spatial grouping retains 24,729 / 1,039,787. Component grouping retains 25,964 / 1,065,218 and admits 2,073 / 16,919 mixed calls, respectively −34 and +1,693 versus the spatial method. Pair availability does not imply cancellation. Opposing projections can double instead. Component census, repeat matching, ordering and assembly together cost 61 / 3,160 ms on this diagnostic. That includes analysis a deployed sorter could omit.

The peeling variant tests individual patch bounds before requiring slab separation and stable orientation. It interpolates the half width from receiver extents to source radius at the common segment depth, skipping irrelevant faces and removing their incidences. It also checks an ambiguous side's own box against that tighter frustum. A group that still fails descends normally. This targets loose slab and endpoint tests without rejecting source extremes. It currently scans patch vertices for bounds on the GPU. Mixed admission changes to 2,120 / 24,273, with 188 / 2,564 admitted among narrow calls by the original 16-site visibility criterion, up from 184 / 420. The implementation costs more in both rooms. Both peeling and component grouping still give two / three binary disagreements on extra partial sites. No nominal-site disagreement appeared in either.

In 31, unresolved mixed calls touching a failed slab test split as follows (again overlapping). A cluster box touches the launch box for 9,518 / 189,680, intersects the sphere for 338,553 / 200,882, and misses both despite failing axial separation for 23,587 / 152,714. These concern cluster bounds. No actual contact with either endpoint follows. Among transverse ambiguity failures, 176,016 / 185,493 affected callers have at least one candidate **vertex** projecting into the cap from the box centre. This is a genuine corner in the projected input, possibly buried, and the box centre need not be an occupied receiver. At least one failed side misses even the tighter box test for 35,324 / 28,940 callers. Better bounds alone cannot remove all finite endpoint variation.

### General openings

The general sampler slices any admitted four-bit mask, including overlapping occluders. Each moving inequality cuts the near-endpoint circle into constant signs, at most two events. Determine the signs just before azimuth zero and sort at most eight toggle events. Sweep once to classify spans by the same truth table. Coincident events enclose zero width. Invert the cumulative unblocked length, remap the azimuth and weight by its fraction of the circle. Simple cases retain the original reader. The general sweep has bounded storage and needs neither projected triangles nor a subdivision across origins. Each polar ring still needs its own sweep. No support guarantee between sampled rings follows.

A cheaper dominance amendment handles the buried shutter by comparing sums and differences of two normalized predicates across the sphere before adding another contour bit. It restores [99, 11, 0, 131, 0] at 0°. Across external calls it admits only 2,118 / 15,226 mixed, up eleven / unchanged. It retains both extra mismatches per room. The general sweep independently recovers [98, 12, 0, 131, 0] in all three buried orientations, even without dominance.

On the extra-site diagnostic the scratch sweep recovers 74 of 80 / 77 of 80 previously black narrow general calls. Four other Kitchen general calls are positive despite no extra open site. Evaluate unscaled RGB response before multiplying by source power. Against the 256-site hardware response on the same audit, the sweep reduces L1 error on 1,044 / 6,264 general calls, increases it on 126 / 634 and ties 180 / 240. Restricted to the narrow subset these are 152 / 242 better, 17 / 21 worse and 6 / 3 tied. These paired errors recompute the original spiral inside the same instrumented kernel. The eligible nominal segment totals differ by 2,505 / 1,260 between separately compiled diagnostics despite unchanged class and mixed counts. Avoid assuming identical floating decisions.

All 16,660 / 107,382 positive sampled general sites pass both mask and hardware checks. Compare total angular mass against 1,024 equally spaced midpoint mask tests on one polar slice per call. No difference exceeds 4.01 angular bins across 1,350 / 7,138 slices. At most four open intervals bound midpoint discrepancy by four bins in exact arithmetic. This checks inversion support and length separately, without proving every root or material integral. The apparent reduction in paid GPU time is much larger than expected from changing these sparse branches. Repeat with compiler and execution counters before attributing it to the sampler.

## Numerical failures and opt-in corrections

The original 16-site binary checks on complete masks showed zero disagreements. Extra shifted sites exposed two in 729,261 checked partial sites in Town and two in 5,088,000 in Kitchen. These are independent hardware queries at prescribed directions. They need not be sites used in the actual production estimator. The following double calculation intersects original translated triangles against the finite biased segment, then against the submitted rounded direction. The displayed coordinate is the native replay address. Largest channel is the absolute linear contribution of **one extra node**, including lamp intensity, if exposed.

| Pose, pixel, light, extra index | Mask / hardware | Double segment / submitted | Nearest triangle on submitted ray | Largest channel |
|---|---|---|---:|---:|
| Town 1, (3237,1760), 0, 63 | dark / clear | dark / dark | 11684 | 0.000835 |
| Town 5, (3718,1736), 0, 41 | dark / clear | clear / dark | 11646 | 0.000102 |
| Kitchen 1, (1962,1156), 1, 247 | clear / dark | dark / dark | 82419 | 0.00000538 |
| Kitchen 1, (2276,1898), 0, 168 | dark / clear | dark / dark | 335237 | 0.00206 |

These are grazing boundaries 0.23–1.68 scene units from the launch. The nearest mask sine is below 3.5 × 10⁻⁸ in each. The second Town site is inherited from the previous patch path and even direction rounding changes its exact intersection. The first Kitchen site leaks according to both double tests. Hardware agreement would still permit physical mistakes. The launch is already displaced, and the double replay tests that model. No claim about downstream perceptibility follows from a single weighted node.

Forming short edges from original local endpoints before crossing the launch vector does **not** remove these four mismatches. A guard band of sine 2 × 10⁻⁶ covers all four and flags 37 / 252 extra sites in the original run. This is empirical. It can repair a sampled binary choice against hardware at low fallback frequency in this subset. It cannot correct a biased analytic moment or certify a thin gap between sites. A material contact may require ordered double adjudication or interval arithmetic.

The second build `9a5e03f307ca3af5` preserves 23 and 30–33, with two explicit new selectors. Method 34 applies local edges plus the guard to sampled decisions only. Near a predicate boundary, issue an ordinary hardware query. Its original simple moment and arc rules still bypass this guard. Method 35 additionally enables general arcs. It takes the original hardware site for a general slice near a tangency, when toggle roots are within two millionths of a revolution, or when the remapped direction is uncertain or classified blocked. This per-slice choice depends on sampled position. It has no unbiasedness guarantee. A fallback site can miss a narrow contribution. Precision of existing simple treatments remains open.

The 34 point classifier would defer 37 / 252 of the extra sites. No remainder disagreed. Of the four raw failures, one in each room is on a simple mask used for integration or remapping, which bypasses point classification. They remain unresolved. At actual nominal sites, the guard sends an extra 3 / 40 eligible directions to hardware. Of 32,084 / 10,925,295 binary decisions checked inside that loop, none disagreed. These include clear classifications. No actual positive simple mapped site was blocked in 11,223 / 198,946 checks.

Method 35 recovers all rotated buried slit codes within one. In the external audit it gives away most of the gain. Deferring the entire ring affected 14,044 / 69,786 general slices and recovered just 17 / 2 of the 80 / 80 previously black narrow calls. No sampled disagreement appeared on 5,239 / 40,239 retained general directions. This is an implementation failure of indiscriminate fallback. A coincident seam can veto useful exposure far from its singularity.

### Short complete verification

Separate from the prospective frontier. First eight motion states in both rooms, one order, no presentation, native 4K, nominal 16. Serial wall means include the first draw and host gaps. Launch and structural assembly are separate. AC was reported at each endpoint with low and falling charge. Treat small differences as inconclusive. MB gives peak sampled Metal allocation / process RSS, which can overlap. Compare the [updated independent physical results](CONTOUR_FRONTIER.md) before interpreting any ratio. Godot point timings above remain application context.

| Room, 9a5e03 build | Mean ms / FPS | p95 / GPU mean ms | MB | Structure ms |
|---|---:|---:|---:|---:|
| Town hardware | 43.64 / 22.91 | 58.67 / 43.00 | 130 / 57 | — |
| Town 31 | 34.86 / 28.69 | 42.05 / 34.24 | 149 / 76 | 51.48 |
| Town 34 | 34.94 / 28.62 | 42.28 / 34.36 | 150 / 76 | 52.92 |
| Town 35 | 38.48 / 25.99 | 45.94 / 37.91 | 150 / 76 | 52.51 |
| Kitchen hardware | 63.77 / 15.68 | 73.47 / 63.03 | 357 / 162 | — |
| Kitchen 31 | 58.67 / 17.05 | 67.74 / 57.91 | 563 / 752 | 2791.82 |
| Kitchen 34 | 56.60 / 17.67 | 63.71 / 55.88 | 563 / 749 | 2831.91 |
| Kitchen 35 | 61.04 / 16.38 | 67.28 / 60.33 | 563 / 752 | 2801.84 |

Method 34 achieves 1.25× / 1.13× hardware throughput here before amortization. Method 35 is 10% / 4% more expensive than 31, with different support. The earlier policies and stronger adaptive alternatives remain in the complete frontier. Neither this shortened trajectory nor unmatched fidelity establishes a competitive win.

### Retain the certain part of a ring

Method 36 (build `0cb28dbe8c86b933`) replaces the all-or-nothing guard on **general** masks. Keep methods 34 and 35 available for direct comparison. Given displaced endpoint vector v, unit edge plane e and near-endpoint distance t, sweep the events of both

    e · v = ±2×10⁻⁶ (t + 0.0003)

for each predicate. This bounds the point guard's scale using the launch displacement. Between events, if the two sign words differ, assign the whole span to hardware. Otherwise use their common word to select clear spans from the truth table. The two sets are disjoint by construction. Coincident events have zero intervening width. Overlapping uncertainty bands, including internal seams, are counted once. The word for clear spans can include both disconnected holes and blocked islands at no extra storage beyond 16 events.

Sample one position in each nonempty set proportional to azimuth length, weighted by its own fraction of the full circle. Each draw's conditional density on its set is the reciprocal of total angular length in radians. The uncertain draw always gets a full hardware visibility test. Recheck the nominally clear draw if its actual point test is marginal or disagrees. This is a sum of two disjoint integrals. No subtraction, discarded positive term or duplicate power is required. A uniform phase would integrate the angular material response in expectation under correct classification even with a fixed phase shift between draws. World uses deterministic phases and polar strata. The margin is empirical, root calculations use float, and the original simple branches remain unchanged. A sub-resolution feature inside uncertainty can still be missed by a single hardware draw. Incorrect classification outside the band, missed radial support and ordered transmission remain open.

On the buried shutters at all three orientations the integrated branch gives [98, 12, 0, 131, 0], within one code, keeping closure exactly black. Compare the following 16-site diagnostics with fresh shifted 256-site hardware responses. This reference measures the same optical model and has its own sampling error. Counts refer to general masks on the new build, including those without a contour. A narrow miss means 1–32 extra open sites and zero open nominal hardware sites.

| General mask diagnostic | Town | Kitchen |
|---|---:|---:|
| Calls | 1,350 | 7,132 |
| Recovered narrow misses / observed | 74 / 80 | 77 / 80 |
| Recovered among contour-involved misses | 16 / 17 | 43 / 45 |
| Previously positive general calls made black | 0 | 0 |
| Positive nominal clear draws checked | 16,660 | 107,286 |
| Additional uncertainty draws, each requiring hardware | 18,709 | 78,621 |
| Lower / higher / unchanged RGB L1 error | 1,048 / 154 / 148 | 6,289 / 671 / 172 |
| Lower / higher / unchanged among narrow | 152 / 17 / 6 | 242 / 21 / 3 |
| Largest decrease / increase in unscaled RGB L1 error | .05326 / .00978 | .64872 / .15463 |

Every checked clear draw agreed with hardware and the original predicate. A ring per general call was checked by independent evaluation of the shifted inequalities at 1,024 azimuth midpoints. Both masses agreed within 8.01 bins (up to eight intervals), with total mass no greater than one plus 10⁻⁶. The numerical guard preserves the observed advantage of the scratch sampler while adding actual work. Nine narrow misses remain black. Four general Kitchen calls were positive despite zero extra open sites. This needs finer independent adjudication. Losses can be concentrated on individual high-response paths. These unscaled errors omit the lamp multiplier and cannot establish displayed accuracy.

| Room, 0cb28d build, same short protocol | Mean ms / FPS | p95 / GPU mean ms | MB | Structure ms |
|---|---:|---:|---:|---:|
| Town 36 | 36.17 / 27.65 | 44.32 / 35.53 | 150 / 77 | 53.84 |
| Town 31 | 36.24 / 27.59 | 44.26 / 35.64 | 149 / 76 | 53.14 |
| Kitchen 36 | 59.93 / 16.69 | 65.03 / 59.24 | 563 / 752 | 2814.38 |
| Kitchen 31 | 57.63 / 17.35 | 64.63 / 56.90 | 563 / 751 | 2803.46 |

Use the same-build 31 for attribution. The earlier same-track hardware clocks give indicative 1.21× / 1.06× throughput for 36 before import. At 64 uses the incremental compiler alone adds 0.84 / 43.97 ms to 36, bringing the comparison to 1.18× / 0.61× hardware. At 3,600 uses it adds 0.015 / 0.782 ms, giving 1.21× / 1.05×. These are different optical approximations, one short order, and separate builds. The [independent full images and motion measurements](CONTOUR_FRONTIER.md) cover only the methods and poses listed there. Do not transfer earlier complete scores to 36 where no corresponding reference was acquired. No general adoption or matched-quality conclusion yet.

## Decision and outstanding checks

* **Mathematically inadequate** for any guaranteed positive-opening claim based only on a finite spiral or the original two-edge reader. The sealed, moving, buried slit is a counterexample. The general map fixes azimuth coverage under exact predicates on a sampled ring. It cannot guarantee radial support, visibility lost to search caps, first-contact materials, or finite precision. Add a radial support bound, conservative uncertainty residual and independent checks at progressively smaller scales before revisiting a guarantee.
* **Insufficiently optimized** for the measured mixed workload. The expensive loss occurs during exposure discovery. The jumps reach far fewer mixtures than suggested by the oracle. Wider additive tables alone address a later cost. Precompute compact patch bounds and use the observed concentration near the light to preselect finite-source candidates per motion group, then pair with the occupied receiver frustum. Retain local corner events and recheck nearby exposed edges before admitting the remaining geometry. Keep the original children for uncertified support. Measure avoided candidates before projection, admitted positive mass, repair cost and direct and indirect dynamic frames versus 23 and adaptive hardware.
* **Inconclusive** on practical component advantage, mature alternatives, originality, economic limits, portable GPU scheduling, ordered visibility, perceptual equivalence and the simultaneous 3–5× objective. No fundamental cost rejection follows. The arc operation is independently useful enough to test as an optional World branch. It needs a downstream matched-quality win against other boundary samplers, independent moving physical references and review of the local regressions before SDK promotion. Keep the failed precision tests, general masks, unresolved chromatic/material updates, extra starts, real scenes, adversarial edits, held-out validation and prior [open work](../../OPEN_WORK.md) active.

## Reproduction

Use [the complete comparison prerequisites](CONTOUR_FRONTIER.md#repeat). From `world/strategy`, all commands use disposable World copies. Audit deliberately exits unsuccessfully after printing any observed binary disagreement. This is a retained failed check. Witness mode reports the contacts without requiring agreement. Only the complete comparison uses the frozen frame protocol.

```sh
python3 -B contour_law.py fixture
python3 -B contour_law.py fixture --dominance
python3 -B contour_law.py fixture --arcs
python3 -B contour_law.py audit --count 16 --arcs --topology spatial
python3 -B contour_law.py audit --count 16 --methods 31 33 30 23
python3 -B contour_law.py witness --detail --count 16
python3 -B contour_law.py witness --stable --count 16
python3 -B contour_law.py audit --peel --count 16
python3 -B contour_law.py audit --topology islands --count 16
python3 -B contour_law.py audit --dominance --count 16
python3 -B contour_law.py operation --methods -1 23 30 31 32 33 --states 4
python3 -B contour_law.py operation --arcs --states 4
python3 -B contour_law.py operation --scalar --states 4
python3 -B contour_law.py operation --peel --states 4
python3 -B contour_law.py operation --topology islands --states 4
python3 -B contour_law.py guard --methods 34 --count 16
python3 -B contour_law.py guard --methods 35 --count 16
python3 -B contour_law.py frames --methods -1 31 34 35 --count 16
python3 -B contour_law.py fixture --methods 35
python3 -B contour_law.py frames --methods 36 31 --count 16
python3 -B contour_law.py guard --methods 36 --count 16
python3 -B contour_law.py fixture --methods 36
```

The [old audit key](DOMAIN_LAW.md) covers entries 0–46 of ordinary audit. Entries 48–56 count encounters with the first six rejection reasons above, any descent, accepted empty or partial group and accepted whole blocker. Entry 57 counts outline reads. Entries 58–64 cover remembered suppressions, their errors, prior conflicts, retained suppressions, their errors, arc trials and nonempty arc trials. Entries 65–73 repeat 48–56 for unresolved mixed callers. Entry 74 marks a reader capacity failure there. Entries 75–79 give extra partial mismatches, then their breakdown by contour use and hardware dark. The last six rows (80–127) give total calls, observed narrow, positive narrow, narrow with no open nominal site, positive on that subset, positive despite no extra open site, zero despite extra open support, and calls with 1–255 open extra sites. Rows are ordinary moments, arcs and general masks, then those same three with contours. Extra open support is visibility above both horizons, independent of whether a material responds.


For `witness`, slot 47 counts tested extra directions, 4 counts those within the proposed sine band. With `--detail`, slots 32–36 count unresolved mixed callers touching launch, source, loose depth, possible central vertex and loose segment classifications. Each mismatch prints the native replay location, light, extra direction index, shader segment, nearest predicate margin, visibility decisions, one node's absolute linear contribution and nearest double-precision intersections on the same translated triangles. The routine can record 32 disagreements per pose. It evaluates the stored segment and the rounded submitted direction separately. Near misses within a barycentric tolerance are shown alongside true hits. This is a contact diagnostic. It does not certify all depth ties.

For `audit --arcs`, the general rows still identify the same class but use the extended sampler. Slots 32–34 count its positive-weight sites, failed mask checks and blocked hardware replays. Slots 35–37 count better, worse and tied unscaled linear RGB L1 error versus the extra 256-site hardware mean. Slots 38–40 restrict these to the narrow subset. Slots 47 and 4 count checked angular masses and disagreements beyond tolerance.

For `guard`, slots 128–133 report extra directions tested, hardware fallback if queried through the point classifier, remaining mismatch after that classifier, raw disagreements on simple masks, general sites and general classifier fallback. These are hypothetical wherever integration or remapping bypasses that classifier. Slots 134–136 count actual extra fallback, guarded binary decisions checked and their errors. Slot 137 counts ambiguous general slices sent to the ordinary site. Slots 138–140 count positive simple mapped sites, hardware blocks and mask blocks. Slots 141–143 repeat that for general mappings. The first build is identified for historical timing. Rerunning its methods now uses the preserved branches in the current source. Shader compilation and hardware rounding can differ.

In 36, slot 137 instead counts uncertainty draws. Width checks use the two shifted inequalities and eight-bin tolerance described above. Slot 43 counts positive general calls made black. The per-pose maxima are printed before integer aggregation. Interpret raw 75 separately from the guarded binary check. A pass of the latter leaves all analytic and remapped support obligations open.
