# Can a failed law still certify an opening?

This is a [bounded follow-up](REACH_SECTOR_PROTOCOL.md) to the [rejection census](REACH.md). The ten-entry prefix alone excludes blocked rays. To use the complement, bound the finite endpoints that each unresolved piece could reach. This experiment spends extra collective construction on a fixed number of tighter, independently solved spatial domains. It tests how much of the failed law could be recovered that way.

## Construction and scope

Only after a whole receiver tile overflows, launch a second GPU pass across the physical sphere. A source endpoint belongs to one Cartesian octant. Split the octant further wherever one absolute component exceeds the sum of the other two. This gives three spherical corner triangles and one middle triangle. Assign ties deterministically. All 32 sectors share the original emitter measure and radius. Sector balls bound possible endpoints only. They never replace the emitter in the material or illumination integral.

For a unit sphere let c be the point on the plane of the three normalized patch vertices closest to the origin. Every vertex v satisfies c·v = |c|². A nonnegative combination projects back to the sphere by normalization. Its length before normalization is at most the sum of weights. Thus every such normalized point has c·v ≥ |c|². The patch lies in the ball centered on c of radius sqrt(1−|c|²). Scale by physical radius and pad numerically. The radii are about .505 and .577 of the full radius at corners and center. A near-contact test can reject balls wholly beyond the horizon for every launch in the receiver box.

Recompile the original domain law over each remaining ball. Existing hierarchy exclusion, ordered faces, signed contour cancellation, overlaps and fallback apply independently. A completed sector can prove open or blocked subdomains even though the parent overflowed. Retain only one-sided exclusion from an incomplete sector. Verify containment of the actual finite endpoint, including launch shift. Ambiguous sign, missing coverage or insufficient capacity without a one-sided decision returns to ordinary hardware.

The [consumer](reach_sector.metal) first applies the original prefix and material horizons. It bins surviving original 64 directions, reads each needed sector law once, and evaluates only unresolved shadow queries in hardware. It still constructs directions and reevaluates the BRDF at original sites. A completed law can describe continuous support before sampling. This test measures that possibility separately. No angular integration speedup can be inferred from counting avoided traversals. Addition order can change. Nearby depth and floating boundary cases lack an exact certificate.

This intentionally expensive construction duplicates walks and reserves all slots. With two lamps it adds 32 × 32,400 × 2 × 192 bytes (398.13 MB). The cost control builds the same extra cells but uses only prefix responses. The difference from the prefix-only build includes memory and layout effects. Consuming the results changes register use and scheduling too.

## Measured reach

The machine switched to battery before this test. The first timing command stopped at its AC check. We then recorded both endpoints of every run and started the paired sweep again. Treat results as battery diagnostics only. Do not compare directly to earlier AC measurements. The same native Apple M5 Pro primary direct workload, two finite lights, independent changes and fallback contract as [the census](REACH.md) apply. Two orders of four states (0, 1, 5, 6) include the first draw, GPU work, output and host gaps to offscreen completion. FPS spans those same completions. No presentation, latency or steady-state claim. p95 is descriptive over eight draws. Startup to first completion includes structural assembly and the first draw. Metal and RSS counters can overlap.

| Scene and route | Mean ms (FPS) | Order means | p50 / p95 | GPU ms | Startup / assembly ms | Metal / RSS MB |
|---|---:|---:|---:|---:|---:|---:|
| Town hardware H | 171.91 (5.82) | 173.50 / 170.32 | 167.13 / 193.56 | 171.05 | 257 / 0 | 130 / 55 |
| Town previous 36 | 126.61 (7.90) | 129.78 / 123.44 | 121.92 / 144.31 | 125.66 | 467 / 52 | 150 / 75 |
| Town prefix | 139.18 (7.19) | 142.31 / 136.04 | 137.63 / 147.52 | 138.27 | 466 / 52 | 149 / 74 |
| Town build only | 179.83 (5.56) | 179.71 / 179.95 | 173.63 / 207.40 | 178.93 | 1,222 / 52 | 548 / 75 |
| Town sectors | 333.96 (2.99) | 329.43 / 338.48 | 330.32 / 359.81 | 333.06 | 1,629 / 52 | 548 / 75 |
| Kitchen hardware H | 284.19 (3.52) | 276.20 / 292.18 | 276.63 / 309.43 | 283.13 | 463 / 0 | 357 / 163 |
| Kitchen previous 36 | 179.65 (5.57) | 171.70 / 187.59 | 182.15 / 194.50 | 178.61 | 3,191 / 2,822 | 563 / 749 |
| Kitchen prefix | 172.76 (5.79) | 167.77 / 177.74 | 172.58 / 187.94 | 171.67 | 3,161 / 2,812 | 562 / 750 |
| Kitchen build only | 282.15 (3.54) | 273.75 / 290.54 | 280.42 / 305.93 | 281.13 | 4,568 / 2,821 | 961 / 751 |
| Kitchen sectors | 492.89 (2.03) | 504.37 / 481.41 | 496.96 / 507.80 | 491.79 | 5,362 / 2,812 | 961 / 752 |

All endpoints reported battery. Against previous, ordinary H takes 1.36× / 1.58× as long while sectors take 2.64× / 2.74×. Relative to prefix, sector construction adds 40.66 / 109.39 ms and consumption adds a further 154.12 / 210.74 ms net of saved queries. One-time assembly divided by lifetime still applies, e.g. +.81 / 43.94 ms at 64 frames for sectors. Host update alone stays under .05 ms. Assembly persists only while structure remains valid. We did not repeat the [faster historical pooled path](MOMENT.md) on battery. Its reduced sampling frequency has unresolved support losses.

[External application clocks](EXTERNAL_RAY.md) are AC only on this machine. Godot point takes 8.31 / 10.23 ms (120.35 / 97.78 FPS) and misses finite support. Cycles MetalRT 8 takes 703.14 / 960.02 ms (1.42 / 1.04 FPS) with different film, material and sampling. Both also use different state selections and endpoints. There is no external speed ratio at matched power and quality for this diagnostic.

### Where the new information appears

The following counts come from actual native receivers and lamps at poses 0 and 6. After the earlier prefix test, only previously unresolved nominal directions count toward additional savings. The whole-image totals include unchanged work elsewhere.

| Measured quantity | Town | Kitchen |
|---|---:|---:|
| Readers entering sector path | 15,166,123 | 12,771,768 |
| Readers with any new decision | 7,715,158 | 7,973,191 |
| Both open and dark new decisions | 536,273 | 2,585,517 |
| At least one decision **and** unresolved directions | 7,700,418 | 7,877,752 |
| Open from whole clear sectors | 110,924,664 | 19,924,117 |
| Open from a predicate | 1,210,003 | 25,816,147 |
| Dark from whole blocked sectors | 3,671,677 | 25,165,556 |
| Dark from a complete predicate | 218,583 | 6,323,994 |
| Dark from one-sided support in an incomplete sector | 10,445,556 | 70,063,733 |
| Still trace in this path | 796,974,383 | 572,778,074 |
| Whole renderer shadow queries, previous 36 | 1,126,535,926 | 858,179,085 |
| Retain prefix alone | 1,112,666,220 | 756,889,539 |
| Consume sectors | 986,195,743 | 609,595,990 |
| Whole renderer material entries, previous → sectors | 527,763,013 → same | 1,022,514,482 → 1,022,514,488 |

All **273,764,030** additional open and dark decisions agree with ordinary hardware at the tested directions. Total query reductions versus prefix differ from the sum of those decisions by −6 / +2. Tiny changes in branch or arithmetic behavior remain unresolved. Sectors remove 12.5% / 29.0% of previous rays, but effectively none of the returning material work. In Kitchen, discarding incomplete sectors would throw away 70.06M dark decisions. Requiring a complete law everywhere would discard nearly all useful work in either scene.

The [audit](reach_sector_audit.metal) separately hashes about one in 128 prefix-unresolved readers. It visits every possibly reachable sector at each selected launch, including sectors absent from the original 64 directions. It also tests 64 extra shifted opaque hardware segments independently of BRDF and horizon gates. Partial masks can turn out to be constant on the actual patch. Bounding balls and near-contact tests can overinclude irrelevant sectors. These estimates carry selection and angular sampling uncertainty. A zero mismatch count cannot establish continuous correctness, physical agreement or ordered ownership.

| Hashed check before nominal directions | Town | Kitchen |
|---|---:|---:|
| Readers checked | 118,686 | 99,860 |
| Possible sectors weighted by readers | 2,948,651 | 2,460,481 |
| No remaining records, already clear at tile level | 0 | 0 |
| Complete record lists needing a receiver | 470,820 | 307,701 |
| Whole sector clear after substitution | 382,745 | 66,556 |
| Nonconstant mask after substitution | 4,794 | 110,305 |
| Whole sector blocked after substitution | 21,963 | 112,191 |
| Still incomplete after substitution | 2,539,149 | 2,171,429 |
| Readers with any whole clear sector | 45,339 | 12,255 |
| Readers with complete laws across all possible sectors | 33 | 199 |

An empty tile list alone recovers **none** of this sample’s positive support. Many complete lists collapse to empty after substitution. Some others overflow four reader predicates or still lack depth order. On the additional shifted directions the sector test recognizes 883,773 of 3,078,529 actual openings in Town and 355,488 of 2,262,231 in Kitchen. It also finds 187,466 / 1,440,185 dark sites. These include potential overlap with prefix decisions. No disagreements on these extra predictions or on 78,526 / 703,520 separately checked prefix exclusions.

### Accuracy and decision

Prefix output equals 36 on both frames of each pair. Grouped sectors differ from 36 at 88 / 74 pixels, peak 4 / 8 display codes, spatial RMS .00244 / .00384 and inter-pose delta RMS .00345 / .00543. Inspect Town (1704,1119) and Kitchen (2612,1991) at pose 6. The instrumented and timed shaders produced identical display bytes. A **post hoc control** preserves direction grouping but forces ordinary traversal on all surviving directions. Its display output is identical to grouped sectors on all four frames. Thus the measured differences are already present with grouped hardware. Summation order, direction rounding and precise edge behavior still need isolation. The four independently checked [Cycles details](REACH.md) retain exactly the previous values, including missed contributions. No improved physical accuracy, broad equivalence, complete ownership or temporal stability follows.

**Keep the mathematical opportunity and decline this layout.** This execution is insufficiently optimized. Repeated hierarchy walks, dense allocation, per-direction grouping, private bins and repeated predicate reads swamp saved traversal. The result is inconclusive on standalone economics. A smaller transferable output could describe when an entire endpoint region clears as a function of receiver position. Test writing one shared list of blocker conditions, a cheap test for the conjunction of their exclusions and a residual footprint for unsupported terms during one walk. Preserve remaining predicates, particularly in Kitchen, and one-sided exclusions. Use settled open support directly in the angular integral to remove material and site work. This must beat a cheap prefix reader and direct hardware, including construction and correction. Simply making more sectors risks multiplying cost. The subdivision and spherical bounds themselves are conventional. Originality would require stronger evidence on the compiled consumer and comparison to equal-information alternatives.

Open checks include AC replay, short-segment and narrow-boundary disagreements, extra scenes and hidden receivers, genuine ordered transport, changed geometry invalidation, material integral accuracy, shadow motion and support, storage scaling, and matched-quality external hardware. The extra eight-octant cost control remains unmeasured.

## Reproduction

Use the [same dependencies, controls and external context](REACH.md). Run `python3 reach_sector.py town both` and repeat with `second`. The runner restores the prior source in disposable scratch. H is ordinary opaque hardware, o is 36, t retains the failed prefix, b32 adds construction only, s32 also consumes sectors. The comparison is specific to the 64-site direct contract. Use `control` in place of `both` for the post hoc grouped hardware comparison. Check and time are also available separately. The eight-sector variant is diagnostic only.

Audit output groups 3600–03 report direction and sector counts by shape. For 3610 + 3 × shape + decision, decision 0/1/2 is fallback/open/dark. Columns give contradictions and sites. Shape 0/1/2/3 means incomplete, all open, predicate, all dark. Groups 3630–37 count receiver calls by observed decision bitset, with resolved open and dark sites either side. Group 3650 cross-checks prefix exclusions. Groups 3651–54 check additional shifted sites by answer (unknown, uniform open, predicate open, dark). Groups 3660–75 cross-tabulate pre-reader and post-reader shape. Groups 3680 and 3700 plus a four-state bitset count selected launches by all possible sector states before and after reading. No raw logs are required.
