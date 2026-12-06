# Visibility at actual receiving surfaces

A secondary hit often lands behind the camera. Assign a little memory to the surface itself before selecting a view. The physical chart stores which blocking patches might affect a finite lamp across that part of the surface. Each reader evaluates the law at its own biased point and with its own material. The same address can serve a direct hit, an indirect donor and a reflected hit. No screen lighting or historical radiance is copied.

This tests one part of the [aperture investigation](DOMAIN_LAW.md). Binary segment blockage can remove secondary shadow work. Camera coverage, ordered return landing and material ownership still use ordinary World. Compare the [previous projected lookup](DOMAIN_SCENE.md) and the [direct frontier](DOMAIN_FRONTIER.md) separately. These connected diagnostics use more transport, lack their own prospective equivalence gates and cannot qualify a joint win.

## Implementation

* [Assembly](../engine/occupied.h) groups opaque faces by common translation. Spend at most 32,400 subtriangles across the largest faces by physical area. Round down to a square per face for direct indexing. A face that gets n² slots has n rows of 2(n−i)−1 equal-area triangles. Two words per packet triangle locate its first slot and n. Each slot has an object-local box padded by .45 mm in these metre scenes. Unallocated triangles have an empty entry.
* [Lookup](../engine/occupied.metal) uses local barycentrics and a row prefix i(2n−i). The primary depth pass still resolves raster ownership, but its changing submitted IDs cannot identify packet faces. Supply the immutable face base separately. Subsequent physical hits carry their primitive and coordinates. A missing chart, failed containment test or uncertain law keeps ordinary opaque hardware visibility for unresolved support. A surviving blocker can still suppress a dark direction. The compiler has no authority to change nearest material hits.
* In serialized packets an unchanged light shape and position can keep an unchanged receiver law if neither old nor new root of any translated group passes the conservative cell-to-entire-source box test. Check both endpoints to catch disappearance. This applies to discrete frames only. Tint, power, camera and local BRDF enter after visibility. Unchanged translations alone cannot protect a moving source. Unsupported topology, opacity or group changes require a fresh packet. Concurrent encoders would need versioned storage and fences.
* **23** uses the previous camera boxes. **40** uses physical boxes everywhere. **41** spends a second bank to keep camera boxes on primary hits. **42** combines physical placement with the [contour and conditioned arc route](CONTOUR_LAW.md). **43** is the corrected experimental version of 41 described below. Methods 40–42 can retain some dark directions when the full expression fails at a reader. Only complete candidate lists support this shortcut in these modes. Source integration uses the existing conditional moment approximation on smooth admitted support, otherwise finite quadrature. Four-site hardware **H** uses the common opaque intersector. **A** uses the coherent shifted rule, seed 37. Above four sites it also spends a four-site pilot and reduces the remaining count in flat regions. A can miss thin openings. At four sites A has no pilot.
* Object-space barycentric addressing, bounds and invalidation are standard techniques. The candidate contribution is composing this inexpensive address with a view-independent finite aperture law reused across optical consumers. A miss can cost both the lookup and the full fallback. This implementation scales with packet triangles plus bounded charts times light count. Reuse checks scale with translated roots, and area biases allocation toward large empty sheets. It depends on mesh subdivision. No standalone originality, portability, economic limit or independent adoption advantage follows from admission counts.

## What changes for hidden light

Country Kitchen, poses 0 and 6, four sphere sites. A separate instrumented build replays every omitted eligible original shadow direction against opaque hardware. Eye classification uses projection and one diagnostic segment from the biased origin toward the camera. It does not infer exact camera sample ownership. Outside includes invalid or near-plane projection. Secondary pools diffuse donors with other secondary landings. Counts below are millions of eligible directions omitted, including a small number of partially retained dark tests.

| Reader | Eligible | 23 omitted | 40 omitted | 41 omitted | 42 omitted |
|---|---:|---:|---:|---:|---:|
| Primary | 114.672 | 58.870 | 38.390 | 59.567 | 38.915 |
| Projected and clear to eye | 69.736 | .509 | 15.587 | 15.587 | 15.841 |
| Projected and blocked to eye | 53.490 | .031 | 6.018 | 6.018 | 6.512 |
| Outside projection | 331.781 | .001 | 151.303 | 151.303 | 151.998 |

No sampled binary mismatch here. This tests the original directions even when a moment or shifted arc replaces quadrature. It does not certify transformed directions, first ownership, radiometry, continuous support or all floating-point placements. Inferred remaining sphere rays across both poses fall from 569.680M in H to 510.268M in 23, 358.381M in 40, 337.205M in 41 and 356.414M in 42. These exclude camera, donor landing, sky, diagnostic eye and replay queries. Pose totals are independent of time means.

Of 115.217M secondary receiver/light calls, complete laws serve .127M in 23, 43.296M in 40/41 and 43.654M in 42. The earlier projected experiment served 6.640M. Most positive analytic integrations are still whole clear discs. Method 40 invokes 32.239M whole versus **120** partial moments, 42 invokes 32.338M versus **2,090**, and 23 invokes .076M versus three. The chart solves the placement problem for many clear hidden donors. It rarely solves their genuinely difficult partial openings.

## Complete native frames

Initial comparison on World `f74f409443e21aa8`, M5 Pro, macOS 26.4 build 25E246. 3840 × 2160, moving camera, groups, materials via tint, source radius, position and intensity. Opaque hardware, ordered landings, camera ownership, four diffuse return sites with donor sky, reflections enabled. Kitchen packet `21a978cab563dd63`, Truck Town `27947667c2bd0162`. Two opposite orders, each a fresh process per mode. AC reported at each endpoint. No clock or intervening power guarantee. Include first draw, all dynamic updates and serial gaps through last offscreen completion. Exclude launch, one-time assembly and instrumentation. Presentation, input latency, games and sustained distributions are unmeasured. FPS is completions over the same interval. Times are ms. MB means decimal peak sampled Metal allocation and peak process RSS, which may overlap. Launch through first completion includes assembly, variable shader caching and first draw. Short samples make tails diagnostic.

| Kitchen | Complete (FPS) | p50 / p95 / p99 | Mean GPU | Assembly | Launch | MB GPU / RSS |
|---|---:|---:|---:|---:|---:|---:|
| H4 | 186.38 (5.37) | 184 / 216 / 221 | 185.67 | — | 554 | 358 / 163 |
| A4 | 205.04 (4.88) | 207 / 221 / 228 | 204.32 | — | 1957 | 358 / 163 |
| 23×4 | 199.29 (5.02) | 196 / 224 / 228 | 198.54 | 2503 | 3083 | 502 / 630 |
| 40×4 | 192.72 (5.19) | 188 / 211 / 213 | 192.01 | 2502 | 4851 | 516 / 736 |
| 41×4 | 197.59 (5.06) | 196 / 221 / 226 | 196.87 | 2499 | 3078 | 528 / 735 |
| 42×4 | 210.86 (4.74) | 210 / 237 / 242 | 210.14 | 2792 | 5543 | 575 / 801 |
| H64 | 1690.40 (.592) | 1706 / 1724 / 1728 | 1687.97 | — | 3469 | 358 / 163 |
| A64 | 1097.02 (.912) | 1109 / 1123 / 1125 | 1095.51 | — | 2992 | 358 / 163 |
| 23×64 | 1645.33 (.608) | 1630 / 1697 / 1702 | 1643.21 | 2531 | 6306 | 502 / 630 |
| 40×64 | 1487.86 (.672) | 1485 / 1526 / 1529 | 1485.76 | 2577 | 6246 | 514 / 737 |
| 41×64 | 1423.17 (.703) | 1427 / 1454 / 1457 | 1421.06 | 2544 | 6137 | 528 / 736 |
| H52 | 1386.87 (.721) | 1394 / 1435 / 1436 | 1384.65 | — | 3055 | 358 / 163 |

Four sites use poses 0–7. Higher counts use **only 0–2**, twice, to bound cost. H52 is a separate post hoc near-budget check, after observing H64 and 41×64. Compare H4 run means 197.29 and 175.47 with 41×4 at 203.12 and 192.06. The short intervals overlap, and even the mean loses to hardware. Prior same-packet H4 and 23×4 measured 183.42 (5.45 FPS) and 196.73 (5.08) on another build. Attribute this cycle only within the new rows. Godot 4.7.2 Forward+ Indirect previously took 17.74 (56.37), Fast 8.52 (117.38) here. Indirect is 11.1× faster than 41×4 in elapsed time with different point lighting, SSIL/SSR, materials, visibility and host clock. No comparable external real-time spherical transport measurement exists.

At 64 sites, 41 costs 222 ms less than 23 (1.16×), 267 less than H (1.19×) but 326 more than A (A is 1.30× faster). The two 41 means were 1428.59 and 1417.75. The paired H means were 1700.80 and 1680.01. Mean host update .041–.051 ms across Kitchen. Charging the 2,544 ms visibility compilation alone adds 39.74 or .71 ms to 41 per frame over 64 or 3600 uses. About ten states repay this setup against H64 on these rates, ignoring other launch differences. No lifetime repays it against faster A64 on elapsed time alone. Small chart construction is only about 11–15 ms of the full geometric compilation. Kitchen assigns 32,257 slots across 1,180 faces, 91.78% of mesh area. The compiled buffers are 145.84 MB in 23, 158.42 in 40, 171.90 in 41 and 219.22 in 42.

### A counterexample to area allocation

Town, four sites, poses 0–7. Same controls and timing. The earlier [Godot Fast](FINITE.md) point-light result was 3.369 ms (297 FPS, battery). Input radii, return, power and host completion differ. There is no matched external sphere result or connected independent error here. This is a scheduling and reach check only.

| Town | Complete (FPS) | p50 / p95 / p99 | GPU | Assembly | Launch | MB GPU / RSS |
|---|---:|---:|---:|---:|---:|---:|
| H | 33.93 (29.47) | 32 / 48 / 48 | 33.31 | — | 121 | 130 / 57 |
| 23 | 36.38 (27.49) | 34 / 51 / 51 | 35.77 | 44.5 | 172 | 150 / 71 |
| 40 | 38.74 (25.82) | 36 / 54 / 54 | 38.13 | 46.0 | 174 | 151 / 75 |
| 42 | 44.08 (22.68) | 43 / 54 / 55 | 43.47 | 53.4 | 183 | 151 / 79 |
| 40 spread | 38.82 (25.76) | 37 / 53 / 53 | 38.22 | 45.8 | 175 | 151 / 75 |

Town reveals the placement problem. Its eight largest faces absorb 32,331 slots and cover 99.46% of total mesh area. Even millions of successful address lookups yield **zero** avoided segments in 40 or 42 at poses 0 and 6. The boxes around those huge triangles are still too coarse or the laws fail. A disposable second allocation at the same budget weights characteristic length (square root of area) to distribute more slots to detailed surfaces. It maps 11,980 faces into 32,399 slots at 99.98% area. Placement costs ~1.36 ms instead of ~.84. Spread avoids 2.430M primary and 1.954M secondary segments with zero sampled binary mismatch. Only .086M secondary but 35.330M primary disappear under 23. All compiled rows lose here. Pure area is an inadequate proxy for optical opportunity on this input. More connected evidence is needed before choosing any replacement.

## Why the large count reduction barely moves time

Separate synchronized stages on poses 1 and 2 after the first draw. Top-level update GPU time is around .06 ms. These timings force waits, exclude the first draw and do not sum to the paired complete interval. Both discovery and the final pass are charged there.

| Kitchen | Depth coverage + cell construction GPU ms | Remaining raster and transport GPU ms |
|---|---:|---:|
| H4 | .33 | 213.17 |
| 41×4 | 2.44 | 176.56 |
| H64 | .32 | 1665.34 |
| 41×64 | 2.48 | 1486.08 |

At 64 sites, instrumented 41 reports roughly 3.72 billion of 9.11 billion eligible binary segments omitted on poses 0 and 6. Two instrumentation versions shifted those counts by ~.16% and .04% respectively while complete classifications, mixed-reader counts and observed mismatch count agreed. Treat counts as diagnostic estimates. A vote over currently participating Metal lanes asks whether any and whether all readers need at least one fallback ray. Of 144.02M receiver/light calls, 87.75M share execution with at least one such call and 84.51M with only such calls. Just 3.24M, or 2.25%, participate in mixed decisions. This does not measure hardware occupancy, masked helper lanes, per-site divergence or traversal coherence. It does argue against a global queue solely to split solved from fallback readers. Even a hypothetical 16-byte handle for each remaining reader costs ~688 MB per frame before readback or the material state it indexes.

The remaining solve dominates measured GPU service. Dropping clear calls preferentially removes paths without blockers. Returning donors, landing geometry, material work, partial-direction loops, sky and the cost of failed domain lookups remain. More expensive residual traversal per ray, register pressure and divergence inside those loops are hypotheses requiring counters. Try a cheap uniform fallback in the existing shader when a cell has no usable candidate list. More importantly, combine adaptive source effort with the partial law on unresolved calls and test narrow openings. First measure residual-cost distribution and actual work group utilization. A more expensive global reorder would need an advantage within the unresolved set.

## Accuracy through secondary transport

[Same independent six-bounce protocol](DOMAIN_SCENE.md), native Kitchen poses 0→1. Cycles 4.5.2 with two seeds and no denoising. RGB display RMS for space / signed change. Full images use 16 total paths per pixel, the prespecified overlapping shadow crop uses 256. Split differences estimate noise, omitting shared model error and truncation. Worst means separate maxima over disjoint full-image 120² tiles. Godot uses prior identical trajectory and point settings from that report.

| Connected | Full | Crop | Worst |
|---|---:|---:|---:|
| Split noise | 24.93 / 19.37 | 13.07 / 13.97 | |
| Godot Fast | 91.61 / 40.21 | 79.64 / 19.43 | |
| Godot Indirect | 86.53 / 42.85 | 78.27 / 19.90 | |
| H4 | 60.063 / 34.921 | 60.976 / 34.291 | 136.97 / 85.34 |
| A4 | 61.056 / 35.833 | 56.472 / 44.613 | 134.87 / 98.67 |
| 23×4 | 60.067 / 34.920 | 60.976 / 34.291 | 136.97 / 85.34 |
| 40/41/42×4 | 60.062–60.065 / 34.917–34.920 | 60.976 / 34.291 | 136.98 / 85.34 |
| H52 | 53.807 / 29.915 | **39.974** / 18.575 | 138.36 / **74.44** |
| H64 | 53.774 / 29.860 | 40.862 / 18.342 | 138.16 / 74.54 |
| A64 | 56.765 / 32.436 | 42.341 / 27.775 | 138.14 / 81.58 |
| 23/40/41/42×64 | 53.774–53.775 / 29.859–29.861 | 40.862 / 18.342 | 138.16 / 74.54 |

The 42×64 image has no paired timing. Relative to H64, 41 changes full display RMS by .113 spatial and .159 motion in a direct pairwise difference. Forty-eight pixel observations exceed 32 in any channel, peak 188. At four sites those figures are .220 / .301, 65 observations and peak 221. Large outliers survive tiny aggregate changes. In the near-budget comparison, H52 costs 2.6% less than 41×64, wins crop spatial and worst motion, and loses full spatial and pooled motion slightly. These small differences lack converged paired uncertainty and blind review. A64 is much faster but loses the measured errors to 41×64. A useful advantage at matched accuracy remains inconclusive. In particular the worst full spatial tile at (2040,1560) gets worse as quadrature improves. First return alone cannot restore missing higher light orders.

## Moving and hidden boundaries remain vulnerable

At 64 sites the 41 audit found six binary disagreements across poses 0 and 6. Each compiled predicate said dark and hardware reported clear. [Regression rays](occupied_contacts.py) preserve the exact input words. An independent double-precision line/triangle test visits all original triangles using the actual float ray direction, endpoint and packet translation. It finds five misses and one geometric hit. This finite check neither certifies all exact contacts nor determines the final display impact of any single ray.

* Pose 0 primary, first light, sites 36, 43 and 56, domains 27501, 30584 and 31061. Complete partial masks miss the projected edge of TableCross_0048 by .016–.024 microradian.
* Pose 6 primary, second light site 58, domain 13123. The retained dark predicate misses TableCross_0005 by .887 microradian. First light site 53, domain 14578 actually intersects TableCross_0062 just .0026 microradian inside its edge. The compiled dark result is preferable there if physical geometry is the criterion.
* Pose 6 outside projection, second light site 48, domain 39155. The retained blocker is just outside LampCable. Neither adjacent triangle receives the segment. Closest barycentric margins are −1.37e−5 and −1.07e−5. Angular clearance is only .017 microradian. All six are fresh constructions, ruling out stale chart reuse as a necessary cause.

Simply forming a local edge vector before subtraction from the receiver improves one simulated float32 cross-product sign. The smallest clearances remain comparable to rounding after the change. A rounded normalized hardware direction, its unnormalized optical segment and a stored unit edge plane need not agree at a grazing sign. CPU arithmetic here does not emulate contracted GPU instructions.

## Edit validity

A separate Kitchen sequence makes a camera/tint/power edit, then moves and resizes just the key, translates the chair group a little, jumps that same group to offset (1.2,−.3,1.7), cuts to pose 6 and returns home. Method 41 reuses respectively 64,514, 32,257, 53,866, 53,874, zero and zero of 64,514 active physical cell/light laws. Independent cold launches and incremental output matched every native RGB byte through the sequence at four sites. Both moving lights in the timing sequence invalidate every physical light law each frame. Charge that complete cost for general changes.

An additional check forces every law to rebuild by inserting an intervening frame with both radii changed. Compare FNV-1a word digests over active physical boxes, cell status and live keys, excluding stale unused memory. The original digest agrees on six of seven states. **It differs on the abrupt group jump**, despite identical final stores. This is a failed law-replay check. Matching displayed pixels cannot resolve it.

## Scoped correction

The ten changed statuses after the jump were all unresolved on both sides. Four changed 17→16, four 24→23 and two 26→25. A distant object can alter how many broad ancestors are visited even when both its old and new bounds miss a cell. Those visits consumed the local traversal allowance and changed which candidate failed last. Method 43 budgets only visits inside the immutable lower trees. This permits up to 2G−1 extra top visits for G groups. The original cap stays in 41 for comparison.

For sampled binary decisions 43 constructs edges from the difference of local vertices before subtracting the distant origin. It returns a direction to hardware if any active normalized edge has absolute dot product with the unit segment at most 2e−6. This is an empirical filter. It cannot guarantee geometric signs, interior moment accuracy, correctly remapped support or machine-independent ties. The geometry-hit witness illustrates a tradeoff. Matching ordinary hardware leaves a physically blocked ray clear. Correcting that requires a common robust ordered predicate on both routes. No unknown law becomes clear merely because its known blockers miss.

A disposable combined correction (`9be5dca41f511de6`) found zero remaining binary disagreements on 3,729,893,893 predicted omissions, including fallback on all six named witnesses. Before declining uncertainty, the changed coefficients and traversal admitted seven disagreements. The band caught all seven among 3,277 marginal decisions. A separate counter recorded 5,384,203,089 actual sphere queries. Subtracting predicted omissions from eligible sites gives two more. The direction audit precedes moment selection, so this subtraction need not match the executed loop. In the paired three-state timing, 41 took 1458.80 ms (.685 FPS), the correction 1423.34 (.703). Peak sampled allocation stayed 528 MB. Across poses 0 and 6, 426 displayed pixels changed, maximum two codes. All seven forced law comparisons passed. These are joint changes to budget, edge arithmetic and fallback. They do not isolate the time of the guard.

### Integrated checks

World `9a5e03f307ca3af5` includes 43 alongside unchanged control selectors. The instrumented audit reproduced the disposable counts above and asserted the exact origins, domain, light and site of all six regression contacts. All six were assigned hardware and none bypassed the test through moment integration. Zero replay disagreements remain within this sample. At four sites all seven incremental physical-law hashes matched forced reconstruction, with the same reuse counts as 41. All seven uninstrumented native images also matched forced reconstruction byte for byte. These checks close those specific regressions on this source. They do not establish general invalidation correctness.

Same-build Kitchen, 64 sites and four return samples, two opposite orders of poses 0–2. AC was present at the endpoints but battery charge fell from 21% to 20% around the final test. Neither sustained clocks nor significance follow from six completions. Host update averaged .043 ms on both.

| Method | Complete ms (FPS) | Run means | p50 / p95 / p99 | GPU ms | Assembly / launch ms | Metal / RSS MB |
|---|---:|---:|---:|---:|---:|---:|
| 41 | 1405.14 (.712) | 1405.95 / 1404.32 | 1400 / 1458 / 1464 | 1403.13 | 2510 / 4257 | 530 / 735 |
| 43 | 1430.92 (.699) | 1397.71 / 1464.12 | 1446 / 1476 / 1477 | 1428.71 | 2527 / 6143 | 530 / 736 |

The corrected mean costs 1.8% more. Its run means bracket both earlier-mode means and the disposable comparison went the other way. Adding assembly over 64 or 3600 states costs 43 another 39.48 or .70 ms per frame. On poses 0, 1 and 6, 612 pixel observations changed, by at most two codes. Paired 0→1 full RMS difference is .00350 / .00494, bounding the change in either method's error against any *same* display reference on this build. Crop images agree byte for byte. Independent six-bounce scores above use the earlier build. Cross-build identity and direct corrected Cycles scores remain unverified. Earlier A64 still has the better time with worse measured errors than earlier 41. H52 has a competitive time with mixed errors. Godot Indirect remains point-light context. No matched-fidelity or simultaneous advantage is established.

**Decision.** Prefer 43 for further occupied-domain experiments. Keep hardware available and leave the ordinary World path unchanged. The mathematical claim of exact floating-point binary replacement fails on the old witnesses. The corrected route is an empirical compatibility improvement. Whole-frame execution remains insufficiently optimized in the tested implementation, and the transferable economic advantage is inconclusive. The useful result is a cheap view-independent address that actually removes many secondary queries in Kitchen. It does little for Town. Do not extract an SDK operation yet.

**Open.** Allocate across connected surfaces using expected optical savings and validity under edits. Retest arbitrary subdivision, sparse moving gaps, buried geometry, more light and group counts, masks, nontranslation edits, extreme scales and ordered ownership. Compare adaptive residuals with stronger temporal and importance controls in the connected path. Resolve the remaining geometric tie, independently converge local motion and deep indirect errors, verify displayed equivalence, repeat corrected results on other environments and hardware, and charge all preparation before claiming transfer or a joint win.

## Reproduce

Use the public [Kitchen and Town setup](DOMAIN_SCENE.md), including attribution and dependencies. Run in `world/strategy` with the World Python environment and Blender 4.5.2. No game checkout or new assets are required. Scripts build disposable copies. Only timing runs are performance measurements. Run them alone. The spread variant, forced invalidation, counters and diagnostic edits have separate roles. New audit instrumentation also prints witness and direct hardware checks. Diagnostic counts can change with code generation.

```sh
python3 -B occupied.py audit timing --modes 0 -1 23 40 41 42
python3 -B occupied.py audit timing --town --modes 0 23 40 42
python3 -B occupied.py spread audit timing --town --modes 40
python3 -B occupied.py timing --states 3 --sites 64 --modes 0 -1 23 40 41
python3 -B occupied.py timing --states 3 --sites 52 --modes 0
python3 -B occupied.py stages --states 3 --extra-sites 64 --modes 0 41
python3 -B occupied.py audit --sites 64 --modes 41
python3 -B occupied.py edits --modes 41
python3 -B occupied.py laws --modes 41
python3 -B occupied.py images --modes 0 -1 23 40 41 42 --extra-sites 64 --spiral-match 52
python3 -B occupied_contacts.py
python3 -B occupied.py audit --sites 64 --modes 43
python3 -B occupied.py laws --modes 43
python3 -B occupied.py timing difference --sites 64 --states 3 --modes 41 43
```

The first forty reader counters form four blocks for primary, projected clear, projected blocked and outside projection. Each block counts fallback, clear, partial, dark, nonzero address, eligible sites, predicted omissions, binary disagreements and whole / partial moments. The next twelve count individual, any-lane and all-lane fallback readers by the same four classes. Hardware checks use the original site directions, matched offsets and opaque endpoint contact. They do not test the biased BRDF moment approximation or shifted arc quadrature. See [contour evaluation](CONTOUR_LAW.md) separately.
