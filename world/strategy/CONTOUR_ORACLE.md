# How many boundaries actually control the light?

**Scope correction.** Historical `--bypass` disabled diffuse bounce but left metallic returns active. Town has no metallic draws. In Kitchen the sparse GPU recorder can capture a reflected landing before the camera receiver. The GPU ceiling therefore prices a mixture of inputs. The independent geometric survey is separate. Keep the original command for reproduction. See [the corrected comparison](PERSISTENT.md) for explicit direct-only controls.

Use the [registered comparison](CONTOUR_PROTOCOL.md), [actual compiler costs](CONTOUR_LAW.md) and [complete clocks, prior Aspect, point Godot and physical comparisons](CONTOUR_FRONTIER.md) together. The experiments below answer a narrower question. If an oracle supplied correct visibility, which parts of the measured direct operation could disappear? No oracle clocks qualify as renderer results.

## Independent geometry census

Trace a camera ray through the centre of each selected native pixel in Truck Town and Country Kitchen, stride 48 starting at (24,24), poses 0 and 6. Take the nearest opaque triangle, face its geometric normal toward the camera and move the launch point 0.3 mm along that normal. Count each lamp separately only when its **whole sphere** lies strictly above this geometric horizon. This excludes missed primaries, grazing, back-facing and inside cases. Counts weight eligible origin–lamp pairs equally. They do not weight power, overdraw, ray cost or BRDF. World can use a shading normal offset, generates directions at the unshifted point, uses raster ownership and trims the segment by another 0.2/0.4 mm. This double-precision independent geometry model sees the exact near sphere from the shifted point and omits those trims. It cannot certify equivalence to World.

For each source evaluate 64 diametral sections through the centre direction. A box test encloses the whole origin-to-emitter cone and defines the broad candidate count. In each section intersect triangles with its plane, clip the chord to the tangent cone, stop at tangent depth, and remove the part inside the sphere with a quadratic. Project remaining segments to signed slope divided by tangent slope. Sort, union all blocking intervals once and record only interior endpoints next to positive gaps. Ignore gaps ≤1e−10 in this coordinate. Ties pick a representative side. Count distinct triangle-local sides across sections. A triangle cut by the source itself has an additional ID for its sphere intersection. This preserves artificial splits of an exposed straight edge and can group disconnected parts of one support. It measures sampled supporting primitives, excluding the known outer rim. It is neither a count of connected holes nor the minimum expression size.

Active counts include every contributing triangle before union. Independently intersect six rays per line with the same input triangles without clipping them, stopping at the first sphere surface. Compare binary blockage and count distinct sampled nearest blocker triangles. The union alone cannot reproduce ordered hits. Integrate the unblocked fraction in solid angle along each line by differencing signed half-cap mass, proportional to sign(v) × (1 − cos(arctan(v tan θ))), where θ is angular source radius. Average over section angles. Degenerate chords, grazing contacts and finite angular resolution remain uncertain. A thin feature can fall between lines or end in a very short taper without having small total support.

| 64 sections | Town | Kitchen |
|---|---:|---:|
| Eligible | 11,739 | 12,432 |
| Observed clear / dark / mixed | 5,712 / 1,685 / 4,342 | 7,191 / 1,286 / 3,955 |
| Mixed candidates, p50 / 90 / 99 | 107 / 196 / 369 | 110 / 746 / 6,703 |
| Active triangles, same percentiles | 46 / 111 / 246 | 59 / 476 / 3,021 |
| Sampled nearest owners | 19 / 42 / 92 | 13 / 62 / 120 |
| Exposed supports | 7 / 10 / 14 | 6 / 12 / 35 |
| Mixed calls with any overlapping blockers | 3,608 | 3,955 |
| Interior positive interval on any line | 226 | 2,420 |
| At least one such interval <1% of diameter | 23 | 757 |
| Visible solid angle ≤1/16, still mixed | 293 | 486 |
| Mixed fitting 2 / 4 / 8 / 16 supports | 135 / 521 / 3,257 / 4,327 | 761 / 1,551 / 3,101 / 3,661 |

No binary disagreements among 4,507,776 / 4,773,888 independently intersected validation directions. Town has 1,905 calls with at least one exposed **sphere–triangle intersection**. Kitchen has none. Remaining IDs are projected triangle sides. A compiler limited to projected linear sides misses a substantial class in Town. If sampled uniform calls and every mixed call with ≤8 observed supports were solved, 90.76 / 93.13% of this eligible census could skip hardware visibility. This optimistic count excludes discovery, classification error and shading.

Of the origins with an interior opening, 191 / 2,236 involve multiple pairs of opposing supports. Kitchen pose 0, lamp 0 at (1272,24) illustrates union complexity. Of 242 candidates, 160 cast on the surveyed sections and 32 occur as sampled nearest blockers. Every section shows at most **one** positive interval. Its interior gap occurs on 58 lines and changes between four rim pairs. Just five supports delimit the observed visible 9.37% of solid angle. A repeated opening can need several local boundary formulas. Sections alone do not establish global connectivity.

Taking every fourth section instead would label 1 / 9 additional mixed calls uniform and report 1,677 / 1,924 mixed calls fitting four supports. The largest change in visible fraction at 64 sections is .0201 / .0223. Sparse probes cannot certify that remaining angles are empty.

## More directions and neighboring receivers

An independent stride-96 lattice (starting at 48,48) tests 64 of 256 sections against all 256 at the **same** origins. All binary checks agree in 4,416,000 Town and 4,678,656 Kitchen directions. No new mixed calls appear, but exposed detail changes substantially.

| Diagnostic | Town | Kitchen |
|---|---:|---:|
| Eligible / mixed | 2,875 / 1,046 | 3,046 / 994 |
| Median exposed supports, 64 → 256 | 7 → 8 | 6 → 6 |
| Mixed fitting eight observed supports | 788 → 558 | 786 → 727 |
| Mixed fitting sixteen | 1,042 → 1,036 | 926 → 901 |
| Mixed with interior gap below 1% of projected diameter on some line | 8 → 16 | 196 → 354 |
| Largest change in visible solid angle fraction | .00453 or less | .00490 or less |

At 256 lines compare sets of exposed IDs. Condition on nonempty initial sets and both launches being eligible. Values show pairs, identical sets, mean intersection over union, and mean newly exposed IDs.

| Second query | Town | Kitchen |
|---|---|---|
| Four native pixels right, same pose | 1,043 · 60% · .914 · .40 | 984 · 70% · .906 · .83 |
| Same pixel at pose 6 from pose 0 | 532 · 4% · .411 · 3.52 | 468 · 17% · .425 · 3.00 |
| Original physical point carried by its object's translation, pose 0 → 6, even if hidden | 542 · 7% · .545 · 2.98 | 509 · 25% · .553 · 2.17 |

This favors trying previously exposed sides first at nearby receivers. A reused ID still requires reprojection. These data do not prove coverage or justify omitting newly uncovered contributors. A useful next test is a small retained boundary list with a conservative test excluding all other objects over the **whole** lamp and current receiver support. Charge repairs and misses.

## What could free discovery save on the GPU?

Capture World shading inputs at the first 16 × 16 positions of each 32 × 32 native tile, two poses per scene. The resulting 1920 × 1088 grid includes padding and empty pixels. Replay one recorded shading input per occupied site and both lights at 64 sites each. This is a native subset direct dispatch with no camera work, discovery, display, presentation or host gaps. In a separate paid pass store every tested visibility bit, a tested-site mask, and the integrated linear response. Read the actual answer at each pose. The alternatives use those answers for different subsets and issue ordinary hardware queries for the remainder. They retain per-direction material integration except the last row.

* Uniform means all actually tested sites agree at that origin. Unseen slivers can invalidate this predicate over the continuous emitter.
* Also simple means the nearby stride-48 sample for this lamp saw 1–8 exposed supports. This only selects the workload, with no assumed accuracy of nearby transfer. It can undercount and overcount.
* All masks still pay for directional arithmetic and material work. An ideal preintegrated response reduces the dispatch to copying a float4. These are illustrative substitution costs. Faster material integration, a different layout, sorting or expensive discovery can change them substantially.

Apple M5 Pro, AC endpoints, two opposite orders per pose. Mean GPU service in ms for this **subset dispatch only**. Compare the remaining budget for added discovery, updates and evaluation to reach 3× / 5× on this same dispatch. A negative amount means this substitution misses the target even for free.

| Substitution | Town ms | 3× / 5× left | Kitchen ms | 3× / 5× left |
|---|---:|---:|---:|---:|
| Ordinary hardware | 37.99 | | 47.05 | |
| Free uniform masks | 15.68 | −3.02 / −8.08 | 21.61 | −5.92 / −12.19 |
| Also simple mixed masks | 8.12 | 4.54 / −.52 | 10.56 | 5.13 / −1.14 |
| All masks free | 4.97 | 7.69 / 2.63 | 5.50 | 10.19 / 3.91 |
| Integrated result free | .26 | 12.40 / 7.34 | .32 | 15.36 / 9.09 |

Across both poses ordinary replay tested 425.75 / 461.59 million segments. Uniform masks remove 68.14 / 69.47%, extending to nearby simple calls removes 91.40 / 91.10%. The separate producer itself took 36.30 / 40.97 ms averaged over one pass per pose, uncharged in every hypothetical substitution. The replay checks found zero differing linear RGB values versus the producer. No claim about unsampled radiance follows. Small sample count, compiler differences, cache state and dispatch order limit precision.

The scratch replay allocates 96 B per grid position for inputs, 16 B output, 32 B masks, 16 B answers and a 3,600 B guide. Caching and access patterns affect real traffic. No actual hardware counter bandwidth or free solution is inferred. The useful transfer candidate is a cheap joint visibility **and** response evaluation with conservative support checks. A transparent or indirect nearest-material path needs additional ordering.

## Repeat

From `world/strategy`, use the same dependencies as the [direct comparison](CONTOUR_FRONTIER.md). These commands discard temporary data. The two GPU commands include the stride-48 survey. For just the CPU results omit the flags on the first command to obtain that default census too.

```sh
python3 -B contour_oracle.py --stride 96 --lines 256 --neighbors
python3 -B contour_ceiling.py --scene town
python3 -B contour_ceiling.py --scene second
```
