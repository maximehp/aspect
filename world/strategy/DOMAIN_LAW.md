# A moving aperture over a receiver box

**Scope correction.** Historical `--bypass` disabled diffuse bounce but left metallic returns active. Town has no metallic draws. In Kitchen the sparse GPU recorder can capture a reflected landing before the camera receiver. Replay can then address that input through a primary slot, subject to the ordinary containment check. These measurements cannot isolate primary-only work. Keep the original command for reproduction. See [the corrected comparison](PERSISTENT.md) for explicit direct-only controls.

[Structural compiler](../engine/domain.h) · [Point evaluation](../engine/domain.metal) · [GPU box compiler](../engine/domain_tile.metal) · [Diagnostics](domain_law.py) · [Complete comparison](DOMAIN_FRONTIER.md) · [Indirect use](DOMAIN_SCENE.md)

Can a light and a whole receiver domain share an expression that already excludes buried and artificial boundaries? World now builds local laws of the original geometry before emitting any shadow rays. Every supported consumer evaluates at its own position. All methods remain opt-in. The previous [aperture](COLLECTIVE_LIGHT.md) and [signed estimators](SIGNED_LIGHT.md) remain available.

## Contract and compilation

These paths answer binary visibility to a uniformly radiant sphere in an opaque translated packet. Geometry can move independently by object each frame. Objects can share a contour across material batches when they share motion and opacity. A material edit, camera move or light change leaves the object hierarchy valid. Refit its top boxes and rebind translations per frame. New topology, local deformation or changed coverage classes need recompilation. Live assets, masks and instanced placements remain unsupported. Glass still casts opaque direct shadows. Keep actual first-contact traversal for every consumer needing owner identity or ordered attenuation.

1. Intern equal position triples per translation group. For at most eight rounds try reversed matching sides. Cancel a shared side only if the union stays convex and planar to double roundoff, with at most eight corners after dropping collinear points. The polygons contain opaque support only. Preserve original triangles for fallback and material hits. A greedy order can leave removable edges. T junctions, nearby discontinuities, inconsistent winding, curvature and independent transforms limit reuse.
2. Build immutable stackless median trees over local patches. Store a top tree over moving groups separately. Common translation reduces all local rebinding to one shift. No pairwise light-to-triangle graph. Preparation is independent of requested angular accuracy. Sorting and tree construction cost about O(T log T) for T triangles with bounded passes and balanced splits. Space is linear. The current host binds shared storage for serial packet rendering. Pipelines overlapping frames would need separate mutable records.
3. For one target box, let X be its centre, B its half extents, C the light centre and r its radius. Any physical blocker is on a segment

       X + u(C − X + q) + (1−u)b,     |q| ≤ r, |b_i| ≤ B_i, 0 ≤ u ≤ 1.

   Expand a tree box by B and intersect the three allowable u intervals using the same depth variable. This tests continuous position and direction cheaply. It can retain false candidates.
4. For a translated side A→A+E the oriented inward edge vector at O is ±(A−O)×E. It changes affinely under translation of either end of the relationship. A receiver sees an extremal rim where a ray to the light lies on that plane. With fixed orientation across the box, the centre test v=(±(A−X)×E)·(C−X) changes by at most

       B·abs((C−A)×E) + r (|(A−X)×E| + |B| |E|)

   over all receivers and source points, before numerical margins. This bound eliminates edges, excludes patches, certifies a whole shadow and can reduce an arbitrary convex contour to a **single moving inequality**. It uses the cancellation of the quadratic receiver term. Check the patch plane side and both biased endpoints too. Opposed obstacles can leave a moving strip. When one active inequality dominates another over the sphere, discard the buried one. This reduction currently handles pairs in encounter order. There is no global silhouette union.
5. Bind at an actual shifted origin. Retain up to four unresolved planes and a sixteen-bit truth table for the union of blocked intersections. For any actual light endpoint subtract that origin, evaluate four signs and look up coverage once. Duplicate optical support never adds blocked power. Plane-order uncertainty, resource caps and unsupported cases decline complete classification. Floating margins remain empirical.

## Integrated evaluation and sampling

The spherical cap has axis k, angular sine s and normalized vector moment k after dividing by πs². For a single edge use the previous small-circle and great-circle [boundary primitive](../engine/aperture.metal). When two blocked caps have disjoint support by the summed-plane bound, subtract the second blocked moment from the first complement. This evaluates a positive moving strip without angular samples. Dot with the local normal and use the normalized moment direction for the local GGX/Fresnel response. This approximates material variation and translates clip planes from the biased launch to the shading point. Require the earlier smooth, small-source and horizon conditions and decline very small projected moments. No perceptual or convergence bound. Sources enclosing the receiver and ambiguous cases keep the ordinary spiral.

A separate direct sampler keeps the actual displaced launch. Conditional on cap polar cosine z, the near endpoints lie on one circle. A visible inequality cuts an azimuth interval with centre opposite the transverse edge normal and half width from a single arccosine. Rotate the first interval to start at zero. Intersect it with the second and its wrap, yielding at most two visible intervals. Invert their length CDF, evaluate the varying material there and multiply by total length divided by 2π. Thus the remaining one-dimensional azimuth measure can be integrated and sampled without rejection even for a thin strip. The mapping is exact in real arithmetic on this binary contract. Finite deterministic polar strata can still miss a thin radial feature. The implementation samples one azimuth per polar stratum with a spiral phase. More general unions keep the original sites and evaluate the truth table.

## Execution variants

Use the World packet flags `--hard-rays --ordered-landings --bypass --camera-owner --emitter-opaque --emitter-aperture --emitter-samples N --emitter-method M`. Domain methods use deterministic directions and ignore the optional emitter seed. The nominal count changes angular resolution on remaining integration and fallback. It does not increase the polygon cap or tighten analytic material tolerances.

| M | Shared work | Work repeated |
|---|---|---|
| 20 | Raw triangle hierarchy | Per-origin traversal, cap or table |
| 21 | Convex patches | Same, with fewer artificial sides |
| 22 | Convex patches | Per-origin traversal, conditional arc sampler for one or two independent rims |
| 23 | GPU box compilation | Bind retained faces and surviving edges per origin, use cap or table |
| 24 | Same plus incomplete support | Continue looking for whole blockage after overflow, reject individual endpoints inside already proved blocked support and query hardware elsewhere |

The first three stop after 384 node visits. The GPU redesign takes current depth to propose one 3D box per 16 × 16 native group. It rebuilds box/light records every frame. A 32-lane group reduces positions and a second launch prepares one expression per box/light. Each record stores whole classification or up to ten references to residual patches and single-edge laws. It visits at most 640 nodes. Every reader checks actual origin containment. Projected depth never supplies shadow visibility. Boundary tiles spanning distant geometry produce poor boxes, and hidden readers usually fall outside. The same law would accept a physically placed box without the camera. No light-independent spatial tiling is implemented.

The index cost is O(groups × lights × bounded traversal), independent of N. Each complete law costs constant time for integrated support or O(N) cheap edge predicates and material evaluations. Failed discovery pays both compilation and O(N) hardware fallback. Partial classification in method 24 may still skip many endpoints. The finite directional site table grows with N even when local integration skips it. No savings are assumed for repeated frames in the measurements.

## Prior work and adoption

[Heckbert and Hanrahan's beam tracing](https://publications.ri.cmu.edu/beam-tracing-polygonal-objects), [Haines and Wallace shaft culling](https://erich.realtimerendering.com/ShaftCulling91.pdf), [clustered shading](https://diglib.eg.org/items/6342d4d6-5220-4376-a5c6-a153058f4a3c) and [analytic spherical material integration](https://eheitzresearch.wordpress.com/415-2/) already establish important ingredients. The candidate combination is the common-motion contour simplification, box-wide affine tests, tiny union predicate, conditional circle sampler and direct continuation into hardware visibility. No priority, legal exclusivity or broad commercial advantage is established. The edge law and arc sampler are separable from camera grouping. Porting needs a hierarchy builder, a subgroup reduction of the appropriate width, consistent endpoint semantics and independent accuracy checks. Keep them in World pending a demonstrated advantage.

## Verification protocol

Follow [World prerequisites](../benchmark/README.md) on a Metal ray Mac. Use Python 3.12 with NumPy 2.5.5 and Pillow 13.0. Packet generation is in [finite.py](finite.py) and [domain_scene.py](domain_scene.py). Input adaptations and the conventional, reservoir and external comparisons are documented in the [scene](DOMAIN_SCENE.md) and [frontier](DOMAIN_FRONTIER.md) reports. Both measured rooms are development data. No reserve is needed.

The diagnostic replays direct operation inputs at actual native receiver positions in the upper-left 16² part of each 32² block. This is a spatial subset, including any edge coverage or overdraw races in the diagnostic recording. It uses the first eight moving states. The replay runs the normal shader operation, writes RGB, and omits rasterization, readback and presentation. Reconstruct the full-resolution box table even when scoring only the subset. Show prepared reads separately from reads with the full dynamic box or earlier angular-index rebuild. A separate forced-wait command measures just that box build. These clocks overlap in scope. Do not add or extrapolate them to whole frames. The CPU translation update, scene import and cold compilation remain separate. Complete timings and predeclared quality thresholds are in the frontier report.

The visibility audit hashes the replay index to select roughly 1/16 of those records. It checks all eligible ordinary spiral segments even where the collective method omitted every query. Report disagreements at actual biased endpoints, including any retained partial exclusions. Independently count mixed opportunities with both a lit and a blocked eligible site. A narrow opportunity has at most two lit sites out of sixteen. This sampled test misses smaller supports and does not certify classifications between sites or agreement of approximate material integrals. The nearest diagnostic uses a separate hardware closest-hit query with unspecified ties. Equal radiance and any-hit visibility cannot establish reflected or transferred ownership.

A scratch-only follow-through (25) tests extra box-wide reduction. For two exposed single-edge candidates use the same box bound on the **sum and difference** of the two normalized reference edge equations. Divide each affine law by its normal length at the box centre only. A strictly positive lower sum covers the entire emitter from every origin, while a fixed difference sign makes one inequality redundant. Remove that side from all subsequent evaluations. Limit the pair search to edges already surviving compilation. No polygons subdivide the box and no optical samples establish the inequality. This test is separate from the frozen frontier.

Regenerate the stages individually from the checkout root. The runner modifies only a temporary build. Here −1 denotes the conventional opaque spiral and 0 the earlier aperture.

```sh
python3 -B world/strategy/domain_law.py regression
python3 -B world/strategy/domain_law.py fixture
python3 -B world/strategy/domain_law.py counts --methods 20 21 23 24 --counts 16
python3 -B world/strategy/domain_law.py counts --methods 25 --counts 16
python3 -B world/strategy/domain_law.py operation --methods -1 0 21 23 24 --counts 64
python3 -B world/strategy/domain_law.py operation --methods 25 --counts 64
```

The audit vector contains failed, clear, table and blocked counts at 0–3. Positions 5–8 partition tables by edge count. Positions 9–12 count eligible, omitted, disagreeing and doubly covered segments (last restricted to two single-edge laws). Positions 13–21 count mixed, admitted mixed, strips, smooth single/strip mixed candidates, narrow, admitted narrow, clear smooth, calls with any wrong segment and actual continuous moments. Positions 22–23 mark full lists and other compile interruptions. Positions 24–30 describe unresolved mixed calls with one sampled nearest triangle, one rigid instance, at least one retained exclusion, retained segments, total segments, full lists and other interruptions, respectively. Position 31 checks unexpected nearest misses. Positions 32–34 in variant 25 count calls whose shared box tested pairs, discarded a side or declared full coverage by a pair.

Positions 35–37 count unresolved mixed calls with at most 1, 2 or 4 nearest triangles among sampled blockers. Positions 38–40 count their eligible segments. Positions 41–46 repeat those counts after greedy plane grouping within one instance. Join when the absolute normal dot is at least .999999 and the first vertex lies within .0001 local units of the representative plane. This deliberately optimistic proxy can join unrelated geometry.

## Measured cost

World `5076307cc7078dd9`, Apple M5 Pro, macOS 26.4, AC at measurement endpoints. Two spherical lights in each adapted packet. Stage means exclude the first state. One sweep, seven timed poses, no repeat interval. The replay consumed about 1.79M occupied primary records per Town pose and 2.04M per Kitchen pose. Parentheses give the interpolated p95 of the rebuilt operation. All entries below are GPU **operation** milliseconds at 64 directions, including fallback. A dash means no separate dynamic GPU discovery on this path.

| Operation | Town prepared | Town rebuilt | Kitchen prepared | Kitchen rebuilt |
|---|---:|---:|---:|---:|
| Hardware spiral | 37.835 (38.599) | — | 47.290 (49.114) | — |
| Previous aperture | 29.388 | 29.564 (29.977) | 46.310 | 55.737 (56.597) |
| 21 per origin | 62.687 (63.501) | — | 63.453 (66.239) | — |
| 23 shared | 28.012 | 28.489 (29.265) | 31.922 | 33.052 (33.753) |
| 24 retained | 29.593 | 31.924 (32.187) | 31.277 | 33.916 (34.382) |

A dash leaves the prepared timing as the complete GPU operation. The execution redesign buys 2.20× and 1.92× over 21 while changing the admitted set. Against ordinary rays the factors fall to 1.33× and 1.43×. Against the previous aperture they are 1.04× and 1.69×. Box construction alone costs .615 / 1.073 ms for 23 and 2.355 / 2.921 for 24, counting unsuccessful searches. In Kitchen retaining exclusions helps the prepared operation slightly. Longer discovery consumes that saving. Most cost remains inside the reader, which still performs considerable ordinary shading and traversal.

| Structural cost | Town | Kitchen |
|---|---:|---:|
| Input triangles | 30,477 | 1,443,509 |
| Patches / remaining sides | 27,730 / 85,768 | 1,174,067 / 3,576,125 |
| Motion groups / node records | 4 / 55,464 | 7 / 2,348,141 |
| Raw hierarchy 20 construction ms | 9.50 | 506.0 |
| Merged 23 construction ms | 43.64 | 2452.42 |
| Raw hierarchy bytes | 3,413,632 | 161,673,360 |
| Merged hierarchy bytes with movable roots | 3,147,216 | 132,358,640 |
| 23 requested Metal bytes incl. box records | 16,625,616 | 145,837,040 |

These are additional shared backing bytes. Temporary host construction, small retained root descriptors, ordinary World resources, pipeline creation and replay instrumentation are separate. Two lights add 13,478,400 bytes for receiver boxes and expressions. Binding current translations and refitting roots took about .7 µs per pose on each packet. New geometry can erase the apparent gain. Dividing structural time by 64 / 3600 valid frames adds .682 / .012 ms in Town and 38.32 / .681 ms in Kitchen. Cold startup, amortization against the previous path, allocations and complete distributions belong to the [full comparison](DOMAIN_FRONTIER.md).

## Which work disappeared?

Eight-state audit, 16 ordinary directions, same hashed subset per mode. The denominator is **eligible hardware segments**, 26,539,414 Town and 28,813,871 Kitchen. The other columns are fully admitted mixed / narrow calls out of 489,091 / 35,082 Town and 508,439 / 131,726 Kitchen.

| Method | Town omitted | Town mixed / narrow | Kitchen omitted | Kitchen mixed / narrow |
|---|---:|---:|---:|---:|
| 20 raw | 9,780,624 | 3,010 / 262 | 16,026,932 | 145 / 15 |
| 21 merged | 9,786,962 | 3,034 / 265 | 14,356,977 | 1,383 / 113 |
| 23 shared | 8,883,689 | 1,711 / 143 | 14,667,967 | 5,416 / 218 |
| 24 retained | 9,116,236 | 1,711 / 143 | 16,022,938 | 5,416 / 218 |
| 25 shared dominance | 8,885,721 | 1,715 / 143 | 14,737,978 | 5,467 / 219 |

No wrong sampled binary exclusions or admissions and no missing closest hits in these audits. The regression test intentionally forms the face normal with an origin-relative third vertex. On two Town poses this bug changed 1,952 of 6,697,434 eligible classifications in 122 calls. The frozen build uses two edge vectors and passed those poses. None of these tests certify ordering at ties, strict omission, moment shading, rare leaks, samples remapped by 22 or coverage between tested directions.

* Merging increased mixed admission. It also **lost** total admission in Kitchen. Changing patch extents and traversal order changes which domains fit the search cap. Test equal visit pressure before attributing that loss to geometry alone.
* Method 23 failed / cleared / returned masks / fully blocked 1,149,524 / 549,638 / 2,429 / 3,264 Town calls and 891,642 / 891,419 / 8,276 / 17,323 Kitchen calls. It omitted 33.5% / 50.9% of eligible segments, yet solved only .35% / 1.07% of mixed calls. Most savings come from clear support. Masks handled at least 1,809 / 1,039 doubly covered segments. Only 11 / 7 calls qualified geometrically as separated two-edge strips. Of 549,961 / 232,349 actual moment evaluations, 549,467 / 232,347 calls qualified for a clear smooth evaluation. The clipped moment path is rare even if every mask took it. Clear smooth counts are eligibility counts before the final projected threshold.
* Method 24 increased fully blocked calls to 7,980 / 26,875 and skipped 34,395 / 840,816 segments in 13,548 / 230,805 unresolved mixed calls. No benefit on narrow completion. With method 25 the pair test removed at least one edge in boxes serving 2,949 / 178,110 calls and proved full cover for 97 / 2,957. Kitchen's rebuilt operation still took 33.13 ms at 64. Pruning pairs this late recovered just 51 extra mixed calls there.
* On an isolated moving shutter, independent integration with 262,144 polar strata, varying Fresnel and displaced near endpoints gave centre display codes 99, 11, 0, 131, 0. This includes a .003 opening, crossing shutters and closed support. With 16 directions, 21 and 23 matched those codes. Conditional sampling gave 98, 12, 0, 131, 0. Ordinary rays gave 85, 0, 0, 127, 0. Splitting each panel into eight strips and adding a buried blocker independently left these results unchanged. Only one orientation and one point. No external renderer reproduces this isolated fixture.

## What limits useful coverage?

Of 487,380 / 503,023 unresolved mixed calls in 23, respectively 486,396 / 483,071 addressed a box that overflowed ten entries. Across the unresolved mixed set the observed nearest blockers were concentrated as follows.

| At most | Town calls | Kitchen calls |
|---|---:|---:|
| One motion instance | 454,928 | 414,983 |
| One / two / four triangles | 36,666 / 94,580 / 202,945 | 33,554 / 71,463 / 173,441 |
| One / two / four approximate planes | 37,929 / 96,233 / 209,787 | 55,886 / 124,377 / 293,207 |

A motion group can span much of the room. Few sampled triangles at a single point can coexist with many actual exposed edges over a box. Some pressure comes from buried or redundant candidates, yet substantial geometric diversity survives even sparse point sampling. If a free oracle solved every unresolved mixed call with up to four observed planes, it would remove another 3.28M / 4.68M segments, 19% / 33% of remaining queries on this audit. Even one plane would cover .58M / .89M. These are conditional workload examples. Sampled planes can miss tiny contributors or have intricate contours. More numerous planes may still admit simple projected unions. No runtime bound follows.

## Decision

Keep 23 experimental. The [native frame and physical sweep](DOMAIN_FRONTIER.md) governs competitive conclusions. At the same nominal 64, before structural amortization, Town 116.20 ms (8.61 FPS) versus previous 119.48 (8.37), ordinary 157.27 (6.36) and adaptive 64.47 (15.51). Kitchen 238.37 (4.20) versus previous 279.53 (3.58), ordinary 287.71 (3.48) and adaptive 177.65 (5.63). Nominal gains over the previous aperture are 1.03× / 1.17×. These are different approximations. The [indirect comparison](DOMAIN_SCENE.md) also loses to ordinary rays on Kitchen with four directions and four return sites, 196.73 ms (5.08 FPS) versus 183.42 (5.45), previous 200.02 (5.00). Full spatial / temporal reference errors remain about 60 / 35 there. Godot Fast point lights run 8.519 ms (117.38 FPS) in Kitchen and historically 3.369 (297) in Town on battery. They cannot price matching spherical visibility. No transferable matched-quality advantage follows from the operation timings.

**Insufficiently optimized** for positive partials. Test moving front contours of common opaque groups before admitting individual leaves. Start with layered planar Kitchen blockers, compile seam-free contours with holes and retain conservative remainder support. Count silhouette complexity against the observed plane proxy. Combine with the same adaptive fallback on both sides. Stop if traversal, construction and missed narrow support erase the gain. **Inconclusive** on originality, general economics, portability and equal physical or perceptual accuracy. Still needed are ordered replay, several moving slit orientations and scales, linear error and variance through hidden consumers, precision-dependent material corrections, adversarial independent edits, offscreen demand, deformations, masks, game adoption costs and broader independent validation. The next test must include uncertainty and motion at the declared accuracy tiers. No general impossibility is established.
