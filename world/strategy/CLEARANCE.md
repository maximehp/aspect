# What can a visibility ray teach its neighbors?

**Keep 36.** One custom traversal can certify a neighborhood. The paid builds lose to retaining hardware fallback. Even perfect selection of a sparse positive seed usually fails to cover other openings.

See the [coupled-segment follow-up](CLEARANCE_EDGE.md) and [progressive World integration](PROGRESSIVE.md). Use the [frozen engineering gates](CLEARANCE_PROTOCOL.md). The practical comparator is World hard rays with method 36. The question is how much **positive** visibility the hierarchy tests of an ordinary segment could also establish. A miss and an empty neighborhood are different statements. Very near a contact an exact miss can have arbitrarily little reusable clearance.

## Mechanism and adoption

[Metal Shading Language 4.1 §6.19.5, pp. 336–343](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf#page=336) documents candidate and committed primitive queries, including IDs, distances, transformations and attributes. It provides no stream of rejected internal hierarchy nodes or separating margins for them. A procedural bounding-box candidate is an application primitive. This is an interface limitation. Access to private traversal state, collection cost inside a modified accelerator and whether such collection pays all remain unknown.

[Apple’s public guide](https://developer.apple.com/documentation/metal/ray-tracing-with-acceleration-structures) covers programmable handling of candidate intersections. An adopter can reuse blocker IDs from ordinary hits and run a separate coarse proof walk today. A built-in miss alone provides no geometric neighborhood.

The [producer](clearance.metal) runs a custom GPU walk over World's existing convex hierarchy. It descends through motion groups and signed-contour nodes to actual opaque faces, including welded connected polygons. At every skip it finds an outward plane with all box or polygon vertices on one side and **both** finite segment endpoints strictly on the other. By convexity, every segment whose endpoints remain on that latter side clears the subtree. Check face normals and crossed edge directions for leaves. For boxes try coordinate and crossed ray-axis directions. Failure to separate a leaf is a contact hint. It need not be an intersection or nearest. Numeric margins are empirical. Full-segment exclusion suffices for the shorter hardware interval but can fail near either end.

* Input is the World 36 atlas after binding all current instance translations. Origin and endpoint are world-space positions, including the actual .0003 launch shift. Output is seven aligned float4-sized words (112 bytes). Start and end hold seed xyz and positive radii. Four unit plane rows encode n·x+w. Last word is uint4 (state, face offset, group offset, visit count). Offsets are float4 indices relative to the immutable polygon array after the two-word hierarchy nodes. Zero state means unknown, 3 asks for a precise test of a candidate face, 1 admits testing the envelope. All callers retain the original hardware path for unresolved segments.
* Rank by the smaller of 16 times start margin and end margin, a fixed preference for source slack. Keep four tight planes and merge exactly parallel equal normals. Discarded planes reduce both endpoint radii to their respective minimum slack. Thus storage stays fixed and the evaluation uses two balls and four affine tests. Rank affects usefulness only. A one-sided face hint never certifies clearance by itself.
* For state 1, require both endpoint displacements plus a nonnegative motion bound strictly inside the radii. Require all plane margins at both endpoints greater than that bound. A uniform bound on every occluder point displacement suffices by the unit-normal inequality. Invalidate on new geometry, changed support, unbounded movement or incompatible bindings. No proof of intermediate shutter times, nearest order, opacity changes, reflection or transmission. Ordinary hardware uses inclusive segment limits near .0002 and length−.0004.
* `clearExcept` omits one specified face only when reached. Consumers must separately resolve it even if it appears unimportant. The conditional experiment instead continues through the first unseparated leaf and records its identity. State 1 with such an exception requires testing its projected support at the actual launch and direction in addition to the geometric envelope. Incomplete tests keep ordinary hardware. Never pass a conditional record to a consumer unaware of the exception. The four-exception variant appends three uint4 identities and uses all 160 bytes of the failed tile's original ten records. No private geometry export is implied by this experimental ABI.
* The [weighted slab variant](clearance_slab.metal) starts with the entry and exit axes of a ray-box miss. A positive combination of outward supports remains a support. At opposed constraints choose weights that equalize the scaled endpoint margins, normalize, recompute the actual box support and compare to either axis alone. If neither works descend. The chosen pair is cheap and can be suboptimal. `fine` opens boxes whose weighted margin is below .005 segment lengths, trading visits for potentially larger regions.

These are combinations of established separating axes, interval testing, convexity and clearance bounds. A possible transferable contribution is a small positive contract that consumes already-rejected subtrees and exposes only a few unresolved contact identities. No originality or commercial advantage follows from its derivation alone. See the independent adapter experiment for adoption cost. No SDK promotion.

## Native work and selection

Town and Kitchen use the same converted two-sphere, opaque primary direct packet as [the previous shared walk](SHARED.md), 64 nominal sites, native 3840 × 2160, M5 Pro on AC. All 36 shortcuts survive. Only remaining exterior shape-zero work is eligible. This exploratory reader can set clear even before checking an existing dark partial. The hardware audit includes those sites. Treat conflicts as requiring ordinary traversal before any adoption. The coupled follow-up explicitly falls back on conflict. Unlike the previous sector experiment, this includes incomplete cases outside the ten-record overflow. The tile execution restricts production to that overflow. Never add these savings. Every unrecognized direction still receives the original evaluation. Discovery cannot suppress exploration or change the measure. It also cannot discover contributions absent from all original sites.

`wave` chooses the first active lane of each eligible fragment SIMD group, traces the first actual nominal segment and broadcasts its certificate. Helpers, horizons or a short segment may make this a speculative query. Candidate blockers go back to hardware, so failed searches can cost two walks. `single` uses a cheaper ray interval box rejection and the same polygon test without storing clearance, serving only exact seed matches. `paid` builds the envelope but restricts reuse to the same seed. `quick` factors launch and whole-source checks out of the site loop. `pair` adds site 1. `seek` instead ranks that site and seven others on the same launch by clearance beyond the failed face or proximity to the previous region's outside frontier. Both perform two searches. These scores ignore radiance. `continue` uses refinement and one conditional face. The post hoc `n_` prefix narrows the separator padding based on the largest coordinate vector norm. Its failure margin is also unproved.

The [batched producer](clearance_batch.py) runs across independent tile-light searches in the existing construction kernel, replacing discarded overflow records. It guesses a launch from center-pixel depth and a camera-facing shift, or the receiver-box center if missing. It aims at the front sphere point. This is a separate speculative seed, cheaper to schedule. Only containment of the actual endpoints grants reuse. `batch` uses ordinary supports, `bank` weighted slabs, `dense` refinement, `gap` refinement plus one conditional face and `family` up to four. `build` computes batch supports and suppresses delivery. The speculative anchor never substitutes for the shaded point.

[Complete clocks](clearance_times.csv) use two opposing orders of fresh states 0,1,5,6 with changing camera, material, geometry and lighting. Each order charges gaps, updates, unresolved hardware work and output from frame begin through last offscreen completion. FPS spans that interval. Power was AC and battery 100% at the session endpoints. The eight-draw p95 is descriptive. Program startup through first completion includes one-time assembly and possible driver caching. Retain assembly over compatible translations only. Resident memory and current Metal allocation overlap. Neither sustained presentation nor latency was measured.

### What an actual seed removes

| Sweep A | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| H ordinary hardware | 179.43 (5.57) | 274.63 (3.64) |
| Previous 36 | 124.03 (8.06) | 191.43 (5.22) |
| Single custom seed | 166.29 (6.01) | 296.69 (3.37) |
| Record and use on seed only | 196.25 (5.10) | 475.79 (2.10) |
| Broadcast and consume | 203.01 (4.93) | 498.31 (2.01) |
| Factor launch tests | 192.30 (5.20) | 489.24 (2.04) |
| Continue through one face | 349.13 (2.86) | 644.75 (1.55) |

A custom seed alone adds 42.26 / 105.26 ms to 36. Recording adds another 29.96 / 179.10 ms relative to that control, including different box tests, registers and delivery to seed matches. Reuse still loses despite fewer Kitchen queries. This method runs a serial walk in one active lane, broadcasts substantial state and adds per-site decisions. These costs cannot be interpreted as extra cycles needed inside a future hardware traversal.

In Town all 607,020 instrumented ordinary first-lane attempts stop at a face. Narrower padding yields 92,595 completed regions. Among the 514,425 remaining failed seeds, 265,687 meet a face plane within .001 of launch, including those also near the endpoint. Of 197,151 apparently blocked seeds actually open in hardware, 197,119 have that near-launch property. The tightened walk admits 1.999M nominal positives. The slab variant admits 2.090M. Continuing past one unresolved contact with conservative padding admits 50.272M. It remains useful to describe **what else** could block a query even after a possible intersection.

In Kitchen 179,543 / 536,123 first attempts complete, 46,465 stop at the visit budget and 310,115 encounter an unresolved face. The default broadcast resolves 22.654M nominal directions, 21.157M at different origins from their seeds. Classify why shifted hardware openings missed the first certificate. In order, 859,987 lack a complete certificate, 509,557 fail the discarded launch radius, 231,399 fail a launch plane, 474,426 fail the endpoint radius and 204,706 fail an endpoint plane. Thus both ends and compression matter. The slab alternative admits 21.887M nominal answers. Exact hardware agreement fails for both.

The original two-seed choice gains no support in Town under conservative padding. With tighter signs in sweep B, targeting the second ray raises total positive decisions from 2.971M to 3.472M. The increment over one seed rises from .972M to 1.472M. The complete clock gets worse, 318.53 ms (3.14 FPS) to 337.85 (2.96). This is evidence of information gain on selected requests only. It does not recover narrow openings there. More expensive look-ahead needs a stronger predictor, such as exposure shared by a connected family, and direct use of the exposed illumination.


In Kitchen the same targeted choice at ordinary padding raises 28.317M to 30.401M, with one disputed answer on each route. Complete time rises from 832.53 (1.20) to 870.36 (1.15).

### Changing GPU execution

| Sweep B | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| Previous 36 | 144.09 (6.94) | 206.86 (4.83) |
| Build batch, suppress reads | 133.97 (7.46) | 203.49 (4.91) |
| Read batch | 146.46 (6.83) | 222.53 (4.49) |
| Batch plus refinement and one contact | 170.93 (5.85) | 254.00 (3.94) |
| Up to four contacts | 205.06 (4.88) | untested |

Costs vary materially even on 36. Compare within sweep. Relative to each control, batching the one-contact version reduces its time penalty from 2.82× / 3.37× to 1.19× / 1.23×. Scope and seed also change. No useful paired acceleration. Suppressing delivery looks cheaper than the unmodified control but does nothing for consumption and compiler elimination is possible. [Split GPU clocks](clearance_stages.csv) introduce extra synchronization. Relative to 36 the one-contact grid increases from 5.11 / 9.03 to 11.67 / 23.30 ms. The final camera, lookup, residual, material and output interval also grows. Discovery alone cannot explain the loss. Light CPU work was permitted during this separate stage diagnostic. Neither occupancy nor physical memory traffic was measured.

The tile reads reuse existing storage. Measured Metal allocation stays near 149.5 / 562.6 MB, above ordinary H at 130.1 / 357.4. Structural assembly costs about 53 / 2,800 ms once. Add that cost divided by compatible frame lifetime, about .83 / 43.75 ms at 64 frames. Avoid counting it again in startup. Every pose still rebuilds or binds the active GPU data.

[Decision census](clearance_decisions.csv) covers states 0 and 6. Actual rays are instrumented remaining hardware sites across the response, excluding audit probes and software discovery. Requests enter before early shortcuts. Material counts pass the BRDF horizon test. Attempted directions are eligible nominal exterior sites passing horizons and length, including possible existing one-sided decisions. They differ from charged rays. Positive is the number given new positive answers. Neighboring requires a different launch from the first seed. Wrong is disagreement with hardware. Extra columns repeat the audit before horizon culling on 64 shifted sites at approximately 1/128 of launches. Last six columns classify true openings missed by the first envelope in rejection order. Factored paths fold failed launch prechecks into rejection. Do not divide four-state clocks by two-state counts.

* Town plain batch supplies zero openings. Continuing through one contact supplies 51.000M of 515.532M nominal openings across 1,124.629M tested directions, without hardware discrepancies here. Four contacts add only 12,055. This still leaves nearly all material work. Even a free positive classifier covering every opening leaves about 54% of directions outside its remit.
* Kitchen plain batch supplies 13.070M. One-contact with refinement supplies only 10.236M of 312.253M openings across 865.060M eligible directions. No sampled discrepancies on these two delivery routes. The older [shared sectors](SHARED.md) supplied 109.879M / 19.621M additional openings after prefix tests on different scope. No monotonic improvement.
* Nominal Kitchen disagreements against hardware include one for broadcast, one each for the two-seed variants and two for weighted slabs. None appear in shifted tests. Agreement fails even though all tested Kitchen final display bytes match 36. Town batch variants change five pixels at peak one code, including build-only. The anchor and preparation can perturb existing classification before any substitution. Unbatched Town displays match 36. These are short diagnostic samples.

### Sparse openings and an impossible seed selector

Define narrow as 1–4 actually open shifted sites of 64. This is a sampled stress test. An unsampled physical slit can remain invisible to every method. The earlier sector narrow probe used different sites. In Town even targeted selection at tighter padding recognizes 0 of 9,291 positive sites. In Kitchen ordinary and targeted two-seed methods recognize 2 and 38 of 20,163 respectively. Unknowns retain the ordinary estimator.

In the [oracle diagnostic](clearance_narrow.py), take the first truly clear shifted direction **at the actual launch** for free, then run the same walk. The control replays each chosen separating plane on other openings before any compression. This is an optimistic discovery experiment, without a runtime claim. It tests the positive side only.

| Diagnostic | Town, tighter | Kitchen, ordinary |
|---|---:|---:|
| Narrow launches | 4,012 | 8,096 |
| Completed seed at 512 visits | 1,029 | 4,674 |
| Completed seed at 4,096 visits | 1,029 | 8,025 |
| Failed face within .001 of launch plane / failed face | 2,976 / 2,983 | 11 / 71 |
| Other true openings on completed launches at 4,096 | 1,368 | 11,987 |
| Other openings inside compact support | 5 | 573 |
| Inside all original separators without compression | 72 | 1,645 |

At real first seeds the initial region is absent or fails the launch precheck on 9,291 of 9,291 Town and 20,154 of 20,163 Kitchen narrow positives. With perfect targeting every completed seed accepts itself. Removing compression still leaves most additional support outside the fixed planes. A nearby path can pass the very same object while crossing a separating plane elsewhere along the segment. This motivates testing a predicate that moves with the segment rather than increasing storage alone.

### Independent motion

[Motion diagnostics](clearance_motion.csv) retain one actual eligible center per 16 × 16 tile and light, with two banks inside a 48 MiB counter allocation and an appended 16 bytes per hierarchy node plus 64 bytes for camera data. Use one abrupt transition, state 0 to 6. Neither a static color cache nor a paid temporal implementation. The test includes all 64 directions before horizon clipping. Old means replay the previous endpoints against new geometry. Live uses the changed launch and changed source in the same tile slot. Open and Close mean transitions from dark to light and vice versa on slots present both times.

Kitchen broadcast has 50,360 openings and 42,164 closures even with the old endpoints held fixed. Reusing the 20,349 apparent old positives blindly gets 688 wrong. Shrinking for maximum motion loses all. Checking moved group root boxes in their current positions retains 15,422. Reopening only moved subtrees with a 512-visit limit retains 19,608. New entrants are included even if the old traversal never approached them. Previously dark sites get fresh exploration. Exception faces always need a current check.

With changed endpoints the corresponding guarded counts are 0, 33 and 255. A stronger association projects the current origin into the previous camera, tries a 5 × 5 tile neighborhood, then validates current moved subtrees. It recovers 14,284 of 1,710,080 tested directions. The projected center alone supplies 6,265. Maximally eroding even this wider search recovers zero. Town conditional batch regains 25,706 of 2,275,648 by projection and local checks, versus zero in the same tile slot. No guarded hardware disagreements in these tests. These scopes overlap and projection tests include more launches. No cost claim for this extra search. Independent rotations, topology changes, skipped generations, arbitrary animation, hidden origins and material reuse need separate validation.

## One disagreement that survives a clean replay

Kitchen state 0, second source, nominal index 6. [Inline capture and independent solver](clearance_witness.py) store the reproducer. The launch already includes the .0003 normal shift. The float inputs, rounded for round-trip, are

```
O   (.492846847, .824069023, -.713249981)
seg (1.21508658, .818794429, .824239314)
D   (.722775578, .487047285, .490286112)
t   [.0002, 1.68073952]
```

[Separate Metal replay](clearance_replay.py) builds fresh full and isolated acceleration structures from the same buffers. Test closest and any-hit, opaque triangle mask 255, both division by length and normalization. In both states the full tree reports t=.000325682253, barycentrics (.822402358,.0257921889). Instance 0 uses tree 0 with identity transform. Geometry 44 is **within that placement**, corresponding through the draw permutation to original batch 63. Primitive 41 is indexed relative to that geometry's first index. Its indices are 50823, 50825, 50826. No dynamic bottom-level refits occur here. Top-level transforms bind for each tested state.

All three vertices lie at z ≤ −.713549972 behind this forward launch. The reported barycentric point differs from the reported point on the ray by .001076. The float64 plane solve gives t≈−.001233. Independent double intersection over all 1,443,509 translated faces finds no hit on the segment in either state, using both recorded GPU directions and mathematical normalization. Isolating the identical three indices in their own acceleration structure also returns no hit. The geometric clear answer is supported **on this segment**. The hardware discrepancy depends on build context here. Its cause and other discrepancies remain unresolved. Keep the matched replay gate failed. Neither result proves a general bound on numeric errors.

## Comparison and decision

In sweep A previous 36 is 1.45× / 1.43× faster than the ordinary in-engine H hardware path, including its existing changes in quadrature. None of this gain belongs to clearance. Keep previous 36. Earlier faster [policy](POLICY.md) M64 Town 116.14 ms (8.61 FPS), F64 Kitchen 157.19 (6.36) and [pooled](MOMENT.md) Q64 66.52 / 150.47 (15.03 / 6.65) used other sequences, power or support and cannot serve as identical-work clocks.

Reuse [external results](EXTERNAL_RAY.md) on the same Mac. Godot 4.7.2 Forward+ Fast point and cube shadows take 8.31 / 10.23 ms (120.35 / 97.78 FPS). Cycles 4.5.2 MetalRT eight paths takes 703.14 / 960.02 (1.42 / 1.04), including different coverage, materials, film and synchronization. Neither matches this finite-source workload and complete timing boundary. No matched external speed ratio. The [independent local CPU Cycles checks](REACH.md) already disagree with previous 36, including a missed Town source at (1761,1357) and Kitchen light at (2173,902). Red is zero versus 16 and 49–80 across two 256-path draws. Unchanged display or the one-code Town change cannot resolve these examples. No new converged physical or perceptual comparison.

**Insufficiently optimized** for these consumers. Positive decisions alone retain all material work and burden discovery and delivery. Test use of the new support by an actual integral alongside contact-driven coverage. **Inconclusive** general accuracy, commercial value and portability. Require opacity and ordering support, unseen and hidden receivers, localization of remaining disagreements, independently matched physical motion and paid transfer. Reusing a miss without checking for moving entrants is **mathematically inadequate** under independent movement. No fundamental economic exclusion follows from these timings.

## Reproduction

Use [the original environment setup](REACH.md) from this directory. Target World fingerprint `4c11174ae76a0ce768ec5ceb7f762022de2b6cb7eba9815fd69b5bb722d53a40`. The scripts patch disposable copies. Use exclusive access for timing. Pipe successful clock runs to `python3 shared_summary.py clock --series A` or B, split runs to `python3 shared_summary.py stage`, and successful checks to `python3 clearance_summary.py` or its `--motion` option. Preserve compact aggregates only.

```sh
set -e
for s in town second; do
  python3 clearance_run.py "$s" time
  python3 clearance_run.py "$s" stages --modes o batch gap
  python3 clearance_narrow.py "$s"
done
python3 clearance_run.py town time --modes o build batch gap family slab n_pair n_seek
python3 clearance_run.py second time --modes o build batch gap slab
python3 clearance_run.py town check --modes o wave slab batch bank dense gap single paid quick pair seek fine continue n_wave n_slab n_pair n_seek n_continue build family
python3 clearance_run.py second check --modes o wave slab gap batch pair seek continue
python3 clearance_run.py town check --history --modes o gap
python3 clearance_run.py second check --history --modes o wave gap
python3 clearance_witness.py
python3 clearance_replay.py
```

The narrow diagnostic prints x / count / z for each numbered bin. 25 gives openings / launches / found. 42–48 classify openings by first failed gate. 49–51 give visits / launches / over 512 by complete, face and exhausted. 52–55 give accepted / tested / failed radius only among completed first and other openings, at 4,096 then 512. 56 counts near-start / failed face / near-end. 63 counts passing every uncompressed plane / other openings / compact-only contradictions.
