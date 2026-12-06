# Learning finite-source visibility from paid intersections

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

[Prospective gates](PROGRESSIVE_PROTOCOL.md) · [Previous receiver comparison](POLICY.md) · [Shared clearance](CLEARANCE.md)

**Keep previous 36 and the earlier chain available.** Progressively compiled contacts help Kitchen. Its fastest new combined path beats the previous forced chain in both orders, but much of the improvement survives discarding all history. Two other workloads lose against 36. A later audit found a real [simple-arc defect](#real-simple-arc-omissions-and-the-repair-control) in both O and P. Keep their clocks separate from the guarded control. A learned contact can make an existing continuous integral possible at additional receivers. Its reach is still small and the positive search is expensive. Inspect the [paired costs](#complete-cost), [motion controls](#independent-edits-and-cold-starts), [physical comparisons](#image-and-motion-checks) and [single-command replay](#reproduction).

These are opt-in builds of the World direct renderer. They keep the normal packet importer, camera visibility, opaque hardware fallback and display. No supplied image, motion vectors or accumulated radiance enter the next frame. Reprojection error cannot by itself justify reusing a result. Old identities propose computations over the **current** physical endpoints.

## A moving opaque contact

An unresolved receiver already asks hardware for a finite trimmed segment. Any opaque intersection can supply a useful witness. It need not be nearest. The all-hit route takes a cancellation vote over those primitive identities at each receiver. A strict majority survives. Its final balance ranks proposals among receivers, with primitive ID breaking ties. A relaxed atomic maximum publishes at most one winning proposal per 8 × 8 quadrant of a 16 × 16 receiver tile and lamp. An idle quadrant keeps its previous proposal. There is no guarantee a minority, a second occluder or a candidate at a different screen location survives. Forgetting one affects work. It cannot imply visibility.

One current group shift applies to a welded convex face. Import links each raw triangle to that face. The stored face index resolves the current shift independently of camera and light. A change in topology, opacity, welding, indexing or relative motion within a group requires new assembly and empty history. The trial requires aligned, disjoint opaque index spans and fewer than 2²⁶ raw triangle slots. Use ordinary traversal otherwise. The page reserves 32 bytes per tile per provisioned lamp. Allocation and resets are charged. The serial command completion is also the publication boundary.

The next GPU preparation deduplicates candidates and checks the entire finite source, current launch box, depth separation and surviving inequalities. A valid opaque interior can end discovery immediately. A single unresolved side can eliminate other nodes. Let A denote one side endpoint relative to the launch box center, E its signed edge, b the launch displacement, Y a point in a candidate node. Its signed side is

    ((A − b) × E) · (Y − b).

Around node center y the box radii B and S bound the absolute variation by

    |A × E| · S + B · |(y − A) × E| + ‖B‖ ‖S‖ ‖E‖.

After numerical padding, strict positivity means every candidate segment through the node ends in guaranteed blocked support. Depth order of the original blocker relative to a newly entering leaf need not be known for **binary** visibility. Only its placement within the two segment trims matters. This is insufficient for nearest material, refraction, coloured transmission or overlapping emission. Those consumers need ordered fallback. Discovery still visits the full complementary support. On overflow only proved dark terms survive. No previous clearance is inferred from absence of a hit.

## Positive and negative support

The late variants preserve all ten existing record slots. Keep the learned halfspace separate. Consult its full current face at delivery if it actually discharged traversal or replaced its own leaf. On overflow, replace the failed list with the retained contact records. Older-only diagnostic counts require that **none** of the four slots received a new vote and that the page has learned support. They undercount older contributions mixed with new ones. Ages on a temporarily unoccupied page can also include the last vote waiting to be consumed.

Y uses a second representation within the launch. A blocker encountered among the first two required sites is tested against ordered trims at this receiver. The remaining positive conjunction becomes an inward-rounded mask over 64 nominal spiral directions via the earlier [disk bank](POLICY.md). This suppresses traversal, direction generation and material work for covered sites. O peels this operation into a short prologue and leaves ordinary boolean-only traversal after it. O publishes the contact with the larger mask among these two. Later hits cannot improve this version's bank. This makes the cost of retaining every identity measurable. P also enables the earlier bounded clear coefficient and conditioned complete aperture rule.

L joins [clearance](CLEARANCE.md) to the same consumer. A sparse subset of actual unblocked readers competes to leave one translated endpoint hint per tile and lamp. The prior origin and emitter-relative endpoint propose a new segment. The clearance producer covers a neighborhood of endpoints with two radii and four plane tests. It may exclude **one** welded face, either a learned candidate or the first otherwise unresolved face. Charge all moving groups conservatively by accumulating each frame's maximum group displacement since formation. Reuse requires sufficient remaining margin after this erosion and independent re-evaluation of the excluded face. Restart the search if the proposed pair loses clearance. Apply the tests again at the actual reader. The whole emitter can promote an incomplete mask when its entire sphere fits. Otherwise use proved clear directions individually. The nearest opaque owner remains unknown. Even a successful search can produce no admissible reader. The first publishing lane can vary. L reserves an additional 176 bytes per tile and lamp.

Complete support can supply the earlier [continuous projected moment](MOMENT.md) directly. It uses the undisplaced projection and an approximate material coefficient. The separate K test tries to extract an integral from **incomplete** one-edge support. For normalized solid angle, the outside-sphere variables are uniform in q = 1 − cos(theta) and azimuth. Add the analytic cosine moment on the undisplaced open side, times the central material coefficient. On each of 32 midpoint latitudes subtract that proxy's exact azimuthal mean. For the actual displaced edge, restrict the ring to its surviving arc, weight by its fraction and evaluate material after ordinary traversal of the rest of the scene. T uses only that last term. The construction permits signed corrections. It preserves the angular support of the unmodeled remainder on each tested latitude. The deterministic radial grid and azimuth sequence are quadrature, with no independent randomization or unbiasedness claim. They can miss thin contributions. Even with no observed open segment, analytic and discrete proxy totals may disagree. Track both signs before display. Never equate a positive predictor with proved clearance.

[Shadow coherence](https://graphicsinterface.org/wp-content/uploads/gi1991-15.pdf), [shaft culling](https://erich.realtimerendering.com/ShaftCulling91.pdf) and the ingredients of the [previous chain trial](POLICY.md) are prior art. The candidate contribution is using actual paid contacts to construct moving inequalities that change hierarchy discovery, fixed-rule work and sometimes the integral at the same receivers. The exposed assumptions are stable indexing, convex contacts, ordered trims for binary support, a current launch domain, mutable GPU storage with a publication barrier and a fallback traversal. The bit bank is optional and rule-specific. Independent adoption, portable costs, originality and commercial value are separate unverified claims.

## Measurement contract

World renders all 8,294,400 native pixels. These are direct-only, opaque material packets, with two moving spherical emitters and exact segment requests on the ordinary branch. See [external adaptations](EXTERNAL_RAY.md), including flattened cutouts and absent normals where relevant. No reflected or transmitted contribution, indirect return, motion accumulation, upscaling, presentation or live input latency is measured. Moving camera, group translations, light and tint are independent inputs. Town uses poses 0–7 and 25–32, Kitchen 0–7, Grey and Sponza 0–3. Poses are distinct. The code keeps the common ordered landing option. Dynamic binary darkness remains different from proving the nearest material.

The Mac M5 Pro ran on AC. Each main cell pools two opposed orders including the first draw, from first frame begin through last GPU completion. FPS divides completed frames by the same elapsed time. No diagnostic counters, extra commands or image exports enter that clock. See the [Town](progress_town.csv), [Kitchen](progress_second.csv), [Grey](progress_first.csv) and [Sponza](progress_sponza.csv) tables for order means, percentiles, GPU service, CPU updates, assembly, startup, memory, fingerprints and power endpoints. These short repeated tracks are sensitive to scheduling and temperature. Treat small or order-dependent margins as unresolved.

Codes refer to 64 nominal sites. S is ordinary hardware spiral. G adapts to a positive nearly uniform pilot and may miss dark slivers. N is previous method 36. W supplies the earlier conditional aperture sampler. F is the preceding forced connected chain consuming actual contacts within a launch. Those are independent baselines. D learns from unresolved hardware hits across frames. J disables D's node burial. Y adds immediate disk masks. L adds positive clearance to Y. K and T reduce voting to one blocker while changing quadrature. Z defers D's admissions. O combines deferred admission and a two-site prologue. P adds material reductions to O. A retains the prologue but omits publication. Lowercase trials empty the same binary's history each frame. Other letters in earlier studies can mean different things.

Use the separate `*_queries.csv` tables for issued finite-source hardware intersections, including angular boundary repairs. The untimed `*_audit.csv` tables compare the live program with an independent unseeded second grid over the same occupied boxes. Their legacy `queried` field omits repairs in the shared angular loop. It is a diagnostic subtotal only. Counts can vary with compiler arithmetic, fragment execution, actual any-hit identity and L's first writer. A disagreement vetoes a substitution pending review. Even exhaustive checks of these finite nominal sites cannot certify a continuum of moving endpoints.

* `darkExtra` and `clearExtra` test newly decided or changed signs against the corresponding ordinary trimmed hardware segment. They compare actual live support to the empty unseeded grid. Partial masks do not establish either a complete aperture or an integral. The check includes nominal signs of newly completed expressions. Conditional quadrature, shifted or near-tangent intervals, continuous support between sites and inherited errors in both grids remain separate.
* `bitSites` tests additional skipped sites after retained mask darkness. `proofSites` tests additional individual clearance decisions. These counters are scoped to their actual readers. They cannot simply be added to infer net hardware savings when eligibility, schedule or mask losses differ.
* `newMoment` counts actual moment calls after previously incomplete support becomes complete. `momentSites` counts unresolved ordinary opportunities at just these calls. Earlier moments displaced elsewhere appear in `lostMoment`. `gainedFromComplete` covers additional prior complete sites that can now use the legacy moment. Compare P's separate `bounded` and `conditioned` counters before attributing any material savings to learned geometry.

## Complete cost

Mean ms / completed FPS. N and F are the previous controls on this Mac in these same runs. Earlier timings on different power are retained separately in [Policy](POLICY.md) and [Transfer](VISIBILITY_TRANSFER.md). In particular, compare against that study's 116.14/8.61 Town material-only, 157.19/6.36 Kitchen forced, 104.67/9.55 Grey material-only and 205.88/4.86 Sponza combined results before extrapolating. Those rows have different power or optical choices. No incremental ratio here uses those earlier clocks.

| Route | Truck Town | Country Kitchen | Grey & White | Sponza |
|---|---:|---:|---:|---:|
| S | 166.04/6.02 | 273.10/3.66 | 213.81/4.68 | 252.41/3.96 |
| G | 124.61/8.03 | 242.97/4.12 | — | — |
| N | 121.48/8.23 | 190.11/5.26 | 115.26/8.68 | 233.11/4.29 |
| W | 123.05/8.13 | 178.94/5.59 | — | — |
| F | 123.88/8.07 | 158.11/6.32 | 117.45/8.51 | 220.95/4.53 |
| D | 131.04/7.63 | 173.44/5.77 | 122.63/8.15 | 239.30/4.18 |
| o | 127.25/7.86 | 164.60/6.08 | 112.47/8.89 | 254.87/3.92 |
| O | 123.30/8.11 | 159.77/6.26 | 120.01/8.33 | 223.56/4.47 |
| A | 125.38/7.98 | 163.99/6.10 | 123.66/8.09 | 222.58/4.49 |
| P | 126.67/7.89 | 146.31/6.83 | 118.82/8.42 | 231.67/4.32 |
| L | 171.94/5.82 | 206.64/4.84 | — | — |
| d | 129.34/7.73 | 190.53/5.25 | — | — |
| J | 133.48/7.49 | 168.36/5.94 | — | — |
| Y | 133.17/7.51 | 163.32/6.12 | — | — |
| K | 136.67/7.32 | 175.59/5.69 | — | — |
| Z | 130.69/7.65 | 178.38/5.61 | — | — |
| T | 133.29/7.50 | 169.71/5.89 | — | — |
| Godot point | 8.31/120.35 | 10.23/97.78 | 9.43/106.08 | 9.18/108.99 |
| Cycles 8 | 703.14/1.42 | 960.02/1.04 | 832.47/1.20 | 1414.66/0.71 |

Reuse the [external four-state measurements](EXTERNAL_RAY.md). Godot 4.7.2 Forward+ uses point sources and cube shadows. Cycles 4.5.2 MetalRT uses eight paths, different coverage and sampling, with host and film work. Neither gives an external implementation price for the identical operation. Use the `prefix` fields for matching state length. S and G are the conventional hardware controls inside World. Gains over S also include earlier 36, the estimator and kernel organization. They are cumulative. No comparison below establishes matched absolute physical or perceptual quality.

Across these four tracks O is 1.35×, 1.71×, 1.78× and 1.13× faster than S in table order, before fidelity and setup. Against N it loses Town and Grey. Kitchen improves 1.19× and Sponza 1.04×. Against F even the Kitchen advantage disappears on a frame-only basis. The smaller setup still matters. At the Kitchen means O amortizes 2.81 s of structural assembly versus F's 6.25 s, making O cheaper until roughly 2,070 frames. With all measured pre-frame costs spread over 64 frames, O costs 206.50/4.84 versus F at 258.63/3.87, N at 236.84/4.22 and S at 275.78/3.63.

O beats its forced-reset binary in Town and Kitchen by about 3% and in Sponza by 14%. Grey regresses. Sponza's large reset gap disappears against A. Suppressing publication without retaining history also changes generated code and avoids votes. A forced reset measures the effect of enabling reuse in that binary. It cannot establish an advantage over rebuilding with a better fresh implementation. D's exhaustive voting also loses against its reset in Town and against J in Kitchen. Collecting more identities is cheap in storage but can add intraloop instructions, atomics and register demand.

### Where the cost sits

Milliseconds except peak Metal allocation and peak RSS in decimal MB, which overlap and must not be summed. Assembly is part of pre-frame setup. First includes setup and the first completion. Discovery and delivery use deliberately separated commands and report means over states 1–7. Delivery includes residual traversal, material work, publication and output. GPU and p95 are from unsplit application runs. Stage sums cannot predict uninstrumented throughput. See [Town stages](progress_town_stages.csv) and [Kitchen stages](progress_second_stages.csv) for first calls and the smaller CPU update, acceleration structure and camera passes.

| Track | Route | Assembly | Setup | First | Metal | RSS | Discovery | Delivery | GPU | p95 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Town | N | 54.19 | 123.74 | 258.52 | 149.5 | 75.43 | 3.28 | 124.32 | 121.01 | 133.25 |
| Town | D | 54.48 | 336.83 | 484.94 | 151.72 | 77.91 | 3.45 | 139.77 | 130.56 | 147.27 |
| Town | O | 53.09 | 121.86 | 266.99 | 151.76 | 78.1 | 3.55 | 130.39 | 122.83 | 138.16 |
| Town | L | 56.18 | 350.43 | 541.25 | 163.22 | 89.42 | 4.28 | 174.95 | 171.43 | 186.88 |
| Town | P | 53.97 | 1376.09 | 1520.23 | 151.81 | 78.43 | 3.57 | 125.56 | 126.2 | 143.09 |
| Kitchen | N | 2810.76 | 2990.29 | 3206.8 | 562.58 | 753.76 | 9.3 | 169.21 | 189.4 | 217.61 |
| Kitchen | D | 2810.82 | 4578.46 | 4793.14 | 570.56 | 773.9 | 7.71 | 166.39 | 172.7 | 211.88 |
| Kitchen | O | 2811.78 | 2990.46 | 3172.5 | 570.62 | 771.54 | 7.93 | 156.95 | 159.07 | 178.01 |
| Kitchen | L | 2827.47 | 4744.65 | 4988.38 | 582.07 | 781.47 | 9.07 | 190.01 | 205.93 | 240.18 |
| Kitchen | P | 2816.58 | 4681.8 | 4860.35 | 570.69 | 770.16 | 7.79 | 136.22 | 145.55 | 177.21 |

For two lights the proposal pages use 2.07 MB. L also pays 11.40 MB for the positive reports. In Kitchen O reduces discovery by about 1.37 ms versus N. P's larger change sits in delivery. L pays more there even when no positive clearance is usable in Town. Comparing L against Y there isolates a failed positive search and larger per-reader program, with identical nominal admissions. Separate register pressure and divergence counters remain missing.

### Isolating Kitchen's best progressive result

In the main comparison P beats S by 1.87×, N by 1.30× and F by 1.081×, including the reverse order against F. P beats O by 1.092× with a different response approximation. No one of those ratios identifies the effect of remembering contacts. Setup matters. Amortizing all observed pre-frame work over 64 frames gives P 219.46/4.56 versus F 258.63/3.87. O is cheaper over this short lifetime on observed setup. P's first driver pipeline construction inflates that comparison. The main means recover P's extra total setup over S after about 36 frames, using this mix.

The [supplementary attribution](progress_response.csv) repeats Kitchen after seeing that result. U adds exactly P's complete clear coefficient and conditioned partial rule to N, leaving ordinary unresolved return in the combined loop. This does not need learned pages. Lowercase p adds local masks and publication, clearing the same pages before each frame. P can use earlier geometry. These are fresh clocks in both orders on the same track. Each adjacent step wins both orders.

| Complete | ms / FPS | p95 ms | Assembly ms | Metal MB |
|---|---:|---:|---:|---:|
| U response only | 169.95/5.88 | 186.20 | 2,799 | 562.61 |
| p empty each update | 153.82/6.50 | 166.21 | 2,821 | 570.69 |
| P learned | 146.08/6.85 | 169.42 | 2,771 | 570.69 |

The implementation reason to separate this control is large. Over the first four Kitchen states P uses 15,494,732 bounded clear coefficients and 103,471 conditioned partial evaluations. Only 390 complete moment or bounded calls replace previously incomplete support. Town has just 43 bounded calls and 43,089 conditioned evaluations. Most of the Kitchen material opportunity exists independently of contact learning. D processes about 1.12 billion blocked votes in Town and 779 million in Kitchen. P considers 25.45 and 14.22 million early blockers respectively. The latter deliberately omits most hits from learning.

The memory clear adds about 0.012 ms to the CPU update. Enabling structural reuse on that binary is worth about 7.74 ms or 1.053×, though p95 worsens. The 1.163× over U includes same-launch reuse, code organization and publication. The original W and F have different material or sampling paths. Do not multiply their measured advantages. See the local checks below before choosing an optical path.

## What survives motion

The dedicated execution change replaces all-hit voting with two actual candidate reports in a short prologue, a fixed two-word mask, a separate boolean residual loop and deferred admission. O keeps geometry immutable across the track except current translation slots and hierarchy bounds. It rebuilds the **decision** over the actual light and displaced launch extent every frame. It carries identities spatially within each tile and in the same page over time. A camera cut needs no trust in the old location. Revalidating a hint can be wasteful, but no new object is declared absent because it was absent last time.

Four initial states, counts in millions except the last three columns. Extra signs are relative to an unseeded grid at the identical launch. Older is a subset of dark with no incoming vote on the whole page. Local is additional blocked nominal sites in the same launch. Moments are new continuous calls from previously incomplete support. Partial is the subset integrating a partially open aperture. Loss counts previously complete classifications now unresolved.

| O | Dark | Older | Clear | Local | Moments | Partial | Loss |
|---|---:|---:|---:|---:|---:|---:|---:|
| Town | 49.819 | 4.395 | 0.031 | 27.162 | 478 | 0 | 0 |
| Kitchen | 333.608 | 130.641 | 0.752 | 141.752 | 151 | 7 | 749 |
| Grey | 104.457 | 28.210 | 0.140 | 55.290 | 116 | 11 | 2 |
| Sponza | 177.682 | 50.566 | 0.209 | 118.012 | 264 | 173 | 1,052 |

Actual finite-source hardware intersections in millions over those same four states, including angular repairs on the active route. The additional routes were counted only in the two larger experiment sets. These are full-workload draws with diagnostic counters. Their execution times are excluded.

| Track | S | N | O | P | Y | L |
|---|---:|---:|---:|---:|---:|---:|
| Town | 3,403.952 | 2,257.533 | 2,180.521 | 2,180.038 | 2,185.359 | 2,185.359 |
| Kitchen | 3,680.773 | 1,705.422 | 1,230.287 | 1,229.831 | 1,200.830 | 1,193.905 |
| Grey | 3,798.401 | 1,195.581 | 1,035.699 | — | — | — |
| Sponza | 3,745.460 | 1,872.178 | 1,576.332 | — | — | — |

On these states O saves about 3.4%, 27.9%, 13.4% and 15.8% of N's hardware intersections. The page, lookup and control-flow costs can exceed the savings. Kitchen L removes roughly 6.93M more than Y, about 0.58%, while running substantially slower. Its first publisher may differ between independent count and audit launches.

None of those O audits lost an earlier eligible moment. Only 64 ordinary opportunities per newly complete call disappear at these particular readers, 64,576 total across the four rows. There are also 10 new legacy moment opportunities among already complete Kitchen masks. The high counts of reused negative decisions should not be read as a comparable positive integration gain. O prunes 642 hierarchy nodes in Town and 39,813 in Kitchen. Most of its useful work is later in the reader. Retaining earlier hints matters measurably. Their fixed screen address still forgets useful contacts after motion.

Early insertion D lost 8,972 / 44,620 complete Town / Kitchen classifications, including 5,693 earlier Kitchen moment opportunities. Deferring insertion alone in Z brought losses to 0 / 1,857 and removed Kitchen's measured moment losses. Residual classification loss still needs a per-event trace. The late path can defer one anchor face to the end, reorder masks and reevaluate the full face. It does not preserve the previous expression bit for bit.

### Positive proof and incomplete integration

L extends Y with the independent [clearance producer](clearance.metal). In the Kitchen audit 2.79M reader calls saw an existing clearance envelope, 1.10M passed the launch-radius test and 856,126 reached a usable proof. These counts include repeated use of one page. They do not count distinct constructions. **No usable reader reported the explicit same-certificate fast path** on this prefix. L reuses the earlier successful endpoint as a search proposal and can reuse an already available certificate after a gap only with revalidation. A single maximum displacement across all groups charges even irrelevant motion.

L discharged 6,939,246 individual positive queries. Another 685 reader calls admitted an entire sphere after resolving the excluded face. Of these, 107 invoked a complete continuous moment, worth 6,848 previously unknown nominal sites here. The other 578 still needed material or angular evaluation. Those 107 are inside the 237 newly completed moment calls in L. Its early contact order also displaced 5,687 previous moment opportunities, the same measured loss as Y. Y had 130 newly admitted calls worth 8,320 formerly unknown opportunities, versus L's 237 worth 15,168. Compare Y and L directly to isolate clearance. In Town 4.57M reader calls had a certificate, but none passed all the tests. Tracking untouched groups and specializing the positive reader separately are promising alternatives to paying for a large conditional on ordinary shading. See [the independent transfer study](NATIVE_HOST.md).

Two **hardware parity failures** occur among Kitchen L's positive decisions. Run `python3 -B progress_witness.py` to capture admitted disagreements and inspect one fixed coordinate, including earlier states where its admission field may be zero. A second replay tests all 1,443,509 actual triangles in double precision, both with the mathematically normalized displacement and the rounded direction read from the GPU. This is ordinary noncoplanar triangle replay, subject to numerical and degeneracy limits.

At pose 3, lamp 1, site 22 the reported intersections at (2339,878) and (2334,989) lie at +0.000588 and +0.006178 in the GPU result. For the same batch 43 triangle their double line intersections lie at −0.001217 and −0.000957. Both independent direction tests find zero valid segment hits. These witnesses favor the clear result physically. The reason for the hardware disagreement remains unresolved. This result does not certify the producer generally or prove parity. First-writer selection can vary. Retain both the veto and the observed physical distinction.

K applies the partially known aperture to 123,855 Town and 539,504 Kitchen responses. Its same-estimator control T drops only the additive analytic-minus-discrete proxy. In K the correction is positive 62,512 / 261,006 times and negative 60,283 / 278,136 times. In linear RGB, 47,076 / 165,533 outputs have a negative channel and 47,805 / 132,955 have positive proxy discrepancy with zero sampled response. A zero sampled sum need not mean zero true contribution. These are real finite-rule problems before display, even though the exact integral identity permits both signs. Fixed radial quadrature does not guarantee nonnegative response or discover every opening. Test analytic residuals conditional on the actual known and unknown event intervals before reusing this rule. K runs slower than T on both workloads.

## Independent edits and cold starts

The [motion track](progress_second_edits.csv) interpolates Kitchen 0 toward 6 at separate rates for pose, translated parts, both spherical lights and tint. The material edit changes tint. Surface topology, material model and textures stay fixed. Two orders again. Time only the first 24 distinct states for throughput. Columns after FPS are mean milliseconds for that interval or the named state. The cut returns only the camera, then geometry, lights with order reversal, and tint return in successive steps. The last two states jump to the other endpoint and back to the exact first configuration. Individual abrupt reactions are diagnostics. No Godot or independent hardware application replays this custom trajectory yet. Reuse the different four-state contexts above only for orientation.

| Route | Mean ms / FPS | p95 | First | Next | 2–7 | 8–15 | 16–23 | Cut | Geometry | Lights | Tint | All | Return |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| N | 185.98/5.38 | 214.1 | 203.8 | 188.6 | 182.3 | 179.3 | 192.9 | 169.4 | 182.3 | 177.7 | 179.9 | 180.1 | 180.1 |
| o | 164.79/6.07 | 192.9 | 190.0 | 165.7 | 164.3 | 161.0 | 165.6 | 172.3 | 171.3 | 154.2 | 168.7 | 142.0 | 155.9 |
| O | 161.05/6.21 | 183.1 | 181.4 | 158.8 | 161.9 | 161.7 | 157.5 | 161.6 | 168.1 | 161.4 | 161.1 | 168.8 | 158.8 |
| p | 161.19/6.20 | 183.4 | 182.3 | 158.1 | 164.3 | 158.1 | 159.7 | 154.8 | 154.8 | 149.2 | 148.7 | 141.4 | 163.1 |
| P | 151.58/6.60 | 173.3 | 173.3 | 146.2 | 148.2 | 147.7 | 156.0 | 135.3 | 149.5 | 150.5 | 134.2 | 144.9 | 163.5 |

Both P and O beat their identical reset binaries in both overall orders. P's 9.61 ms gain is already substantial on the second state. Its lead varies, recedes late and reverses on the lighting step. O also loses individual edits. Even with zero usable history the first-state costs differ between paired runs. No convergence to a limiting frame rate follows. The opportunity changes rapidly with the inputs.

Reopening the entire packet and rebuilding from immutable geometry at states 0, 23, 24 and the exact return independently matches the corresponding forced-reset images for both O and P. This costs about 3.2 s to the first completion (0.31 FPS including open), of which about 2.82 s is structural assembly. Compare resetting only the learned page and fully rediscovering current support while retaining immutable assembly, measured in o and p. A short unrelated compiler syntax check occurred during the broader untimed verification interval. Use the separately isolated mid-motion launch below for independent startup costs. No paired rendering clocks overlap that activity.

Across 13 inspected states, both warm routes differ from their respective cold versions by up to 12 display codes. The largest inspected consecutive change at (1650,1220), state 27→28, starts at 14/12/10 on both sides. Cold ends at 13/10/9. Warm ends at 25/17/13. The independent CPU result ends at 28/19/13, halves 31/21/14 and 24/17/12. This example favors the warm response. A history-dependent difference can still be objectionable in motion. Both warm routes differ from their own first image by up to ten codes on exact return.

Across the 24 changing states O issues 7.189 billion finite hardware intersections versus N's 10.236 billion, including angular repairs. On state 1 O adds 116.6M dark decisions to unseeded classification. On 23 it adds 125.6M including 91.9M on pages without a new vote. That second contribution survives the camera cut at about 91.0M. Reversing light slots at state 26 drops all additional darkness to 0.415M, of which 0.285M is older-only. State 27 recovers 116.9M, almost all fresh proposals. See the [full edit counts](progress_stress_audit.csv). This is a useful automatic invalidation signal. A slot has no semantic identity by itself. All claims still require current validation. The raw extra counts include [uncertain nominal signs](#do-the-disputed-signs-affect-the-delivered-integral).

### Held-state diagnostic and independent middle reopen

[Cold and returned states](progress_stress_returns.csv) compare independent assembly at interpolated state 15 with that same view reached after motion. First completion including open was 3,222 ms (0.31 FPS) on O and 3,150 ms (0.32 FPS) on P, including 2,854 and 2,798 ms of structural assembly. At their shared peak change (2424,1813) the warm 177/155/127 **loses** to cold 184/163/134 against CPU 183/162/133 with halves 184/163/135 and 182/161/132. Conversely the largest difference on the exact return at (1997,1729) moves 38/31/27 to 48/37/31 versus CPU 47/37/30, halves 47/36/30 and 47/37/30. P changes 40,701 pixels on return. The optional return animation alternates those exact-state crops and includes a fixed 16× absolute difference. It cannot demonstrate live playback.

Hold state 15 fixed for sixteen draws starting in its independent cold process. P changes 9,312 pixels from draw 0 to 1 (peak eight) and 124 from 1 to 4 (peak two). Draws 4, 8 and 15 agree exactly. O changes 9,308 and 125 with the same peaks and agreement thereafter on those draws. Delivery appears to settle quickly at this fixed state. This does not prove internal cache convergence. Individual begin-to-completion diagnostics in ms, excluding intervening image writes, are 166, 137, 154, 163 and 147 for P on draws 0, 1, 2–4, 5–8 and 9–15. O gives 186, 131, 167, 159 and 171. The measured costs do not fall monotonically. All repeats are excluded from the speed comparison.

### Do the disputed signs affect the delivered integral?

These are postselected **untimed** direct Kitchen checks. Compare the matched operation and image controls above and below. Point Godot cannot replay these finite-source intervals. Nothing here establishes higher physical fidelity.

1. The original stress diagnostic intentionally bypasses the angular uncertainty band on complete partial masks, then compares changed signs against ordinary hardware on a fixed spiral. O reported five false dark signs at states 9, 16, 24, 25 and 29. Keep these as failures of the raw classification. An independently instrumented build reported six false dark signs (9, 10, 12, 14, 16, 29) and six false clear signs (13, twice at 20, 21, 24, 25), with the same counts for O and P. These lists change with the diagnostic build. Reproducing the same coordinates does not restore the exact compiled instructions or guaranteed contact identities.
2. The reader normally remaps a ring into open and uncertain intervals, weights them by angular length and traverses for the uncertain representative. P can use a separate 32-ring schedule. A nominal probe inside the band neither proves a skipped ray nor forces the implementation to trace that exact direction. The [guard audit](progress_guard_audit.csv) checks changed learned signs over all 30 states, compares real positive representatives that bypass hardware with explicit traversal and tests one midpoint in each discarded nonempty dark interval of learned complete split sweeps. Simple direct arcs have their own positive check. This does not test every point of the interval, every rejected shortcut or integrated moments against a continuum.
3. The [site replay](progress_guard.csv) fixes the original five locations and three additional dark witnesses and captures new discrepancies of either sign. Keys give mode, state, x, y, light and site. A forced location can become uncontroversial. Role 1 means forced, 2 a current raw disagreement. Guarded and sweep zero mean uncertain. Exact and rounded hit IDs come from a separate double triangle hierarchy with the same trims, on normalized displacement and the direction supplied in GPU float respectively. A negative ID means clear. Side IDs perturb the normalized displacement by ±10⁻⁶ along the closest projected edge normal. The naive signed bias is hypothetical, charging a full nominal site at weight 1/64 against rounded-direction double visibility.
4. Compare each actual pre-light linear RGB response with replay on its actual remapped quadrature. Replayed uses GPU decisions and recorded material. ActualDouble changes visibility to double triangle intersection. MaterialDouble also reconstructs the angular argument from the segment and evaluates the material in double. Dense uses independent equal-solid-angle integration over the full spherical cap, with visibility and material both in double and the same shifted launch and trim convention. Split is half the absolute difference of two randomized 32,768-site estimates, a noise indicator rather than a confidence interval. All returns exclude lamp scaling, later display and any subsequent bounce.

In the expanded diagnostic O and P each had five changed raw dark and six changed raw clear disagreements. Their **guarded** point tests had none among over 3.27 billion changed dark and 7.33 million changed clear decisions. All five original locations, all additional forced sites and every new disagreement fit in 14 observations per route. Every one was uncertain both by the plane test and by replaying the interval partition at that nominal latitude and azimuth. The largest nearest-plane absolute dot product was 5.20 × 10⁻⁸. The smallest uncertainty half-width there was 2.68 × 10⁻⁶. This is a hard loss of the raw sign guarantee near physical boundaries. A nominal site did not reappear among those consumed representatives within 10⁻⁶ in segment coordinates.

Geometry matters at these margins. At state 9, (2342,2123), the double replay misses but the side test crosses triangle 38111. At state 29, (1693,2146), the rounded direction misses while normalizing the displacement in double hits triangle 82418 at the bevel near x = 0.57578, z = −0.734573. At state 10 the two independent versions both hit 38608 where the hardware reports clear. No universal tie winner or driver explanation follows.

O used 1,485 actual positive or uncertain representatives at the 14 launches and P used 1,431. Zero skipped positive representatives disagreed with independent visibility at those launches. One **traversed** sample differed on each route. The largest absolute channel difference against reevaluating those same weights with double geometry and material was 1.23 × 10⁻⁷. Against denser independent integration it reached 0.0006374 with peak split 0.0000277. There is still substantial quadrature error relative to that noise indicator.

### Real simple-arc omissions and the repair control

The broader check exposed a separate failure on both O and P. In the inherited simple arc rule a positive remapped weight bypasses the ordinary two-sided check. **Thirty actually used samples** from seven launches landed on hardware blockers in each route. Role 13 retains each one. Double replay agrees on 28. The other two miss in both independent normalizations. These are genuine failures of a general valid-bypass claim, even where a tiny term cannot change a display byte.

* Twenty-six lie on three adjacent receivers at y = 415, x = 1468–1470, state 22. The opposite-edge strip rule intersects two wrapped intervals by subtracting starts and ends in float. Their apparent overlap is just 2⁻²⁴ or 2⁻²³ of a ring. Perturbing across the boundary switches between triangles 82524 and 82539. These triangles meet along y = 0.854848, z = −0.713550. Neither side is open there.
* The four single-edge cases are near triangle 67427 with weights between 0.000330 and 0.000851 of one ring. At states 5 and 6 both independent replays confirm the blocker. At states 1 and 17 both favor clear. Tangent roots and the intersection tolerance each matter here.

The opt-in **H** control sends O/P's simpler sampled arcs through the existing two-sided split. It samples the uncertain region with ordinary traversal, keeps open support only after rechecking the actual positive representative and retains ordinary fallback for incomplete support. It leaves the earlier projected-moment approximation and other unresolved shortcuts untouched. The same repair on O is available with `--repair`. The original measured builds remain available.

Across [30 changing and cut states](progress_repair_audit.csv) the repair removes that unguarded branch. No positive bypass was hardware-blocked among 80,664,831 O and 68,886,885 P learned split representatives. No discarded interval midpoint tested clear among 219,617,393 O and 206,149,800 P checks. Both sides still had the raw five and six disagreements. The [independent replay](progress_repair.csv) revisits all 14 probes and all seven actual failure locations. It finds no wrongly bypassed representative there, with one remaining disagreement on ordinary traversal. The repair retains positive exploration on sampled latitudes only. It cannot guarantee all opening, tangency or ordering behavior. Verification used AC power at 100% and excluded its additional queries from all clocks.


The [isolated energy replay](progress_effect.csv) revisits those seven P launches, including all ring representatives. The 30 hardware-disputed samples are also generated by the simultaneously built **unseeded** simple rule at identical weights and relative segment distance below 2 × 10⁻⁷. This points to the inherited interval computation. It does not establish the exact disputed count on a separately compiled 36 binary.

Reintegrating the same rounded basis and mask in double gives zero overlap for every one of the 26 disputed strip intervals. Float endpoint subtraction manufactured positive support of 2⁻²⁴ or 2⁻²³ of a ring. The single-edge intervals have real positive measure in that supplied mask, but the GPU mass differs from double and their selected representatives lie within 1.32 × 10⁻⁸ normalized plane distance. The physical replay distinguishes a valid interval from the visibility of its representative.

Independent traversal found 34 physically blocked bypasses across all seven launch returns, including six tiny strip terms where hardware also missed. Subtracting only the blocked terms changes the largest pre-light channel by 8.23 × 10⁻⁷. Under either the CPU or hardware decisions the largest projected display change is 0.00324 of a code, with no predicted byte change. This counterfactual uses the measured complete linear signal, actual sphere scale and World tone curve, checking the unchanged prediction against the captured bytes. The broader **actual** repair also changes the quadrature. It turns off the strip leak and changes one of the seven RGB triplets, 42/27/18 to 42/26/18. Its single-edge errors against the independent dense integral move in both directions. No visibility parity guarantee, global imperceptibility or improvement in overall accuracy follows.

### Cost and delivered images after the repair

A separate [paired Kitchen check](progress_repair_clock.csv) uses the original eight moving states, M5 Pro on AC at 100%, opposite orders and uninstrumented native World. P took 150.53 ms (6.64 FPS), H 148.78 ms (6.72 FPS). The apparent 1.012× reverses between orders. P took 161.57 then 139.50 ms and H took 142.91 then 154.65 ms. Treat the speed difference as inconclusive. The respective p95 values were 172.45 and 166.53 ms, GPU means 149.78 and 148.02 ms, peak Metal 571 MB each and peak RSS about 775 MB each. Mean observed setup before the first frame was 3.01 and 5.81 seconds with different driver cache exposure. A short session can therefore favor P. This is separate from the earlier P clock and provides no warmed speed claim for a different workload.

As same-track context only, H is about 1.28× earlier N (190.11 ms, 5.26 FPS), 1.06× F (158.11 ms, 6.32 FPS), 1.84× ordinary fixed S (273.10 ms, 3.66 FPS) and 1.63× adaptive G (242.97 ms, 4.12 FPS). Those comparators were outside the repair pair and have unresolved quality differences. Prior Godot point took 10.23 ms (97.78 FPS) with different lighting. No matched external speedup follows.

Across all eight completed native images H changes 36,993 pixel observations versus P, at most one display code. At the first maximum, state 0 (14,41), red improves from 58 to 57 against 57 in both independent CPU halves. The maximum change to a consecutive difference is two codes at (1314,1316) on 0→1. P red goes 136→148, H goes 135→149 and CPU goes 129→143 with halves 129→143 and 129→142. H follows the size of the change more closely and ends farther from the physical estimate. Both comparisons use postselected extrema and two independent 256-path halves. The optional animation shows actual native crops there at 0.8 seconds per state. It cannot qualify ordinary playback.

Treat the unguarded simple rule's universal bypass guarantee as **mathematically inadequate** for the implemented precision. Keep the repaired split as an opt-in control. Test a cheaper local enclosure that switches to ordinary traversal or split only near root uncertainty and validates any nonzero interval. Demand both signs, previously learned and unseen contacts, costs at equal precision, secondary delivery and native motion before promotion. The speed and broader physical behavior of that alternative remain **inconclusive**. Do not attribute the repaired clock to the original proof, estimate a speedup from omitted sites alone or assume that switching only the sampled branch repairs continuous moments.

## Image and motion checks

All spatial and temporal errors here are native display RGB codes. The held-site thresholds were frozen before the clocks. Later-selected extrema and repeat checks are diagnostic. Ordinary and compiled paths can differ at a shadow even when nominal signs agree. A complete expression can activate a different moment or conditional quadrature. Different loop organization can also change floating-point or hardware visibility results. The independent image comparison retains these differences.

* Compare [Grey](progress_first_screen.csv) and [Sponza](progress_sponza_screen.csv) on native states 0 and 1. Use independent Cycles 16 paths per half over full images and 64 per half over guarded CPU crops. Split is half the difference of the two estimates. It measures noise within the reference, with no allowance for model or pixel-filter differences.
* Grey O matches N's two displayed images. Against Cycles both score 7.397/9.342 spatial / change RMS. P scores 7.397/9.342 and changes 12,933 pixels by at most two versus N. S scores 7.398/9.342. Split is 1.898/2.417. All remain at the working screen.
* Sponza O changes 44 pixels by at most one. P changes 11,024 by at most one. Both score about 4.487/5.456 like N. S scores 4.477/5.441. Split is 1.958/2.234. O, P and N fail even the broad ceiling because the worst native tile is 65.184 versus a limit of 65. S reaches 64.763. Split worst tile is 11.805. Small changes under that uncertainty do not establish a perceptual advantage.
* Town and Kitchen use six and five inspected states per mode respectively, including all preceding updates on their benchmark tracks. Full-image early and late pairs use 12 independent Cycles paths per half. Fixed crops also include 5→6 with 256 paths per half. The separate same-model target combines eight 256-site linear estimates before display. Review paired gates with `progress_review.py`. Earlier S and F optical scores in [Policy](POLICY.md) remain applicable on the same shader inputs. `cpu` stores pooled RGB and both halves at the largest change from N. `pairRGB` stores control, candidate and the same reference triplet at the largest direct ablation change. These postselections use CPU Cycles.
* In Town, both K and T recover 24/29/10 at pose 1 (2679,1625) where N misses a positive response at the grass shadow boundary. CPU gives 38/44/16 with halves 36/43/15 and 39/45/16. The gain there comes from the common path. Adding K's correction changes 36,132 pixels versus T. Its largest change at pose 31 (989,1607) lifts black to 9/15/9 while both independent halves stay black. Zero sampled light does not prove emptiness. L and Y agree across the six frames. O and P each move N by at most two codes but inherit much larger absolute errors. For example both deliver 55/49/41 at pose 5 (1866,1159) versus CPU 26/23/19 with halves 29/25/21 and 23/21/17.
* In Kitchen P and O move N by at most 12 over the inspected images. P versus U changes 59,876 pixel observations. At its largest change, (1650,1220) pose 6, N and U give 13/10/9. P and O give 25/17/13 versus CPU 28/19/13. The same coordinate appears on the edited track above. At the earlier chain defect (1651,96) pose 1, P still gives 60/51/42 instead of N's 55/47/39. CPU gives 55/47/39 with halves 53/46/38 and 56/48/40. The apparent gain elsewhere cannot clear that local loss.
* L changes only eight Kitchen pixel observations versus Y, each by one. Both change N by up to 17. At their shared peak, pose 1 (1841,1139), N's 50/27/13 becomes 67/35/17 versus CPU 48/25/13, halves 50/26/13 and 46/25/13. The bulk of the positive proof's effect is saved individual work. It does not repair inherited quality.
* At Kitchen pose 7 (3203,424), N underestimates at 24/28/32. K and T both overshoot at 137/126/101 against CPU 99/91/74, halves 94/86/72 and 104/95/76. Adding only the analytic correction changes 329,826 pixel observations against T, three by more than 32 codes. **Local veto** at pose 1 (2454,324). K adds 45/36/27 where T and both physical halves stay black. Reject this fixed correction as a guaranteed nonnegative finite rule. That finding does not reject the continuous identity or targeted residual sampling.

Early full-image Cycles spatial / change RMS on Town is 6.73046/8.34272 for N, 6.73046/8.34273 for P and 6.73087/8.34172 for S. Split is 2.81516/2.19986. On Kitchen it is 14.22629/13.45742 for N, 14.22633/13.45747 for P and 14.22796/13.46046 for S. Split is 11.42370/10.23799. O and P reach only the working Town and broad Kitchen physical screens. The paired model and physical summary regressions stay inside their tolerances against N. Such small pooled changes do not distinguish relative perceptual quality. The public controls S, G and F match their previous source fingerprints. Reused captures are represented only by earlier aggregate scores.

P preserves the previous ordinary result 43/38/29 at Kitchen pose 7 (811,547). Use the earlier [high-count CPU site](MOMENT.md), 35/31/24, instead of the noisy full-image zero there. Pose 1 (3367,1147) stays at 86/50/27 against CPU 88/50/27, halves 86/49/27 and 90/52/28. The native crops still show conspicuous stepped shadow transitions and texture differences. No blind comparison or claim of indistinguishability follows.

The [independent staged checks](PROGRESS_CHECKS.md#findings-on-the-public-stage) reproduce both Kitchen L contradictions, the short original bypass failure and the tested repair. Coverage counters can vary between executions. Keep the longer measured controls separate.

## Decision and remaining tests

* **Keep 36 and the earlier options.** No tested configuration demonstrates the simultaneous comparative objective or a superior equivalent-accuracy frontier. The new paths remain executable in World through disposable builds. Repeat H on Town, Grey, Sponza, longer independent motion, games and hidden receivers. O received the same guard audit but lacks the later isolated energy and clock comparison. No SDK promotion or default change. The measured O and P originals fail the [simple-arc check](#real-simple-arc-omissions-and-the-repair-control). Use the guarded H control to study that issue separately. The user-facing still command below exercises both structural updates and real image delivery.
* **A useful negative operation, with insufficient execution efficiency across scenes.** O compresses actual overlapping contact evidence into a cheap page. A page uses 32 bytes plus existing grid storage. The raw-to-welded relation costs about four bytes per original index triplet, including gaps. A second current scan remains necessary for open support. The learned search tests at most four prior contacts per occupied tile and lamp, but neither the underlying walk nor residual intersections have scene-independent useful coverage. Source count scales page memory and search linearly. Screen locality breaks on cuts. Test whether recent useful mask density and residual cost can turn off capture or choose the smaller ordinary program before paying the register and lookup cost. Compare against A, U, F, N and the same adaptive hardware alternatives.
* **A real positive contribution with inadequate coverage.** Optimize whole-source clearance separately. Track only moved groups whose swept hull can enter the support, recheck those groups and evaluate complete masks in a smaller specialized reader. Keep discovery of all previously unobserved supports. Compare to one-pass ordinary rays and equally informed sampling. Quantify pressure, shifts, missed openings, disocclusions and density over longer trajectories. Test diffuse return, hidden launches, specular and ordered transmission separately. Learned darkness by itself is mathematically inadequate for identifying a first material or integrating a partly open aperture.
* **Still inconclusive.** Independent ordered ownership at ambiguous trims, all newly transformed directions, robust interval error, full reference convergence, blind native playback, sustained rates, memory pressure, host overhead, topology edits with regeneration, many lights, rotating and deforming meshes, other GPUs, established matched external finite-source costs, broader external workloads, the original component advantage and its acquisition value remain open. A compile site or performance loss here supplies no fundamental lower bound. B was not clocked separately. K and T use the first blocker but change the residual estimator. Isolate that voting choice before attributing an effect to vote order.

## Reproduction

Use [World's public dependencies](../benchmark/README.md) on a ray-capable Mac, the [external scene imports](EXTERNAL_RAY.md#reproduction) and Blender 4.5.2. Set `BLENDER` if outside the default location. Run from `world/strategy` with a fresh writable output directory in `out`. The current World source starts with `4c11174a`. Each experimental build modifies a temporary copy. The runner checks source identity before extending a row. No earlier images, fitted weights, private paths or saved GPU state are required.

To see the integrated result on Kitchen, run the following. It assembles the real packet, builds the native executable and renders all preceding states in order before exporting pose 6. Use H64 for the guarded P comparison, O64 for the narrower visibility change, L64 for the additional clearance and continuous moment trial or N64 for the previous renderer. The letter names are local to this experiment.

```sh
python3 -B progress.py second --modes P64 --still 6 --plate "$out/new.png"
```

For the full study use these commands. Sponza can also reuse its public packet with `--packet`. Keep clocks exclusive. Every invocation clears its own temporary builds and captures. Explicit output options retain small aggregate tables and selected review images. For `--images`, supplying `--plate` also enables postselected CPU checks and a slowed two-pose lossless animation at native pixel scale. Inspect at 1:1. The pair is a motion diagnostic, with no display cadence or perception claim.

```sh
for s in town second; do
  python3 -B progress.py "$s" --table "$out/progress_$s.csv" \
    --modes 'S64 G64 N64 W64 F64 D64 d64 J64 Y64 L64 K64 T64 Z64 A64 o64 O64 P64' \
    --audit 'D64 Z64 O64 P64 Y64 L64 K64' --audit-frames 4 --stages 'N64 D64 O64 P64 L64'
done
for s in first sponza; do
  python3 -B progress.py "$s" --table "$out/progress_$s.csv" \
    --modes 'S64 N64 F64 D64 A64 o64 O64 P64' --screen 'N64 S64 D64 O64 P64' \
    --audit O64 --queries 'N64 S64 O64'
done
python3 -B progress.py second --modes 'U64 p64 P64' --table "$out/progress_response.csv"
python3 -B progress.py second --modes '' --edits 'N64 o64 O64 p64 P64' --table "$out/progress_second.csv"
for s in town second; do
  image='N64 D64 Y64 L64 K64 T64 Z64 O64 P64'
  if [ "$s" = second ]; then image="$image U64"; fi
  python3 -B progress.py "$s" --modes '' --table "$out/progress_$s.csv" \
    --images "$image" --plate "$out/progress-$s.png" \
    --queries 'N64 S64 D64 Y64 L64 K64 O64 P64' --audit-frames 4
done
python3 -B progress.py second --modes '' --stress-audit --frames 30 --queries 'N64 O64' --returns 'O64 P64' \
  --audit O64 --plate "$out/progress-return.png" --table "$out/progress_stress.csv"
python3 -B progress_witness.py
python3 -B progress_witness.py O64
python3 -B progress_witness.py P64
python3 -B progress_guard.py --table "$out/progress_guard.csv"
python3 -B progress_guard.py --repair --also progress_guard.csv --table "$out/progress_repair.csv"
python3 -B progress_effect.py --table "$out/progress_effect.csv"
python3 -B progress.py second --modes 'P64 H64' --repair-screen \
  --table "$out/progress_repair_clock.csv" --plate "$out/progress-repair.png"
python3 -B progress_review.py
```

Guard follow-ups deliberately use the shipped original witness coordinates even when local raw disagreements differ. H in this runner means repaired P. Earlier plane and fan labels still refer to their own runners. Review reads the shipped aggregates by default. Pass individual timing CSV paths to inspect a rerun. The first four frames have separate paired costs in `prefix`. Lowercase d and o clear the contact pages before each update on the same binary. A removes publication while retaining the first two local contacts and paying for the page infrastructure. Startup includes pipeline preparation as observed with the machine's existing driver cache. Different mode order or previous builds can change this cost substantially. The lifetime arithmetic adds mean observed pre-frame setup once, then repeats the measured frame mix. It is a projection, independent of scene export and offline executable compilation.
