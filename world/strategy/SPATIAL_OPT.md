# Receiver-space visibility and positive angular moments

See the [screen fixed before timing](SPATIAL_OPT_PROTOCOL.md). This is an opt-in disposable lowering of World hard rays for moving finite spheres and opaque binary shadows. It consumes the previous renderer's actual shading normals, geometric hemisphere, view, material and transported light at the receiver. Ordered contacts, opacity textures and return paths still need their own treatment. No player, default or SDK change.

**The useful condition is on the receiver side.** In all three scenes every additional positive result depended on testing the actual launch against a stored plane. Compiling only an unconditional answer over the box would have lost all of them. Combining this with explicit residual traversal is promising on the original quadrature. Certifying complete angular sectors is more selective. Its current midpoint fallback changes important local contributions. Against the same detached predecessor the new operation stays within one display code on the tested motion. Combining the scheduling change with it breaks the local gate in Town and Kitchen. Keep these claims separate. See [charged comparison, motion gates and external alternatives](SPATIAL_OPT_COST.md).

## A function on a region

The camera suggests a box by enclosing actual transferred depth in a tile and allowing launch displacement. The proof applies throughout that physical box. The reader checks containment of the actual displaced launch, including at discontinuities or depth-layer changes. The nomination and lookup are still camera-indexed. No off-camera reach follows. A tile is a construction convenience and can straddle multiple objects, normals, materials, depths and motion groups.

Let the displacement of the launch from the box centre be b, with component magnitudes bounded by B. For an edge starting at A relative to that centre, with vector e, and light endpoint E+q, |q| ≤ h, one signed incidence is

    ((A−b) × e) · (E+q−b)
      = (A × e) · E + b · ((E−A) × e) + (A × e) · q + b · (q × e).

Bound the last three terms by |(E−A) × e| · B + h (|A × e| + |B| |e|), plus a float margin. Test both crossing orientations, every side and both signed depths. A certain blocker needs the full .0002/.0004 m launch and endpoint trims. For possible support use the untrimmed segment so grazing and uncertain ordering remain possible. Union all possible and all certain footprints separately. The complement of possible is clear. The difference is unresolved and retains the prior paid contact and hardware path. No weight is transferred between disconnected openings.

Two changes reorganize the optical geometry.

* Near launch, a plane crossing the box normally prevents clearance even when the actual receiver and the whole lamp are on its same side. Compile a sufficient guard n·b > t that discards this face. Near-parallel guards across any opaque batches can share one g by raising its threshold to at least t + |n−g|·B. Up to four such planes describe an extra physical domain. If the conjunction fails, retain only the unconditional subset. A new plane can be left out only if its possible obstruction stays in both sets. The local version sizes the launch margin using face coordinates, offset and normal conditioning. Town showed why adding a world-scale pad to every constraint can hide smaller but resolvable displacements. Guard events are explicit. A crossed event sends work to hardware, without blending an obsolete contribution.
* A pair of independently ordered opaque faces can cover an entire family while neither face does alone. When each has one remaining uncertain sign and they use opposite orientations of exactly the same moving edge, at least one blocks, including their common boundary in closed geometry. This remains true on a hinge. No shared texture, material, vertex index, flat patch or same draw is required. Canonical IDs use equal positions inside the same translation group. Retain one live partner per family. A missed pairing loses an opportunity. Coincident-edge ownership in hardware and exact shading identity remain separate. The audit annotates pairs with two nonparallel incident normals or two original draw batches, only where the identity is unambiguous.

Structural work builds the prior welded opaque tree and, when requested, a packed edge identity per side. This preserves the original index, material and hardware ownership path. Current transforms are rebound. Every box, candidate list, support condition and moment is rebuilt from current inputs. No stale sign survives movement. Old contacts can only suggest geometry to the prior compiler, which checks current conditions. Topology changes or independently moving previously welded parts require structural rebuild. Programs are bounded, with fallback on branch, extent, degeneracy, 128-record and 4,096-visit failures. These are implementation limits. Memory and classification still grow with the configured capacity and rule. This is not a general compression of arbitrary meshes.

## From a moving endpoint to incident radiance

For an exterior sphere at distance d and radius r use x=(1−cos θ)/c uniform on [0,1], c=1−√(1−(r/d)²), and azimuth φ. The near endpoint relative to the sphere centre is r times the moving unit vector with axial component −cos ψ and transverse component sin ψ along φ. Here ψ=asin(d sin θ/r)−θ. Bound the two monotone angle terms independently at the extreme radii and distances. Add the azimuth excursion and transported frame rotation. The frame has a branch at k.z=0. Decline boxes crossing it. On one side its quaternion before normalization is (1+s k.z,−s k.y,s k.x,0) up to a fixed reflection. Its norm is at least √2, giving a rotation excursion bounded by 1.415 times the axis chord bound 2w/(2d−w), with w also enclosing the .0003 m launch displacement. [Endpoint implementation](spatialopt.metal) and [sector extension](spatialopt_ring.metal). The [portable arithmetic test](spatialopt_verify.py) exercised 9,924 admitted double cases. This does not establish floating-point certification on Metal. Margins are empirical, and the unchanged prior also has recorded physical and hardware disagreements.

Two distinct operations follow.

1. On the original spiral the certificate is for each moving quadrature endpoint throughout receiver space. There is **no angular area proof** from that point alone.
2. With continuous sectors, ring i of R covers x from i²/R² to (i+1)²/R² and contains 4(2i+1) equal azimuth sectors. Each sector has identical solid angle at the receiver. Bound the **entire** angular sector jointly with launch motion. Where positive coverage and material admission both hold, integrate over that sector. Else keep the corresponding explicit quadrature and any necessary shadows. Compare against the identical changed midpoint rule as well as the original spiral. In the fixed-parent version 64 certificates retire all four children per successful parent at width 256. Missing narrow energy among unresolved midpoint samples is still possible. This is deterministic quadrature, with no claim of unbiased residual estimation.

Write (u,v)=√x(cos φ,sin φ). The common sums over positive support include 1,u,v,x,u²−v²,2uv,x(u,v),x²(u,v). For sectors use analytic radial powers and azimuth sinc integrals. At the actual receiver the solid angle is 2πc times the admitted mass fraction. Its axial first moment uses 1−cx exactly. The transverse moment rotates the integrated (u,v) weighted by √(2c)√(1−cx/2) into the current frame. Approximate the last root by 1−cx/4−c²x²/32. Its absolute remainder is at most c³x³/[128(1−c/2)^(5/2)]. This bound concerns only the geometric factor.

Fit the actual response in the six-term basis at the current receiver. Integrate the polynomial with the stored moments. Restore the central cosine-weighted component using the transported vector moment above. This gives a piecewise continuous angular and spatial response law whose area, direction, material coefficients, attenuation and support guard all depend on the actual consumer. It shares moment construction and removes constituent directions, shadows and many positive material evaluations. It still fits per admitted receiver. The nine evaluations, horizon, view, width and held-out diagonal checks are empirical. They cannot bound a missed glint or guarantee temporal stability. No centre agreement authorizes visibility interpolation. See [response](spatialopt_fit.metal) and [consumer](spatialopt_read.metal).

These ingredients build on interval visibility, blocker fusion, winding cancellation, equal-area quadrature and moment contraction. The candidate contribution is the combination of conditional domains, robust shared-edge removal and moving joint positive support at the consuming operation. Neither novelty nor independent commercial advantage follows from that description.

## Which geometry actually changes the result

D and E preserve earlier O shortcuts. On the expensive remainder they also compile a sufficient plane per plausible near contact. Each angular family records **which** guard failures matter. At consumption only the affected families lose their conditional clearance. Additional signs freed after a failed conjunction get explicit material. The simpler intermediate n uses just two sets, with all guards passing or with none assumed. A world-scale launch pad initially admitted no positive terms on Town state 0. The local margin recovered 54.84M on the same original sites. Margins and corner sampling are not a verified rounding theorem.

D and E can also pair two **different** uncertain edges without shared topology. Orient each remaining sign inward, divide by a positive edge length and sum the two (A × e, e) coefficient pairs. Evaluate the same interval lower bound on this sum, including both numerical margins. A strictly positive lower bound proves their union covers the whole family. Either constituent may change sign. No overlap is double counted. Only one partner is held. This is a small separating inequality, not exhaustive contour construction.

[Instrumented counts](spatialopt_audit.csv), states 0 and 1, millions of actual calls or terms. O is the prior full spiral. D uses that same rule. E integrates proven continuous sectors with different quadrature. Timings exclude challenge rays. The same history may evolve differently as contacts disappear, so tiny changes in request routing are expected.

|64 nominal sites|Truck Town|Country Kitchen|Opaque Sponza|
|---|---:|---:|---:|
|Total receiver–light requests|27.40|29.00|30.33|
|D previous unresolved requests entering spatial reader|18.34|13.20|15.29|
|D admitted, including weak or empty results|12.43|6.87|9.90|
|D lost to candidate capacity|4.96|5.21|4.85|
|D additional clear / dark classifications|108.79 / 73.56|73.56 / 195.22|120.19 / 194.84|
|Of dark, paired edge / nonparallel subset|57.47 / 34.44|10.58 / 6.56|72.35 / 66.75|
|Of dark, overlapping different edges|0.23|8.40|3.79|
|D folded terms on partial reader / earlier fully clear|83.38 / 570.32|17.74 / 383.86|74.00 / 493.08|
|E additional clear / dark sectors|59.08 / 4.96|25.66 / 29.94|57.98 / 59.35|
|E folded terms on partial reader|42.05|12.28|35.64|
|Actual hardware queries O → D / E|1,075.09 → 904.84 / 1,019.12|509.77 → 383.48 / 505.07|668.19 → 485.19 / 611.50|
|Material entries O → D / E|1,144.29 → 585.91 / 623.77|1,258.68 → 915.67 / 919.24|1,250.00 → 784.40 / 815.19|

For both D and E, `newGuard == clear` exactly in every state above. In D the number of nominal sites still live on entry to the ordinary progressive contact tail falls from 1,167.5 to 986.6M in Town, from 774.8 to 541.4M in Kitchen and from 940.3 to 648.0M in Sponza. The number of requests reaching that point with zero remaining sites rises from 1,319 to 248,562, from 5,865 to 463,049 and from 5,607 to 1,399,250. These are paired net changes at that hook. They do not count earlier exits or imply every fitted material term would have needed a hardware query.

A classification counts even if the traditional path would later cull a back-facing direction or infer the same obstruction. Only the net query and material rows account for lost shortcuts and the cost of coefficient probes. Material counts are entries reaching the BRDF body. The full-clear-only control A is important because it can fold earlier work without a new spatial walk.

The direct two-batch shared-side marker recorded **zero** across these rooms. It requires two original incidents still identifiable on the same final edge. Welding can remove that identity. A separate Sponza trace mapped each welded face to one contributing original draw. In D **242,889** dark classifications came from two-face unions with different draw representatives, and 173,271 in E. This demonstrates nontrivial sharing across original draw boundaries. It does not prove either face belongs exclusively to that representative, distinguish all transforms or count every seam removed.

Fresh binary hardware challenges of all additional assigned centres found zero disagreements in these runs. E also challenged four corners and one interior point on approximately 1/256 of admitted calls (hash of actual launch), about 4.68M additional tests across the three scenes, with zero disagreements. These checks share the device and visibility model. They exclude unchanged earlier proofs and are not independent physical validation. Counts are correlated across neighbours and motion.

**Narrow positives remain the main warning.** On the sampled admitted subset, among requests with one to four lit nominal sites, D certified 7/1,084 such lit sites in Town, 833/4,622 in Kitchen and 116/3,386 in Sponza. E certified **none** of 876, 4,063 and 2,845 respectively on its changed rule. Unknowns retain fallback. Neither scheme finds contributions between missed ordinary quadrature nodes. The optional fixed-origin counters retry the same list with a smaller endpoint or receiver envelope and conservative numerical strips. The event diagnostic drops the group guard. These are alternative constructions, not ceilings or independent labels of true optical complexity.

## Calibrated appearance

[Scores and extreme sites](spatialopt_images.csv) cover two changing native states, registered 240 × 240 crops and full-frame differences. O and D share the original spiral. The h control moves only the nominal nodes and corresponding scheduling tables to sector centres. E uses those centres as fallback. One World camera sample per pixel, one deterministic direct rule per eligible lamp, no new independent samples from analytical terms or reused directions. Full-width positive terms reuse the same geometry, materials and rule. The reference is [Cycles 4.5.2 with explicit sphere binding](SPHERE_LIGHTS.md), CPU, camera integration, direct only, 256 samples per split (seeds 2031 and 2032), shared between methods. It uses its own material/texture filtering, camera integration, endpoint and light-sampling conventions. Camera samples are not a count of independent shadow rays. The half-difference of split display images is an uncertainty indicator, not a confidence interval. Each cell is display RGB RMS over both states / their first difference.

|Method|Town (960,1200)|Kitchen (480,480)|Sponza (1800,960)|
|---|---:|---:|---:|
|Reference split proxy|0.672 / 0.945|1.011 / 1.346|0.210 / 0.299|
|Previous O64|5.754 / 7.767|4.061 / 4.667|2.001 / 2.824|
|D64|5.754 / 7.767|4.061 / 4.667|2.001 / 2.824|
|h64|5.715 / 7.843|3.552 / 4.408|2.006 / 2.814|
|E64|5.715 / 7.843|3.552 / 4.408|2.006 / 2.814|

D vs O and E vs h each stay within **one code** anywhere spatially and temporally on these full images. No physical improvement is resolved. Changing the rule from O to h moves individual full-image pixels by 74, 251 and 109 codes and increases local absolute crop error by up to 13, 19 and 9. This **fails** the local gate for replacing the original spiral even in Kitchen where aggregate error improves. All retain physical peaks of 156, 115 and 75 codes. The Kitchen wall still has visible deterministic bands. At (639,523) in state 1 the delivered dark edge remains RGB 22,18,13 versus 137,113,90. The Sponza crop includes a dark ownership error against both independent splits. No calibrated normal playback or full-image physical acceptance follows.

The panels display original native pixels. Each two-state animation is slowed for inspection. [Public adaptations](../../benchmarks/aspect-world/assets/README.md) include changed cameras, movement, geometry, coverage, materials and lighting. No third-party package or derived image is part of the SDK.

![Truck Town](spatialopt_town.png)

[Godot Engine contributors, Truck Town](../../benchmarks/aspect-world/assets/source/town/README.md), [MIT notice](../../benchmarks/aspect-world/assets/source/town/LICENSE.md).

![Country Kitchen](spatialopt_second.png)

[Jay-Artist, Country Kitchen](../../benchmarks/aspect-world/assets/second/LICENSE.txt), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/).

![Sponza](spatialopt_sponza.png)

[Public Sponza source and modifications](RESIDUAL.md#reproduce). Crytek geometry, Alexandre Pestana textures. Alpha masks treated as opaque. Verify exact source and derived image rights before distribution.

## Independent context and limits

Run the [reproduction steps](SPATIAL_OPT_RUN.md). All primary clocks here use the Apple M5 Pro, 64 GB, macOS 26.4, native 3840 × 2160, two spheres, one camera sample and direct opaque hard packets. A prior battery run was interrupted by a power transition. We discarded that timing series and repeated all primary comparisons on AC. Each row covers eight completions in two opposite method orders over the same four successive moving states. Fresh motion changes camera, translated geometry, lights and tint. The compiler can learn contacts within each four-state run. The new boxes and moments use current state every frame. Means and FPS include issued-frame gaps and delivery to an offscreen target. Setup and first completion are separate. Short distributions show variability over these poses only. Driver caches can change first use. There is no presentation, input latency or sustained-rate result.

[Godot 4.7.2 Forward+](EXTERNAL_RAY.md) on the same Mac and native resolution remains much faster in point/cube-shadow application context. Respectively Town, Kitchen and Sponza complete means in ms / FPS were 8.31 / 120.35, 10.23 / 97.78 and 9.18 / 108.99. Source shape, visibility, materials, host work and fidelity differ. For an external sphere comparison see [Cycles](CYCLES_POSITIVE.md) and [current host execution](HOST_EXEC.md). Historical stock explicit-sphere Kitchen at eight paths took 977.0 / 1.02. Its camera, integrator, variance, host costs and material support differ from this deterministic direct workload. No external matched-quality ratio follows. No implementation outside World consumed this exact spatial program. Keep the historical [changed sampling](PAYABLE.md) and [execution results](EXECUTION.md) on their own support, numerical checks and power.

## Decision and open work

* **Keep as an experimental lowering.** The transferable candidate is a joint bound on emitter motion over actual launch regions, conditional support across surface seams and the resulting positive moments, combined with efficient delivery. The frame evidence separates implementation, earlier whole-clear contraction and genuinely new spatial work. Keep conventional and earlier O routes. Automatic selection, paid regret over mixed workloads, precision versus search sweeps, sustained games and independent component adoption remain unverified. No change to a production default or benchmark acceptance.
* **Mathematically inadequate for a universal claim.** A finite set of nominal directions can miss a positive interval. Matching nominal decisions cannot establish exact continuous irradiance. Certified sector signs address only part of that problem. Quadratic response and empirical float guards lack end-to-end bounds. Keep observed disagreements, test grazing, non-manifold overlap, coincident depth, independent ordered geometry, non-opaque support and local peaks through motion before broader use.
* **Insufficiently optimized.** Remaining traversal, rejected discovery, broad depth envelopes, detached traffic and structural preparation limit these implementations. Try launch-domain guards at physical depth layers with shared camera-independent indexing. Keep a compact set of currently active separating inequalities rather than repeating every triangle over the same samples. Use partial sector integration plus an independently supported residual specifically where it removes costly ordinary work, preserving tiny openings. Verify saved queries, groups, material terms, discovery and end-to-end error together.
* **Inconclusive beyond these workloads.** Check genuinely hidden, reflected, refracted and indirect domains with ordered ownership, independently deforming topology, many lights, dense alpha, changing continuity, disocclusion, scene jumps, offline quality and temporal competitors. Compare adaptive and importance sampling, matched external optical workloads, more GPU families, full-image converged physical motion and blind perception. Verify credits and redistribution before external use. Neither mathematical novelty, general transfer, a matched frontier, 3–5× with higher fidelity nor fundamental uneconomy is established.
