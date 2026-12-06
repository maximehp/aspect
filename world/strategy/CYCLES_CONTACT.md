# Contact reuse inside Blender Cycles

> **Historical lamp correction.** The finite Cycles comparisons here used the Blender default receiver-facing disk. World and the independent geometric sphere checks retain their own stated geometry. Treat any sphere-equivalence reading of these scores as withdrawn. See [the branch check](SPHERE_LIGHTS.md) and [the corrected host study](CYCLES_POSITIVE.md).

[Prospective checks](CYCLES_CONTACT_PROTOCOL.md) · [Standalone source and contract](../../sdk/CONTACT.md) · [Earlier independent Metal host](NATIVE_HOST.md)

**Keep the angular compiler available for coherent batches. Keep unmodified Cycles for this workload.** The standalone mask retained the second native host's earlier gains and modestly improved Kitchen. The real upstream renderer ran the contact operations with its own rays and materials. Its low, adaptive and high path counts did not demonstrate a dependable complete gain. Neither host showed simultaneous 3–5× acceleration and higher physical accuracy here.

## Paid application results

Mean complete ms (FPS) through native linear film. Spatial speed divides stock time by Spatial. Last column is stock / shifted / spatial shadow dispatch ms per frame in the separate profile, including hardware fallback. Spatial also pays reset.

| Scene and paths | Unchanged Cycles | Shifted face | Spatial | Spatial speed | Shadow profile |
|---|---:|---:|---:|---:|---:|
| Grey 1 | 296.60 (3.372) | 294.68 (3.394) | 298.09 (3.355) | 0.995× | 3.65 / 4.40 / 4.45 |
| Grey 8 | 889.66 (1.124) | 855.89 (1.168) | 854.39 (1.170) | 1.041× | 30.50 / 34.80 / 32.40 |
| Grey adaptive | 1,838.38 (0.544) | 1,856.94 (0.539) | 1,882.68 (0.531) | 0.976× | 68.15 / 80.25 / 72.85 |
| Grey 32 | 2,707.90 (0.369) | 2,754.47 (0.363) | 2,706.64 (0.369) | 1.000× | 117.65 / 138.45 / 126.60 |
| Kitchen 1 | 366.76 (2.727) | 371.91 (2.689) | 377.55 (2.649) | 0.971× | 4.80 / 5.35 / 4.90 |
| Kitchen 8 | 1,007.15 (0.993) | 989.13 (1.011) | 976.70 (1.024) | 1.031× | 38.10 / 43.30 / 37.95 |
| Kitchen adaptive | 3,316.80 (0.301) | 2,579.90 (0.388) | 3,176.04 (0.315) | 1.044× | 116.40 / 132.20 / 112.85 |
| Kitchen 32 | 3,066.80 (0.326) | 3,087.76 (0.324) | 3,059.57 (0.327) | 1.002× | 150.10 / 170.85 / 149.20 |

At eight paths, the implementation controls use the same input and clock. The final pair compares the conventional retest inside the same spatial placement with the shifted expression.

| Scene | Lane | Group | Harvest | Ordinary lane retest | Ordinary spatial retest | Spatial |
|---|---:|---:|---:|---:|---:|---:|
| Grey | 889.48 (1.124) | 854.41 (1.170) | 859.57 (1.163) | 887.37 (1.127) | 889.90 (1.124) | 854.39 (1.170) |
| Kitchen | 1,014.70 (0.986) | 983.51 (1.017) | 1,016.40 (0.984) | 1,015.47 (0.985) | 1,004.38 (0.996) | 976.70 (1.024) |

Display RGB errors against unmodified Cycles. Pairs report spatial RMS and RMS of signed motion. Split is the half difference of independent estimates. The native F consumer has different materials, endpoints and pixel integration. The compact tables include worst tiles and peaks.

| Scene | Native F full / crop | Cycles 1 full | Cycles 8 full | Adaptive full | Fixed 32 full | Split full / crop |
|---|---:|---:|---:|---:|---:|---:|
| Grey | 7.38, 9.31 / 8.10, 11.38 | 27.65, 21.56 | 4.90, 5.93 | 2.75, 3.51 | 2.57, 3.35 | 1.90, 2.42 / 0.34, 0.47 |
| Kitchen | 12.18, 12.27 / 4.61, 6.06 | 64.23, 37.45 | 22.48, 20.02 | 12.86, 11.80 | 12.92, 11.71 | 8.95, 8.37 / 2.87, 3.98 |

At eight paths, leader serialization and identity collection alone cost 35.15 and 45.30 ms of shadow service versus stock 30.50 and 38.10. Shift took 34.80 and 43.30 versus ordinary Möller retest on the same schedule at 35.75 and 42.95. Spatial took 32.40 and 37.95 versus ordinary spatial retest at 31.15 and 37.70. There is no dependable advantage attributable to the expression itself. At fixed 32 the separate reset cost rose from 1.35 ms in both rooms to 1.65 and 1.55. Do not subtract profile costs from the complete clocks as an exact attribution.

The apparent eight-path spatial gains shrink once first-use variation is separated. Grey stock and spatial after first were 803.92 (1.244) and 800.23 (1.250). Kitchen was 911.14 (1.098) and 912.25 (1.096). First draws differ much more, 1,147 vs 1,017 and 1,295 vs 1,170 ms. These few samples do not establish a sustained advantage. At fixed 32 paths the two complete means are within 0.3% in both scenes despite the much larger number of nominal suppressions.

An apparent Kitchen adaptive gain did **not** survive a supplemental reverse pair. Shift was 2,579.90 (0.388) versus stock 3,316.80 (0.301) initially. Rerunning shift then stock gave 2,587.90 (0.386) versus 2,563.60 (0.390). Stock after first changed from 3,188.49 to 2,494.81 ms. Same power source and no reported thermal warning are insufficient to explain that shift. Preserve both observations. Do not extrapolate the initial ratio.

At eight paths spatial took p95 1,017.67 and 1,173.50 ms with launch-to-first 1,617 and 3,148 ms. Python-side scene updates averaged 1.37 and 5.30 ms. The upstream synchronization log averaged 1.77 and 7.58 ms. Those partial clocks do not isolate all preparation or waiting. Blender's reported peaks for stock and spatial were the same 2,971 and 3,091 MB. Spatial process RSS peaks were 1,576 and 2,107 MB. Do not add these overlapping measures. The compact tables include setup, process lifetime estimates, service excluding synchronization and percentiles. Device traffic, occupancy and presented latency are unmeasured.

## Native host adoption

The extracted angular mask preserves the earlier host's useful coverage. Literal slots give the best extracted result in both rooms. Grey stays near the inline version. Kitchen improves on it in both orderings. The larger gains over H also include the existing visibility preparation. Do not attribute them all to the extraction or to novel mathematics.

Native 4K, 64 directions per sphere, Apple M5 Pro on AC. Mean complete ms (FPS) over two opposite four-state runs through the host texture. Full source, packet, imports, stages, percentiles, motion and counts are in the linked tables.

| Scene | H ordinary | N prior 36 | I previous inline | E extracted | F fixed slots | U fixed and unroll |
|---|---:|---:|---:|---:|---:|---:|
| [Grey](component_first.csv) | 129.16 (7.74) | 82.38 (12.14) | 78.15 (12.80) | 79.18 (12.63) | 78.49 (12.74) | 78.66 (12.71) |
| [Kitchen](component_second.csv) | 208.66 (4.79) | 146.67 (6.82) | 125.52 (7.97) | 123.39 (8.10) | 117.95 (8.48) | 119.98 (8.33) |

* F is 0.996× and 1.064× previous I, 1.05× and 1.24× N, and cumulatively 1.65× and 1.77× H. The earlier [azimuth ordering](NATIVE_HOST.md) Z reached 79.36 (12.60) and 117.19 (8.53) with a different schedule. F alone does not beat that earlier Kitchen mean. Combining them is unmeasured.
* At F, p95 was 84.33 and 135.37 ms. Preparation and evaluation GPU times were 9.90 + 66.16 and 10.14 + 101.96 ms. Prior I evaluation was 65.78 and 109.54. Memory stayed at 371.72 and 801.69 MB of Metal allocations, against 337.07 and 589.27 for H. This includes the separate geometric hierarchy used by the host, which is optional for the headers.
* Structural preparation costs 284 and 2,831 ms, including 1.46 and 14.01 ms copying 21.16 and 198.93 MB. At 64 frames per structure, charging startup and teardown once as in the earlier study gives F 86.19 (11.60) and 164.45 (6.08), against H 132.62 (7.54) and 211.75 (4.72). At 3,600 frames F becomes 78.62 (12.72) and 118.78 (8.42). These are amortizations, not sustained traces.
* All six routes matched H display RGB on the first moving pair here. Earlier runs had isolated one-code differences. I/E/F/U had no nominal hardware conflicts on the all-query checks. F resolved an additional 68.42M and 197.29M blocked sites beyond the inherited law, losing zero and one old answer respectively. They count resolved visibility tests before material evaluation. Kitchen's extra count varies by up to 46,576 among lowerings. Hardware any-hit identities need not be stable. Small workload or compilation differences can enter the timing. We did not isolate the exact cause.

## Cycles placement and physical checks

Fixed-count counterfactual blocked answers as a percentage of scheduled opaque shadow queries. Columns give 1 / 8 / 32 paths per pixel over two complete images.

| Scene | Lane | Group | Shared shifted face | Spatial prior contact |
|---|---:|---:|---:|---:|
| [Grey](cycles_first.csv) | 0.452 / 0.604 / 0.726 | 0.301 / 0.414 / 0.509 | 0.462 / 0.594 / 0.736 | 0.052 / 1.358 / 1.887 |
| [Kitchen](cycles_second.csv) | 7.571 / 8.627 / 9.039 | 3.759 / 4.850 / 5.513 | 7.555 / 8.615 / 9.052 | 1.108 / 8.207 / 11.112 |

No predicted blocker disagreed with the original hardware query in these fixed-count diagnostics. The spatial key loses at one path. At 32 it recovers 9.32M of 493.81M Grey queries and 57.54M of 517.85M Kitchen queries. This supports reusing contacts where several endpoints sample a nearby surface. Assignment and contention are order dependent. Even the two first-lane implementations receive slightly different cohorts. No causal speedup follows from the counts.

Subtracting scheduled shadow shading from intersection threads in the opaque fixed-32 stock profiles gives 47.43M and 241.85M blocked queries. The separate spatial audits recover roughly 20% and 24% of those totals. In adaptive profiles stock scheduled 276.09M and 385.70M intersections. Spatial ran 46 and 48 filtering dispatches and 5 and 57 compactions, with 8,388,608 states in each reset. Adaptive routing changed actual work. Counter film changes the stopping rule, so we do not infer exact suppression there.

The highest tier passing all seven limits for every measured Cycles placement at each setting was 0 / 4 / 4 / 4 in Grey and 0 / 0 / 1 / 1 in Kitchen, in order of 1, 8, adaptive and 32 paths. Native F reached 2 and 1. The Kitchen split remains noisy.

Within each sample tier, aggregate RGB RMS against the reference varied by less than 0.00001 code among host placements, yet **exact replay fails locally**. In Grey adaptive, differences reached 39 codes at pose 0 (735,1361), also in a stock repeat. Motion peaked at 39 and linear differences at 0.15107. At eight paths Spatial reached 20 at (1446,1723), against a stock repeat peak of 15 elsewhere. In Kitchen fixed 32, Group changed 46 pixels across the pair, peaking at 10 codes at pose 0 (2903,1156) and 0.10539 in linear light. Spatial and Shift peaked at three codes. A Kitchen adaptive stock repeat differed by up to two. Neither accumulation order nor the contact operation explains every difference on this evidence. Replay decisions and sums in matched order and converge independent local references before claiming equivalence.

For the one-path independent strided geometry check, shifted supplied 8,997 and 162,419 blockers. Spatial supplied 1,033 and 22,961. Every supplied triangle matched an exact transformed packet face. Every replayed interval was blocked in double and in the original Metal query. This establishes binary support at those sampled points only. Restoring the original Grey cutout thresholds produced identical linear pairs on stock, shift and spatial. Transparent handling uses the unchanged upstream branch. No acceleration claim applies to it.

### Application context

The prior [World prefix and external comparison](NATIVE_HOST.md#independent-comparators-and-current-world) remains separate. Same Mac, scenes, native resolution and four-state motion. Godot 4.7.2 Forward+ fast point gave Grey 9.43 ms (106.08 FPS) and Kitchen 10.23 (97.78). Its point lamps fail the finite-source fidelity screen. Previous Cycles 8 gave 832.47 (1.20) and 960.02 (1.04). Use the paired unchanged source above to judge this cycle. World ordinary S64 gave 213.81 (4.68) and 276.19 (3.62), N64 gave 115.26 (8.68) and 192.48 (5.20), and P64 gave 118.82 (8.42) and 157.59 (6.35). Different filtering, direction sets, material models, numerical admission and endpoints prevent combining those ratios with either host.

## What transfers

A binary shadow hit identifies a candidate opaque face. Its intersection support is continuous in launch and direction. One implementation binds homogeneous edge equations at a launch. Another factors the same triple products around a shared face and one changing line moment. For several directions at one origin the mask compiler clips constant terms over the finite source domain, unions surviving restrictions in four signs and keeps earlier answers on overflow. No operation certifies clearance after merely failing to find a blocker. These are standard geometric identities. Caching a prior occluder for retesting also has direct precedent in [Haines and Greenberg](https://erich.realtimerendering.com/LightBuffer.pdf). The candidate advantage is learning and reusing just enough support in an already scheduled native workload. Compare ordinary hit caching and direct retest before attributing anything to mathematical compilation.

Two adoption levels exercise different operations.

* **Established host.** Installed Blender 4.5.2 LTS, build `ab25eae04993`, Apple MetalRT. A temporary runtime kernel source overlay changes Cycles itself. The upstream binary, queue, intersection functions, samplers, MIS, lights, materials, camera, actual varied origins, film and adaptive policy stay with Cycles. No World ray generator, hierarchy, materials, projected light approximation, denoiser or frame history. This host supplies unrelated shadow requests. It consumes the face component and its varying-origin form. It does not provide a batch of directions per receiver or use the four-boundary mask.
* **Separate local Metal host.** The [previous second consumer](NATIVE_HOST.md) supplies 64 independently scrambled directions per sphere per surface pixel, its own GGX and a shared World visibility preparation. In a disposable assembly replace its World angular polygon compiler and query predicate by the standalone mask, including updates from the first two scheduled slots. The host retains its early completeness rules, weld lookup, source sampling, fallback, lighting and delivery. This exercises the full aperture operation in an integrated consumer. This host is project code.

### What the Cycles overlay does

For one active lane, the original opaque any-hit query returns exactly its usual answer and may expose an accepted triangle ID. The original ID and mask select a proposal. Check current object, mask equality, instance transform, static triangle type, both self identities, shadow linking and current interval. Preserve the upstream query on every decline. Transparent shadow handling still takes the original separate path. One lane never substitutes its own sampled binary result at another launch. No proposal or path weight changes.

| Label | Work |
|---|---|
| stock | Exact installed source copied without edits, same process-local initialization |
| simd | First active lane observes. Peers rebind the candidate triangle, retaining guarded homogeneous signs |
| group | First entire SIMD group traces. Each lane publishes its contact or a successful peer to the corresponding lane in later waves. One threadgroup barrier and 512 bytes per group, Apple 32-lane layout only |
| shift | Same schedule as simd. First active lane alone fetches and transforms the face. Broadcast anchor, basis, normal and scale. Contract each remaining segment with one cross product |
| ordinary | Same leader choice and fallback. Conventional per-query Möller–Trumbore with matching margins |
| harvest | Same leader choice, all original rays and observable two-int publication into unused opaque intersection storage. Includes leader serialization, broadcast and explicit stores, so this is an export control |

SIMD and group identities expire inside their launch. There is no persistent buffer, host copy or extra dispatch. Rebinding and failed proposals occur inside the measured shadow kernel. Preparation includes the ordinary scene updates, Metal acceleration structures and private source setup. Divergence matters. Suppressing scattered lanes can leave every wave executing traversal. Running an ordinary leader first can add a second serialized traversal even when arithmetic is shared. Compare dispatch time on actual support and the fraction of the full renderer spent there.

## Measurement contract

Use the [external finite-source adaptation](EXTERNAL_PROTOCOL.md). Grey & White and Country Kitchen are public development inputs. Use native 3840 × 2160, poses 0–3, independently changing cameras, translated objects, tint and two finite spherical lamps. Preserve Principled materials in Cycles, box pixel filtering, direct visibility and its own samples. Use a black environment, zero indirect bounces, no denoising, disable normal maps and make cards opaque for the shared domain. A separate Grey check restores the authored cutout thresholds. Neither main route represents full game optics, glass transport or actual presentation.

* Clocks use the same Apple M5 Pro, AC power, serial applications and cached pipelines. Cycles starts a new Blender process for each route and pass. The mean spans first state update through fourth complete linear film, including interframe gaps. The native host spans first update through fourth completed display texture. Divide completed frames by elapsed time. Neither clock includes launching the process or optional export. Keep process launch, first use, preprocessing, application memory and device allocation distinct. The headline includes the first draw. Use the paired opposite orders for 1 and 8 paths and one pass each for adaptive (.03 threshold, minimum 4, ceiling 32) and fixed 32. Short tails and small changes need repetitions. Frame costs across these two hosts are not directly comparable.
* Source preparation times cover copying and patching the installed kernel tree in private scratch. Cycles lifetime columns charge that setup and one measured four-frame process, including teardown, then extrapolate its three moving after-first frames. Native lifetime columns separately preserve the earlier repeated first-draw mix. Do not divide those unlike lifetime projections. Prewarm checks may overlap other diagnostics. They show setup mechanisms, not competitive timings. OS and driver cache state is uncontrolled. No user application or shared cache is cleared to manufacture a cold measurement. Installation and offline app builds are outside both routes.
* Separate `image-*` runs capture two new renders of poses 0–1, with upstream [Metal dispatch profiling](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/device/metal/queue.mm). Profile milliseconds are the sum of reported kernel service divided by two, rounded by Blender. Thread columns are totals across both images. They count scheduled logical work, not hardware traversal instructions. Profiling, EXR export and RGB conversion stay outside the paid clock. Compare aggregate shadow requests and adaptive convergence dispatches with fixed 32. The upstream [profiling switch](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/device/metal/device_impl.mm) can change pipeline readiness and emits shader text. It is absent for complete clocks. Those clocks verify the private source in process. Separate profiles additionally verify emitted variant markers. A profile cannot isolate GPU occupancy or vendor execution of predicated lanes.
* Fixed-count `check-*` diagnostics keep the original query even when reuse succeeds. Film records logical requests, positive blocker decisions and conflicts with unmodified MetalRT. We require the recovered total to equal profiler shadow threads. Direct opaque fixed paths are essential because this diagnostic changes film values. Projected suppressions describe those measured requests. Thread ordering can differ between launches. Do not infer adaptive counts. Adaptive measurements preserve the stock stopping policy and compare completed images and profile cost.
* The separate one-path `truth` diagnostic exports actual shifted proposals at film indices 7 modulo 8 into the preceding six slots and a marker, using only the opaque branch's temporary intersection fields. It checks row alignment, disjoint records, the same transformed triangle among all packet faces (exact float vertices, ignored winding, normalized signed zero), the trimmed query in double via plane and edge tests, and the original hardware result. It validates the supplied obstruction, never a nearest owner. Exported identities and traces are discarded.
* Score signed motion and spatial error on the original pair, 120² tile extremes and fixed 240² crops in common display RGB. Also compare untonemapped linear film. [Seven simultaneous limits](DOMAIN_PROTOCOL.md) include crop peak. A common tier is insufficient for matched perceptual quality. Compare against unmodified Cycles seeds 7081/7082, 16+16 GPU paths full and 64+64 CPU paths in crops. Average linear light before display. The half difference estimates noise. This provides an independent physical reference for the project host. For Cycles variants it estimates convergence under the same model. A separate stock replay at 8 and adaptive checks natural variation. No calibrated motion panel or independent integrator verification of Cycles is implied.

### Spatial follow-up

After the sparse SIMD audit, use a cheap address key instead of hoping the queue already places related rays side by side. Group four neighboring linear film positions and separate eight direction octants. Reduce that index modulo available entries. Store a single opaque proposal as one relaxed 32-bit atomic word (10 object bits and 22 global triangle bits). Ignore unencodable IDs. All ones is empty. Collisions and scheduling can change the proposal. A proposal is never itself an answer. Only identical ordinary opaque masks participate. Reapply current instance, triangle and interval semantics every time. Rawslot tests the same organization with a conventional guarded triangle retest.

This branch is tied to the pinned [GPU scheduler](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/integrator/path_trace_work_gpu.cpp). For the opaque path, intersection slot zero is unused and the last slot carries self. The existing reset initializes at most 1,048,576 entries and one capacity word. The following ownership checks apply equally to low, fixed, high and adaptive batches.

* The source tree digest, application binary digest, Blender build ID and exact input packet are checked. The private layout and 32-lane experiments additionally require the reviewed M5 Pro device. The runner constructs only background path tracing jobs. It disables automatic project scripts. It never loads a user scene or persists the overlay.
* [Shadow layout](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/integrator/shadow_state_template.h) allocates object and primitive arrays at the same positive maximum path count as the reset dispatch. Reset checks the path tracing feature, rejects shadow linking and transparent processing, bounds the initialized prefix by the actual state count and writes capacity once. Every access reduces the bin modulo this positive bound. The public packet uses one GPU. Scene, geometry and opacity are immutable during each batch.
* The pinned scheduler enqueues reset before its initial camera batch, then synchronizes that batch before the first shadow iteration. This ordering matters because the [Metal queue](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/device/metal/queue.mm) can encode concurrent integrator dispatches. The cache remains bounded even as active paths thin. Count reset threads and dispatches separately from active shadow work in each profile.
* Opaque self references use slot three. Opaque continuation sets zero recorded hits. The patch explicitly excludes slot zero from the [shadow compactor](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/integrator/state_util.h) in opaque mode. The spatial trace diagnostic carries raw data only in slots one through three **after** reading self and exits before ordinary shading. Production stores none there. Capacity remains read-only. The only writers during lookup publish one complete 32-bit identity atomically. Relaxed access suffices because no geometry or other entry payload is published through that word.

Each reset discards all hints, including on new frames and potentially between sample batches. No cross-frame validity is assumed. When transparent shadows operate, the original all-hit path exclusively owns its intersection slots. This reuse of private internals requires a new layout and scheduling audit on any host change. A production adopter should supply a dedicated bounded array and explicitly price it. This patch runs only on the specified disposable path-tracing jobs.

## Decision and outstanding checks

* **Useful extraction, limited attribution.** The independent headers remove a host dependency and offer two practical binding orders. The second host benefits when several directions already share a launch. Its cumulative gains include imported geometry, welded links, earlier coverage preparation and existing execution changes. The extraction alone is a modest implementation gain in Kitchen. Neither generic shadow caching nor a scalar triple-product identity establishes originality.
* **Insufficiently optimized for the tested Cycles queues.** Single-lane harvest serializes traversal. Leading waves expose fewer usable neighbors. The spatial key recovers more high-count proposals without paying for a dedicated producer query, but lookup and scattered remaining rays consume most of the apparent saving. A single active fallback lane can keep a whole wave in traversal. We have no direct wave occupancy, memory traffic or cache-hit counters to apportion that loss. The full timings cannot establish fundamental uneconomy.
* **Next test.** Integrate where an upstream consumer naturally owns many directions per physical domain. Expose opaque face links or host-owned convex patches directly at the hit, bind one small mask while geometry is resident and consume surviving support before forming the next batch. Compare prior-hit retests and tuned hardware scheduling on the identical endpoint rule. Measure whether any full groups or costly shaders disappear. Charge building links, validity through edits, opacity restrictions and failed binds. Avoid imposing a second hierarchy or a full-frame queue sort on sparse path tracing.
* **Open.** Cycles has no integrated welded aperture, early-domain sampling or ordered transport from these headers. Its adapter depends on private layouts. A production integration needs explicit host storage, synchronization, support bounds, feature negotiation and versioned build hooks. The exact adaptive suppression count, newly entering geometry beyond the tested reset contract, transparent acceleration, secondary material ownership, calibrated moving perceptual equivalence, independent verification of the reference model and performance on another GPU architecture remain unverified. Keep ordinary traversal available. See the [portable checks](../../sdk/CONTACT.md#portability-evidence). Novelty and independent adoption value remain inconclusive.

## Reproduce and inspect

Use [public setup](EXTERNAL_RAY.md#reproduction) on the matching Apple M5 Pro with the public Grey and Kitchen assets, Python 3.12, NumPy, Pillow and Xcode command-line tools. Install Blender separately from [4.5.2](https://download.blender.org/release/Blender4.5/) and set `BLENDER` to its absolute arm64 executable path. The private scheduler experiment checks build `ab25eae04993`, executable SHA-256 `ca92bd00ea0a724b77c4009dcc90272ca6e23a12a8db9828668a105ab309bffc` and installed kernel tree fingerprint `ca63f31e8ed9d4285278d199df69301f91246f177bef6a0df9c28cdee85a9fd8`. Review the array contracts, synchronization and SIMD assumptions before porting the overlay. The [standalone headers](../../sdk/CONTACT.md) have no such host dependencies.

From `world/strategy`, set `results` to an empty writable directory. Use an idle machine. The optional plate contains two original native crops, in order, at one display code per source channel. To inspect supplied tables without rendering, run `python3 -B contact_review.py`.

```sh
for s in first second
do
  python3 -B component.py "$s" --table "$results/component_$s.csv"
  python3 -B cycles_adopt.py all "$s" --table "$results/cycles_$s.csv" \
    --component-table "$results/component_$s.csv" --plate "$results"
done
python3 -B cycles_adopt.py repeat second --table "$results/cycles_second.csv" \
  --levels adaptive --kinds shift stock
python3 -B contact_review.py "$results"
```

* [component.py](component.py) compiles the [previous consumer](native_host.py) without editing it and substitutes the standalone operations in a disposable shader. H is ordinary, N prior 36, I the previous fixed prefix, E extraction, F fixed slots and U fixed plus unroll. Keep the older U azimuth experiment separate. Distinct RGB pairs are regenerated and checked by hash against the same references during `images`. The native build, import lifetime, copy, resource and timing definitions follow [the earlier accounting](NATIVE_HOST.md#repeat).
* [cycles_adopt.py](cycles_adopt.py) can run `check`, `warm`, `time`, `images`, `audit`, `truth`, `spatialtruth` and Grey `cutout` separately. Keep the same source and table. The normal `all` route manages disposable caches automatically. For split sessions only, an enclosing disposable directory may supply `ASPECT_DISPOSABLE_CYCLES_CACHE` for application pipeline binaries until the session ends. Never use an existing user cache. The operating system may manage its own driver cache. No prior raw image, log or private scene is required.
* [cycles_patch.py](cycles_patch.py) creates each overlay from the installed kernel directory inside scratch. [Lane and group](cycles_contact.metal), [contracted and ordinary](cycles_extra.metal) and [spatial](cycles_spatial.metal) sources are local. A process-local `_cycles.init` selects the copied tree, including an unchanged stock copy. The runner uses background factory settings, private configuration paths, debug source checks and a final installed-source fingerprint check. It never edits the installed app. Full capture EXRs, intermediate arrays, compiler trees and logs expire. [cycles_truth.py](cycles_truth.py) performs the independent check.
* Blender remains upstream software under its [own terms](https://www.blender.org/about/license/). The pinned [Cycles source](https://github.com/blender/blender/tree/v4.5.2/intern/cycles/kernel) contains Apache-2.0 files with Blender Foundation notices, including the patch anchors. Preserve those notices and upstream license requirements. Do not distribute the modified tree, binaries, private API adapter, benchmark assets or resulting media as standalone SDK source. See [project provenance](../../sdk/PROVENANCE.md). This local experiment provides no upstream endorsement, redistribution grant, ownership clearance or patent opinion.
