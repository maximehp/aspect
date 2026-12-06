# A second native Metal consumer

> **Historical lamp correction.** The finite Cycles comparisons here used the Blender default receiver-facing disk. World and the independent geometric sphere checks retain their own stated geometry. Treat any sphere-equivalence reading of these scores as withdrawn. See [the branch check](SPHERE_LIGHTS.md) and [the corrected host study](CYCLES_POSITIVE.md).

[Prospective protocol](NATIVE_HOST_PROTOCOL.md) · [Independent CPU reader](VISIBILITY_TRANSFER.md) · [Standalone runner](native_host.py)

## What paid for itself

**Reuse early blockers in the host. Keep the larger positive search optional.** The independent application benefited from the previous visibility compiler in all three public scenes at 64 directions per sphere. Using hits from the first two scheduled directions to refine later visibility improved all three further. The separately searched positive representation also helped Kitchen after compact binding. It did not win the other two. There is no simultaneous 3–5× and higher-accuracy result, no established perceptual equivalence and no independent third-party adoption.

Native 3840 × 2160 on Apple M5 Pro. Mean ms (completed FPS) over two opposite four-state orders through the host-owned texture. The first ratio is cumulative over conventional any-hit. The second isolates this cycle against the previous compiler in the **same application**. See [external anchors below](#independent-comparators-and-current-world) for Godot, Cycles and World. Row links contain exact controls, percentiles, power, setup, transfer, edits and errors.

| Scene | Hardware H | Previous N | Joint A | Merged K | Learn two hits J | Fixed prefix I | H/I | N/I |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| [Grey](native_first.csv) | 133.28 (7.50) | 84.43 (11.84) | 97.75 (10.23) | 91.89 (10.88) | 82.86 (12.07) | 79.45 (12.59) | 1.68× | 1.06× |
| [Town](native_town.csv) | 171.68 (5.82) | 133.92 (7.47) | 149.49 (6.69) | 136.18 (7.34) | 138.92 (7.20) | 130.20 (7.68) | 1.32× | 1.03× |
| [Kitchen](native_second.csv) | 208.94 (4.79) | 141.60 (7.06) | 134.78 (7.42) | 121.71 (8.22) | 121.33 (8.24) | 121.52 (8.23) | 1.72× | 1.17× |

Reordering the same directions is an ordinary optimization available to any renderer. Against the fastest ordinary order and fastest previous order the I ratios are 1.68× and 1.06× in Grey, 1.29× and 1.02× in Town, and 1.68× and 1.17× in Kitchen. The small Town change needs longer repetition. The supplemental two-slot result is particularly relevant to transfer. It works without World's fixed angular table, new seed searches or a temporal cache.

**Kitchen is the useful exception.** In the same aligned order, ordinary U took 203.68 (4.91), previous V 143.73 (6.96), merged joint X 116.03 (8.62), and simple prefix Z 117.19 (8.53). X is 1.76× U and 1.24× V. Its 1% mean edge over Z reverses between orders. X spends 7.76 ms more than V on GPU preparation but recovers 35.49 ms in the consuming dispatch. X and Z differ in discovery, binding and memory. This does **not** isolate a benefit from positive answers alone. With A discovery still paid, serving only additional dark answers took 130.19 (7.68), only additional positives 144.20 (6.93), both 134.78 (7.42). A matched merged dark-only control and fresh X comparison remain necessary.

### What the host bought

Million sites, two complete moving frames. Net figures count ordinary fallback queries removed beyond N. The A clear column counts its additional positive decisions including those using old evidence. Identity counts include misses on queries that keep possible hit information. Opaque fallback, ownership lookup, binding and material response are charged above.

| Scene | N fallback | A net | K net | J net | I net | A clear | Identity opportunities J → I |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey | 599.58 | 79.74 | 79.51 | 83.66 | 68.42 | 14.66 | 383.41 → 17.21 |
| Town | 1136.58 | 89.38 | 89.36 | 32.54 | 28.54 | 60.61 | 433.87 → 34.14 |
| Kitchen | 840.72 | 239.12 | 237.60 | 243.24 | 197.34 | 14.40 | 224.12 → 21.64 |

The simple prefix I restricts identity handling and keeps an immutable predicate in its long loop. Discovery changes too, so timing cannot isolate register cost. K folds multiple predicates into that same small representation. Relative to A it lowers evaluation from 78.66 to 72.86 ms in Grey, 140.27 to 126.99 in Town, and 112.34 to 98.30 in Kitchen. Dedicated optimization recovers real time. Larger arithmetic reductions alone predict neither the winner nor deployment value.

### Construction, edits and delivery

Structural CPU construction, combined GPU preparation, consuming dispatch and short-sample complete p95 are milliseconds. Allocation is sampled Metal MB. Last columns give projected startup-inclusive service over 64 frames and a separate measured nine-state sequence with abrupt edits, each ms (FPS). Long-life projections, host update, submission, synchronization, split discovery, process memory and tail details are in the tables.

| Scene and path | Import | Prep | Consume | p95 | MB | 64-frame life | Edit run |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey H | 0.00 | 0.00 | 129.39 | 143.78 | 337.07 | 136.00 (7.35) | 132.73 (7.53) |
| Grey N | 285.60 | 9.91 | 72.06 | 89.20 | 371.15 | 91.99 (10.87) | 83.62 (11.96) |
| Grey A | 278.91 | 16.54 | 78.66 | 104.67 | 400.18 | 104.98 (9.53) | 96.08 (10.41) |
| Grey I | 280.84 | 9.91 | 67.01 | 84.95 | 371.72 | 87.06 (11.49) | 78.60 (12.72) |
| Town H | 0.00 | 0.00 | 168.25 | 181.18 | 299.55 | 172.72 (5.79) | 168.46 (5.94) |
| Town N | 51.73 | 3.59 | 127.24 | 143.72 | 317.64 | 135.83 (7.36) | 125.69 (7.96) |
| Town A | 53.69 | 6.80 | 140.27 | 153.86 | 346.67 | 151.40 (6.60) | 139.28 (7.18) |
| Town I | 51.98 | 3.50 | 123.79 | 137.93 | 317.77 | 132.07 (7.57) | 121.26 (8.25) |
| Kitchen H | 0.00 | 0.00 | 204.76 | 217.83 | 589.27 | 211.11 (4.74) | 221.71 (4.51) |
| Kitchen N | 2807.68 | 9.80 | 126.81 | 154.65 | 795.92 | 187.75 (5.33) | 151.71 (6.59) |
| Kitchen A | 2851.22 | 17.24 | 112.34 | 150.01 | 824.95 | 181.59 (5.51) | 136.26 (7.34) |
| Kitchen I | 2837.08 | 10.11 | 106.14 | 137.37 | 801.69 | 168.10 (5.95) | 128.55 (7.78) |

On Kitchen, X copies 193.16 MB into the atlas in 14.13 ms within 2,812 ms structural compilation. It allocates 824.95 MB against Z's 801.69 MB and U's 589.27 MB. Actual translated binding costs about 0.0013 ms on X. The main adoption burden is separate structural construction. X projects to 162.22 (6.16) versus U 205.85 (4.86) over 64 frames. At 3,600 frames those become 116.86 (8.56) and 203.72 (4.91). At measured means, unchanged topology would need roughly 33 frames to recover initial extra cost. At 16 directions, Kitchen N projects to 96.22 (10.39) over 64 frames, losing to H at 60.84 (16.44). Do not force import when lifetimes or sampling demand are low.

Retaining the A proposals rather than rebuilding them (C) was inconsistent. C took 100.13 (9.99), 147.32 (6.79) and 131.98 (7.58). A was slightly faster only in Grey. Forcing structural reconstruction too (B) raised those clocks to 310.04 (3.23), 185.89 (5.38) and 2,242.96 (0.45). Retain structural import across valid motion. Do not require a history cache.

### Independent physical and motion checks

Compare the first two native images with independent Blender Cycles 4.5.2 (ab25eae04993), two seeds of 16 full GPU paths and 64 CPU paths in each fixed native 240² crop. Average linear radiance before display. Errors are display RGB codes. Report spatial RMS and signed temporal-difference RMS, then the half-difference of independent seeds as a noise scale. Apply all seven [predeclared ceilings](DOMAIN_PROTOCOL.md), including tile extremes, together. The last three columns give lower-cost 16-direction times (ms and FPS). A shared tier is a screening result.

| Scene | H64 full / change | Split | Crop | Crop change | Crop peak | H16 | N16 | A16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Grey | 7.38 / 9.31 | 1.90 / 2.42 | 8.10 | 11.38 | 147 | 37.41 (26.73) | 31.93 (31.32) | 43.79 (22.83) |
| Town | 6.19 / 7.99 | 1.88 / 1.79 | 6.00 | 7.86 | 148 | 47.28 (21.15) | 40.23 (24.86) | 51.71 (19.34) |
| Kitchen | 12.18 / 12.27 | 8.95 / 8.37 | 4.61 | 6.06 | 128 | 57.57 (17.37) | 49.87 (20.05) | 56.11 (17.82) |

Grey and Town reach the working screen. Kitchen reaches broad only, with substantial reference noise. The host's center sample leaves visible stair steps on the Grey window compared with Cycles box filtering. Town texture filtering also differs. No evidence that this compiler improves physical accuracy. Normal-view motion, reference convergence and both the simultaneous advantage and full equivalent-accuracy frontier remain open.

The two full ordinary-order frame audits found no hardware disagreement in supplied decisions for N, F, A, K, J or I. Across nine uninstrumented states, Grey N/A/I each changed five pixels by one code against H. Town matched. Kitchen A changed one pixel by one code on the radiometric edit (1717,390). Kitchen I and J matched H. In the additional Kitchen ordered check V and Z matched U on nine complete images. X differed by one code at that same site, with zero conflicts across the two full and nine sampled omission audits. The ordered crops each differ from the supplied A plate by at most one code. Merely permuting direction order moves 181 / 119 / 101 early pixels by a single code in the three ordinary hardware replays. The earlier uninstrumented divergence remains relevant.

At each scene, A/J/I separately replayed approximately 1.06–1.09 million records against double geometry. No supplied decision disagreed. Seven Town records per route disagreed in ordinary hardware fallback, five false-open and two false-dark relative to double, including repeats. At pose zero linear pixel 1244605, for instance, double finds two disputed segment hits at .0002307 and .0002353, just beyond the .0002 trim, on separate rays. This is a numerical disagreement. Exact grazing behavior remains open.

**Narrow light is still mostly unresolved.** Count actual illuminated sites on receiver-lamp pairs with one or two surviving sites out of 64, including hemisphere rejection. A supplies 5,969 of 274,333 in Grey, 549 of 414,774 in Town and 3,843 of 852,475 in Kitchen. N supplies 5,957, 549 and 3,740. Retaining hardware fallback preserves sampled contributions. Nothing here bounds missing subpixel openings between samples.

**Edits exercised retained support.** On camera cut all A positive seed reuse vanished. The displaced group disappeared from sampled pixels in each scene. On restoration, A retained 22,084 / 6,284 / 20,189 positive proposals in Grey / Town / Kitchen. Current hardware found 117,733 / 1,301,508 / 4,020 newly blocked sample indices with that group nearest. These counts cover the whole sampled edit, without claiming that every transition used retained evidence. Radiometric edits alone produced no change in hardware visibility. No sampled motion audit found a conflict. A, K, C and B match each other on all nine completed images per scene. This covers the scripted changes only. Topology edits and arbitrary support evolution remain unverified.

For localized independent checks, choose the central recorded narrow-lit pixel by linear index and a newly blocked nonentrant receiver, independent of RGB. Compare 240² A crops around each with Cycles CPU 128+128. Narrow-site crops give spatial / change RMS 0.50 / 0.61, 1.35 / 0.77 and **10.39 / 14.22** respectively. The last crop surrounds Kitchen (2732,735), with split noise 1.62 / 1.46. Entrant crops give 3.91 / 1.90, 7.81 / 1.62 and 4.36 / 4.36. These include surrounding geometry and other lights. They establish localized residual error, without isolating its cause.

## Transfer contract

This is a standalone, locally written Metal application. The [host](native_host.mm) loads public indexed packets, uploads textures, builds per-object opaque acceleration structures, rebuilds the instance structure each frame and rasterizes depth and three half-float targets. The [shader](native_host.metal) independently generates scrambled Hammersley sites in each sphere's solid angle. Multiply intensity divided by πr² by solid angle per site and the directional response. The host evaluates textured diffuse and isotropic GGX with correlated Smith masking, Schlick Fresnel, two-sided smooth normals and minimum roughness .045. It owns the completed RGBA8 texture. No World camera, material implementation, player, emitter quadrature or frame loop. No temporal colour or lower-resolution input. The [direct adaptation](EXTERNAL_PROTOCOL.md) uses two lamps, black environment, opaque substitutions, translations and no normal maps. No indirect, transmission or reflected paths.

Ordinary any-hit uses distance interval [.0002, segment length − .0004], after shifting the origin .0003 along the facing normal. Return open, blocked or unknown on the current segment. Unknown always invokes the same hardware query. Never return a material owner from these binary decisions.

* The adapter supplies object IDs, triangle spans, translations, camera/depth convention, actual launches and finite sources. Vertices use eight floats and indices are uint32. The [frame view](native_host.h) and batch accessors satisfy the real World compiler. The runner imports `domain.h`, extracts visibility from `domain.metal` and its tile and contour helpers, and uses [shared clearance](clearance.metal). Other layouts need conversion or a strided loader. Packed-face access and source extraction are current adoption costs.
* Import the hierarchy and welded polygons once. Refit in mapped storage. In G groups the host assigns 36G + 24(G−1) logical bytes for shift, leaves and internal bounds. The contact adapter additionally stores 16G bytes plus four per draw and assigns 12G per update. The seed pass writes 129,600 records including unknowns (14.52 MB). History reserves two banks. These are payloads, excluding padding, commands and ordinary updates. DRAM transactions are unmeasured.
* Host and producer share device, encoders and buffers on one queue. Charge hazard tracking, writes, reads, submissions and wait through texture completion. Keep buffers alive until then. No serialized page copy or CPU visibility round-trip. Other APIs need an equivalent resource and synchronization path.

### What the producer supplies

| Prefix | Visibility supplied to the same host |
|---|---|
| H | Ordinary opaque any-hit to every admitted site |
| N | Previous method 36. Compile and evaluate projected contours and convex blockers in depth-derived domains |
| F | N plus two fresh seed traversals per unresolved tile-light, capped at 384 visited nodes each |
| P | F with globally eroded prior support and current-frame obstruction retests |
| L | P with the local changed-group check when supported |
| R | L with a 1,536-node cap |
| A | R with tighter descent and one conditional face. Consume both positive and blocked support |
| C | A with fresh seed discovery each frame, keeping the structural import |
| B | C rebuilding even the structural import on every update |
| D, O | Pay A discovery. Deliver only additional blocked or additional positive answers respectively. Both retain the complete N path |
| K | A with one merged four-edge truth table for 36, hints and conditional faces. Decline a new term on overflow |
| J | Supplemental same-reader contact learning from required hardware queries |
| I | Supplemental fixed prefix. Allow contact lookup only in the first two nominal slots, then consume a fixed mask |
| U, V, W, X, Y, Z | H, N, A, K, J, I with a per-pixel permutation of the same site set to align azimuth. This is an ordinary implementation optimization available to both sides |

For unresolved 16×16 tile-light pairs, search from up to two real pixel origins. Bind the first usable positive law, two balls plus up to four separating planes. Test actual displaced origin, emitter extent and individual endpoint where necessary. Conditional clearance excludes one face. Rebind the current polygon before taking any positive answer. An unresolved residual still falls back. Overlap contributes once. Complete darkness skips the lamp. Partial support still constructs directions and shades visible sites.

Global retention erodes both radii and all plane offsets by a padded maximum displacement **at each carry**. Local retention (up to 31 groups) accumulates every changed group since original discovery. On every reuse require **all** those current bounds to miss the complete tile-to-emitter hull, even groups stationary on the latest update. Require actual origin containment and endpoint scope. Recheck exceptions and blocked hints at current positions. Rediscover on failure. Pads are empirical. Topology, active set or opacity changes require a fresh host snapshot. No arbitrary insertion or deletion support.

J and I keep identities of already required opaque queries. An identity points from host instance, geometry and primitive to the original triangle, welded polygon and current translation. Keep the current ray's hardware answer. Propose a restriction for later directions only. Require depth beyond the start trim and before the nearest emitter extent minus endpoint trim, with padding, before darkening. Ties and capacity loss keep fallback. Audits verify each draw lookup and check every mapped polygon against the actual motion group's descendant leaves. Repeated hits can nominate the same polygon.

World also tests learned tile contacts, larger chains, fixed-direction masks and material integrals. The portable test shares structural compilation, clearance and face evaluation. It does not establish transfer of those other mechanisms. J and I use no separate seed search, temporal cache or fixed-direction mask.

## Repeat

Use the [public setup](EXTERNAL_RAY.md#reproduction), Xcode tools, Apple Metal ray hardware and Blender 4.5.2. From `world/strategy` with `results` set to an empty writable directory run

```sh
for scene in first town second
do
  python3 -B native_host.py all "$scene" --table "$results/$scene.csv" --plate "$results/$scene.png"
  python3 -B native_host.py review "$scene" --table "$results/$scene.csv"
done
python3 -B native_order.py "$results/second.csv" "$results/second.png"
python3 -B native_order.py "$results/second.csv" --returns
```

Plates are optional. They show two native crops held one second and a reduced overview. Scratch self-cleans. Use `time`, `audit` and `images` separately with the same table and source, or `smoke first --modes 'H64 A64'`.

* **Clocks.** Two opposite orders. First frame begin through fourth texture completion including gaps and first draw. Percentiles are short screens. No sustained, presentation or input-latency inference. `cameraGPU` includes acceleration update. Preparation and consumption use separate submissions. A split diagnostic adds another submission to separate N from discovery. Do not subtract overlapping waits or infer exact arithmetic costs. `first` includes startup. `assembly` includes additional pipelines and storage. `structure` isolates construction including the two measured mapped copies. `bind` includes forced updates. RSS and sampled Metal MB overlap.
* **Lifetime.** Add variant staging and all measured process time outside the four-frame interval once over 64 or 3,600 frames. Includes teardown. Excludes source build (separately measured), benchmark packet preparation, optional capture and verification. Driver and filesystem cache states vary. Ignore B's generic lifetime fields. B imports once before timing then rebuilds inside each subsequent frame. A continuous forced-rebuild projection would need one construction per frame beyond this four-frame mix.
* **Power.** Headline pairs sampled AC 100% at endpoints. Power changed during untimed Town validation and returned partway through the first Kitchen order. Repeat all affected Kitchen pairs on AC in the affected subsequence forward and reversed. Preserve superseded order means and endpoints in `mixed_*`. Keep unaffected pairs and edit clocks. Thermal state can differ.
* **Replay.** Grey timing and omission rows retain `preAnalysisFix`. A Python image-report loop reused a crop coordinate. The sole change renamed that aggregate variable. Shader and executable inputs were unchanged. Grey images were regenerated. Tables identify the corrected source.
* **Motion.** Four ordinary states precede a camera translation, moving the largest animated group behind the camera, restoring it, changing tint and powers alone and returning to state zero. `edit_ms` is this separate run. `newLit` and `newBlock` compare admitted pixel/site indices. Only departure and entry isolate object motion. `enteredBlock` requires a formerly open site with the chosen object now nearest. This includes changed receivers.
* **Support.** `allSites` instruments every nominal omission on states 0–1. Other counts use one hashed pixel per 128-pixel block across nine states. Sum fallback and support buckets 1–6 for admitted count. Old evidence denotes participation. K mixes blocked attribution, so use net fallback. `reuseOpen` and `reuseBlock` count retained seeds, including unused ones. `rejected` includes missing prior information. `lookupRays` counts queries retaining identity, `contacts` their blocked subset, `wholeDark` closures and `edgeAdds` additions. For J and I subtract `lostBase` from `extraDark`.
* **Double check.** Use [independent triangle traversal](visibility_consumer.cpp) and [segment replay](native_truth.cpp). Add uploaded float vertices and shifts in double. Recompute trimmed rays. For ordinary-order early disputes also test rounded translated vertices. Double rows 0–6 follow support buckets, 7 thin positives, 8 entrants, 9 pooled. Count records, including oversampled and repeated sites. Overlap means at least two triangles. `supportWrong` covers supplied answers only. Other disagreements include fallback. Neither numerical implementation proves exact grazing ownership.
* **Ordered follow-up.** After timing identified X and Z, extend them and same-order U/V through nine Kitchen images. Recheck V/X/Z omissions on both complete early frames and the nine-state sample. This extra audit uses independent double replay only on early disputes. The optional plate argument checks ordered pixels against its compiled crops.

### Reliability finding

An early production shader skipped fully dark lamps by continuing the outer lamp loop. On unchanged Grey pose zero three uninstrumented repeats changed hundreds of pixels, including very large channel differences. F changed 885–1,532 pixels (peak 209–225 codes), A 585–904 (205–228) and C 441–1,017 (218–254) against stable ordinary hardware. N remained stable. A separately instrumented replay appeared exact. Disabling sample-loop unrolling alone did not fix the symptom. Assigning zero iterations to dark lamps and preserving the outer control flow removed it in a short repeat. To investigate the old shape, change both assignments to `count=0` in the lamp admission block to `continue` in a disposable copy. Keep uninstrumented final texture checks. The cause and recurrence risk remain unresolved. No driver attribution.

**Separate return defect.** The corrected code gives a single hash for three unchanged poses on every checked route in Grey and Town. Kitchen gives **two hashes even on plain hardware**, with no optical compiler or history. On H the next two repetitions of state zero each change 732 pixels relative to the first, peaking at two codes at (2401,622), RGB 251/216/208 → 251/215/206. Returning after edits changes the same count and peak on H, A and I. Investigate first-use material texture preparation, raster inputs and hardware results separately. Nothing here identifies a cause. Keep exact repeatability and perceptual acceptance open.

The [independent staged checks](PROGRESS_CHECKS.md#findings-on-the-public-stage) reproduce the Kitchen return defect. The aligned Z route also varies in its contact and fallback counts across builds. Its sampled omissions still matched hardware.

## Independent comparators and current World

All following entries are native 3840 × 2160 mean ms (completed FPS) on Apple M5 Pro AC. Use the four-state prefix from this cycle's paired World runs. Reuse the [established applications](EXTERNAL_RAY.md) on the corresponding public inputs rather than rerunning them. Godot failed these finite-source screens. Its 4.7.2 Forward+ fast point result has a different visibility model, lighting and frame endpoint. Cycles 4.5.2 MetalRT with eight paths per camera pixel uses finite sources, its own camera filter, adaptive light selection, materials and numerical offsets. Its endpoint is completed linear film before ordinary display conversion. Neither supplies a matched independent implementation of these predicates.

| Scene | Godot point | Cycles 8 | World ordinary S64 | World previous N64 | World F64 | World P64 |
|---|---:|---:|---:|---:|---:|---:|
| [Grey](progress_first.csv) | 9.43 (106.08) | 832.47 (1.20) | 213.81 (4.68) | 115.26 (8.68) | 117.45 (8.51) | 118.82 (8.42) |
| [Town](progress_town.csv) | 8.31 (120.35) | 703.14 (1.42) | 176.50 (5.67) | 127.23 (7.86) | 130.02 (7.69) | 132.70 (7.54) |
| [Kitchen](progress_second.csv) | 10.23 (97.78) | 960.02 (1.04) | 276.19 (3.62) | 192.48 (5.20) | 157.76 (6.34) | 157.59 (6.35) |

Those letters refer to the World experiments only. The host places a different direction set at each pixel, uses independent projection and material arithmetic, admits by the facing smooth normal, and lacks World's additional geometric-plane rejection. Frame layout, texture handling, launch reconstruction and submission differ. Check each host against its own ordinary and previous paths. There was no previous standalone GPU host. The earlier CPU verification reader cannot time this operation.

## Scope of transfer

The transferable evidence is an actual second consumer using the same compiled geometric structure with unrelated directions and material evaluation. It gives an adopter opaque support, independently useful contact identities and a fallback contract. It still depends on a specific indexed geometry layout, the signed-mask implementation, depth-derived tile construction, translation groups, Metal and same-device synchronization. A stable independent ABI, an established external adopter, a second GPU family and a matched third-party ray-kernel comparison are missing.

Blocker coherence, separating planes, interval bounds, polygon welding and truth tables have familiar precedents. A candidate contribution is the combination of an import-time source-to-physical-face map with cheap conservative rebinding to a finite emitter in the consumer's own direction loop. Measure against optimized ordinary blocker caching, convex occluder proxies and native query reordering before claiming originality. The extra I discovery opportunities are bounded by two nominal positions per unresolved receiver-light. Per-sample predicates and residual traversal still scale with admitted directions. A can visit up to 1,536 nodes twice per unresolved tile-light, including failed searches, then repeats some origin and endpoint work across many readers. Its delivery footprint scales with tile-light count even when no seed helps. The present positive path is insufficiently optimized. Its standalone advantage is inconclusive. No unavoidable economic lower bound follows.

Keep import and visibility adoption optional. A host with an existing acceleration structure may not want a second hierarchy. Test direct mapping from its acceleration geometry to conservative blocker laws, retain its own opacity and ordered traversal, and charge conversion, topology changes, motion and residuals. Consider a blocked-only link map without a second full atlas if the map's incremental gains survive. Keep the positive path experimental until demand can amortize discovery and make its consumption materially cheaper.
