# Paired dielectric transfer in World hard rays

Can one map serve a continuum of origins and directions through a curved wall? Test the positive transmitted term on the [Khronos Vase](GLASS_PATH.md). Compare against the same eight-event estimator with ordered hardware traversal and its usual ceiling. Give hardware the same homogeneous material shortcut. Separately measure an aggressive conventional control using mixed opacity and native closest contacts with unspecified ties. Keep the Godot comparison separate. Its opaque vessel cannot price this operation.

## What is shared

For an entrance triangle A and an opposed exit B of the same clear draw, every connecting segment lies in the convex hull of their six vertices. The [compiler](../engine/glass_family.h) looks for separating axes against other triangles. Each accepted plane must separate both relative interiors. Shared rims may touch. Other moving objects are treated as solid throughout independent axis ranges of permitted translations. A CPU check disables the maps outside those ranges. No camera, lamp or illumination sample enters compilation.

On an admitted crossing, let p be the varying entry and w the Snell direction from the interpolated normal. The [chart](../engine/glass_family.metal) maps the family to exit points

    q = p + w dot(nB, b0 - p) / dot(nB, w)

and evaluates a second smooth normal with the two affine barycentric coordinates at q. With tint C and unpolarized Fresnel fractions F and G, the contribution before incoming weight is

    C (1-F) / index² · local(q) + C² (1-F) (1-G) · radiance_after_exit(q, refracted direction).

The paired term cancels medium conversion and reuses the material without launching an internal traversal or resolving its ownership again. The intermediate term still uses the existing local lighting. Total internal reflection preserves the intermediate weight and continues inside. The shader retains geometry-dependent Fresnel, remaining interfaces, direct visibility, primary mirror, branch truncation and event cap. This compiles a continuum of segment owners and a positive transfer law. Each admitted pixel still evaluates its own directions and varying response. There is no integral over a pixel footprint or arbitrary chain of specular paths.

Only aligned, disjoint flat packet index spans are supported. Pair proposals are bounded, intra-draw and require uniform full transmission, no metal, no cutout or textures. Near rims, grazing, short, unsupported and unclassified paths retain ordinary traversal. Geometric separation is an exact argument in real arithmetic for exact points on both faces. Floating separators, raster interpolation, approximate hit locations and subsequent branching need empirical checks. No exact omitted-contact or perceptual guarantee follows. See the [base path](GLASS_PATH.md) for the remaining physical limitations.

[Beam tracing](https://publications.ri.cmu.edu/beam-tracing-polygonal-objects) already groups polygonal specular paths. [Shaft culling](https://www.realtimerendering.com/erich/ShaftCulling.pdf) already exploits shared visibility volumes. [Manifold exploration](https://rgl.s3.eu-central-1.amazonaws.com/media/papers/Jakob2012Manifold_1.pdf) treats families of specular paths in a different estimator. The candidate here is the combination of bounded face maps, dynamic invalidation, paired material response and ordinary hardware continuation. Originality and portability remain unverified.

## Positive terminal response

A distinct operation prices an entire outgoing cone directly at the current ambient radiance. For each exit B choose an axis n along its geometric normal. Each possible blocker T may use its own separating direction m. Require

    max dot(m,T) ≤ min dot(m,B) + 1 μm
    dot(m,w) > 0.05

for every transmitted direction w in the common cone. At the ordinary 0.2 mm near endpoint the projection has advanced at least 10 μm. This exceeds the separation allowance and a 2 μm landing reconstruction tolerance. It only increases thereafter. A finite set of tilted supports and an object hierarchy prove the inequalities where possible. Translation boxes expand every independent blocker. Store one limiting cosine per exit. Guard position and cone membership in the shader. A qualifying direction pulls the current environment through the entire accumulated transmission weight. It creates no terminal traversal. Exit lighting and refraction direction still vary per sample. Unknown cases use hardware. This reduction relies on World's direction-independent environment and unchanged flat geometry.

## Reproduction

With [World prerequisites](../benchmark/README.md), run from the repository root

```sh
python3 -B world/strategy/collective_glass.py --plate /tmp/paired-glass.jpg
```

Omit the plate to discard all images. Use `--actions check time split count physical` to select stages. The default repeats whole and split measurements three times. Every configuration uses `--hard-rays --glass-interfaces 8` on the same public packet. Use `--ceiling-landings` except for explicit exhaustive `--ordered-landings` or aggressive `--hardware-landings`. Use `--camera-owner` if the owner pass is not already enabled. The material control `--glass-plain` bypasses constant textures and zero diffuse response. Both `--glass-family 1` and `--glass-family 4` imply it. The second layout adds `--glass-packed` to transpose four affine tests. Add `--glass-escape` independently or jointly. The translation range comes from the supplied animation, without requiring its order. `--glass-invalidate` forces an out-of-domain fallback for timing. `--glass-count` replays admitted segments using the selected hardware policy, separately from timing. `--glass-only` suppresses non-transmitting resolve draws after unchanged ownership and ray preparation. It is an incomplete image diagnostic.

## Work removed and construction charged

M5 Pro, macOS 26.4, AC. Native 3840 × 2160, engine fingerprint `619f6ca7d87888b8`, packet `62d3c082a3618f18`. Across all 64 changing frames the ordinary chart replay encounters 203.18 million forward branch segments. This denominator excludes mirrors, shadow rays, camera ownership and donors. There are 80.60 million transmitted entrances. Nearest proposals are ranked geometrically, limited to sixteen and filtered before retaining one or four. The complete ordinary fallback remains in the same shader.

| Compiled domains | Construction ms | Extra table MB | Entrance traversals replaced | Paired transmissions continued | Terminal queries replaced |
|---|---:|---:|---:|---:|---:|
| One exit | 82.0 | .449 | 13.84 M | 12.48 M | 0 |
| Four | 102.7 | .449 | 28.09 M | 24.25 M | 0 |
| Four transposed | 103.5 | 1.797 | 28.09 M | 24.25 M | 0 |
| Cone | 11.4 | .477 | 0 | 0 | 11.37 M |
| Four and cone | 114.2 | .477 | 28.09 M | 24.25 M | 11.37 M |

The four-exit maps span 2,249 of 3,200 glass faces with 8,810 links. Admission ranges from 33.8% to 36.5% of entrances. The combined route removes 19.4% of forward branch traversals. The 668 cone faces serve a positive terminal directly. Continuation counts measure use of the paired expression, without asserting every destination contributes nonzero display light. No count includes untimed verification calls.

The first direct search cost 262–264 ms on two pilot starts. A median hierarchy now serves both proposal and separation. The four-exit audit built the same number of links in 103–109 ms. These are process-local setup observations, with changed source and no exact link-identity test. No preparation speedup multiplies a frame ratio. Membership checks run every update. Translation beyond the compiled envelope disables the whole plan. Geometry or material topology edits need reclassification. In the worst case overlapping bounds still approach quadratic work, and foreign-object tests visit each object's root. Reject large dynamic envelopes or shorten the plan lifetime when this kills coverage.

The same-segment ceiling and exhaustive replays each found zero owner disagreements on 28,091,227 scalar substitutions and zero false escapes on 11,366,101 combined terminal substitutions. Largest same-owner position / normal vector differences were 1.68e−8 m / 4.31e−7. Transposed ceiling alone reached 2.24e−8 m / 1.31e−6 with zero sampled owner disagreement. This instrumentation changes code generation. Both ordinary and paired central plate and internal reflection fixtures returned their expected RGB. These samples cannot certify true physical ownership, boundary cases, or downstream equality.

## Complete cost

Each whole result pools three alternating serial 64-frame runs, from first update through final completion, including dynamic checks and waits. FPS uses the same total interval. Startup, structural compilation, captures and presentation are separate. Tails are the largest per-run p95 and p99 by upper rank. Glass-only and full resolve are independent forced-wait GPU commands averaged across three runs of poses 1–63 after the first completion. Glass-only includes all shading of visible transmitting primary draws, including reflected, transmitted, fallback and local work, with actual scene occluders and donors. It isolates the complete optical consumer. It cannot price a single skipped traversal.

| Ordered ceiling | Whole ms (FPS) | Run range ms | p95 / p99 ms | Whole GPU ms | Glass-only / full resolve ms |
|---|---:|---:|---:|---:|---:|
| Prior eight events | 7.626 (131.1) | 7.477–7.741 | 9.05 / 33.83 | 7.303 | 6.546 / 6.919 |
| Uniform material | 7.681 (130.2) | 7.556–7.842 | 8.76 / 30.61 | 7.362 | 6.704 / 7.043 |
| One exit | 7.980 (125.3) | 7.672–8.496 | 9.32 / 38.14 | 7.646 | 6.794 / 6.997 |
| Four | 8.007 (124.9) | 7.767–8.480 | 9.64 / 30.22 | 7.648 | 6.877 / 7.083 |
| Transposed four | 8.370 (119.5) | 8.215–8.515 | 9.27 / 42.49 | 8.036 | 7.103 / 7.293 |
| Four, forced fallback | 8.195 (122.0) | 7.937–8.447 | 9.60 / 31.24 | 7.860 | 7.037 / 7.289 |
| Cone alone | 7.564 (132.2) | 7.431–7.691 | 8.72 / 36.86 | 7.237 | 6.520 / 6.817 |
| Four and cone | 8.240 (121.4) | 7.977–8.418 | 9.72 / 39.76 | 7.905 | 7.184 / 7.264 |

Dynamic CPU update averaged .006–.009 ms. Separate GPU preparation, return and owner coverage took about .06–.07, .10–.11 and .09–.10 ms. Map-labelled preparation in the legacy CSV updates acceleration structures. No shadow map is rendered. First completion ranged from 110 to 1,248 ms, including loading, compiler cache effects and structural discovery. Sampled Metal allocation / peak process RSS in MB were 131.4 / 56.1 for prior, 131.8 / 60.3 for four and 133.2 / 60.7 for transposed. These can overlap. Input-to-display latency is missing.

Four recovers .188 ms relative to carrying the same disabled map. Its shaders, tests and hardware fallback still cost .381 ms more than prior in the full frame. Combined loses .614 ms and adds setup. Cone alone is within run spread of prior (1.008× whole and 1.004× glass-only). Rebuilding once per 64 / 1,000 / 10,000 frames adds 1.60 / .103 / .010 ms for four, 1.78 / .114 / .011 for combined and .18 / .011 / .001 for cone. Charge normal startup separately when relaunching. At 64 frames even the cone's small raw lead disappears. The apparent crossover near 186 frames assumes an unestablished stable difference.

Historical eight events ran 7.737 ms (129 FPS) on AC. Reuse the [Godot 4.7.2 Forward+ Fast control](GLASS_PATH.md) on the same Mac and native packet at 2.770 ms (361 FPS). Godot finishes 2.73× faster than ordered cone and 2.97× faster than combined under different host and drain conditions. It draws opaque glass, so neither ratio compares equal transport. No established external matched dielectric renderer has been measured here.

## Stronger conventional execution changes the answer

A separate alternating batch uses native closest accepted hardware hits, mixed opaque descriptors and the same eight-event optical model. Keep its results separate because visibility changes. The first batch's uniform native row was 5.576 ms (179.3 FPS). The second batch pairs all configurations under this policy.

| Mixed native | Whole ms (FPS) | Run range ms | p95 / p99 ms | Whole GPU ms | Glass-only / full resolve ms |
|---|---:|---:|---:|---:|---:|
| Ordinary material | 5.696 (175.6) | 5.597–5.842 | 6.30 / 28.42 | 5.383 | 4.627 / 4.928 |
| Uniform material | 5.520 (181.2) | 5.507–5.535 | 6.20 / 26.17 | 5.195 | 4.470 / 4.678 |
| Four | 6.049 (165.3) | 5.898–6.191 | 6.84 / 32.55 | 5.732 | 4.895 / 5.132 |
| Cone | 5.789 (172.7) | 5.687–5.911 | 6.43 / 34.75 | 5.453 | 4.663 / 5.003 |
| Four and cone | 6.362 (157.2) | 6.307–6.414 | 6.93 / 33.00 | 6.027 | 5.323 / 5.624 |

The uniform shortcut is a conventional 1.032× frame and 1.035× glass improvement here. The ordered batch did not reproduce that benefit. Fast native is 1.38× as fast as prior ordered and takes 1.99× as long as opaque Godot. It fails repeatability. Two launches of the same binary and flags changed 999, 1,065, 1,097 and 1,289 pixels on poses 0, 1, 31 and 32, peaking at 138 codes. Mixed combined replay found **1,111 owner disagreements** among 28,085,235 mapped contacts and no false escapes among 11,363,543. Their physical ownership is unresolved. Treat the variants as different visibility approximations with unstable outputs. Do not assign all errors to ties. Investigate native opacity, rejected candidates, distance ordering and endpoint behavior independently.

## Physical and temporal checks

Two independent eight-path Cycles 4.5 draws averaged in linear light, native packet basis. Values are spatial / signed-change display RGB RMS. Split is half the discrepancy of the independent reference draws. No row establishes convergence or blind perceptual equivalence.

| Renderer | 0 → 1 | 31 → 32 |
|---|---:|---:|
| Ordered prior, plain, forced fallback, cone and exhaustive | 6.165 / 4.863 | 6.045 / 6.032 |
| Ordered one, four, packed, combined | 6.165 / 4.863 | 6.045 / 6.032 |
| Mixed uniform, first capture | 6.173 / 4.882 | 6.055 / 6.052 |
| Mixed combined | 6.171 / 4.877 | 6.054 / 6.050 |
| Godot opaque, reused | 32.33 / 8.89 | missing |
| Reference split | 2.006 / 1.832 | 1.890 / 2.427 |

The first row matched RGB on these four stores. Worst ordered 120-pixel tile change error still reaches 32.19 / 32.82 on the two pairs, against split 9.44 / 13.27. Scalar four and combined change 50 and 54 pixels across the respective pairs, peaking at 4 and 85 codes. Packed mapping introduces a further 121-code loss at (2008,1944) in pose 0. Mixed uniform in the first capture replaces ordered (107,116,115) with black at (1875,2097) in pose 32 versus Cycles (115,123,128). Its reference draws agree to one code on red and blue. That native sample may vary on replay.

**Why a matching owner still goes black.** Run `python3 -B world/strategy/glass_trace.py` to insert an event trace in disposable source. Rows log mapped, internal reflection, inside, hit, transmission, chart ID, start, direction, landing, shading normal, weight and accumulated RGB. At (1778,2067) in pose 31 both trace outputs reproduce production. The first and only mapped internal crossing differs by about 0.8 nm and 6e−8 in normal. The next event internally reflects. Subsequent direction and contact differences grow through repeated bends and reflections. Before the eighth event the positions differ by about 1.7 mm. Hardware exits into the environment for (76,85,73). The perturbed path reflects again and exhausts its cap, yielding black. Both follow glass throughout. Cycles gives (91,99,99), with draws (99,108,110) and (80,88,87). This is downstream amplification and truncation, with no evidence for a wrong first material.

## Decision and remaining work

Keep the ordinary ordered estimator. These controls stay experimental in World. The chart is **mathematically inadequate as an end-to-end exact replacement** in its present precision and capped transport. Replay sensitivity around internal reflection and the cap before accepting any approximation. Reverting only the first internally reflecting chart to ordinary traversal could repair this sentinel. It cannot certify later paths. Trace the packed outlier, repeat across long motion and check ordinary playback, concentrated converged references, rough interfaces, thin and nested walls, motion outside the compiled range and independently moving occluders.

Execution is **insufficiently optimized** for promotion. The four-map operation costs more even with setup excluded. Transposing four independent tests uses four times the table space and regresses both glass and frame. Forced invalidation isolates the cost of carrying the fallback path. Lookup and fallback in one shader can retain both branches and long-lived state, but occupancy and divergence were not measured. A useful next test would separate eligible continuation from ordinary traversal in an existing compacted transport queue, with full charge for queue traffic, sorting, uncertainty and replay. Avoid adding a queue solely for this case without a cost bound.

Cone economics remain **inconclusive**. It is simpler, independently usable for constant-environment escape in rigid closed scenes, and survives the ordered sampled checks. Its lead is small and disappears under native execution. Test reuse across several expensive terminal consumers and broader environments. Neither result proves fundamental uneconomics, general accuracy, originality or a transferable advantage. Keep the mixed native comparator explicit until stable and independently ordered. Repeat on other workloads, architectures and a matched external dielectric implementation. The complete performance–quality frontier, perceptual and simultaneous 3–5× goals remain open.

The reproduction command combines the two measurement batches into one repeatable sweep. Recorded results used the same frozen binary across both batches, shared the physical draws and executed the timing, capture and trace functions separately. The final combined script and chart illustration assembly have not been run end to end together.
