# Direct spherical apertures in World hard rays

[Kernel](../engine/aperture.metal) · [Consumer](../engine/finite.metal) · [Reproduction](collective_light.py) · [Previous finite lights](FINITE.md)

Which receivers can integrate a whole finite source without choosing any ray directions? This experiment admits a wholly clear cap, a wholly blocked cap and one partially visible cap cut by an opaque triangle edge. Ordinary hardware segments handle unsupported cases. The same response runs at actual secondary hits and receiver-return donors. Keep this opt-in until coverage, accuracy and total benefit transfer beyond one packet.

## Discovery before ray generation

For each light centre C, radius r, biased receiver O and point C+q on the source, every blocking point has the form

    X = (1-u)(C+q) + u O,     |q| <= r,    0 <= u <= 1.

Then C+u(O-C) lies in the triangle box expanded by r in all three axes. Project this expanded box into six angular faces. Append its triangle to every touched bin. The lists never store sampled visibility. All possible blockers of O must appear in the single bin for O-C. This holds for changing receiver positions, including hidden surfaces. No tessellation of the source or receiver domain is needed.

World rebuilds the lists and translated triangle records on the GPU each frame. Structural setup compiles the fixed list layout, cone rule and material code. Cost scales with triangle-light pairs plus total projected footprint. A nearby triangle can touch all bins. Overflow always declines the shortcut. Lower angular resolution changes admission and fallback, never grants a clearance on its own.

At O, reject candidate triangles whose plane leaves O and the sphere strictly on the same side, or whose oriented edge planes exclude the sphere. To count any coverage, require an opaque blocker plane strictly between O and the entire sphere with margin for both endpoint biases. Three inward edge tests then certify total coverage. Two certify that only one remaining plane can clip the source. Decline overlapping unresolved clips, uncertain geometry and relevant alpha masks. For binary occultation this tests the union once. No first-owner identity is inferred for transport through the blocker. Numerical pads are empirical and the direct segment model still treats glass as opaque.

## Positive integral and its limitations

At the unshifted shading point P set d=|C-P|, k=(C-P)/d, s=r/d and c=√(1−s²). The cap k·w≥c has vector moment ∫w dΩ=πs²k. For a visible halfspace n·w≥0, let a=n·k, b=√(1−a²), y=√(s²−a²), h=atan2(y,−ac). If |a|<s, integrating half of w×dw along the circular rim and closing great circle yields

    M = h s² k − c y (n−ak)/b² + atan2(y,c) n.

Outside this range use the full cap or zero. The kernel evaluates a short series for the small transverse difference to avoid cancellation. With both receiver horizons clear, N·M is the continuous projected aperture. For constant BRDF f and source radiant intensity I, outgoing radiance is I f (N·M)/(πr²). The result varies with receiving position and blocker motion. There is no ray loop in an admitted family.

World approximates its smooth GGX and Fresnel factors once in the normalized moment direction. It also translates the clip plane through P, parallel to its orientation at O. This can shift the near-endpoint visibility boundary. For a near hit at distance t the true sign uses n·w − n·(O−P)/t. Since t ≥ d−r, a translation disagreement lies inside |n·w| ≤ ε = |n·(O−P)|/(d−r). Intersecting this band with the admitted small cap bounds the change in projected moment by 4 ε asin(s/√(1−ε²)) steradians before normalization. At fixed n·w the admissible azimuth spans less than π and its chord is at most 2s. Integrate that maximum span over the band's width 2 ε. This bounds the translation term in exact arithmetic only. Small positive projected moments below 1e−6 after normalization by πs² are dropped. Admission requires roughness⁴ ≥ 0.12, 10⁻⁸ < s² < 0.016, N·V > 0.08, exterior clearance and full hemisphere support. These restrictions are heuristics. A sharp residual or significant grazing variation can remain. Abrupt changes in admission can reveal the difference from finite fallback quadrature. No display or downstream error bound follows.

`--emitter-aperture` enables the integral. `--emitter-classify` additionally retains the original per-direction material and exact biased endpoint tests against the admitted plane. This isolates classification from the moment and BRDF approximations. `--beam-audit` on the integral executes every original segment and counts classification disagreements separately from clip-plane translation. `--emitter-opaque` specializes the native any-hit intersector and rejects any packet with cutout materials. Both controls and candidates use the precompiled unit cone spiral, moving near endpoint and ordinary ray fallback. The earlier general and single-blocker implementations remain available.

## Reproduce

Use the dependencies and developed Truck Town packet from [moving spherical lights](FINITE.md). From the checkout root run

```sh
python3 -B world/strategy/collective_light.py fixture audit connected scatter timing images details replay capacity
```

For a normal-exposure plate add `--plate /absolute/path.jpg` with `details`. The runner disposes of builds, receipts and captures. Replay instruments a disposable source copy after the production tests. It records the first receiver evaluated for light zero at each selected native pixel, including position, normals, view and material parameters. A separate GPU command replays both lights on these records using the same acceleration structure, candidate buffer and response. The top-left 16² block in every 32² native region retains local coherence. Empty records write zero. This measures operation service with buffer loads and output stores on a subset. The prepared replay excludes discovery. A second command also rebuilds the complete candidate table inside its timer. Both omit capture, other receivers, common acceleration setup and display. Never extrapolate it to a full frame.

## Prior art and transfer

Angular binning, conservative extrusion, irradiance vector boundary integration and directional approximations to glossy response are established ideas. Compare [Heitz et al. on polygonal lights](https://eheitzresearch.wordpress.com/415-2/) and [Heitz and Hill on line, sphere and disk lights](https://eheitzresearch.wordpress.com/757-2/). Their transformed-cosine work is relevant to glossy integration. A complete comparison must also charge visibility discovery. The candidate contribution is their combination as a bounded proof and positive integral in ordinary hardware-ray shading, with a common representation for hidden readers. Inputs are triangle geometry, current translations and opacity class, source sphere and intensity, and material response at an arbitrary receiver. Output is direct radiance. Porting needs GPU atomic append, buffer synchronization and an equivalent first-blocker fallback. Originality, portability and standalone commercial value remain unverified.

## Coverage and independent checks

On the Apple M5 Pro, Truck Town poses 0, 1, 31 and 32 used the previous ordered camera-owner comparison with two moving spherical lights, changing geometry translations, tint and camera. The direct comparison disables return and ambient. Compare Godot Fast point and Cycles separately below. The aperture implementation uses 32² bins per cube face, 48 candidate slots per bin and 48 bytes per translated triangle. It allocates 3,871,344 bytes for this two-light, 30,477-triangle packet. The first implementation used loose projected boxes and 24 slots. The revision additionally tests each of four angular side planes against the actual triangle expanded by a ball, doubles capacity and rejects candidate boxes separated from the entire receiver-to-sphere hull on any Cartesian axis. That last cheap separation matters when large flat triangles would otherwise fail a numerical margin on their own plane.

* Pose zero improved from 1.61% eligible segments removed (214,765 clear, 51 one-edge, no blocked families) to 25.27% (3,368,855 clear, 61 one-edge, 6,332 blocked). Angular overflow fell from 7.35 to 6.29 million receiver-light evaluations.
* Across all four poses the integral replaced 205,103,952 of 824,864,013 candidate hardware traversals at 16 directions (24.87%). Of these, 204,358,368 were clear, 4,864 one-edge and 740,720 blocked. Every clear or clipped admission produced a positive projected moment. Audit ran all original segments. Zero disagreements against hardware at the biased origin, zero sampled direction sign changes from translating the clipping plane. This finite check cannot establish exact boundary location between samples or floating-point robustness.
* Of 39.07 million attempts after material and horizon checks, 24.07 million overflowed and another 2.19 million failed geometry tests. A receiver-coordinate hash sampled 38,720 attempts. Overflow lists averaged 231 triangles. In the original serial build, 29.7% of the triangles in the retained 48-entry prefixes were wholly past the receiver on the centre axis and 2.5% were within .001 scene units of its plane with the receiver inside the expanded triangle box. For nonoverflow lists (mean 10.9), these figures were 12.0% and 17.6%. The plane proxy includes coplanar neighbors. Neither statistic identifies the actual receiving triangle. Prefix order depends on atomic scheduling, and the categories overlap. With parallel scatter the overflow prefix changed to 21.1% past and 2.7% near-plane. Actual admission counts were unchanged. Depth rejection alone cannot be assumed to solve overflow.
* Independent polar integration over 99 halfspace cuts and cap sizes agreed with the normalized moment expression within 7.9e−8 per component in double precision. A moving single-edge GPU fixture compares against axial integration using exact near hits, the displaced launch and varying Fresnel. Five centre values were 135, 126, 98, 69, 0 display codes on both aperture and reference, versus 135, 127, 92, 68, 0 from the 16-ray spiral. Making the shutter transparent by alpha cutout restored the bright centre. This is an isolated correctness check, with no corresponding Godot sphere fixture.

## Discovery ablation

One early implementation processed the bins of each triangle serially. The following eight-state diagnostics use that scatter, the integral, static opacity and 16 fallback directions. Admission comes from a separate instrumented pose zero. All World measurements here are on AC, macOS 26.4, native 3840 × 2160 serial update through offscreen completion. Include first draw and gaps, exclude earlier setup, capture and presentation. Godot Fast point from the [previous comparison](FINITE.md) took 3.369 ms (297 FPS) on the same hardware on battery. Its point lighting, filtering, materials, synchronization and power state prevent a matched speed ratio. No external interactive engine with an equivalent spherical-source contract has been measured here.

| Serial candidates | Pose-zero rays removed | Complete ms (FPS) | Metal MB |
|---|---:|---:|---:|
| Loose 24 | 1.61% | 42.91 (23.3) | 133 |
| Tight 24 | 23.37% | 36.68 (27.3) | 133 |
| Tight 48 | 25.27% | 37.19 (26.9) | 134 |
| Tight 512 | 35.69% | 44.69 (22.4) | 157 |

Tighter tests produced most of the coverage change. A longer flat list alone spent more than it saved. At 512 slots only 462,433 attempts overflowed, yet 5.55 million attempts remained unresolved. This short ablation cannot choose the best cap across hardware or scenes. The runner reconstructs the serial study using one lane in the later linearized loop, so instruction scheduling can differ from the original nested loops.

The first paired 64-state forward and reversed configuration runs used serial tight 48. The previous general 16 route took 39.79 ms (25.1 FPS), opaque 38.67 (25.9), classification alone 36.02 (27.8), and the full integral 34.21 (29.2). The earlier fastest recorded general 16 owner was 37.445 ms (26.7 FPS) on battery. At four directions the new serial route lost, 12.03 (83.1) against 10.95 (91.3). At 64 it gained, 132.71 (7.54) against 166.26 (6.01). Forced-wait preparation grew from .079 to 2.285 ms at 16. This motivated parallelizing bin scatter independently of admission.

## Independent visual comparisons

Cycles 4.5.2 Metal traces the same adapted moving spheres at zero bounce. Values below are display RGB RMS in space / signed frame change. Full pairs average two independent 12-path images. Crops use two 256-path images. Half-split differences indicate noise magnitude. These estimates have no confidence calibration. The moving penumbra crop at (960,1200) was fixed in [the earlier test](FINITE.md). The one-edge column isolates the 40 actual pixel-frame admissions in the densest 240² admission tile at (1920,1680) across poses 0 and 1. Motion there uses the union of those pixel positions across the pair. These are completed images with all other light and material errors still present.

| Route | Full 0–1 | Full 31–32 | Moving penumbra | One-edge sites |
|---|---:|---:|---:|---:|
| Godot Fast point | 14.42 / 9.52 | 13.22 / 15.23 | 43.26 / 34.22 | 19.88 / 17.79 |
| Opaque 4 | 7.90 / 8.99 | 7.17 / 10.12 | 12.85 / 12.80 | 21.61 / 20.58 |
| Aperture 4 | 7.89 / 8.99 | 7.17 / 10.11 | 12.85 / 12.80 | 20.53 / 20.03 |
| Opaque 12 | 6.92 / 8.41 | 6.54 / 9.25 | 6.71 / 9.30 | 20.79 / 19.92 |
| Previous, opaque and classification 16 | 6.90 / 8.54 | 6.46 / 9.14 | 6.78 / 8.49 | 20.33 / 19.51 |
| Aperture 16 | 6.90 / 8.54 | 6.46 / 9.14 | 6.78 / 8.49 | 20.53 / 19.60 |
| Opaque 64 | 6.73 / 8.34 | 6.42 / 9.08 | 5.89 / 7.74 | 20.54 / 19.77 |
| Aperture 64 | 6.73 / 8.34 | 6.42 / 9.08 | 5.89 / 7.74 | 20.50 / 19.75 |
| Half split | 2.82 / 2.20 | 3.01 / 4.32 | .67 / .94 | .65 / unmeasured |

Classification-only, opaque and previous 16 matched all four native RGB stores. Aperture 16 changed individual channels by at most one code, with paired motion differences of .154 and .159 RMS. Aperture 64 changed channels by up to two. At four directions the late pair reached a 30-code difference. Neither whole-image resemblance nor a one-code limit on selected frames proves perceptual equivalence. The aperture result at 16 still misses the worst early 120² motion tile by 45.34 RMS. The actual one-edge sample is tiny, mixed in sign relative to hardware and still substantially wrong. The common penumbra barely changes because complex partial occlusion falls back. Godot point performs better on the selected one-edge sites despite worse aggregate physical agreement.

## Final integrated comparison

Each triangle-light pair now gets 32 cooperating lanes over its projected bins. `--emitter-serial` with aperture runs the same loop with one lane. Keep the 32-lane schedule for the experimental path. In a separate 16-state forced-wait split after the first pose, geometry plus discovery fell from 3.130 to .389 ms (8.04×), while the shading pass stayed near 30 ms. The complete change from serial to parallel is 1.07×. Linearizing the serial loop introduced different indexing costs from the initial nested implementation.

World engine source fingerprint `9f22d5a1e3d990dd`. The independent full-image comparison used `14b0c45546fc3781` before the scatter change. Rechecked all four native stores for both 16-direction modes against the earlier RGB fingerprints. Serial and parallel aperture matched each other, and the new classification control matched opaque. Earlier four- and 64-direction full comparisons have no equivalent four-pose cross-build check.

The table pools two complete passes over 64 dynamic Truck Town states per configuration in reversed configuration order. Percentiles show the range of the two run values. GPU is unsplit mean command service. Previous is the preceding general 16 with owner, the fastest previously reported 16 schedule. Compare within each count first. Opaque forces native any-hit opacity on this all-opaque packet. It retains camera ownership, ordered material hits and the precompiled direction table. This is a tuned in-engine hardware comparison. Godot Fast remains an external point-source control only.

| Direct route | Complete ms (FPS) | p50 ms | p95 ms | p99 ms | GPU ms |
|---|---:|---:|---:|---:|---:|
| Godot point, historical battery | 3.369 (297) | — | 3.35–4.38 | — | — |
| Opaque 4 | 10.81 (92.5) | 10.4–10.7 | 10.9–11.6 | 17.6–18.6 | 10.52 |
| Aperture 4 | 10.48 (95.4) | 10.0–10.2 | 10.8–11.4 | 17.2–20.6 | 10.17 |
| Opaque 12 | 28.21 (35.4) | 27.9–28.2 | 29.3–29.9 | 35.7–35.9 | 27.90 |
| Previous 16 | 38.22 (26.2) | 37.9–38.1 | 40.4–41.3 | 46.7–51.1 | 37.90 |
| Opaque 16 | 37.73 (26.5) | 37.0–38.0 | 40.0–42.0 | 45.8–47.5 | 37.42 |
| Classification 16 | 33.92 (29.5) | 33.8–33.9 | 36.7–37.8 | 42.3–42.8 | 33.59 |
| Serial aperture 16 | 34.58 (28.9) | 33.5–34.3 | 38.2–39.4 | 42.9–43.5 | 34.23 |
| Aperture 16 | 32.19 (31.1) | 30.9–32.1 | 34.9–38.9 | 41.5–43.4 | 31.81 |
| Opaque 64 | 164.10 (6.09) | 163.0–163.3 | 187.7–187.7 | 189.4–192.5 | 163.77 |
| Aperture 64 | 130.26 (7.68) | 130.1–130.2 | 140.3–143.8 | 150.9–152.0 | 129.91 |

Relative to tuned opaque, classification 16 gains 1.11× at the observed identical stores. Integrating instead gains another 1.05× on that route with changed optical evaluation. Total aperture gains versus opaque are 1.03×, 1.17× and 1.26× at four, 16 and 64 directions. Godot point completes 9.56× faster than aperture 16 under incompatible optics and power. Even the ordinary 12-ray route completes 1.14× faster than aperture 16. It has lower early full temporal error and lower early penumbra spatial error, but worse penumbra motion and worse late full errors. No matched frontier dominance follows.

Peak sampled Metal allocation rose from 130.1 to 134.1 MB. Process RSS was about 56 MB on both and may overlap Metal. CPU pose update averaged .011–.017 ms. Internal startup through first completion varied with compiler caches, from 99 to 1,438 ms across the sweep, 125–127 ms for opaque 16 and 116–126 for aperture 16. Offscreen timings omit input and presentation latency.

With authored ambient restored, four sampled indirect receiver directions, donor sky and four emitter directions, one eight-state trial took 36.50 ms (27.4 FPS) opaque and 36.56 (27.4) aperture. Early completed images changed by .25 / .31 spatial / motion RMS, peak two codes. This is a tie within the limited evidence. Godot point and the direct-only references cannot score this connected configuration.

## Isolated operation and failure investigation

Across poses 1–16 the replay addressed 2,088,960 native slots per pose, averaging 1,773,450 populated. These are coherent selected blocks at native pixel spacing. The second replay command pays the full two-lamp rebuild even on this subset. Both reuse the already current hardware acceleration structure. GPU service in milliseconds is measured separately from whole-frame throughput above. The commands run in fixed order, so their difference alone cannot isolate construction.

| Operation | Prepared mean / p95 | Including discovery mean / p95 | Gain including discovery |
|---|---:|---:|---:|
| Opaque 16 | 9.34 / 9.97 | same | control |
| Classification 16 | 7.87 / 8.21 | 8.25 / 8.67 | 1.13× |
| Aperture 16 | 7.53 / 8.02 | 7.69 / 7.89 | 1.21× |
| Opaque 64 | 37.45 / 39.11 | same | control |
| Aperture 64 | 28.98 / 30.06 | 29.52 / 30.94 | 1.27× |

A second forced-wait split on the full moving scenes measured geometry plus discovery at .475 versus .104 ms for opaque 16, .466 versus .124 at 64. Final camera shading after owner coverage was 35.68 versus 39.55 ms at 16 and 133.51 versus 184.70 ms at 64. Split waits change service. Never add these numbers to replay or substitute them for the paired complete clocks. The controls compile different shaders, so cost differences include code generation, branch coherence and register pressure. Exact attribution to arithmetic alone needs same-binary forced fallback.

**Failed low-count fidelity.** In pose 31 at (1668,1242), the largest four-direction change, Cycles returned RGB (44,47,15), half split (−1,−1,0). Opaque and classification four gave (30,25,20). Aperture four gave black. Both 16 modes gave (22,18,14), opaque 64 gave (29,23,18) and Godot point gave (47,38,30). In the surrounding 240² tile the four-direction temporal errors were both about 14.81 RMS, obscuring this regression. A four-direction pose audit found zero classifier disagreements. A separately compiled admission marker was black there, consistent with fallback. Recompilation can move a marginal contact. Exact cause is unresolved. Next capture identical primary ownership, geometric side, segment endpoints and first contacts under a shared compiled shader with a runtime toggle. Check the edge through motion before permitting low-count adoption.

## Decision and open work

Keep this in World as an opt-in candidate. The operation and complete-frame gains are measured on one external packet. Most savings come from proving an unobstructed emitter before traversal. Positive partial integration works on the isolated knife but reaches very little of the real penumbra. The broad claim of higher accuracy and matched-frontier advantage is **inconclusive**. Low-count acceptance failed locally. The flat-list approach is **insufficiently optimized** for dense overlap. Larger lists were slower, which establishes no lower bound.

Next compile angular candidate groups with shared depth intervals, coalesce compatible opaque support across internal seams and keep unresolved residuals on ordinary segments. Require a larger fraction of real positive partials at lower complete cost. Preserve narrow openings, cutouts, endpoint ordering and changing hidden blockers. Check the low-count defect first. Revisit source-size and light-count scaling, independent motion and abrupt edits, actual indirect and reflected image accuracy, admission transitions, ordered replay, grazing BRDF error, converged physical and blinded motion comparisons, adaptive and temporal hardware baselines, external equivalent area lights and another GPU. Presentation, live assets, unsupported shapes, independent adoption, originality and commercial value remain open. The linked finite-light obligations persist.
