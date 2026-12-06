# Direct visibility before segment generation

The [hardware witness follow-up](../strategy/EXPLOIT.md) reopens implementation optimization. It removes projected span construction, gives up clearance proofs and still resolves every unsupported segment with the same ray oracle. The decision below describes the original full-envelope implementations.

[World implementation](../engine/beams.metal) · [Rebuild policy](../engine/beams.h) · [Benchmark](../benchmark/beams.py) · [O1](OPTICAL.md)

The target is the work of tracing a hard-shadow segment at each actual shaded point. Previous [receiver visibility](WEIGHTED_RESULTS.md) charged up to eight such rays per field read and still lacked usable support. Here each point source supplies irradiance directly. A successful classification removes a hardware query before it is issued. Primary material evaluation and reflected landings share the representation. The ordinary indirect term remains unchanged and approximate. No claim is made about repairing that term.

## Directional relation

Partition each cube face around a point light into fixed square beams. No overlay of projected triangles is built. The coordinates u,v define an unnormalized direction r whose signed major component has magnitude one. A triangle plane n·x=d in lamp coordinates gives reciprocal face depth f=n·r/d. This function is affine throughout the beam, even when only a fragment of the beam intersects the triangle.

* For every triangle possibly meeting a beam, extrapolate f to **all four corners**, including those outside the triangle. Take positive maxima independently per corner, including masked surfaces. A singular or uncertain plane falls back to the reciprocal of a conservative axial minimum or disables clearance. At a query direction, bilinear interpolation reproduces each affine function. Positivity of the interpolation weights makes interpolation of the four maxima an upper bound U for every possible first intersection in reciprocal depth.
* To certify a blocker require an opaque triangle whose three projected edge half-spaces strictly contain the four beam corners, everywhere at positive depth beyond the lamp exclusion. Its minimum corner f is a lower bound for that witness along every direction in the beam. Maximize such minima into L. Near seams, masked holes or disconnected support can leave L zero. A patchwork of blockers need not supply one complete witness.
* At the actual endpoint of axial depth z, U z < 1 proves clear and L z > 1 proves blocked in real arithmetic. Intermediate, ambiguous and touching cases issue ordinary native any-hit rays with a full candidate fallback after a rejected cutout. One opaque witness suffices for binary visibility. The representation never substitutes that witness for a nearest radiance owner. Ordered landing selection still determines the reflected point. Overlapping blockers do not add light or darkness twice.

All compared direct variants trace from the lamp toward the receiver displaced by 0.0003 along its shading normal. Exclude 0.0004 at the lamp and 0.0002 at the end in packet units. These are shadow offsets and can miss real contacts. Glass blocks these segments. Cutouts use level zero. Cube crossings are tested on each relevant face. Projection first bounds candidate cells by inflated triangle boxes, then rejects cells disjoint from a projected edge half-space. Numeric margins, strict tests, and fallback near ill-conditioned projections reduce risk. They are **not a certified floating-point enclosure** for arbitrary scenes, scale, degenerate triangles or near-coplanar contacts. The independent audit traces every segment including classified ones. Agreement tests equivalence to this ray implementation, not ground truth.

## GPU construction and adoption

Supported inputs are flat, rigidly translated World packets with point lights, traced donors and O1. Five nonnegative float extrema per beam reduce by unsigned atomic maxima. Storage is 120 × light count × side² bytes plus the last light and batch translation key. Unchanged positions and coverage classes permit reuse through camera, intensity, tint and finish edits. Any key change rebuilds the atlas. Moving only one source still pays the full build. The dynamic tests change the key every pose.

One GPU expression scans each triangle's projected rectangle serially. The second compiles the same extrema by prefix-summing rectangle lengths within a 32-lane group, finding the owner of each flattened index and shuffling its plane data. This shares long spans across lanes. Work scales with projected rectangle area including overdraw and empty cells, triangle count and source count. Lookup is constant, followed by the residual ray only when inconclusive. The classification count is an upper limit on avoided lane work. Mixed groups, register pressure and nonuniform memory traffic remain.

An independent renderer needs light-relative triangles, the opacity contract, native residual visibility, five atomic reductions and ordered build/read access. A port must adapt subgroup width and validate precision and ray conventions. This relation generalizes to arbitrary receiving positions for the same point source, including hidden material interactions. Finite emitters or changing source origins require a new joint bound over source extent. A single point beam cannot establish such visibility. Multi-layer transport needs first-owner and source-response information not represented by the two inequalities.

[Hertel, Hormann and Westermann](https://www.inf.usi.ch/hormann/papers/Hertel.2009.AHG.pdf) already combined conservative light-space bounds with residual hard-shadow rays. [Frustum-traced irregular Z-buffers](https://doi.org/10.1109/TVCG.2016.2572689) target actual receiver samples with conservative rasterization and early depth rejection. Compare against both before claiming differentiation. Relevant questions here are whether the four extrapolated corner maxima recover enough self-surface clearance, whether heavy overlap can be culled before reduction, and whether the representation repays itself across different readers. Neither novelty nor general commercial advantage is established.

## Native comparison

Apple M5 Pro, macOS 26.4, **AC** at every traversal endpoint, 4 December 2026. Frozen engine digest prefix `988bd4a426ccd912` under the [benchmark hash](../benchmark/run.py). The two [external interiors](../benchmark/BASELINES.md) supply 64 independently changing translations, lamps, tint and camera views including jumps. Four processes per route in alternating order, native 3840 × 2160, serial completion including first draw and gaps. No upscaling or generated frames. Launch to first completion and isolated GPU stages use different clocks. Display, gameplay and input latency excluded.

O1 uses the ordinary map path. Map ordered changes reflected ownership to [ordered](ORDERED.md) in all subsequent rows. Ray and beam share exactly the direct optical model, ordered material landings and ordinary traced donors. They omit point-map construction. Ray requests every contributing segment through native any-hit hardware and retains candidate fallback for masks. Beam uses the same code on unresolved rays. SIMD is the default build mode. Scalar differs only in span scheduling. Side is cells per face edge. P95 and P99 pool 256 intervals. G/W divides Godot time by World time, so larger favors World.

| Room and route | ms (FPS) | G/W | p95 / p99 ms | GPU ms | Launch ms | RSS / Metal MB |
|---|---:|---:|---:|---:|---:|---:|
| Grey O1 | 1.971 (507.4) | 2.28 | 2.27 / 22.73 | 1.624 | 118 | 73 / 143 |
| Grey map ordered | 2.156 (463.8) | 2.09 | 2.35 / 22.57 | 1.794 | 115 | 73 / 143 |
| Grey ray | 7.351 (136.0) | 0.61 | 8.15 / 28.61 | 7.007 | 199 | 74 / 130 |
| Grey 32 | 7.641 (130.9) | 0.59 | 8.68 / 26.88 | 7.285 | 201 | 74 / 130 |
| Grey 128 | 12.178 (82.1) | 0.37 | 12.88 / 27.01 | 11.820 | 205 | 74 / 134 |
| Grey scalar 32 | 7.455 (134.1) | 0.60 | 8.03 / 27.55 | 7.109 | 197 | 74 / 130 |
| Kitchen O1 | 3.371 (296.6) | 1.67 | 3.75 / 24.98 | 2.930 | 206 | 161 / 336 |
| Kitchen map ordered | 6.017 (166.2) | 0.93 | 7.10 / 28.09 | 5.568 | 209 | 161 / 336 |
| Kitchen ray | 11.518 (86.8) | 0.49 | 13.16 / 40.28 | 11.104 | 223 | 162 / 323 |
| Kitchen 32 | 13.472 (74.2) | 0.42 | 15.23 / 39.43 | 13.023 | 227 | 162 / 324 |
| Kitchen 128 | 21.274 (47.0) | 0.26 | 22.76 / 37.74 | 20.799 | 221 | 162 / 327 |
| Kitchen scalar 32 | 13.672 (73.1) | 0.41 | 15.28 / 39.58 | 13.202 | 225 | 162 / 324 |

[Reused Godot 4.7.2 Fast Metal](../benchmark/BASELINES.md) used the same machine, power and poses. Grey 4.496 ms (222.4 FPS), Kitchen 5.614 ms (178.1 FPS). Differences include attenuation, material and reflection support, indirect light, shadow filtering and command drain. Godot was 1.70× and 2.40× faster than 32 on different optics. Previous AC [O1](WEIGHTED_RESULTS.md) took 1.899 (526.7) and 3.472 (288.0). Earlier faster settings at 1.8304 (546.3) and 3.2099 (311.5) change optics. No earlier beam build on a matched clock. The same-build ray comparison isolates query removal.

## Where time goes

Separate GPU means after first, with extra waits. Preparation includes acceleration updates and any beam construction. Return costs another 0.12–0.14 ms. Memory figures above overlap.

| Route | Grey prep / camera ms | Kitchen prep / camera ms |
|---|---:|---:|
| Ray | 0.066 / 6.618 | 0.071 / 11.047 |
| 32 | 0.824 / 6.024 | 2.604 / 10.486 |
| Scalar 32 | 0.733 / 6.159 | 2.828 / 10.493 |
| 128 | 5.787 / 5.630 | 11.381 / 9.113 |

At 32, discovery adds .758 / 2.533 ms to save .594 / .561 ms in the camera. Host update / encoding averages .014 / .119 and .037 / .200 ms. Even free discovery at 128 would save only .988 / 1.934 ms of split camera work. If the light-space key stayed valid, 128 would need about six uses per build in each room just to repay construction. At 32 the corresponding estimates are two and five. These are optimistic stage estimates. They exclude host work and the ray control already includes both primary and onward receivers. Dynamic motion invalidates the key every pose. All beam variants lose to ray on complete and post-first means. Longer playback cannot amortize a repeated loss. Changing scheduling alone did not reverse the decision. Driver caches were uncontrolled. Process initialization includes shader compilation.

## Which queries disappear

Millions over 64 poses, counted separately by forcing a ray even on certified outcomes. Include raster overdraw. Avoided fractions describe normal execution. Every unresolved eligible segment still traces. The two rooms use two lights, so side 32 / 128 takes 245,760 / 3,932,160 bytes plus 1,072 / 4,752 key bytes by room. Both rebuilt 64 times. No wrong clear or blocked result was observed against the hardware segment oracle in the three audits per room.

| Room, side, reader | Clear | Blocked | Residual rays | Avoided |
|---|---:|---:|---:|---:|
| Grey 32 primary | 380.48 | 71.39 | 1516.17 | 22.96% |
| Grey 128 primary | 556.86 | 219.13 | 1192.05 | 39.43% |
| Grey 32 onward | 16.12 | .02 | 16.31 | 49.74% |
| Grey 128 onward | 20.71 | .08 | 11.66 | 64.07% |
| Kitchen 32 primary | 303.54 | 1120.95 | 3151.34 | 31.13% |
| Kitchen 128 primary | 580.38 | 2068.85 | 1926.60 | 57.90% |
| Kitchen 32 onward | 14.41 | 1.88 | 100.88 | 13.90% |
| Kitchen 128 onward | 27.73 | 14.27 | 75.16 | 35.85% |

An earlier SIMD expression used the wrong lane for a numeric margin. All reported runs followed the correction. Scalar 32 still differs slightly in classification totals (largest count difference 1,426 in Grey). The precise cause remains unverified. Never infer identical float enclosures from these outputs. The separate correctness fixture passed both scales on motion, return, coincident masked and opaque layers, narrow gaps, a face seam and a degenerate primitive. Its fourth tint-only frame reused the previous build. Fixture equality is to the same segment semantics.

## Decision

**Keep O1. No SDK operation.** At identical tested direct appearance native any-hit beats the proposed filter. Conventional filtered maps in the ordered renderer are much faster than either, at a quality trade. The strongest published irregular or conservative shadow variants have no matched port here. There is no evidence for superiority over those alternatives. At 3× the measured Godot throughput a complete frame must fit 1.499 / 1.871 ms and deliver higher accuracy. Even the 128 camera alone takes 5.630 / 9.113. The inexpensive O1 map path still needs 1.32× / 1.80× overall and more accurate transport.

Binary clear or blocked certification is useful in principle for many independent readers under stationary or co-moving emitters and casters. Neither dynamic workload repays discovery. Current construction pays for every overlapping projected rectangle and cell before resolving depth. Atomic contention, padded spans and subgroup divergence are implementation costs. Replacing atomics alone leaves the expensive ambiguous segments and does nothing about the visibility-invalid indirect field. The [follow-up implementation](../strategy/EXPLOIT.md) tests nomination before enumeration. One testable candidate is hardware depth competition on coherent opaque patches, retaining a common first-depth and response law over their interiors. Generate irregular receiver queries only at true projected residuals such as cuts, crossing layers and material discontinuities. Require measured savings against optimized raster depth and residual rays including boundary discovery, edits, partial coverage and ordered first contact. Finite sources and indirect domain pairs need a separate support proof before substituting this relation.

## Independent images

Full native 0→1 and 31→32. Spatial / change RMS in display RGB codes against two independent 16 spp Blender 4.5.2 LTS Cycles draws per pose. Half their difference estimates noise in their mean. [Godot scores](OPTICAL_RESULTS.md) reused on the same poses. References include packet adaptation and differ from the approximate indirect and reflected models. These sparse, noisy comparisons cannot establish perceptual parity, physical convergence or temporal stability.

| Pair | O1 or map ordered | Ray or beams | Godot Fast | Reference noise |
|---|---:|---:|---:|---:|
| Grey smooth | 15.18 / 12.47 | 15.00 / 12.11 | 24.50 / 15.43 | 5.97 / 5.77 |
| Grey jump | 15.49 / 19.63 | 15.28 / 19.32 | 28.98 / 27.75 | 6.21 / 8.39 |
| Kitchen smooth | 16.98 / 14.82 | 16.82 / 14.45 | 35.61 / 16.73 | 8.27 / 7.25 |
| Kitchen jump | 17.97 / 22.18 | 17.83 / 22.00 | 40.76 / 33.84 | 8.14 / 10.58 |

Beam images matched ray RGB exactly on these eight frames. Small global improvements over maps come from the hard ray model alone. The worst native 120-square jump change error remains 66.44 at (1200,960) and 68.24 at (600,840). The optional inspection plate selects the largest ray versus O1 spatial changes and shows those native crops at 2× nearest plus a signed 4× difference about grey. Hard visibility recovers detail beneath Grey foliage but single-sample boundaries alias. Neither offsets nor a binary sample integrate pixel coverage. No indirect visibility correction, continuous motion viewing or matched physical advantage follows.

## Reproduce

From the checkout with [native dependencies](../benchmark/README.md), Python, NumPy and Pillow, run each command separately. Use Blender for images. A fresh build is the default. Here a frozen temporary build was shared via `--build` and newly generated Cycles draws via `--refs`. A clean independent replication remains open.

```
python3 -B world/benchmark/beams.py check
python3 -B world/benchmark/beams.py time
python3 -B world/benchmark/beams.py images
```

Add `--plate new.png` to images for the inspection plate. The harness cleans temporary builds, captures and traces. Performance runs omit diagnostic atomics and readback. Use the linked Godot protocol for external reproduction.
