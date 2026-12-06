# Meridian Foundry

[Play Foundry](../../../Play%20Foundry.command) · [Direct solid follow-up](ANALYTIC.md) · [Meridian control](README.md) · [Authoring](../AUTHORING.md) · [Open checks](../../OPEN.md)

The observatory now includes turned pillars, counterbored clockwork collars, curved luminous domes and beads. Twelve assemblies translate relative to the hall. The same camera, three lights, texture maps, tint and 240 poses drive every representation. Space starts motion, drag looks around, WASD moves, Q/E changes height and Esc exits. The launcher selects the split experiment in the ordinary World player. Existing projects are unchanged.

## Authoring solids

[Radial compiler](radial.py) · [Examples](foundry.py). Construct solids in a local orthonormal frame. Height runs along u × v. At a height z the primitive occupies radii 0 through r(z) between its end caps. A cylinder is a disk extrusion. Subtract a second cylinder for a bore. Compose arbitrary binary union, intersection (`meet`) and subtraction (`cut`) within one common frame. For example,

```python
from radial import cylinder, curve, revolve
body = curve(lambda z: 1 - z*z/4, -1, 1, 0.5, 0.0001)
bore = ('union', cylinder(-2, 2, 0.2), cylinder(0.7, 2, 0.35))
vertices, triangles = revolve(('cut', body, bore),
                               [0, 0, 0], [1, 0, 0], [0, 1, 0], 0.0001)
```

Give `curve` a nonnegative radius, a genuine bound on |r″| and an interpolation allowance. Linear interpolation over length h deviates by at most h² max|r″| / 8. Explicit piecewise affine profiles avoid this sampling step. Before revolution the compiler splits at height knots and all pairwise radius crossings inside each slab. Between consecutive ordered radii Boolean membership is constant. Emit only transitions, including exposed portions of caps where membership changes vertically. Adjacent bands share radial coordinates. The final azimuth count bounds polygon sagitta using the largest radius. This direct construction avoids a volumetric Boolean grid and general mesh Boolean solver.

Limits matter. The solids lower to triangles, including their caps, so sides and caps meet. Normals are smooth in azimuth and can kink at profile knots. UVs use axial projection, with degenerate wall derivatives unsuitable for normal maps. The radius tolerances apply before topology changes. Nearly touching operands can lose a feature. Profile crossings use doubles and radii round to 12 decimal places in metres. Tangencies and nonmanifold results are possible. This is a source compiler for coaxial profiles. Arbitrary swept centerlines, unrestricted solids, analytic curved ray intersections beyond the [direct radial subset](ANALYTIC.md), shape deformation and typed interchange remain open. Six local shape meshes are generated once then copied into 108 placements. Translations, tint, camera and lights leave that construction valid. Changed profiles or tolerances require rebuilding.

## Hardware interiors and curved boundaries

The 1,352 planar supports retain their analytic equations. For an annulus r ≤ ρ ≤ 1 choose n sectors and c = cos(π/n). Every point of a regular polygon boundary with vertex radius a has distance between ac and a from the centre. Thus polygons with radii slightly above r/c and slightly below 1 enclose a guaranteed interior band in real arithmetic. World emits it with ordinary opaque material, using a centre fan for disks. Two narrow strips extend to conservative carriers on the outside of the outer curve and inside the hole. Only the strips need the quadratic coverage predicate. If there is no safe band or material opacity also needs testing, retain the old analytic path. The same local coordinates drive shading, shadow rasterization and secondary acceptance. Finite raster coverage and depth ties remain separate issues.

Set `interiorSides` per [ellipse](../../engine/ellipses.h) (6–128, Foundry uses 32). Independently set `firstLandings: true` on a flat packet with layered maps and `--query-landings`. The [landing shader](../../engine/world.metal) asks for one native nearest hit. A miss finishes immediately. A covered hit supplies all landing attributes. A rejected hit triggers a full programmable traversal from the original minimum, preserving other eligible candidates at the same depth. Ordered ownership overrides this shortcut. Equal-distance accepted surfaces still lack a unique physical winner. Unlike the earlier shifted restart test, the new route keeps all depths available after rejection.

These are portable geometric and scheduling choices in principle. Adoption needs a nearest triangle operation with instance, primitive, distance and barycentrics, explicit coverage evaluation, and an exhaustive nearest-covered fallback. Candidate traffic and the cost of repeating traversal determine the crossover. [Metal opacity flags](https://developer.apple.com/documentation/metal/mtlaccelerationstructuregeometrydescriptor/opaque) and [Vulkan opacity and candidate traversal](https://docs.vulkan.org/spec/latest/chapters/raytraversal.html) are established techniques. No general speed, originality or SDK claim follows.

## Native comparison

4 December 2026, M5 Pro, macOS 26.4, AC at both endpoints. Native 3840 × 2160. No swap, upscale or generated frames. Two opposing traversals of poses 0–63, including first draw and gaps, excluding preparation and captures. Every route missed the former 4.167 ms threshold on every frame. This is a new workload. Sector uses Meridian's previous 20-sector coverage and full candidate query with the added solids. Old Meridian clocks apply to different geometry. Foundry uses the same ordinary specialized material path, 512² layered shadows, traced donors, reflection, normal and glass flags for geometry attribution. Engine filename/hash digest starts `48fd55027d403787`. Other workers continued development after these builds.

A100 and A10 inscribe the original disks and rings at 100 and 10 micrometre sagitta respectively. They use ordinary opaque traversal. Solid azimuth sagitta is 350 micrometres in every row except refined, which combines A100 with 50 micrometre solid sagitta. These are separate from the analytic profile sampling tolerances. Process RSS and Metal allocations overlap. Godot 4.7.2 Forward+ Fast reuses the same A100 assets and inputs. Its drain synchronization, attenuation, material response and shadows differ. It lacks equivalent indirect return and pool reflection. Godot ran separately on these same packets during the first series. Ratios divide its time by World's. Above one favors World.

| Route | Triangles | ms (FPS) | G/W | p95 / p99 ms | GPU ms | Metal / peak RSS MB |
|---|---:|---:|---:|---:|---:|---:|
| Sector | 329,918 | 15.341 (65.2) | .70 | 18.32 / 36.32 | 14.42 | 167 / 91 |
| Sector + nearest first | 329,918 | 14.209 (70.4) | .76 | 16.24 / 35.85 | 13.31 | 167 / 91 |
| Split + full query | 473,720 | 14.718 (67.9) | .73 | 16.13 / 35.94 | 13.18 | 188 / 108 |
| Split + nearest first, launcher | 473,720 | 12.937 (77.3) | .83 | 14.57 / 35.58 | 11.39 | 188 / 108 |
| A100 | 595,145 | 9.614 (104.0) | 1.12 | 9.64 / 29.32 | 8.78 | 208 / 112 |
| A10 | 1,199,017 | 23.528 (42.5) | .46 | 24.86 / 44.61 | 22.65 | 300 / 165 |
| Refined | 1,109,913 | 10.916 (91.6) | .99 | 11.13 / 32.58 | 10.09 | 286 / 158 |
| A100 + full query | 595,145 | 15.934 (62.8) | .68 | 16.40 / 36.87 | 15.08 | 208 / 112 |
| A10 + full query | 1,199,017 | 36.981 (27.0) | .29 | 39.48 / 59.00 | 36.11 | 300 / 165 |
| Godot A100 | 595,145 | 10.768 (92.9) | 1 | 11.33–11.48 / 27.01–36.42 | unavailable | 318 device / 335 RSS |

Interior separation plus nearest-first improves throughput 18.6% against Sector. Holding the split geometry fixed, nearest-first improves 13.8%. Splitting also changes the carrier resolution, draw count, clipping and sampled visibility. These two timings cannot isolate a universal interior advantage. A100 wins time, A10 loses. No matched-fidelity winner. Separate nearest-first and full timings for the opaque A100 control show the penalty of forcing programmable traversal. Keep this path optional.

### Construction and failure cases

One CPU construction observation per layout, in the initial study, includes generating profiles, assembling geometry, serializing the packet and writing buffers. It excludes common texture generation, frame description and native loading. Analytic cases took 26–31 ms for 14.24–14.27 MB, A100 101 ms / 26.39 MB, A10 122 ms / 52.96 MB and refined 104 ms / 49.16 MB. These counts exclude textures and frames. The revised key name changes metadata by a few bytes. Caches were uncontrolled. Subsequent process initialization took 104 ms Sector, 132 ms split-first, 110 ms A100 and 151 ms A10. First processes sometimes exceeded 500 ms. Comparing second-process setup and first draw, split-first adds about 28 ms to Sector, approximately 12 frames of nominal savings after setup. Pose update grows from 0.14 to 0.27 ms. No structural rebuild occurs on these translations.

A discarded faster shortcut tagged opaque Metal geometry, removed forced instance opacity and read the automatically committed nearest triangle after a mixed query. On the same Foundry workload it measured 11.835 ms (84.5 FPS), versus previous Sector 14.977 (66.8), Godot A100 10.768 (92.9, 1.10× faster) and Cycles spatial/change 32.90/32.03, similar to the retained route. It intermittently lost even interior reflected pixels. Forcing programmable candidate checks on all primitives restored the tested contacts. Keeping a software backup of accepted candidates did not repair the mixed mode. The backend cause remains unknown. Do not select it by time alone.

## Independent checks

The six generated prototype meshes passed paired opposite-edge and positive-volume checks after welding positions. Analytic volumes for a bored cylinder and crossing profile union/intersection checked the sampled construction. The moving camera, light-depth and reflected disk checks passed outside their numerical exclusion bands, including both draw orders for coplanar holes. A touching disk and thin ring at 82 degrees produced 19 and 9 ownership differences in two native frames, all within 0.0001 in normalized radius of an authored boundary. The thin ring did not admit a safe interior. No certification at grazing incidence, arbitrary scales or tangent Booleans follows.

Blender Cycles 4.5.2 integrates A100 independently with the Meridian adapter, two eight-sample seeds, six events, linear pooling and no denoising. Inputs and tessellation conventions are shared. Full-image noise estimate 13.91 spatial / 15.46 signed-change RMS in display codes. Compare frames 0 and 1. The local screen inherits Meridian's 120² worst tile limit of 3 and at most 0.1% above 16 codes. These are consistency tests, not human visibility thresholds.

| Route | Cycles RMS space / change | Worst tile vs Sector | % above 16 vs Sector |
|---|---:|---:|---:|
| Sector, either traversal | 32.90 / 32.02 | 0 / 0 | 0 / 0 |
| Split, either traversal | 32.90 / 32.03 | 7.26 / 10.20 | .192 / .374 |
| A100 | 32.90 / 32.02 | 7.08 / 8.50 | .267 / .429 |
| A10 | 32.90 / 32.02 | 7.29 / 8.83 | .235 / .359 |
| Refined | 32.90 / 32.01 | 8.41 / 11.36 | .316 / .527 |
| Godot A100 | 42.61 / 23.36 | 135.95 / 107.65 | 24.02 / 13.46 |

Split and Sector each match their own full-query control on these two frames. Changing the geometry fails the local screen even though global physical scores nearly coincide. Tightening solid angular tessellation alone shifts some tile motion by 11.39 codes RMS. Godot has lower aggregate change error alongside the missing pool reflection. Check independent converged curves and areas, depth competition, pixel integration, longer motion, visual review and cold replay before claiming optical equivalence.

With the same split geometry, nearest-first and full traversal also agreed on all RGB values in eight additional adjacent pairs starting at poses 12, 42, …, 222. Each pair starts cold. This comparison isolates traversal. It cannot justify changing geometry.

### Practical O1 control

Treat power during this follow-up as unverified separately from the main endpoint checks. A second pair of opposing 64-frame traversals enabled [O1](../OPTICAL.md) throughout, retaining the above analytic and tessellated routes. O1 admits 28, 354, 354 and 361 draws respectively. Splitting makes more opaque work eligible for the specialized material law.

| O1 route | ms (FPS) | Godot / World time |
|---|---:|---:|
| Sector | 15.609 (64.1) | .69 |
| Split + full query | 14.623 (68.4) | .74 |
| Split + nearest first | 12.623 (79.2) | .85 |
| A100 | 9.728 (102.8) | 1.11 |

The same-geometry traversal advantage survives O1. Both split routes matched each other in the two O1 captures. Against their ordinary counterparts, all four O1 paths changed at most one display code spatially or temporally in these frames, leaving the Cycles comparison limited by the same noise and substitutions. Cross-series changes include cache and order effects. The interactive geometry demonstration uses the ordinary material path for continuity with the full geometry ablation and media.

## Reproduce

Use [Meridian prerequisites](README.md) and set `GODOT` to the official 4.7.2 executable. From the checkout root run

```sh
d=world/compiler/gallery
python3 -B "$d/foundry_study.py"
./Play\ Foundry.command --window-check
```

Pass `--media /absolute/new/folder` for a native JPEG and 120-frame 4K movie at 30 Hz sampling every second pose. Encoding and playback are outside timing. Use `--mode adaptive`, `--mode fine`, `--mode sector` or `--mode splitManual` with the launcher for controls. For the isolated checks, point both `python3 -B "$d/check_radial.py"` and `python3 -B world/compiler/check_ellipses.py` at a fresh World executable. The former also runs mesh-only checks without the executable argument. The benchmark automatically removes scratch. The launcher window exercise passed after the timed snapshot. Decoding verified 120 native frames at 30 Hz. The study was run in constituent passes. An uninterrupted clean wrapper replay, independent host port and direct motion review remain open.
