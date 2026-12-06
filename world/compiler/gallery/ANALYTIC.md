# Direct constructive solids in World

[Play Analytic Foundry](../../../Play%20Analytic%20Foundry.command) · [Earlier Foundry](FOUNDRY.md) · [Source and comparison](turned.py)

Keep this path optional. It serves an exact authored surface through multiple optical operations and substantially reduces geometry storage. Adaptive triangles win elapsed time here. This authored mathematical environment does not count toward independent-scene acceptance.

## The expensive operation

Camera shading includes repeated reflected traversal. The previous split carrier study spent almost its entire frame on the GPU despite modest preparation. Can one compiled profile remove the need to generate, store and intersect curved surface triangles for every consumer?

* [Profile sweep](radial.py) splits coaxial affine radial functions at knots and crossings. Within each slab the radial ordering is fixed. Evaluate union, intersection and subtraction as intervals there. Emit exposed oriented walls and the differences of neighbouring cross sections as annular caps. Ignore internal interfaces. This performs the Boolean work once, including counterbores. Ray time needs just the earliest admitted surface root, with no per-ray CSG event sort. A camera in a bore can see through it. This is static construction in local space, reused through translation. Edits of the operands require recompilation. Profile crossings can grow quadratically.
* [Metal intersection](../../engine/turned.metal) shifts the ray near the solid, solves x²+y²=(a+bz)² restricted to nonnegative radius and slab height, tests annular caps and returns the nearest normal and planar UV. Six domes and forty beads are newly authored half and full spheroids. One scaled unit-sphere quadratic replaces a whole meridian, plus a disk for a dome. Earlier Foundry used different parabolic profiles. Its groove and rim still use bounded linear fits at 400 and 200 micrometres before this sweep. Exact here describes the surface model after those fits. Floating point ownership remains approximate.
* [Raster](../../engine/turned_shade.metal) covers padded boxes. Entry faces discard before solving. Exit faces work even inside a box. Camera and point maps write actual first-hit reversed depth. Tangent gradients select camera texture filtering. [Secondary visibility](../../engine/turned_query.metal) traverses native boxes alongside triangles with separate acceleration structures per motion group and primitive type. It commits actual depths to the common query for reflections, refraction paths and indirect donors. No solid surface tessellation enters these paths. The rest of the room still uses split carriers for planar elliptical coverage. Finite point maps, return interpolation, bias, material approximations and pixel sampling remain.
* [Packet](../../engine/turned.h) adds turns with a centre in metres, unit orthogonal axes u,v, object translation index and one material. Supply oriented [height,radius,height,radius] bands or [height,equatorialRadius,polarRadius,upperHalf] spheroids. Supply exposed surfaces only. No Boolean between arbitrary spheroids. World appends float4s to the existing vertex buffer and updates instance translations. Flat opaque radial materials allow a base texture and scalar response. No transmission on the solid itself, cutout or extra texture channels. Other objects can still use the existing effects. Fall back explicitly to the mesh generator for unsupported inputs.

## Same scene and clocks

4 December 2026, M5 Pro, macOS 26.4, battery. Native 3840 × 2160 offscreen. Three moving lights, camera, tint and translating assemblies in matching poses 0–63. Two processes per route in opposite route order, serialized completions including first draw and gaps, excluding construction, initialization and capture. No presentation or latency inference. Device allocations and RSS overlap. Construction includes writing geometry and scene metadata, one observation excluding common textures, animation and native setup. File sizes use decimal MB. Same World optical effort 1 request, common lighting and surrounding materials. Solid shading has dedicated analytic normals and derivatives. Timings include these implementation differences.

| Route | ms (FPS) | p95 / p99 ms | mean GPU ms | peak device / RSS MB | build ms / packet MB |
|---|---:|---:|---:|---:|---:|
| exact, 89 boxes | 30.658 (32.6) | 32.42 / 48.71 | 29.08 | 141 / 89 | 23 / .377 |
| grouped, 282 boxes¹ | 33.440 (29.9) | 59.88 / 71.70 | 31.80 | 141 / 91 | 21 / .400 |
| linear meridians¹ | 35.821 (27.9) | 59.10 / 64.38 | 34.26 | 141 / 89 | 24 / .424 |
| mesh, full traversal | 14.730 (67.9) | 15.55 / 33.20 | 13.13 | 188 / 109 | 29 / 14.45 |
| meshFast, previous split launcher strategy | 12.399 (80.7) | 12.72 / 31.62 | 10.89 | 188 / 109 | 26 / 14.45 |
| tight, refined mesh | 16.901 (59.2) | 17.55 / 36.32 | 15.39 | 290 / 168 | 39 / 43.71 |
| adaptive, opaque traversal | 9.618 (104.0) | 9.79 / 27.90 | 8.76 | 208 / 114 | 95 / 26.57 |
| Godot 4.7.2 Forward+ Fast | 10.961 (91.2) | 11.56–11.91 / 36.41–36.76 | unknown | 318 / 334 | same adaptive input |

¹ A separate worker's diagnostic may overlap part of the first pass. Grouped and linear changed markedly between passes. In the undisturbed reverse pass grouped took 24.715 ms (40.5 FPS), linear 30.808 (32.5), exact 30.690 (32.6), mesh 14.582 (68.6), meshFast 12.417 (80.5), adaptive 9.677 (103.3), Godot 11.001 (90.9). Use those paired observations for direction. Avoid fine ranking. Initialization ranged 114–440 ms exact and 120–398 adaptive, with uncontrolled caches. Mean pose update cost .27 vs .14 ms. Godot uses its own synchronized drain clock, lighting attenuation, shadow and material evaluation and lacks equivalent pool reflection and indirect return. Its pack and launch also differ. Godot is 2.80× faster than exact. Adaptive World is 1.14× faster than Godot. Neither comparison establishes quality parity.

Mesh shares the split elliptical path and full programmable query with linear. Both use the same 350 µm meridian approximation for spheroids. Mesh additionally tessellates azimuth at 350 µm chord tolerance, 319,288 solid triangles. Tight uses 50 µm for both, 981,472 triangles. MeshFast tests the nearest triangle before falling back to full traversal. Adaptive also tessellates the surrounding ellipses at 100 µm and permits ordinary opaque traversal instead of testing carrier coverage. Opaque here concerns acceleration candidates. The same transparent water response remains enabled. Comparing exact against adaptive therefore combines geometry, other scene representation and cheaper traversal. The prior launcher strategy alone beats exact by 2.47×. Even mesh with full traversal wins by 2.08×. The 38× packet reduction against mesh becomes only 25% less allocated device memory.

Separate forced stage boundaries, poses 1–63, give point maps / return / camera GPU ms of 1.53 / .23 / 27.48 exact, .83 / .21 / 21.91 grouped, 1.54 / .22 / 27.62 linear, .79 / .17 / 11.99 mesh and .78 / .16 / 10.02 meshFast. Replacing 672 profile records by construction barely moves this camera stage. Grouping at most eight nearby bands per box trades more draws and overlapping boxes for shorter root lists and smaller footprints. It helps without closing the gap. Cost still scales with admitted bands, projected proxy overdraw and divergent mixed queries. Stage clocks cannot isolate each term. Exit depth with depth(any) gives no reliable early rejection against existing surfaces. Conservative entry depth would require inside and near-plane handling for each light and camera and leaves secondary traversal untouched. Do not pursue that alone as a route to a broad speed advantage.

## Optical checks and unresolved limits

[Independent geometry checks](check_turns.py) trace double precision closed forms for a tapered hollow tube and full spheroid, moving each laterally between two poses. Native pixel-centre silhouettes agreed everywhere. The +Z 128² point depths passed 1e−6 absolute plus 1e−5 relative reversed-depth tolerance. Unfolding a plane mirror, each solid disagreed at one pixel over both frames. Both lie where perturbing ray slope by 2e−6 (0.00384 pixel) changes predicted ownership. No proof at tangencies, apices, coincident surfaces, very thin cuts or extreme scale. Secondary origin bias and equal-depth traversal order remain relevant. These checks test geometry only.

Cycles 4.5.2 Metal traces the adaptive triangle input independently, six bounces, two eight-sample seeds per pixel without denoising. Pool seeds before the common display transform. Errors below are RGB display RMS over poses 0–1 and the signed frame difference. Split half-difference RMS is 13.92 / 15.47, a noise indicator only. This reference shares tessellation with adaptive, which biases geometric comparisons. The local column compares the worst 120² tile against native exact over each measure. MeshFast and mesh agreed on these poses.

| Route | vs Cycles space / change | worst tile vs exact space / change |
|---|---:|---:|
| exact | 32.92 / 32.03 | 0 / 0 |
| grouped | 32.92 / 32.03 | .25 / .25 |
| linear | 32.93 / 32.03 | 7.10 / 8.96 |
| mesh or meshFast | 32.93 / 32.04 | 8.84 / 12.28 |
| tight | 32.93 / 32.04 | 5.68 / 7.38 |
| adaptive | 32.93 / 32.03 | 9.75 / 12.74 |
| Godot | 42.63 / 23.36 | 135.95 / 105.45 |

The native and adaptive whole images score similarly, yet 0.53% of pixels differ by over 16 codes in at least one channel of the temporal change. Only grouping clears the earlier local three-code tile screen against exact here. Exact's worst tile against Cycles is 102.8 / 109.8, with split estimates 33.5 / 39.7. Godot loses spatially but has smaller signed-change error, which can also reflect absent effects. No evidence that switching solid representation corrects dominant transport errors. Need converged continuous references, localized reflection and shadow motion and normal-view inspection before claiming perceptual parity.

## Transfer decision

Ray casting constructive geometry is established work ([Roth, 1982](https://doi.org/10.1016/0146-664X(82)90169-1)), as are [clipped quadric roots](https://pbr-book.org/4ed/Shapes/Cylinders) and [procedural ray queries](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf). A possible reusable component for turned CAD and product models is exposed profile compilation feeding raster and secondary tests with the same compact coefficients. A host needs custom depth, procedural candidates or its own traversal, shared object transforms and hit attribute evaluation. No demonstrated original speed advantage, independent demand or portability. Keep in World. Prefer triangles for this workload when speed matters. Reopen on external turned assets with measured storage pressure or an algorithm that jointly avoids root lists and mixed programmable traversal. Compare a second backend and geometry-adaptive hardware alternatives before extraction.

## Reproduce

Open the launcher linked above. Space animates, drag looks around, WASD moves, Q/E changes height and Esc exits. Add `--mode meshFast` or `--mode adaptive` to compare. A three-frame native window exercise passed. It does not test sustained presentation.

Use the [Meridian prerequisites](README.md), including a Metal ray-query Mac, Apple compiler, Python with NumPy and Pillow, Godot and Blender. Set GODOT and BLENDER to their executables. From this directory run

```sh
python3 -B turned.py
python3 -B turned.py --window-check
```

The first command builds World in disposable scratch, generates inputs, runs clocks and the geometry checks, and compares captures with Cycles. To request a single demonstration append `--media /new/output/folder` to that command with FFmpeg installed. The still is pose 0. The four-second H.264 clip encodes even poses 0–238 at 30 Hz, independent of rendering speed. Judge measurements from raw frames before encoding. Timed engine manifest prefix f996e5b5b96e47b0. Subsequent validation rejects unsupported backlighting and the final launcher exercise was repeated after that guard.
