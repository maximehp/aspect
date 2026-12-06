# Diffuse return at the actual surface

Use `--hard-rays --surface-bounce 16 --donor-sky` as the **first-visible indirect research reference** on supported World packets. Each evaluated direction checks actual geometry subject to the existing numerical and material limits. Its finite sampling and truncated transport make it a conventional cost and support control. Independent Cycles images remain the physical reference. This optional path asks what a visible receiver can actually see, including when another material reflects or refracts its result. The default hard-ray renderer still approximates diffuse return by interpolating a prepared field. Its hard direct shadows do not repair that field's missing receiver visibility. Neither path demonstrates complete transport.

## What changes

[World shading](../engine/world.metal) draws 1–256 equal-weight cosine directions on a fixed equal-area disk spiral. It builds the local frame by the [Duff et al. basis construction](https://jcgt.org/published/0006/01/01/). A direction below the geometric surface contributes zero. Use the existing origin offsets and closest-hit policy, including masked material checks. A miss admits sky. The first admitted surface supplies emission and direct diffuse plus GGX response under current point lights, with a separate finite visibility segment to each contributing lamp. Keep the actual first hit even if it is dark. No probe, grid or shadow map supplies that visibility.

The cosine and Lambert factors cancel the sampling density. The usual receiver material multiplies the mean incoming term, and the fraction of escaped directions scales existing ambient fill. This retains World's approximate ambient specular and diffuse coefficients. The same rule runs at reflected and transmitted landings before the parent combines their radiance. Donor glass is an opaque endpoint for this one extra diffuse link. This is an explicit limitation. A finite emitter implementation must integrate its projected visible radiance over the actual lamp at every direct call, including the specialized primary loop and each of these donor landings. Replacing the lamp by a point cannot supply its penumbra.

[Host selection](../engine/world.mm) requires ordinary flat hard-ray packets with active return. Unsupported live, placed and constructive inputs fail the request. Existing field scratch still resides on the device but its update is skipped. No stale field is read. The method reuses no previous camera state. Parallel receivers can share a direction by construction, although this first control executes independent hardware rays. Work grows with visible fragments, secondary readers, directions and lights seen at each landing. The fixed spiral can draw false bands, move discontinuously at a tangent frame change, miss narrow openings or bright gloss, and cannot bound errors from finite directions, numerical ties, geometric bias, level-zero hit textures or missing subsequent bounces. This study makes no claim about finite emitters or bounded accuracy.

## Cost on adapted Truck Town

Apple M5 Pro, macOS 26.4, battery at measured endpoints, native 3840 × 2160. Build `d3a308fd0d9eadd5`. Two 64-state offscreen traversals per setting in opposite orders, independently changing camera, light, tint and object translations. Means include first draw, updates and serial completion gaps. Exclude setup, presentation, input latency, diagnostic captures and physical references. Mean GPU service uses unsplit commands. P95 / p99 pool 128 intervals.

| Return path | Complete ms (FPS) | Traversal means ms | p95 / p99 ms | GPU ms |
|---|---:|---:|---:|---:|
| Same-build hard with previous field | 5.330 (187.6) | 5.221–5.440 | 5.74 / 26.81 | 5.021 |
| Surface 4 | 19.132 (52.3) | 18.721–19.543 | 20.64 / 33.68 | 18.836 |
| Surface 16 | 67.681 (14.78) | 67.017–68.345 | 74.56 / 78.23 | 67.382 |
| Surface 16 plus visible donor sky | 77.775 (12.86) | 77.266–78.283 | 89.33 / 98.04 | 77.455 |

Separate forced-wait GPU means on poses 1–7 show preparation .061 / .063 / .103 / .147 ms, field update .156 ms then below .001 in each new path, and complete camera work 4.53 / 18.32 / 71.60 / 75.34 ms. Moving an operation into shading does not remove its cost. These timings cannot isolate the extra transport from other shader changes. Peak Metal allocation 96.2–96.3 MB and process RSS 53.5–53.9 MB may overlap. Internal startup through first completion spanned 92–101 / 100–350 / 145–385 / 170–1241 ms including cache effects.

Reuse [same-power external controls](RESIDUAL.md#external-controls). Godot 4.7.2 Forward+ Fast completes in 3.588 ms (279 FPS), respectively 1.49× / 5.33× / 18.86× / 21.68× faster. Earlier conventional mapped O1 took 1.285 ms (778 FPS). [Earlier smaller maps](HARDWARE.md) reached 1.230 ms (813 FPS) on AC. These use different indirect, material, shadow and completion assumptions. This cycle's same-build hard comparison changes indirect fidelity. It establishes no matched-quality speed advantage, original algorithm or fundamental economic limit.

## The grazing failure

The initial build oriented every smooth normal toward the viewer. At native pixel (3780,420), pose 0, the view ray hits the top of a grass triangle at about (−54.94,0,−289.40). The interpolated normal is approximately (−.0584,.9952,−.0611), yet its dot product with the unnormalized ray is positive, about .037. Flipping it toward the viewer puts the cosine hemisphere almost entirely underground. Clipping the directions against the physical surface then rejects every direction. The worst smooth spatial tile reached 69.48 codes at all of 4, 16 and 64 directions. Mean smooth error at 16 was 21.78, against 8.32 for the previous field and 15.82 for Godot. Increasing the direction count did not solve it.

Orient the **bounce sampling** frame around the admitted geometric side, including at reflected and transmitted landings. Keep the receiver's direct BRDF and mirror/interface code unchanged to isolate this fix. To reproduce the original orientation failure remove the `if(dot(g,n)<0)n=-n;` line and run the fixture or image check without donor sky. The older interpolated field has no per-ray geometric clipping, so this specific all-rejected mechanism does not apply to it. The shared view-oriented normals can still bias direct shading, secondary origins, mirror directions and transmission side selection at grazing incidence. A full correction needs a common geometric-side convention across physical interfaces, including tilted normal maps and uncertain winding. Check light leakage and reflection continuity before changing those paths.

The optional `--donor-sky` extends only the diffuse incoming supply at each first hit. A second cosine direction around its physically admitted normal tests environment escape against current opaque and cutout geometry. Add that hit's diffuse response times sky radiance only when the direction escapes. The second sequence uses different deterministic coordinates, so misses and finite quadrature errors can correlate with the first. No empirical ambient term is added at a blocked donor. Neither the full indirect specular lobe nor subsequent diffuse feedback is resolved.

## Independent display and motion checks

Same public Truck Town packet, first four selected states (0, 1, 31, 32), native size. Compare against two independent 16-path Cycles draws through six bounces, averaged in linear light before the common display transform. Motion means signed RGB frame change, smooth 0→1 and cut 31→32. Local maxima use 120 × 120 tiles. Values are display code RMS. The last column uses a separate two-by-128 path reference for the previously identified [missing grass return](HARDWARE.md) at pose 31, tile origin (2760,1680). Godot Fast uses the same packet with different optics. Counts above 16 are untimed quality checks.

| Route | Smooth spatial / motion | Cut spatial / motion | Worst motion tile smooth / cut | Road |
|---|---:|---:|---:|---:|
| Godot Fast | 15.82 / 8.19 | 16.08 / 13.84 | 29.04 / 38.67 | 34.77 |
| Hard with interpolated field | 8.32 / 6.90 | 10.22 / 12.47 | 29.27 / 47.13 | 44.09 |
| Surface 4 | 6.77 / 6.88 | 7.43 / 9.42 | 30.16 / 39.27 | 26.81 |
| Surface 16 | 6.37 / 6.54 | 6.39 / 7.72 | 28.47 / 26.84 | 22.83 |
| Surface 16 + donor sky | 6.17 / 6.44 | 6.12 / 7.42 | 27.80 / 25.44 | 21.45 |
| Surface 64 | 6.29 / 6.39 | 6.37 / 7.57 | 27.81 / 28.04 | 23.25 |
| Surface 64 + donor sky | 6.09 / 6.31 | 6.07 / 7.22 | 27.34 / 26.19 | 21.39 |
| Half split difference | 2.15 / 1.85 | 2.52 / 3.24 | — | 1.83 |

Four directions already improve the selected average spatial errors, but lose locally through motion and produce a nearly black false strip beneath the road. Even 256 plus donor sky gives 21.57 RMS there. At 16 plus donor sky the road remains dark by mean RGB (13.30,12.75,12.52) versus the previous signed error (−43.71,−38.97,+15.92). Smooth whole-frame signed bias shifts from −.04 to −1.62. The pose 0 grazing tile (3720,360) now scores 7.74 at 16 plus sky, equal to interpolated hard and below Godot's 15.36. The moving shutter fixture with a red emitter gave centre red 0→208→0 directly, 0→171→0 via a mirror and 0→145→0 through a transmitting sheet at 16 directions. The previous interpolated return missed this direct-view opening entirely. A separate grazing fixture retained at least 139 codes of visible sky.

### Which energy is missing?

Repeat the physical road crop with black and ordinary environment at zero and one allowed bounce, then six with ordinary environment. Subtract in **linear** light and average over the tile. Differences include sampling, BRDF and integrator-depth conventions. This is a reference decomposition, not a decomposition of the World residual.

| Cycles contribution | Linear R | G | B |
|---|---:|---:|---:|
| Zero bounce, black environment | .09307 | .06453 | .04226 |
| Zero bounce, environment increment | .01160 | .01382 | .01485 |
| First additional bounce, black environment | .09949 | .10216 | .01244 |
| First additional bounce, environment increment | .00657 | .01125 | .00267 |
| Remaining orders through six | .00565 | .00827 | .00038 |

Half split differences in these tile means were below .000039 per channel. The first return of lamp light matters most here. The earlier grass intervention supports the donor attribution. Further directions and sky visibility alone did little to recover the remaining local deficit. Check material response, texture filtering, geometric-side shading, offsets and first-contact order against matched individual paths before raising sample counts. Separate them from missing higher orders. No proof excludes transfer sharing. A candidate compiler could reuse a verified nearest planar donor law and lamp support across parallel launch bundles, retaining ordinary rays for boundaries and changing contributors. Compare to optimized traversal on exactly these same directions including failed discovery and validation costs.

**Decision.** Keep this optional higher-accuracy control. Performance and general equivalence are insufficient for production selection. Broader external environments, thin moving apertures, animated masks, terminal glass, finite-source combinations, independent converged comparisons, long motion and blind viewing, uncertainty and another device remain unverified. Use this as a physical-support target when replacing the faster approximate field. No SDK or originality claim.

## Reproduce

Follow [World prerequisites](../benchmark/README.md) including public Truck Town, Godot 4.7.2 via `GODOT`, Blender 4.5.2, NumPy and Pillow. From the repository root run

```sh
python3 -B world/strategy/surface_bounce.py fixture clock images decomposition
```

Append `--plate /absolute/path.jpg` for one comparison of native crops on macOS. The script freezes a build, runs both traversal orders, generates independent references and deletes scratch. Timings and images are separate. Repeat after subsequent source changes. The moving packet is a development input. Small isolated fixtures do not count toward external coverage.
