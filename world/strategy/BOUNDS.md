# One contribution budget for two optical operations

**Keep the existing routes.** A shared bound now removes work in completed native frames. This implementation is insufficiently optimized. It touches almost every eligible fragment to eliminate at most 2.94% of active lamp evaluations, and its new data layout duplicates storage for unmodified readers. Neither independent component advantage nor fundamental uneconomics follows.

## A portable rule

Represent the difference between a complete response and its proposed replacement by a signed interval in linear radiance. For a term in [a,b] replacing f, carry [a−f,b−f]. A missing reflection can remove bright fallback even when the actual reflection is dark. Include both sides. Multiply by every downstream coefficient, exchanging endpoints when its sign changes. Add intervals across operations, even if correlated. For a cheaper test take the larger absolute endpoint as the radius and accumulate radii with absolute weights. Unknown support or a nonlinear consumer without a bound keeps the complete operation.

Compile the final response once. For World's opaque packet curve D in display codes, put x=(1.65 L)^1.24 on positive L, q=1/2.2 and y=x/(.74+x). Then D=255 y^q. D is increasing and concave on positive L, constant zero below. Its logarithmic slope 255 × 1.24 q y^q (1−y) peaks below 59. Given display allowance t and a lower bound C on the retained result, accept a total linear radius up to

```
max(inverse_D(t), C t / (59 + t))
```

The first limit follows from the largest change over a length r occurring at zero. For the second, C>r and the worst change is at most 59 r/(C−r) by integrating the slope bound. Test RGB independently. A known linear exposure scales both centre and radius before the test. Adjacent signed change can deviate by the sum of the two frame allowances, plus output quantization. Allocate accordingly. The interval alone supplies no bound for adaptive exposure, reuse across frames, perceptual visibility or later transport with unknown gain.

[Independent scalar checks](check_bounds.py) exercise the inverse, near-black and saturated values, signed substitutions through varying gains and exposure, unknown support and a rough dielectric lamp envelope. These are real-arithmetic checks sampled in double precision. No SDK export.

## What runs

Reproduce the mapped experiment with `--legacy-packet --auto --reflect --normals --glass --ordered-landings --optical-effort 2 --optical-atlas` in [World](../engine/world.mm). Zero tolerance isolates the alternate O2 execution. A positive `--optical-error` shares the budget. Ordinary O2 and O1 remain unchanged. [Shader](../engine/budget.metal) and [field writer](../engine/world.metal).

* **One hardware resource.** Replace six dynamically selected textures on eligible reads by six slabs of one 3D texture. Clamp to texel centres before placement. The power-of-two depth simplifies addressing. Preserve existing fields for unsupported materials, subsequent hits and other readers. This first implementation pays for both writes. Tiny interpolation differences remain possible even at zero tolerance.
* **Indirect lighting.** Each directional RGB texel also bounds both signs of the other two axes in alpha. Positive common interpolation preserves the bound over the same stencil. Read the largest squared-normal component first. Bound the rest by alpha times the sum of remaining weights times absolute tinted colour. The omitted part can have either sign. Charge its radius before skipping either remaining read.
* **Direct light and material.** After geometric rejection and before fetching filtered visibility or evaluating the complete GGX response, bound the unknown multiplier by one. For the eligible opaque dielectric, Fresnel mixes diffuse and specular. Bound each colour by the larger of cosine times diffuse and D_GGX / (2(g_v+n_v)), since the light-side Smith root is at least n_l. Compute D_GGX from the squared half-vector cosine with no normalization root. Multiply by current intensity over π distance squared. Add this radius to any outstanding debt before dropping the entire lamp. The retained centre can rise with accepted direct light. Negative colour disables omissions. Intensity is checked nonnegative on input. No independently spent per-lamp tolerances.
* **Applicability.** Only primary opaque O1-eligible dielectric reads with the fixed display transform use this reduction. Secondary data and unsupported materials retain full evaluation. Dynamic tint, lamps, camera, placements and the incoming field are rebound each frame. Material dependency changes require recompilation. No rough secondary path is skipped here. A reflection would need current bounds for hidden supply, the replacement, filtering and all downstream uses.

The shader reserves .05 codes, inflates radius estimates, and applies empirical rounding margins to filtered half values and the half-angle bound. Require finite representable inputs, compatible filtering and nondegenerate directions. No proof covers GPU arithmetic, saturation of intermediate storage, atlas-coordinate rounding, contact selection or physical-model error. Retain complete evaluation when stronger evidence is needed.

## Controlled measurements

Apple M5 Pro, macOS 26.4, battery at timed process endpoints. Source digest prefix `1194de9a468e60df`. Native 3840 × 2160 offscreen, four alternating forward/reverse traversals per setting, 64 independently changing camera, tint, geometry translation and light states. Ordered landing traversal on **all** routes. Whole intervals include first draw, preparation, gaps and completion. Exclude build, prior startup, display and input. Device caches uncontrolled. Each p95/p99 pools 256 intervals. GPU service uses unsplit commands. Return preparation and camera including complete shading use a separate forced-wait diagnostic excluding first use. Those clocks do not add to whole time. No isolated net win for a transferable operation has been measured.

| Input and route | Whole ms (FPS) | Run means | p95 / p99 | GPU ms | Return / camera ms |
|---|---:|---:|---:|---:|---:|
| Town O1 | 1.344 (744) | 1.279–1.444 | 1.85 / 11.73 | 1.026 | .113 / .673 |
| O2 | 1.459 (685) | 1.338–1.785 | 1.93 / 12.08 | 1.086 | .113 / .673 |
| Previous O2 at 4 | 1.478 (676) | 1.412–1.556 | 2.02 / 11.49 | 1.127 | .112 / .785 |
| Atlas at zero | 1.419 (704) | 1.321–1.646 | 1.97 / 12.29 | 1.080 | .117 / .713 |
| Joint at 4 | 1.536 (651) | 1.410–1.763 | 2.31 / 12.27 | 1.201 | .114 / .833 |
| Grey O1 | 2.118 (472) | 2.069–2.200 | 2.34 / 21.98 | 1.744 | .125 / 1.315 |
| O2 | 2.162 (463) | 2.131–2.223 | 2.42 / 21.81 | 1.784 | .124 / 1.345 |
| Previous O2 at 4 | 2.319 (431) | 2.299–2.347 | 2.58 / 22.42 | 1.935 | .124 / 1.477 |
| Atlas at zero | 2.201 (454) | 2.177–2.222 | 2.42 / 22.28 | 1.826 | .125 / 1.389 |
| Joint at 4 | 2.429 (412) | 2.391–2.488 | 2.63 / 22.71 | 2.056 | .126 / 1.599 |
| Kitchen O1 | 5.831 (171) | 5.754–5.888 | 6.40 / 26.62 | 5.368 | .122 / 4.537 |
| O2 | 5.765 (173) | 5.746–5.815 | 6.37 / 25.35 | 5.309 | .123 / 4.720 |
| Previous O2 at 4 | 5.928 (169) | 5.863–5.986 | 6.29 / 25.61 | 5.486 | .122 / 4.770 |
| Atlas at zero | 5.940 (168) | 5.864–6.094 | 6.35 / 27.00 | 5.481 | .123 / 4.783 |
| Joint at 4 | 6.054 (165) | 5.988–6.195 | 6.56 / 26.77 | 5.602 | .123 / 4.866 |

Whole cost rose 3.9%, 4.8% and 2.1% against previous O2 at 4. Town run ranges overlap. Preparation stayed close. The split camera cost rose in all three comparisons. Joint launch through first averaged 175/194/204 ms vs previous 176/194/204. The atlas adds 2.10 MB nominal. Reported joint Metal memory was 111/145/338 MB vs previous 109/143/336. RSS stayed near 53/74/161 MB and may overlap.

In separate atomic diagnostics, millions of indirect reads per frame for O1 / previous O2 at 4 / joint at 4 were 40.55 / 13.52 / 13.52 Town, 47.70 / 19.06 / 19.02 Grey and 103.08 / 36.58 / 36.38 Kitchen. Joint additionally skipped 0.737 / 0.035 / 0.214 million direct shadow and material evaluations per frame (2.94% / 0.12% / 0.32% of eligible lamps after geometric tests). These are executed source branches under instrumentation, including overdraw. Hardware traffic and lane efficiency remain unmeasured.

## Accuracy and external comparison

Compare RGB and adjacent signed RGB change at 0→1, 31→32 and 62→63. Peak differences to ordered O2 at zero were at most one code for atlas at zero (interpolation or arithmetic can move) and 1/4/4 for joint at four, both spatially and through motion. Worst frame RGB RMS across those six poses was .074/.201/.197 or less for joint. This sampled test cannot certify all frames or visual equivalence. In particular, ordinary traversal's Kitchen contact instability remains open.

Reuse [the same native packets and Godot 4.7.2 Fast](INTEGRATED.md). Historical AC times were 3.575 (280 FPS), 4.496 (222) and 5.614 (178). Relative to those, battery joint was 2.33× and 1.85× faster in Town and Grey. Godot was 1.08× faster in Kitchen. Cross-power, shading, shadow, reflection and synchronization differences prevent matched attribution. Previous ordinary AC O1 was 1.294 (773), 1.942 (515), 3.360 (298). Earlier faster altered settings were 1.230 (813), 1.830 (546), 3.210 (312). Only the new ordered controls above isolate this cycle.

The [battery Godot Fast repeats](RESIDUAL.md#external-controls) give a better power match. Town, Grey and Kitchen took 3.588 (279 FPS), 4.410 (227) and 5.655 (177). Relative to those means the new joint setting is 2.34× and 1.82× faster in Town and Grey. Godot is 1.07× faster in Kitchen. Optical and host differences persist.

All four-pose ordered O1 fingerprints match the [previous ordered builds](INTEGRATED.md). Only Town also matches the ordinary [independent reference screen](FRONTIER.md). There the new joint image differs from O1 by .0621/.0705 or less in smooth/cut pair RMS. The maximum cut change tile RMS of their difference is below .411. By the triangle inequality against the **same noisy Cycles draws**, joint retains O1's lower smooth RMS (at most 8.48 vs Fast 15.82), and worse maximum cut change tile (at least 46.84 vs 38.67). Independent split spatial noise itself was 2.15/2.52. Re-render the interiors, nonlinear perceptual metrics and longer motion with convergence and uncertainty before broader claims.

## Reproduction and next decision

Use the [World prerequisites](../benchmark/README.md), public packets, NumPy 2.2.6 and Pillow 11.2.1. Run from the project root on an idle Metal Mac. Scratch is temporary. The measured build ran the constituent stages separately, repeating timing on stable battery after the AC check refused the initial attempt. Replay the combined wrapper independently.

```sh
python3 -B world/strategy/check_bounds.py
python3 -B world/strategy/bounds.py clock images
```

**Insufficiently optimized** applies to scheduling and layout. **Inconclusive** applies to perceptual equivalence, novelty and independent adoption. No unavoidable economic loss was established. Compare real saved work against the cheapest ordinary path. Prefer one bound per tile, light cluster or material domain using already prepared conservative depth, angular and radiance ranges. Keep bright fallback removal and discontinuities explicit. First measure how many coherent tasks this could reject before paying for a new pass. For exact O2 test eliminating instructions in compiled homogeneous draws, including added submission and shader costs. For reflections test current off-screen supply and signed host replacement on both sparse and dense games against existing classification and fallback [controls](NOVEL.md). Charge complete operation cost including bound discovery, memory, rejection and host use. Check another GPU before portability claims.
