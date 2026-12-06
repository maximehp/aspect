# Exposed openings in two independent interiors

**Return scope.** “Return disabled” below means diffuse return disabled. The hard profile kept eligible metallic reflection in both packets. See the [feature toggle](EXTERNAL_RAY.md#scope-correction-affecting-earlier-work). Keep the masked Sponza checks separate from the newer opaque conversion.

The [prospective direct test](DOMAIN_PROTOCOL.md) adds a new lighting and motion workload from Jay-Artist's Country Kitchen to Truck Town. This report separately tests transport through a subsequent receiver in Kitchen and a masked workload in Sponza. Both interiors already influenced earlier development. Neither counts as unseen. No constructed mesh or private asset enters these comparisons.

## Inputs and selection

* **Country Kitchen.** Keep all 1,443,509 triangles and materials from the public [adaptation](../../benchmarks/aspect-world/assets/README.md). Carry Jay-Artist's [CC BY 3.0 notice](../../benchmarks/aspect-world/assets/second/LICENSE.txt), import changes and these changes with derivatives. The adapted kitchen already treats panes as opaque and omits original lights, some material details and bump mapping. The [new eight-pose track](domain_scene.py) places a moving spherical key beneath the table so overlapping rails illuminate narrow strips of floor and cabinetry. A weaker fill moves independently. The nominal key radius varies between .071 and .095 metres across its sinusoid. The chair, cushion and ties translate together, with no new geometry. Camera, global tint and original moving groups also vary. There is no collision guarantee. Black environment. Sphere packet hash prefix `21a978cab563dd63`.
* **Frozen Kitchen crop.** Before comparing candidates, choose (480,480) in top-left native coordinates, size 240². Scene adapter SHA-256 starts `5c421b31a052a7f1`, [selection script](domain_visibility.py) `4388fc1659b438ad`. Cast independent Blender BVH rays every 40 pixels and 64 equal-solid-angle spiral sites on the key. At front-facing receivers above the light-horizon cutoff, count partial support P, partial with an overlapping blocker O, narrow (1–4 positive sites) N and narrow with overlap B. Select the first pose-zero maximum of P+2O+2N+4B. An overlap needs one line crossing two different authored draws before reaching the source, searching up to six more intersections after the first. It can include buried blockers or multiple draws on a single solid. This finite geometry screen uses face normals, ignores textures and differs from World biases. It cannot certify physical coverage, independent blocker motion or true thinness.
* **Sponza.** Fetch [pinned public Khronos geometry and licensing notes](https://github.com/KhronosGroup/glTF-Sample-Assets/tree/e124e8d8d7330a5372bc2b4d00d39a4a9d7997ea/Models/Sponza) on demand. Crytek architecture, Alexandre Pestana textures, upstream modifications credited there. Review distribution rights separately. No source assets are redistributed here. Use the [existing conversion](../benchmark/residual.py), retaining cutouts, two-sided shading, reconstructed tangent convention, common texture filtering and the first eight states with four moving lights, camera, tint and translated masked geometry. Add radii .14, .23, .11, .40 m in order. Retain ambient. Sphere packet `5e77eccedd83a56b`. There are 262,267 triangles, including 34,940 masked. A fixed central 240² crop (1800,960) follows the earlier close foliage study. The new domain operation requires opaque input. Sponza checks the general hardware and previous aperture paths where that requirement fails. It is outside the opaque direct ranking.

| Kitchen key | Eligible / screened | P | O | N | B |
|---|---:|---:|---:|---:|---:|
| Pose 0 | 3957 / 5184 | 2462 | 2141 | 255 | 244 |
| Pose 6 | 3877 / 5184 | 2261 | 2007 | 244 | 240 |
| Selected tile, 0 | 36 / 36 | 36 | 36 | 14 | 14 |
| Selected tile, 6 | 34 / 36 | 24 | 24 | 16 | 16 |

## Secondary transport diagnostic

Native 3840 × 2160 M5 Pro, macOS 26.4, AC at measurement endpoints. World ordered landings, four directions per spherical light, return disabled or four cosine sites with donor sky. Reflections remain enabled. **Hardware** evaluates conventional visibility, **aperture** uses the earlier collective shortcut. Each World mean pools two opposite-order eight-state runs including first draw, dynamic updates, fallback and serial completion gaps. Startup, live presentation, input and host transfer excluded. Short runs, no steady-state confidence intervals. Godot 4.7.2 Forward+ uses one eight-state run per tier including first draw and the same positions and intensities as **point** sources. Its BRDF, screen-space indirect effects, visibility and host work differ. Neither Godot time prices spherical return.

Errors use native RGB code RMS, pooled spatial / signed change over states 0→1. Independent Cycles 4.5.2 Metal, up to six bounces, no denoising, two seeds averaged in linear light then the same display transformation. Full images have 16 total paths per pixel, crops 256. Half differences gauge reference noise, excluding shared model and truncation error. Large differences persist even when the algorithms agree with each other.

| Interior and method | Complete ms (FPS) | Allocated MB | Full | Crop |
|---|---:|---:|---:|---:|
| Kitchen, split noise | | | 24.93 / 19.37 | 13.07 / 13.97 |
| Godot Fast | 8.52 (117.38) | 359 | 91.61 / 40.21 | 79.64 / 19.43 |
| Godot Indirect | 17.74 (56.37) | 1318 | 86.53 / 42.85 | 78.27 / 19.90 |
| World, return disabled | 22.10 (45.26) | 323 | 77.39 / 35.71 | 69.17 / 35.19 |
| World, hardware | 182.45 (5.48) | 324 | 60.06 / 34.92 | 60.98 / 34.29 |
| World, aperture | 189.27 (5.28) | 395 | 60.06 / 34.92 | 60.98 / 34.29 |
| Sponza, split noise | | | 8.39 / 10.03 | 3.19 / 4.37 |
| Godot Fast | 8.58 (116.55) | 647 | 16.92 / 20.14 | 13.49 / 15.11 |
| Godot Indirect | 18.97 (52.73) | 1606 | 16.32 / 19.80 | 17.65 / 18.79 |
| World, return disabled | 161.87 (6.18) | 516 | 14.55 / 16.76 | 14.37 / 14.91 |
| World, hardware | 1590.30 (.629) | 516 | 13.73 / 17.22 | 14.29 / 17.26 |
| World, aperture | 1663.35 (.601) | 534 | 13.73 / 17.22 | 14.29 / 17.25 |

World build `871fc40d1911aeb3`. Default camera ownership is off in opaque Kitchen and on in masked Sponza. MB is maximum sampled World Metal allocation or Godot device bytes, with different accounting. Prior aperture slows the connected path by 3.7% and 4.6% respectively in these short trials. Kitchen aperture means spanned 182.32–196.22 ms (5.48–5.10 FPS), overlapping hardware at 180.73–184.16 ms (5.53–5.43 FPS). Sponza aperture means 1651.38–1675.31 ms (.606–.597 FPS) exceeded hardware 1575.38–1605.23 ms (.635–.623 FPS). Sponza's hardware return improves full spatial agreement slightly, worsens motion, and loses the crop to Godot Fast on both errors. A dense alpha workload exposes substantial remaining secondary cost. These two inputs differ on many axes. No speed ratio isolates triangle count or alpha alone.

## Can the same moving aperture serve a secondary landing?

A second experiment on Kitchen uses identical camera ownership in every route. Engine `5076307cc7078dd9`, same packet and pose order. The ordinary domain shader looks in the tile of the original pixel, checking containment of the **actual** query origin before applying its law. An alternative projects each subsequent landing into its own tile and asks the law there. Invalid depth, projection, allocated bounds or failed containment keep ordinary hardware. Projection only selects an address. It never copies a visible sample's lighting into a hidden point.

| Connected route | Complete ms (FPS) | Two means ms | GPU ms | Metal MB | Full | Crop |
|---|---:|---:|---:|---:|---:|---:|
| Return disabled | 22.04 (45.37) | 22.81 / 21.27 | 21.30 | 357 | 77.39 / 35.71 | 69.17 / 35.19 |
| Hardware | 183.42 (5.45) | 188.83 / 178.02 | 182.68 | 358 | 60.06 / 34.92 | 60.98 / 34.29 |
| Previous aperture | 200.02 (5.00) | 201.77 / 198.28 | 199.29 | 429 | 60.06 / 34.92 | 60.98 / 34.29 |
| Domain 23 | 196.73 (5.08) | 199.03 / 194.43 | 196.01 | 504 | 60.07 / 34.92 | 60.98 / 34.29 |
| Readdressed | 204.69 (4.89) | 208.47 / 200.91 | 203.98 | 504 | 60.07 / 34.92 | 60.98 / 34.29 |

Domain 23 loses 7.3% frame time to ordinary hardware before its separate 2476 ms structural compilation. Amortization adds 38.69 or .69 ms per frame over 64 or 3600 unchanged structural states. Readdressing used about 2465 ms setup. Peak process RSS rose from 163 to 593 MB and can overlap Metal. Host updates averaged .04 ms. Timings exclude counters. Godot Indirect (17.74 ms, 56.37 FPS) is 11.1× faster than Domain 23 here with much larger full spatial error and different optics.

The [reader audit](domain_readers.py) separately instruments poses 0 and 6. Each count is a receiver-light evaluation reaching the domain operation after horizon rejection. Admission means a clear, blocked or partial shape avoided the ordinary hardware shadow loop. Some admitted shapes still evaluate individual directions. A partial shape may have zero actual visible light or wholly visible support. Neither classification nor candidate count proves correct coverage. The diagnostic sends one extra ray toward the eye from the biased origin for secondary calls with valid projections. A blocker indicates occlusion at that segment, subject to endpoint offsets. This does not reconstruct camera pixel ownership. Offscreen includes invalid projection and near-plane rejection. Conditional classifications are measured in the diagnostic build only.

| Reader | Calls | Inherited admissions | Readdressed admissions |
|---|---:|---:|---:|
| Primary | 28,805,256 | 14,734,725 | 14,734,725 |
| In view, unobstructed donor | 17,566,829 | 120,190 | 6,563,558 |
| In view, unobstructed other secondary | 221,407 | 113 | 50,256 |
| Outside projection | 83,586,360 | 335 | 0 |
| In view, blocked to eye | 13,842,301 | 6,777 | 26,558 |
| All secondary | 115,216,897 | 127,415 | 6,640,372 |

Primary admitted 14,246,160 clear, 308,018 blocked and 180,547 partial shapes. Continuous moment evaluation fired for 3,663,439 clear calls and just **91 partials**. Secondary reach rose 52.12×, from .111% to 5.763%, including 71 analytically integrated partial moments versus three. Complete execution slowed. Looking up projected cells does little for the 72.55% outside projection and 12.01% occluded to the eye. The spatial index is poorly placed for this consumer. A subsequent experiment should compare a light-relative or object-relative domain lookup serving hidden donors against this low admission ceiling, and require gains including unsuccessful lookups.

## Why Kitchen is so dark

The selected tile shows the cabinet beneath overlapping illumination from the dining furniture. Compare identical input and exposure using independent Cycles depth ablations. Each depth uses two independent 128-path seeds per pixel. The depth-zero and depth-one runs verified camera corner directions to 1.3e−7, eye, global tint and sphere centre, radius and recovered radiant intensity against the packet. Object offsets agreed to Blender vector precision. Both renderers consume the same adapted materials, with Principled versus World's approximate material response, texture footprints and point coverage differences. The comparison maps linear RGB once using the packet display function and applies no exposure fit.

| Crop, poses 0→1 | Mean RGB code | Spatial / change error against direct Cycles | Against one bounce | Against six |
|---|---:|---:|---:|---:|
| World diffuse bypass 4 | 15.59 | 33.80 / 31.08 | 52.39 / 32.07 | 69.17 / 35.19 |
| World diffuse bypass 64, diagnostic | 34.44 | 4.27 / 4.99 | 27.40 / 9.40 | 46.61 / 17.37 |
| World hardware or compiled return 4 × 4 | 25.24 | 31.70 / 30.15 | 45.63 / 31.14 | 60.98 / 34.29 |

Independent means rise from 36.14 direct to 59.68 at one bounce and 76.67 at six. Respective split spatial / change RMS are 1.79 / 2.23, 6.75 / 7.08 and 13.07 / 13.97. Across 49 integer registration offsets the minimum direct error occurs at zero for both World counts. Direct underdelivery falls sharply with better angular quadrature. Even accurate direct light omits substantial redistributed energy. The first-return estimate also inherits sparse source visibility at donors. More bounces, BRDF, pixel footprint, texture filtering and reference noise remain intertwined. Display-space changes cannot be added as independent energy deficits. This diagnosis concerns the tile and poses only. Resolve individual paths and converged light orders before extrapolating to the full image.

**Decision.** Keep the retargeting experiment disposable. Its current execution is insufficiently optimized, and its broad economic potential remains inconclusive. Preserve failures of narrow direct support and multi-bounce delivery. Verify independent first ownership at shifted contacts, geometry and material invalidation, masked domains, hidden coherent support, higher precision and full physical motion on more geometry. These secondary diagnostics are outside the frozen direct-light gates. They establish neither perceptual equivalence nor a transferable joint win.

## Reproduce

From the checkout root use the [World environment](../benchmark/README.md), Python 3.12, NumPy 2.5.5, Pillow 13, Xcode command-line tools, a ray-capable Metal Mac, Blender 4.5.2 and Godot 4.7.2. Set `BLENDER` and `GODOT` to executable paths as needed. Sponza requires HTTPS and curl. Its glTF descriptor is SHA-256 checked and the packet fingerprint is printed for comparison. No personal game checkout is needed.

```sh
python3 -B world/strategy/domain_onward.py visibility
python3 -B world/strategy/domain_onward.py kitchen
python3 -B world/strategy/domain_onward.py sponza
python3 -B world/strategy/domain_onward.py kitchen --extra='--emitter-aperture --emitter-method 23'
```

Use optional `--plate /absolute/comparison.jpg` to keep one labeled visual. The two Kitchen commands compare different camera schedules. Scratch is disposable. Measurements here used individual stages and shared identical independent references across runs. Rerunning the consolidated commands on later source can change build fingerprints, timing and marginal contacts. The [runner](domain_onward.py) prints per-frame timings, allocation and separate verification errors. The [reader diagnostic](domain_readers.py) modifies only a temporary build.
