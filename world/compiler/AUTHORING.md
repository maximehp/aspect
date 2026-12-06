# Direct continuous input in World

A standalone World packet can contain affine disks and annuli, alongside imported mesh draws or on their own. Write the two files below in one directory and open `scene.json` with [World](../README.md). Coordinates use the [packet units](../../benchmarks/aspect-world/INPUT.md). This minimal input illustrates the format. It is reserved for correctness checks.

`scene.json`

```json
{
  "materials": [
    {"base":[0.6,0.4,0.1,1], "metallic":0, "roughness":0.5, "cutoff":-1}
  ],
  "ellipses": [
    {"center":[0,0,2], "u":[0.9,0.15,0], "v":[0.25,0.56,0],
     "inner":0.4, "material":0, "object":0}
  ]
}
```

`frames.json`

```json
[
  {"eye":[0,0,0], "forward":[0,0,1], "right":[1,0,0], "up":[0,0.5625,0],
   "lights":[{"position":[0,0,0], "power":[8,8,8]}],
   "tint":[1,1,1], "ambient":[0,0,0], "offsets":[[0,0,0]]}
]
```

The surface is `center + offsets[object] + x u + y v` for `inner² ≤ x² + y² ≤ 1`. Independent vectors u and v permit rotation, anisotropy and shear. The local normal follows u × v before ordinary two-sided shading. Texture coordinates are `((1+x)/2, (1+y)/2)`. Omit inner for a solid disk. The axes and inner ratio are fixed at load. Move the surface with offsets. Supply the usual mesh files only when also using mesh draws.

## How it renders

[Lowering](../engine/ellipses.h) appends four vertices and six indices per domain, 152 bytes of raw geometry. The two triangles cover the bounding parallelogram for rasterization and native ray traversal. The curved edges remain quadratic through evaluation. No polygon count controls curvature and no sampled silhouette texture is required. The material variant carries inner² and still applies authored cutouts. Ordinary scenes compile without the quadratic predicate.

The [camera, raster depth, donor and landing shaders](../engine/world.metal) and [ray map visibility](../engine/raymaps.metal) test the same domain at their own samples. Imported geometry and these surfaces share visibility, shading and motion through World. The fitted mesh optimizer must preserve these masked draws, including holes. Authoring bypasses shape discovery. This first path does not fit ellipses to meshes or share a recovered conic field across lighting queries.

Support is analytic at a queried position in real arithmetic. Raster and map coverage still sample discrete positions and use finite precision. Very narrow rings, grazing views, extreme scales, coincident hits and filtered edges can fail. Ray restart paths can skip equal-depth hits or reach the 64-layer limit. The ordinary diffuse field can leak. There is no analytic pixel integral, finite area emission, general curved surface evaluator or proven speed advantage. A thin ring can waste almost all carrier work. Shapes are specific to World packet loading. Other importers need explicit support. Avoid unsupported exchanges that drop them.

Use the ordinary default or layered and query maps. For direct visibility rays enable `--alpha-rays`. World rejects the live host, gathering and occluded transfer routes that could treat the carrier as solid. Optional depth filtering and bias can still change shadow shape.

## Recheck

With NumPy and Pillow installed, build World and run this isolated test. Use a fresh executable with matching headers and shaders. Captures are temporary.

```sh
sh world/engine/build.sh
python3 world/compiler/check_ellipses.py world/engine/world
```

On Apple M5 Pro the loader and shaders passed two translated poses with moving light, an oblique annulus basis and a disk behind the hole. An independent double plane intersection and basis inversion checks front identity at native camera centers and depth on the relevant +Z face at 128². It excludes samples within 0.0001 in squared normalized radius of a boundary. Layered raster and query maps passed. A third run replaced the disk with an ordinary two-draw opaque backdrop. The compiler merged its two draws for depth and preserved the annulus as fallback. The same independent camera and depth checks passed. Coincident axes were rejected after replacing a float cross product that admitted equal axes under contraction. The existing ordinary moving cutout and camera order fixture passed separately. These are isolated correctness checks. They establish neither physical image agreement nor throughput. There is no external benchmark for this fixture.

The same check passed secondary ownership through a planar mirror. It unfolds two hidden emitting surfaces, includes the shader’s 0.0003 origin offset and classifies the reflected annulus, disk and misses independently. Automatic layered and query map configurations passed both translated poses at more than 8.29 million native centers each, excluding narrow bands around the three radial boundaries. This leaves boundary behavior, rough reflection, refraction and general transport accuracy open.

## Additional authoring paths

[Meridian Foundry](gallery/FOUNDRY.md) adds coaxial profile solids, adaptive revolution, extrusions and Boolean composition. Per-domain `interiorSides` separates ordinary opaque interiors from precise planar edge strips. The independently selectable packet key `firstLandings` attempts a native nearest hit before falling back to full candidate traversal after rejection. See the Foundry comparison for required flags, motion and remaining precision limits.
