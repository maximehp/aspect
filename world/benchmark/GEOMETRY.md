# Geometry competitors

[Integrated measurements](../RESULTS.md) · [Godot clocks](../../benchmarks/aspect-world/third-party/RESULTS.md) · [Comparison protocol](README.md#comparison-protocol)

## What runs

* World full detail keeps authored order and culls translated draw bounds plus contiguous ranges. Use `whole` to remove range culling. Use `cluster` for a centroid tree split along the longest axis. Its 512-triangle leaves get independent frustum tests. Construction is charged at load. Reordering can change ties and secondary hits. This control measures spatial grouping without coarser substitutes, GPU traversal or occlusion.
* The external comparison uses official Godot 4.7.2 Metal Forward+ Fast on the expanded packet. Full retains the original triangles. The additional [ImporterMesh](https://docs.godotengine.org/en/stable/classes/class_importermesh.html) path constructs reduced index levels per draw. Godot selects detail using its [viewport threshold](https://docs.godotengine.org/en/stable/classes/class_viewport.html#class-viewport-property-mesh-lod-threshold). It still shades a native 3840 × 2160 target. Label reduced geometry explicitly. A projected error threshold does not certify appearance or preserve holes. There are no authored [group visibility ranges](https://docs.godotengine.org/en/stable/tutorials/3d/visibility_ranges.html) or baked occluders.

## What remains competitive and unmeasured

[Epic's Nanite assemblies and voxels](https://dev.epicgames.com/documentation/en-us/unreal-engine/nanite-foliage) combine reusable component placement with aggregate voxel bricks where small disconnected geometry loses shape under triangle reduction. [Area preservation](https://dev.epicgames.com/documentation/unreal-engine/nanite-technical-details) can dilate simplified geometry. Matching total area alone cannot ensure the same openings at successive depths. A useful Aspect comparison would retain prototype-local opacity and material response by direction, with exact descent on uncertain rays. Test camera, light, diffuse and mirror consumers separately. Include transition motion, update cost, resident bytes and data brought in on abrupt turns. No Unreal timing or matched importer exists here.

[Greene, Kass and Miller](https://research.adobe.com/publication/hierarchical-z-buffer-visibility/) combine spatial bounds with a multiscale depth buffer. For World reversed depth, each coarse cell needs the minimum child value including empty depth. Cull only if every touched cell is strictly nearer than the closest possible instance point. Masked holes, ties and near-plane crossings can force descent. Last-frame hits can propose occluders but independently moving blockers require current confirmation. Charge current depth construction and retests. Compare compressed bounds and survivor dispatch against the existing [Metal mesh-stage screen](../engine/CAMERA.md) and [Apple object-stage grouping](https://developer.apple.com/videos/play/wwdc2022/10162/). Neither Hi-Z nor Apple sample performance is measured by the CPU cluster control.

## Reproduce

Use the [benchmark scratch procedure](README.md). Set B to the absolute World benchmark directory, TRAIL to the expanded forest packet and PLACED to its instanced counterpart. The second invocation validates all triangle bindings, textures, UVs, transformed positions and normals within CPU tolerances, and motion before looking up external results by expanded input. Placement rounding can still change images. Split runs wait between passes. Their first GPU interval includes the acceleration update and point maps, their second estimates diffuse return, and their last measures camera work. Submitted triangles count raster submissions across passes. They exclude traversed acceleration geometry. Omit the first interval from split averages only.

```sh
python3 "$B/scratch.py" python3 "$B/common.py" "$TRAIL" . clock trail mixed 48 whole cluster default --split
python3 "$B/scratch.py" python3 "$B/common.py" "$PLACED" . clock trail mixed 48 default --expanded "$TRAIL" --split
```

Repeat with packet and jumps. Compare separately saved images through the full mixed prefix at 0, 1, 31 and 32 using common.py score against the expanded Cycles scene. Never supply local prototype vertices as world-space reference geometry. Compare cold starts with replay. Retain compact summaries only.

## Spatial grouping test

Frozen World f0ab005837fa7bd5, AC on M5 Pro, native mixed trail, 48 requests, serial completion including the first. One traversal each in the order shown. An earlier run of original ranges averaged 15.27 ms (65.5 FPS), so small differences require repeats. Launch includes source loading, pipeline construction and acceleration setup through the first completion. GPU columns exclude first and use separate waits. Triangle counts include camera submissions and six-face map invocations. Peak RSS and Metal overlap.

| Route | Mean ms (FPS) | p95 ms | Launch ms | Peak RSS MB | Submitted M | Map / return / camera GPU ms |
|---|---:|---:|---:|---:|---:|---:|
| Whole draws | 15.95 (62.7) | 17.23 | 2555 | 2892 | 29.28 | 3.60 / 0.14 / 11.67 |
| Reordered clusters | 15.60 (64.1) | 16.94 | 4085 | 4363 | 16.72 | 3.80 / 0.14 / 10.96 |
| Original ranges | 14.25 (70.2) | 15.86 | 2252 | 2892 | 17.93 | 3.61 / 0.13 / 10.15 |

All intervals missed. Metal sampled 5551 MB in each. Original ranges took less time despite submitting more triangles than clusters. Mean host update through submit rose from 0.48 to 0.64 ms on clusters, alongside a slower camera. No cluster adoption. Earlier specialized restarted rays gave 13.34 ms (75.0 FPS), with different optics and a cutout limit. Godot Fast took 42.56 ms (23.5 FPS), 2.99× original range time. Different optics prevent an equal-quality speed claim. See [World](../RESULTS.md) for current rates and [Godot](../../benchmarks/aspect-world/third-party/RESULTS.md) for generated LOD costs.

The three rows rounded to identical spatial / signed-change RMS versus independent Cycles draws on mixed smooth (36.69 / 39.85) and jump (35.38 / 41.81). Godot Fast gave 38.04 / 45.13 and 37.34 / 52.24. Reference half disagreement was 11.28 / 15.47 and 11.17 / 15.76. Whole and original matched four captured images. Reordering clusters changed 311 pixels across those images, peaking at 176 display codes. Seven pixels exceeded 30. Check visibility ownership, filtering and overlap before treating them as interchangeable.

## Tree count

Use garden.py cases fixture, base and canopy, 480 poses, default seed, generated both ways. Pass each name as the comparison label with `packet 48 default --split`. For Godot use the expanded packet, Fast rate and poses 0–47, without mesh simplification. All use the AC depth-one native conditions above. Previous is automatic f0ab0058. No faster earlier controls or matched Cycles images exist on these prefixes. Obtain separate motion pairs, especially reflected and refracted views, before ranking fidelity. Fast lacks corresponding glass, return and reflection work. See [Godot startup and tails](../../benchmarks/aspect-world/third-party/RESULTS.md#woodland-controls).

| Input | Previous ms (FPS) | Expanded | Placed | Godot Fast | Godot / placed | Metal MB expanded → placed |
|---|---:|---:|---:|---:|---:|---:|
| 600-triangle optical fixture | 2.55 (392.2) | 2.58 (388.0) | 2.61 (383.4) | 3.66 (273.5) | 1.40× | 92 → 92 |
| Base, 6.25M triangles | 7.47 (133.9) | 7.39 (135.4) | 7.39 (135.3) | 12.09 (82.7) | 1.64× | 1090 → 471 |
| Canopy, 20.69M | 11.70 (85.5) | 11.00 (90.9) | 10.51 (95.1) | 27.75 (36.0) | 2.64× | 3228 → 471 |

Only the first fixture interval missed for World. Every tree interval missed. Current expanded / placed completion p95 was 2.75 / 3.44, 7.33 / 7.39 and 10.64 / 10.18 ms, respectively. The fixture removes plants. It separately tests repeated boxes, metal, moving objects and glass. [Placement checks](../engine/INSTANCES.md) found large local differences.

Base → canopy adds seven tree placements to three with the same forty ferns, lights, materials and identical pose stream. This includes real changes to occlusion. Both formats choose layered raster at base and query depth at canopy, so whole-frame growth includes a representation change. Placed storage keeps 2.07M triangles in both scenes.

| Input | Submitted M, all raster passes | Expanded map / return / camera GPU ms | Placed map / return / camera GPU ms | Launch expanded → placed ms |
|---|---:|---:|---:|---:|
| Fixture | 0.0024 | 0.07 / 0.09 / 1.80 | 0.08 / 0.09 / 1.67 | 64 → 359 |
| Base | 17.86 | 2.49 / 0.12 / 4.24 | 2.49 / 0.12 / 4.48 | 457 → 263 |
| Canopy | 12.08 | 2.57 / 0.12 / 7.74 | 2.64 / 0.12 / 7.81 | 1319 → 410 |

Separate warm split runs exclude first. Launch includes first, excludes import and is sensitive to pipeline caches. Placed and expanded submit the same triangle counts. Shared trees flatten storage growth but leave camera work. Repeat in alternating order with a fixed map route before attributing a small time difference to placement.
