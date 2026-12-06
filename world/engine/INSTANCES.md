# Shared local geometry

Use the ordinary portable packet for external renders and the established speed baseline. Add `--instances` to the World glTF importer or garden generator when reducing memory and initial tree construction matters. The primary player consumes the packet automatically. This is an experimental storage choice. It has no demonstrated general frame-time or matched-quality advantage.

The packet marks `instances: true`. A draw references an index span and may supply three rows of an affine local-to-scene matrix. Absence means identity. glTF nodes reuse a primitive by mesh, primitive and determinant sign. Negative determinants reverse triangle winding before sharing. Materials and offsets belong to the placement. The garden generator shares original mesh arrays and identically sized box geometry across different finishes. Prebatched ground cover remains baked. Independently translated groups and nested authored translation tracks work as before. Animated rotation, deformation, skinning and EXT_mesh_gpu_instancing remain unsupported.

Each unique span has one local vertex/index payload and one bottom-level ray tree. The top level uses the affine placement plus current edit translation. A hit resolves through its instance and primitive to the correct material. Camera and raster light passes reuse the same vertices, applying placement before projection. Normals use the normalized inverse transpose. UV differences, alpha texture, intrinsic material maps and topology survive placement. Ray footprint and tangent edges use the placement linear map. Lobe orientation, lamp visibility, returned radiance and the visible owner depend on current surroundings. These remain per consumer. Flat shaders compile out the transforms and retain 128-byte hit records. Placed records take 240 bytes. Camera draws keep authored order for ties and chunk culling. This version does not collapse draw calls, remove projection work or support optional cluster reordering on compact input.

## Isolated instance screen

M5 Pro, macOS 26.4, AC, automatic routing, native 3840 × 2160, packet poses 0–47 at depth one including first and gaps, excluding loading and display. This isolates placement before subsequent hierarchy changes. Compare [integrated results and common physical errors](../RESULTS.md), [Godot](../../benchmarks/aspect-world/third-party/RESULTS.md). Time is ms (completed FPS). Memory is sampled Metal allocation in decimal MB, separate from overlapping RSS.

| Workload | Flat | Placed | Metal flat → placed |
|---|---:|---:|---:|
| Trail with one of thirteen repeated tree placements | 8.42 (118.8) | 8.66 (115.5) | 2865 → 789 |
| Six | 11.56 (86.5) | 11.64 (85.9) | 3984 → 789 |
| All thirteen | 15.78 (63.4) | 16.63 (60.1) | 5551 → 789 |
| Mirror, glass and moving box fixture | 2.86 (350) | 2.61 (383) | 92 → 92 |

The thinning control keeps all buffers resident, deleting draws [1+3n,40) only. Placement changes also change visible overlap. Every historical forest deadline was missed. Full forest means pool opposing orders (flat 15.76 and 15.79, placed 17.37 and 15.88). First / p95 ranges are 45–51 / 15.87–15.88 flat and 44–45 / 16.08–17.73 placed. RSS fell from 2897 to 449 MB. Player entry through engine init took 2.27–2.69 s flat and 0.70–1.01 s placed. These runs exclude packet generation. Startup still scans placed triangle coordinates for tight bounds. Fixture and thinning use single runs without comparable external clocks or physical references. Build those exact inputs in Godot and Cycles before inferring speed at equivalent quality.

On the full trail the preceding automatic default took 15.46 (64.7), older specialized restart 14.49 (69.0) with different optics. Godot Fast took 43.96 (22.7), 2.79× flat and 2.64× placed time. Its shadows, materials and synchronization differ. Ordinary trail lacks matched physical pairs. Separate warm split GPU measurements with waits gave flat → placed point maps including hierarchy 3.62 → 4.10 ms, return 0.137 → 0.153 and camera 11.56 → 11.43. There is no matched Godot stage clock. Both submitted the same 20.57M mean camera triangles. Instancing alone has no path to 4.167 ms here. Build shared conservative visibility and optical detail levels once per prototype to skip projecting entire groups. Account for top-level traversal, movement and opacity across transitions.

CPU verification checked all 108M ordered forest corners. Bindings, UVs and edits agree. Maximum position component difference is 1.91 micrometres and unit-normal component difference 2.39e−7. Geometry shrank from 1352 to 129 MB (36.08M → 3.48M stored triangles, 58 trees for 1420 placements). The fixture has five trees for fifty placements. Reordering arithmetic, precision and tree intersection can still change visibility. In four separate native captures (0,1,31,32), forest RGB RMS ranged 0.24–0.38 codes with a 205 peak, fixture 0.79–0.87 with a 122 peak. This fails exact equivalence.

## Reproduce

Run from the project root inside disposable storage with absolute paths. Set W to the World source, C to the pinned Plants cache, B to a disposable copy of engine built with build.sh. Generate the same two packets with garden case fixture for the small control. For trusted glTF repeat the same import command with and without --instances. Leave flat input available to Cycles and Godot.

```sh
python3 "$W/workloads/garden.py" forest flat --cache "$C"
python3 "$W/workloads/garden.py" forest placed --cache "$C" --instances
python3 "$W/engine/check_instances.py" flat placed
for p in flat placed; do
  "$B/world" --scene "$PWD/$p/scene.json" --out "$PWD/$p-time" --count 48 --auto --normals --glass --reflect
done
python3 "$W/check_import.py"
ASPECT_ENGINE="$B/world" python3 "$W/check_optics.py"
```

Reverse order with fresh output names. For split controls add --stages and omit first. For capture runs repeat --save-frame for each index. Remove scratch after extracting aggregates. Four malformed inputs (missing format marker with affine data, nonboolean marker, singular matrix and missing rows) were rejected.

## Local failures

At trail pose 31, 699 pixels differ by more than ten RGB codes. A disposable primary ownership probe hashed draw and within-draw triangle into 24 bits. It distinguished 126 of these, including the maximum at (2341,45). Hash collisions remain possible. Replacing output by only the mapped normal differed at 135. Primary direct alone differed by over ten at 671. The counts overlap. Coverage is one failure. Separate depth bias, cutout filtering and sidedness before blaming the others on placement. Repacking the flat geometry with identity per-draw instances kept every pixel within one code, so regrouping acceleration trees alone does not explain this result.

In the box fixture at pose 32, the maximum at (2878,781) changes from sky to a solid owner. All other 4,814 large differences were glass pixels with matching primary ownership hashes, quantized normals, primary direct and primary ambient/return probes. Identity placements reproduced this fixture exactly. Test branch choice inside glass separately from edge drift.

A second probe put the draw number in the unused offset w component and returned the reflected owner, first transmitted owner with interface status, and final transmitted owner as RGB. Every one of those 4,814 pixels switches its first transmitted landing between draws 5 and 17 (zero based). These are the stone top and glass underside. Both are authored at y = 0.05 m. Flat float vertices store both at 0.050000000745. Applying the compact float transform on CPU gives 0.050000011921 for the glass, an 11 nm gap. Either winner occurred in either representation. The one-owner model can therefore change optical response across a contact under transform and traversal rounding. Preserve both sides of an actual contact and distinguish it from a genuine gap. A larger global ray bias would also erase narrow openings.

The added analytical witnesses in check_optics.py passed on the isolated implementation. One reused sheet supports mirror, cutout, transmission, moving raster and queried shadows. In the oblique slab, a green target only 48 mm wide is centred on the ray after both refractions. The sheared nonuniform front and back placements reach it. Both host and shader paths use the inverse transpose for transformed normals. Entry and exit still infer side from unperturbed shading normals, which can be wrong near a smooth silhouette. Check true geometric orientation and adjacent media. Godot has no matching contact or slab probes yet. Port those witnesses before comparing their handling.
