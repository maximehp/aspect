# Aspect World

For four native Kitchen frames see the [execution study commands](strategy/EXECUTION_RUN.md). The opt-in L256 experiment evaluates direct light in compute with a reusable strip of storage. See [spatial sharing](strategy/SPATIAL_OPT.md), [host integration](strategy/HOST_EXEC.md) and [replay checks](strategy/EXECUTION_CHECKS.md). World defaults and SDK interfaces remain unchanged.

Start with [integrating positive contributions](strategy/README.md#integrating-positive-contributions), [public replay](strategy/POSITIVE_CHECKS.md) and the [finite-light correction](strategy/SPHERE_LIGHTS.md). The player default has not changed. Positive response trials compile disposable variants.

The previous cycle covers [reducing the remaining integration domain](strategy/README.md#reducing-the-remaining-integration-domain). Reproduce the [discrete schedule](strategy/SURVIVOR_RUN.md), [continuous experiment](strategy/SURVIVING.md#reproduction), [external host](strategy/CYCLES_CONTACT.md#reproduce-and-inspect) or [public checks](strategy/RESIDUAL_CHECKS.md). These use disposable builds. No player or default changes are required.

For the underlying work see [learning visibility from ray contacts](strategy/README.md#learning-visibility-from-ray-contacts). Run the [progressive World replay](strategy/PROGRESSIVE.md#reproduction) for a native frame including its prior updates. See [staged checks](strategy/PROGRESS_CHECKS.md) and [separate host comparisons](strategy/NATIVE_HOST.md). These opt-ins modify disposable builds. Keep their failures and the guarded comparison separate.

For the preceding work see [compiling optical visibility](strategy/README.md#compiling-optical-visibility). World retains the same default. Method 36 is the practical finite-light baseline. In eligible native hard-ray packets add `--optical-policy 1` to test local choices within that method. The [policy study](strategy/POLICY.md) names the additional, disposable variants. Reproduce the [independent checks](strategy/VISIBILITY_CHECKS.md) before attributing differences to visibility.

The preceding [collective angular integration](strategy/README.md#collective-angular-integration) queue is opt-in. Use [complete frames](strategy/COLLECTIVE.md), [the fourth public check](strategy/QUEUE_CHECKS.md), [discovery cost](strategy/REACH.md) and [equal-input comparisons](strategy/FAIR.md) together. Leave the queue disabled for the prior hardware and compiler controls.

The [previous investigation](strategy/README.md#persistent-visibility-and-material-response) compares reusable visibility and material reductions with ordinary hardware rays, Cycles MetalRT and Godot. These routes remain opt-in. For finite direct-only checks specify `--hard-rays --bypass --no-reflect --no-glass`. Verify the printed reflection, glass and indirect settings. Earlier Kitchen bypass clocks include eligible metallic return.

Start with [exposed contours and occupied receivers](strategy/README.md#exposed-contours), [moving apertures](strategy/README.md#moving-apertures) and [signed partial visibility](strategy/README.md#partial-visibility). Compare experimental optical operations with conventional hardware rays as required accuracy rises, with independent physical errors and separate Godot context.

The [collective transport studies](strategy/README.md#collective-transport) compare experimental receiver sharing, finite lights and paired transmission inside hard rays. Each includes reproduction instructions and limits.

See the [three directions](strategy/README.md), [matched game replay](strategy/GAMES.md), [public foliage comparison](strategy/RESIDUAL.md) and [matched accuracy protocol](benchmark/README.md#equivalent-accuracy). [World hard rays](strategy/RAYS.md) is the production path. Mapped O1 remains a separate conventional control.

[Play Analytic Foundry](../Play%20Analytic%20Foundry.command) · [Direct beam bounds](compiler/BEAMS.md) · [Selective contact refinement](compiler/SELECTIVE.md) · [Native solid intersections](compiler/gallery/ANALYTIC.md)

World is the integrated Metal reference renderer for [Aspect](../README.md). Reuse individual operations through the [SDK](../sdk/README.md). See [technical comparisons](ADVANTAGES.md) and [dependency boundaries](../sdk/PROVENANCE.md).

[Weighted optical transfer](compiler/WEIGHTED.md) · [Comparisons against O1](compiler/WEIGHTED_RESULTS.md) · [Stable contact checks](compiler/ORDERED.md) · [Play Foundry](../Play%20Foundry.command) · [Profiles, solids and edge evaluation](compiler/gallery/FOUNDRY.md)

[Optical compilation](compiler/OPTICAL.md) · [Native comparisons](compiler/OPTICAL_RESULTS.md) · [Adaptive geometry](compiler/README.md) · [Geometry comparisons](compiler/RESULTS.md)

[Play Meridian](../Play%20Meridian.command) · [Continuous geometry and tessellation comparison](compiler/gallery/README.md) · [Directly author disks and annuli](compiler/AUTHORING.md)

[Play I Am Good](../Play%20I%20Am%20Good.command) · [Native gameplay and physical comparisons](adapters/games/README.md)

[Neutral host interface](engine/LIVE.md) · [Metal texture bridge](adapters/godot/native/README.md) · [Live Godot game](adapters/godot/README.md) · [Game benchmark](adapters/comparison/README.md)

Use external games to test adoption and integration costs. The standalone importer below supports independently authored environments. Generated triangle workloads are retired. Small fixtures are for isolated correctness only.

[Imported Godot measurements](../benchmarks/aspect-world/third-party/RESULTS.md) · [Comparison protocol](benchmark/README.md#comparison-protocol)

[Launch the reference player](Launch.command) · [Measurements](RESULTS.md) · [Open failures](OPEN.md) · [Benchmarks](benchmark/README.md)

Double-click Launch.command on a Metal Mac with Xcode command-line tools. Choose an interior, Truck Town or a trusted external model. The [default](default.args) traces hard point-light visibility for primary and secondary shading. It retains compatible material specialization and resolves camera ownership before shading ordinary flat cutout packets. It traces donor hits, sharp metal reflections and limited transmission. The default diffuse reconstruction can leak through blockers. It has no physical error bound. Open the scene picker without choosing a rendering mode. The command-line controls below remain available for comparisons. Space starts or pauses motion. The renderer produces 3840 × 2160 stores even when the window is scaled. Use the [joint speed and accuracy comparison](benchmark/README.md#comparison-protocol). The former fixed deadline is diagnostic.

Drag to look, move with WASD and change height with Q/E. Select lights with 1, 2 or N and move them with IJKL and O/P. Tab selects a group. Arrows and comma/period move it. Brackets adjust roughness. Shift increases the step. B toggles indirect return, R resets edits and Escape exits.

The [paired comparisons](benchmark/README.md) measure the tradeoff. Dense contact alone changes both indirect lighting and motion error, with mixed results across the two interiors. Four rough samples improve the measured indoor errors over sharp local contact but add ray work. The launcher keeps the simpler reflected path for interaction. Neither preset establishes physical equivalence. See [failed replay and remaining tests](OPEN.md).

See the [combined review](strategy/RAY_REVIEW.md) for attribution, independent image checks and known losses. Live game adapters have [their own switches](strategy/RAY_GAMES.md). Packet rendering uses mesh UVs. Hard packets reject triplanar cutout coverage. Opaque projected inputs warn before UV substitution. Live triplanar ray parity remains open.

## Run from the checkout root

```sh
world/Launch.command benchmarks/aspect-world/assets/first/scene.json --default --play
world/Launch.command benchmarks/aspect-world/assets/second/scene.json --rough 4 --play
world/Launch.command benchmarks/aspect-world/assets/second/scene.json --mapped-o1 --play
world/Launch.command /absolute/path/model.glb
python3 world/benchmark/routine.py check
python3 world/benchmark/routine.py time --world first
```

Pass the following after a packet path and `--default`. Check the reported policy on startup. Do not combine independent diagnostic alternatives without checking support.

* [Camera and landing controls](strategy/RAYS.md) include `--no-camera-owner`, `--ordered-landings`, `--ceiling-landings` and the different nearest-hit policy `--hardware-landings`.
* [Binary shadows](strategy/RAY_GEOMETRY.md) automatically specialize eligible opaque point packets. `--dynamic-mask` keeps the previous mask code. `--shadow-opaque` explicitly requests specialization. `--shadow-group` or `--shadow-charts` build separate experimental geometry with observed mismatches.
* [Receiver return](strategy/RAY_PHYSICAL.md) uses `--surface-bounce 16 --donor-sky` on supported flat triangles. It samples actual donor visibility and adds expense. For [sphere lighting](strategy/FINITE.md) set positive light `radius` in the pose data. This selects eight emitter and four receiver directions by default. Use `--emitter-samples 16` for a different quadrature or add `--emitter-shared` to test whole-source blockage. Penumbra steps remain.
* [Longer transmission](strategy/GLASS_PATH.md) uses `--glass-interfaces 8` on ordered flat triangles. Treat separate air interfaces only. Reflected energy, volume and transmitted shadowing remain incomplete.
* Experimental packet switches include [shared receiver return](strategy/COLLECTIVE_RETURN.md) (`--return-patch 4` with compatible surface bounce), [spherical aperture integration](strategy/COLLECTIVE_LIGHT.md) (`--emitter-aperture` with sphere lights) [moving receiver apertures](strategy/DOMAIN_LAW.md) (methods 20 through 24 with opaque packet prerequisites) and [paired dielectric transfer](strategy/COLLECTIVE_GLASS.md) (`--glass-family 4 --camera-owner` with extended transmission). Use the linked configurations separately. Each changes the work and can change the image. None is a live adapter option.

The [routine checks](benchmark/README.md) print results and clean their own scratch. Run `python3 world/budget.py --additional 126597561` to include selected review media outside the checkout against the 2 decimal GB limit. Update the count as selections change. On 5 December this includes 126,081,760 previous bytes, 239,227 bytes for two execution plates and 276,574 bytes for two Cycles plates. The spatial and continuous examples are already counted inside the checkout. Generate other captures only for inspection in disposable scratch.

The launcher builds the same source in a temporary directory, runs a window and removes its build, logs and imported packet on exit. This keeps separately built benchmark executables stable. Passing only a path selects the suggested view. Pass --default first to combine the suggested settings with --play or --count. Use --mapped-o1 to request conventional filtered maps, or prefix historical low-level experiment flags with --legacy-packet. For low-level diagnostics build with `world/engine/build.sh` and use `world/engine/world` directly. Keep shared.h and all Metal shader files beside it. Rebuild after source changes. Ray paths need Metal render ray support and tier 2 argument buffers. Use a fresh output directory. Omit capture for timing. Repeat --save-frame N to retain selected offline stores only. Supply --frames to override the adjacent frames.json. Use --window --play for continuous presentation. The bare executable and launcher share the hard-ray profile. Startup names the direct visibility and return approximation. Supplying incompatible historical settings stops the launch.

Each CSV row spans current pose updates, submission and synchronous completion. GPU service comes from command buffer timestamps. PNG readback and encoding occur afterwards. Include the gaps between rows when estimating throughput. Startup, first use, steady operation, diagnostic --stages command splits and window presentation are distinct. allocated_bytes samples Metal allocations and excludes other backing. Check present.csv for callbacks and missing timestamps. Window refresh, scanout and input latency need independent tests.

## One renderer, independent comparisons

The player accepts [shared mesh placements](engine/INSTANCES.md) automatically when the World importer or generator writes an `--instances` packet. This optional format shares storage and ray trees, with measurable placement differences. Keep the expanded packet for external comparisons. See [geometry controls](benchmark/GEOMETRY.md) for Godot mesh detail levels and World cluster tests.

All routes consume the same current camera, translations, tint and lights. No scene name selects a budget. Triangle rasterization resolves native primary visibility with one centre sample, alpha testing and a depth buffer. Mip generation explicitly completes before rendering. The map path renders six point views per light. The default diffuse approximation redistributes 96 angular samples per light into six directional lobes at each of 32³ sites. Pure raster variants omit hit records, acceleration builds and ray bindings. Ray variants reuse static per-group triangle trees and rebuild the translated instance hierarchy every frame. No image history is reused.

| Switch | Change |
|---|---|
| --bypass | Direct plus ambient. Skip diffuse return. |
| --occluded | Trace donor visibility and sky in the first field. Use without a gather mode. |
| --near, --gather, --probes | Choose one. Trace 64 directions per site for local contact, full gathering, or conventional full gathering without the first donor field. Each enables reflections. |
| --reflect, --no-reflect | Enable sharp metal hits or isolate diffuse gathering without those hits. |
| --rough 1, 4 or 16 | Replace sharp metal hits with this many GGX samples. Enable reflection too. |
| --normals | Apply linear tangent-space normal maps on primary, donor and secondary surfaces. |
| --glass | Trace a dielectric reflection and refracted landing. A back-facing transmissive second interface can bend the ray again. |
| --hard-rays | Default. Native primary raster coverage, alpha-aware visibility segments and traced secondary owners. See [ray profiles](strategy/RAYS.md). |
| --ordered-landings | Exhaustively rank covered triangle candidates. The default already does this for placed triangles, nonstandard estimators and ellipse packets. Analytic radial solids have a separate contact policy. |
| --ceiling-landings | Use the nearest accepted carrier as an empirical depth ceiling and replay through its depth, preserving the near endpoint. Automatic on ordinary flat hard point packets. Use exhaustive replay for verification. |
| --hardware-landings | Conventional fast comparison using native closest with programmable cutouts. Unspecified ownership on ties. It can change visible results. |
| --mapped-o1 | Explicit comparison with filtered point maps and ordinary material specialization. |
| --legacy-packet | Start from the historical low-level controls for diagnosis. Most old map, probe and approximation options below require this switch. |
| --shadow-size 128, 256, 512 or 1024 | Point map side in texels, default 512. |
| --plane-shadow | Adjust primary depth comparisons by the receiver plane. Combine with --ray-direct for selective repair at uncertain taps. |
| --ray-direct | Hard visibility segments for camera and reflected direct lighting. |
| --ray-donors | Sample donor first hits by ray instead of reflective maps. |
| --ray-maps | Generate point depth by restarting after rejected cutouts. Layer 64 blocks. Implies traced donors and excludes --layered. |
| --query-maps | Same [map settings](engine/VISIBILITY.md). After the first rejection, resume near that depth with a Metal intersection query that checks coincident candidates and has no layer cap. Direct and secondary paths retain their existing limits. Run `python3 world/engine/check_query.py` after building to check moving cutouts against analytic depths and layered raster. |
| --math-effort 0, 1 or 2 | [Experimental shadow geometry](compiler/README.md), off, within draws or across compatible draws. Use --legacy-packet --auto --reflect --normals --glass with an expanded packet. |
| --math-error e | Maximum permitted two-sided geometric distance in packet units, default zero. Does not bound radiance or temporal error. |
| --math-merge-only | Grouping control with effort 2. |
| --auto | Under --legacy-packet, enable reflections, normals and glass separately. Select layered raster or query maps and specialize the camera. Explicit map switches take priority. See [selection and limits](engine/CAMERA.md). |
| --specialize-camera, --full-camera | Omit reflection and transmission branches on draws with both material factors zero, or force the general camera shader. Sampled RGB can differ. See [measurements](RESULTS.md). |
| --alpha-rays | Respect cutouts on --ray-direct segments. |
| --layered | Batch admitted point faces into an array render pass. |
| --cluster, --whole-draw | Repartition expanded geometry by centroid or disable chunk pruning. |

The [lighting study](lighting/README.md), [workloads](workloads/README.md) and [independent comparisons](benchmark/README.md) exercise this engine. See [asset credits and modifications](../benchmarks/aspect-world/assets/README.md). The room images adapt [Wig42’s Grey & White Room](http://www.blendswap.com/blends/view/75795) under [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/), with converted geometry, materials, animated lighting and a new camera. See [woodland credits](workloads/) for the outdoor images.

## Import and animate

The picker accepts trusted GLB, glTF or scene.json. Conversion needs Python with NumPy and Pillow. Set ASPECT_PYTHON or use the launcher's existing offline uv cache. Keep reusable packets by invoking the converter directly.

```sh
python3 world/import_gltf.py model.glb my-model --eye 0 2 5 --target 0 1 0 --animation 0 --fps 60
world/Launch.command my-model/scene.json --near --normals --glass --play
```

Omit --animation for procedural object motion. Repeat --move-node INDEX to animate selected subtrees independently. Otherwise instances cycle through eight groups. An explicit clip accepts translation-only LINEAR and STEP channels, including nested transformed parents. It samples up to 1,024 poses with endpoint clamping. fps controls sampling, while playback advances one pose per completion. Camera, tint and lights still follow generated motion. Inspect audit.json for substitutions. Use --strict to reject reported substitutions. Auto framing can miss enclosed interiors.

Use the [original packet contract](../benchmarks/aspect-world/INPUT.md) with optional additions. Each material may include normal (linear UV0 image path), normalScale (1), transmission (0 to 1, default 0) and ior (at least 1, default 1.5). The converter reads normalTexture, KHR_materials_transmission scalar and KHR_materials_ior. A pose may replace the legacy pair with lights, an array of 1–32 objects containing position and power RGB intensity in the same units. Count may change. Allocate for the largest pose. Use current world translations in offsets indexed by draw object. Preserve licensing when redistributing any derivative.
