# Aspect

Start with [executing collective transport](world/strategy/README.md#executing-collective-transport). Compare the [native World sequence](world/strategy/EXECUTION_RUN.md), [receiver sharing](world/strategy/SPATIAL_OPT.md) and [Cycles alternatives](world/strategy/HOST_EXEC.md). These studies preserve the existing World default.

The mathematical target is [collective integration of positive contributions](world/strategy/README.md#integrating-positive-contributions). Compare [continuous](world/strategy/POSITIVE.md), [sampled](world/strategy/PAYABLE.md) and [Cycles](world/strategy/CYCLES_POSITIVE.md) implementations. **[Reference correction](world/strategy/SPHERE_LIGHTS.md)** applies to earlier finite-light results. Historical Cycles positive-radius defaults rendered disks. New sphere claims require explicit calibration.

Earlier studies ask [what remains to integrate after each paid contact](world/strategy/README.md#reducing-the-remaining-integration-domain). Compare [fixed directions](world/strategy/SURVIVOR.md), [continuous support](world/strategy/SURVIVING.md) and [adoption inside Cycles](world/strategy/CYCLES_CONTACT.md). The experimental [contact](sdk/CONTACT.md) and [angular response](sdk/RADIANCE.md) operations are individually usable. World retains the existing hard-ray renderer.

For the underlying methods see [learning visibility from ray contacts](world/strategy/README.md#learning-visibility-from-ray-contacts). Compare [World](world/strategy/PROGRESSIVE.md), [continuous clearance](world/strategy/CLEARANCE_EDGE.md) and the [second native renderer](world/strategy/NATIVE_HOST.md). The complete research pipeline remains outside the SDK.

The [moving aperture study](world/strategy/README.md#moving-apertures) compares shared optical boundaries with adaptive, importance-sampled and spatiotemporal hardware rays under predefined accuracy thresholds.

[World hard rays](world/strategy/RAYS.md) is the primary renderer. The default uses native raster coverage and ray visibility for point shadows, reflected and refracted contacts and donor collection. Its approximate indirect field can leak across occluders. The [receiver experiment](world/strategy/RAY_PHYSICAL.md) traces from actual receiving surfaces. Keep `--mapped-o1` for explicit comparison.

See the [combined evidence](world/strategy/RAY_REVIEW.md) and [packet controls](world/README.md#run-from-the-checkout-root). Eligible opaque packets compile away needless coverage handling in binary queries.

On supported triangle packets the default keeps every nearer contact and trims the far search at a covered hardware hit. The [ordered comparison](world/strategy/RAYS.md#decision-and-numerical-limits) explains its numerical limits. [Game launchers](world/strategy/RAY_GAMES.md) enable ray blocking even where the artist disabled it. This can leave rooms very dark. Use **a** for the old compatibility rendering or **g** for Godot.

Follow the three concurrent directions in the [development strategy](world/strategy/README.md). Alongside the joint target, measure speed at equivalent physical and perceptual accuracy through the [full quality range](world/benchmark/README.md#equivalent-accuracy).

Aspect develops rendering techniques that other graphics teams can integrate individually. We judge them by complete frame cost, fidelity in motion, generality, ease of adoption and demonstrable advantages over established alternatives. The [governing comparison](world/benchmark/README.md#comparison-protocol) requires a reproducible 3–5× computational advantage with higher visual accuracy than competitive conventional rendering across most independently authored environments. We retain native 4K and independent motion.

* [Play Analytic Foundry](Play%20Analytic%20Foundry.command) · [Direct beam bounds](world/compiler/BEAMS.md) · [Selective contact refinement](world/compiler/SELECTIVE.md) · [Native solid intersections](world/compiler/gallery/ANALYTIC.md)
* [Collective light transfer](world/compiler/WEIGHTED.md) — compare weighted boundary differences with direct integration of the same visible cells. Retain [mapped O1 as a historical comparison](world/compiler/WEIGHTED_RESULTS.md) and [ordered visibility](world/compiler/ORDERED.md) for precision checks.

* [Optical compilation](world/compiler/OPTICAL.md) in World. See [external optical comparisons](world/compiler/OPTICAL_RESULTS.md), [geometry compilation](world/compiler/README.md) and [its separate sweep](world/compiler/RESULTS.md).
* [SDK](sdk/README.md) — reuse C++17 animated bounds, native Metal deformation or [masked visibility and UV gradients](sdk/MASKED.md). Portability of GPU execution remains open.
* [Technical assessment](world/ADVANTAGES.md) — mechanisms, competitors, evidence and limitations. No general advantage at matched quality has been established.
* [Dependency and rights inventory](sdk/PROVENANCE.md) — source boundaries and outstanding transfer checks. No public distribution grant is supplied here.
* [Development objectives](AGENTS.md) and [open work](OPEN_WORK.md) — acceptance, unresolved defects and next checks.

## Integrated reference renderer

[Aspect World](world/README.md) exercises the SDK alongside the remaining Metal implementation. Use the reference application to measure complete costs and reproduce failures.

[Launch the Metal player](world/Launch.command) on a Mac with Xcode command-line tools. Choose a scene and press Space for motion. Drag to look and use WASD to move. The player renders native 3840 × 2160 even in a smaller window.

[Play Foundry](Play%20Foundry.command) — explore [coaxial constructive solids, opaque interiors and analytic edges](world/compiler/gallery/FOUNDRY.md).

[Play Meridian](Play%20Meridian.command) — explore a kinetic hall built from [directly authored continuous domains](world/compiler/AUTHORING.md). See the [comparison with tessellation](world/compiler/gallery/README.md).

## External integration demonstrations

[Play I Am Good](Play%20I%20Am%20Good.command) · [Controls, requirements and native gameplay comparison](world/adapters/games/README.md) · [Install Aspect in a Godot project](world/adapters/godot/HOST.md)

[Play the Marble game through Aspect](Play%20Godot%20Game.command) on this Mac. See the [launcher instructions](world/adapters/godot/README.md) for requirements, the original-renderer control and compatibility.

[Live game integration](world/adapters/godot/README.md) · [Game comparisons](world/adapters/comparison/README.md)

Use real gameplay and externally authored environments. Keep generated triangle benchmarks historical.

[Imported Godot measurements](benchmarks/aspect-world/third-party/RESULTS.md) · [Comparison protocol](world/benchmark/README.md#comparison-protocol)

## Reproduce World checks

[Controls, builds and imports](world/README.md) · [Benchmark methods](world/benchmark/README.md) · [Results](world/RESULTS.md) · [Current goals and failures](OPEN_WORK.md)

From the checkout root, run the player or repeat the checks with the Python dependencies in the benchmark guide.

```sh
world/Launch.command
python3 world/benchmark/routine.py check
python3 world/benchmark/routine.py time --world first
python3 world/benchmark/routine.py time --world second
```

No external environment yet demonstrates the joint advantage. Assess physically convincing motion, tail times and actual delivery separately for every environment. Historical deadline counts remain diagnostics.

## Other studies

For the browser studies, install the package dependencies and run `npm start` with Node and Python (NumPy and SciPy, or uv). Open the [browser room](http://127.0.0.1:8736/), [paddle pool](http://127.0.0.1:8736/water-study/flow-map.html?release), [liquid division](http://127.0.0.1:8736/water-study/division.html) or [fur grooming](http://127.0.0.1:8736/fur-lab/). See the separate [fluid](FLUID.md) and [water](WATER.md) studies.
