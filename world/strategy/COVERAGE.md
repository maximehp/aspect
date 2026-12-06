# Resolve camera ownership before lighting

The [Sponza study](RESIDUAL.md) counted many more primary lamp requests than four lights could issue at one landing per pixel. Instrumentation could itself change rejection. This test uses ordinary uninstrumented rendering for timing. Its question is whether resolving the nearest admitted camera surface first reduces the total cost of direct lighting, secondary traversal and material evaluation.

## Implementation

Pass `--camera-owner` to [World](../engine/world.mm) on flat packet geometry. The camera submits each visible index range twice, in identical order and with the same vertex projection. A cheap [coverage shader](../engine/world.metal) uses the normal camera's centre alpha test and explicit texture gradients. Strict greater reversed depth stores a unique nonzero primitive ordinal at the nearest admitted surface. Equal depth retains the first in draw order. The ordinal advances by primitive count even when clipping, cutout or occlusion rejects a candidate.

The second pass loads depth, disables depth writes and requests early equality testing. At equal depth the primitive still needs to own the pixel. Only that owner can evaluate lighting. This rejects opaque ties and transparent holes in coincident cutouts without sorting geometry, reconstructing derivatives or shading a different surface. No previous frame enters the decision. Existing pixel sampling, biases, transfer and approximate reflection remain unchanged. Blended live views, instances and constructive solids are outside this path. The ID map adds 33,177,600 logical bytes at native size, plus depth store and reload traffic. Alternative tile-local execution may remove external traffic.

This is conventional visibility buffering combined with a depth prepass. It is an integrated implementation opportunity. No originality claim follows. It can complement optical compilation whenever avoided fragments outweigh the extra geometry, memory and scheduling.

## Reproduce

Use the [World prerequisites](../benchmark/README.md) and the public Sponza adaptation in the [residual study](RESIDUAL.md). From the checkout root run

```sh
python3 -B world/benchmark/coverage.py --actions smoke time split audit cross
```

The [runner](../benchmark/coverage.py) builds locally, acquires the public scene and removes scratch. Smoke checks a nearer rejected cutout and equal-depth emitters that change order and return. The separate audit replaces host PNG export with native BGRA SHA-256 after completion. It checks all 64 images per route. Split clocks use eight close and wide states after a warmup and force extra waits. They measure actual GPU work for setup, return, coverage and remaining shading in those commands. Whole timings use serial completion from first update through last completion, including gaps and first draw. They exclude build, initialization before the first update, diagnostics, host game, presentation and latency.

## Current-cycle measurements

Apple M5 Pro, macOS 26.4, battery at all Sponza timing endpoints, native 3840 × 2160, build `4e6dce2d40cd37b7`. Two 64-state traversals in reverse order per configuration. The four lamps, masked translations, tint and view change each frame. Whole means pool the 128 intervals. Tail ranges show the two individual traversal percentiles. Initialization is measured separately through first completion and depends on caches. Metal allocation and peak RSS can overlap. MB are decimal.

| Route | Whole ms (FPS) | Run means ms | p95 / p99 ms | GPU mean ms | Start ms | Metal / RSS MB |
|---|---:|---:|---:|---:|---:|---:|
| Previous ordinary O1 maps | 46.213 (21.64) | 46.845, 45.581 | 56.5–57.5 / 73.2–74.0 | 45.71 | 405 | 507 / 332 |
| Maps with camera owner | 18.377 (54.42) | 17.328, 19.425 | 23.8–25.5 / 34.7–39.2 | 17.92 | 336 | 541 / 332 |
| Previous ordered hard rays | 215.255 (4.65) | 226.228, 204.281 | 265.6–278.6 / 280.1–280.3 | 214.85 | 700 | 482 / 333 |
| Hard rays with camera owner | 71.462 (13.99) | 72.697, 70.228 | 90.4–92.7 / 94.6–95.6 | 71.03 | 399 | 516 / 333 |

The measured **whole-frame** speedups are 2.51× and 3.01× respectively over the preceding schedule in this build. The earlier independent runs without the pass in the [same cycle](RESIDUAL.md#sponza-complete-frames) were 48.600 ms (20.58 FPS) and 203.102 ms (4.92 FPS). The historical beam preparation gain is unrelated. Ordinary and hard paths differ in visibility and secondary order. No comparison between these two optical models establishes scheduling gains.

**Operation and preparation.** With maps the split camera operation including new coverage goes from 38.27 to 0.43 + 17.85 ms (2.09×). With rays it goes from 225.39 to 0.33 + 73.35 (3.06×). Lighting and acceleration preparation have no algorithm change. Maps split preparation was .52 → .81 ms and return .22 → .25. Rays preparation was .082 → .086 and return .28 → .25. These clocks use a shorter trajectory. They cannot be added to whole-frame timings. Map GPU service in ordinary uninterrupted runs fell from 49.95 to 15.49 ms for close poses 1–31 and 37.08 to 23.16 for wide poses 32–47. Hard service fell from 218.06 to 63.63 and 183.93 to 88.56 respectively. Camera motion changes geometry and optical work together.

**External comparison.** [Godot Fast](RESIDUAL.md#external-controls) used 6.688 ms (149.51 FPS) on the same native adaptation and battery. Godot remains 2.75× faster than mapped owner and 10.69× faster than hard owner. Materials, lighting, visibility and host synchronization differ. No matched physical or perceptual advantage is established.

## Validity and limits

All **128** native BGRA pairs matched across the complete Sponza trajectory, 64 mapped and 64 hard, using the same optical settings within each pair. The tie fixture also matched completely. A disposable negative control deleted only the line containing `owners.read(uint2(h.clip.xy))` in the frozen build's world.metal and reran smoke. It failed the expected red, blue, red order. Depth equality alone permits a later coincident surface to overwrite the first. This establishes the role of the ID test on ties. The speed comparison measures the entire two-pass schedule and does not isolate an ID-only speed gain.

The [physical comparison](RESIDUAL.md) used a different frozen build. Its noisy smooth spatial display RGB errors were 20.85 for Godot, 19.36 for mapped World and 17.38 for hard World. Hard improves leaf silhouettes but still delivers excessive light and can lose to maps locally in motion. Treat these as context pending cross-build image checks and independent convergence. Matching the previous schedule preserves its defects. It cannot resolve physical contact ambiguity or improve pixel coverage.

**Keep optional.** Repeat `time` with `--packet benchmarks/aspect-world/assets/town_view` as a lightweight control. On battery, Town maps averaged 1.435 ms (697 FPS) → 1.380 (725), but the advantage reversed between runs. The no-pass means ranged from 1.239 to 1.632, with the earlier smaller-map 1.230 (813) on AC and different optics. Town hard rose from 5.233 (191) to 5.463 (183) in pooled means and lost in both runs. Map device memory rose from 109 to 143 MB. [Godot Fast](RESIDUAL.md#external-controls) used 3.588 (279) on battery, 2.60× slower than owner maps and 1.52× faster than owner hard under different optics. No Town image claim in this timing check. Previous [independent comparisons](FRONTIER.md) favor World on average and Godot on a worst local motion error.

A future selector could use conservative projected overlap, expected shading per draw and memory availability. Include selection cost, camera cuts, active shader variants and comparison to a tuned front-to-back opaque schedule and tile-local owner attachment. A reorder alone can change tie priority. Validate degenerate and clipped primitives, fine alpha thresholds, exact depth invariance across shader builds, other GPUs, motion and presentation before promotion. A live port must reproduce placement, deformation, triplanar alpha and any shader-specific discard after animation. Keep transparent composition separate. Neither game uses the prepass yet. Existing [game integration timings](GAMES.md) do not include it.

## Does this change the economics of the shared light bounds?

The separate `cross` run combines the new owner pass with each side-32 hard-shadow compiler on the same Sponza trajectory. Two further full 64-state traversals in reverse order on battery gave the following complete intervals.

| Hard visibility with camera owner | Two means ms | Pooled ms (FPS) |
|---|---:|---:|
| Hardware binary | 72.78, 74.26 | 73.517 (13.60) |
| Previous projected span | 75.03, 79.92 | 77.476 (12.91) |
| Span with empty prefix | 76.52, 83.03 | 79.778 (12.53) |
| Previous opaque witness | 74.34, 85.14 | 79.740 (12.54) |
| Partial witness | 81.14, 87.25 | 84.198 (11.88) |

Neither residual improvement reduced complete time in either round. The [component study](RESIDUAL.md) audits the light bounds independently. The combined rows here are timing evidence only. Exact whole-image agreement for every combination remains unverified. Sustained variation and the limited workload leave broader economics inconclusive. Compare physical receiver work after ordinary coverage rejection when estimating future savings.
