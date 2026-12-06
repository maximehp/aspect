# First Gems · live game comparison · 4 December 2026

[Current same-game host and standalone comparison](../../strategy/RAY_GAMES.md) separates this historical result from the current live policies.

[Current house workload](../games/README.md) · [Install the plugin](../godot/HOST.md) · [Play Marble](../godot/README.md) · [Neutral interface](../../engine/LIVE.md) · [Metal handoff](../godot/native/README.md) · [Open work](../../../OPEN_WORK.md)

Terry Hearst's MIT Marble Game runs its own physics, camera, pickup animation, score, input and HUD. Aspect replaces the gameplay 3D viewport. This is the first game baseline. Reuse it only for the specified revision and bridge. The newer plugin has separate house measurements. The earlier Aspect route copies the same completed image through loopback. No older player ran this game. Original means Godot 4.7.2 stable ed1daf0bf, Forward+ Metal, original 3D draws and translation disabled. All use the same pinned project, camera, assets and actions on one Apple M5 Pro, macOS 26.4, AC. See the [adapter limits](../godot/README.md#optical-translation-and-limits) before comparing optics.

## Complete intervals

Each run covers 321 consecutive completions, including gaps. Active excludes 90 countdown intervals. Rates divide frames by elapsed time. Late means longer than 25/6 ms. Original and current pool two runs each, reversing order. Copy has one matched run. A window copy attempt skipped early state and was excluded by replay validation. Short traversals are sensitive to scheduling.

| Clock and route | Mean ms / FPS | Active ms / FPS | p50 / p95 / p99 / max ms | Late all · active |
|---|---:|---:|---:|---:|
| No swap · original | 3.320 / 301.2 | 3.363 / 297.3 | 3.245 / 4.057 / 5.673 / 11.334 | 23/642 · 15/462 |
| No swap · Aspect copy | 29.131 / 34.3 | 29.241 / 34.2 | 28.938 / 33.880 / 35.723 / 38.501 | 321/321 · 231/231 |
| No swap · Aspect native | 3.695 / 270.7 | 3.720 / 268.8 | 3.756 / 4.908 / 5.296 / 8.849 | 213/642 · 202/462 |
| Window · original | 7.366 / 135.8 | 7.159 / 139.7 | 8.178 / 10.265 / 16.022 / 24.179 | 525/642 · 364/462 |
| Window · Aspect copy | 28.849 / 34.7 | 29.089 / 34.4 | 29.013 / 32.264 / 33.905 / 34.260 | 321/321 · 231/231 |
| Window · Aspect native | 7.848 / 127.4 | 7.719 / 129.5 | 8.268 / 10.452 / 17.606 / 21.794 | 597/642 · 422/462 |

Without swap, native texture exchange gives **7.88×** copy throughput at identical sampled output. Original Godot remains **1.11× faster** than native Aspect. Original runs averaged 3.208 and 3.432 ms, native 3.809 and 3.580 ms.

Window texture handoff gives **3.68×** copy throughput. Godot averages **1.065×** native. Treat that small difference cautiously. Individual original passes were 8.341 and 6.390 ms, Aspect 8.332 and 7.365 ms. Optical settings differ from Godot. Neither route meets the former sustained native 4K240 threshold.

Both paths produce **3840 × 2160** gameplay stores, scale 1, MSAA off, no upscaling, frame generation or history reconstruction. Gameplay 3D draw count in the Godot viewport reaches seven on original and stays zero with Aspect. Godot still composites into a 1280 × 720 host window. Vsync requested off. Window rates include display-path pacing. No-swap forces one draw per logical frame with the same UI and no buffer swap. Both serialize on a [synchronous device read](https://github.com/godotengine/godot/blob/4.7.2-stable/servers/rendering/rendering_device.cpp) of four bytes after drawing. The clock includes simulation, QA accounting, host and GPU work through this checkpoint. It measures neither queued throughput nor presented FPS. Recording and reference rendering run separately.

### Time and memory attribution

Without swap, native spends 0.076 ms translating and 2.462 inside the bridge. The bridge includes 0.046 for renderer update, 0.044 submission and 2.297 waiting through completion. GPU timestamps average 2.113 (p95 3.057), inside that work. Another 1.157 ms covers simulation, HUD composition, QA and other host work. Copy pays 18.098 for transport plus rendering including 8.502 readback, then 1.662 upload submission for 33.18 MB/frame. Its GPU mean is similar at 2.065. Window native GPU and bridge means rise to 3.303 and 3.692. Godot's viewport clocks returned zero, so original GPU service is missing.

On late active native frames without swap, GPU service averages 2.800 vs 1.517 on time. That 1.28 ms difference accounts for most of the 1.51 ms interval difference. Translation differs by only 0.015. Profile GPU passes at those camera states before optimizing scene traversal. Test queue dependencies that allow composition without blocking the CPU, checking generation ownership, image alignment and input latency.

A separate instrumented no-swap pass measured 0.547 ms inside the first device drain for native and 2.585 for original, including outstanding work. Native already waits inside the bridge. An immediately repeated idle drain took 0.171 and 0.158 ms respectively. This probe changes pacing. Do not subtract either measurement to predict unsynchronized throughput.

| Route | First level ms | Action mean / p95 ms | Peak process RSS MB | RenderingDevice MB |
|---|---:|---:|---:|---:|
| No swap original | 119–122 | 3.53 / 5.30 | 460 | 465 |
| No swap copy | 286 | 29.14 / 30.77 | 545 + separate 105 | 202 |
| No swap native | 211–215 | 3.77 / 5.06 | 463 | 183 |
| Window original | 121–122 | 7.43 / 11.04 | 462 | 472 |
| Window copy | 612 | 28.40 / 29.95 | 553 + separate 105 | 210 |
| Window native | 208–217 | 9.25 / 17.04 | 463 | 191 |

First level spans the QA level request through first game texture drain. It excludes download, per-launch import, local build, process startup and menu. Caches were warm or uncontrolled. No cold startup claim. Action spans the last scripted button injection to that frame's checkpoint, seven observations/run. It omits hardware sampling, proof of visible response and scanout. Process RSS sampled about every 25 ms during the game and renderer RSS sampled per frame can miss peaks. Device counters have different scope, share backing and exclude some allocations. Never add columns. Copy's separate Metal process reports about 81 MB of device allocations.

## Replay and fidelity

The [driver](../godot/qa.gd) starts First Gems, seed 224, fixed 60 Hz logical steps, original 200 Hz physics. It injects movement, steering and jump through game input, never writing transforms. The [QA-only copy](../godot/prepare.py) replaces one wall clock with logical time for gem bobbing. All routes collect a gem at interval 297. Ordinary play uses the original clock. This small level has 4,572 submitted mesh triangles before hiding, eight placements, static lighting and materials. It cannot establish independent changes to every optical input or large-game performance.

Within each clock all accepted runs match the 321 physics, camera, score and action snapshots. The translation audit retains Godot draws while extracting the same packet files and poses as both Aspect routes. Its extra work is excluded from original timing. No-swap draws at the start of the next physics step, after the previous idle transforms reach rendering. Physics can already be ahead at that callback. Compare rendered poses across clocks, physics hashes within clocks. An earlier draw inside idle processing left original frame 145 showing window frame 144 despite matched node hashes. Forcing individual node updates was insufficient. Those timings were discarded. Always check actual images and registration after changing scheduling.

With corrected ordering all 321 translated poses match across clocks. In separate acquisitions at 145, 146, 274, 275 and 302, native PNG bytes match between copy and native, original and audit, and corresponding window and forced draws. Concatenated PNG SHA-256 prefixes in that order are `8657035976998f53` original and `d132f5198ed46ae2` Aspect. Compare the printed hashes across clocks. Investigate differences before joining results. All 161 reduced window HUD JPEGs also match between Aspect routes. Timed runs omit image readback for QA. Unsampled stores remain unverified.

[Cycles](physical.py) 4.5.2 Metal independently integrates the common translated geometry, camera, textures and lights. This checks transport under a **shared interpretation**. Extraction errors can affect the reference too. It uses Principled surfaces, local axis-aligned triplanar reduction, thin alpha, a hard directional source, sampled procedural sky without solar halo and six bounces. No denoise or glow. Aspect approximates sky fill and transport, shadows, reflection, glass and filtering differently from Forward+. Matching authored intent does not imply equivalent rendered quality.

Two independent eight-path/pixel box-filtered native estimates (2031, 2032) are averaged in linear light and mapped to clipped sRGB. Below are display RGB RMS codes out of 255, spatial / signed frame-change residual. Half split disagreement estimates sampling noise only. These are noisy diagnostics, without convergence, blind playback or general perceptual equivalence.

| Pair | Original | Aspect both | Half disagreement |
|---|---:|---:|---:|
| 145–146 | 9.46 / 7.84 | 7.03 / 5.69 | 3.15 / 2.68 |
| 274–275 | 4.50 / 4.06 | 2.85 / 3.15 | 1.40 / 1.51 |

Each renderer is closer to the intended physical frame than the adjacent one in all four checks (2.67–9.65 vs 33.4–44.1). Both split estimates favor Aspect overall. In the second pair's central 480 square, spatial errors are 17.09 Godot and 8.95 Aspect. The marble shadow differs visibly. Inspect off-center detail too. In the first pair the 120 square at (3480,840) favors Godot 3.66 against Aspect 9.94. The worst Aspect spatial tile reaches 31.75. Resolve boundaries, local illumination and material differences before claiming a quality match.

## Reproduce

Use the [pinned launcher prerequisites](../godot/README.md#setup-and-reproduction), Python with NumPy 2.5.5 and Pillow 13.0.0, Blender 4.5.2 for physical comparisons and FFmpeg 7.1.1 with libx264 only for movie export. From the checkout root, keep the window visible and avoid input and other heavy work. Compare like clocks. The harness rejects mismatched replay and disposes intermediate files even on ordinary interruption. A successful timing run alone cannot verify rendered registration. Repeat captures when the scene, scheduler or renderer changes.

```sh
b=world/adapters/comparison/bench.py
python3 -B "$b" original native tcp audit native original
python3 -B "$b" --offscreen original native tcp audit native original
ASPECT_DRAIN_PROFILE=1 python3 -B "$b" --offscreen original native
python3 -B "$b" --capture --reference original audit native tcp
python3 -B "$b" --offscreen --capture --reference original audit native tcp
```

For a selected demonstration add `--movie --export /absolute/disposable/directory` to the window capture. The PNG comparison scales each gameplay view to 1600 × 900. The separate Aspect PNG is native. The 30 Hz clip shows alternate logical steps, with each HUD window scaled to 960 × 540. Playback indicates simulation time. Delete temporary outputs after inspection. Store only reusable aggregates and methods.
