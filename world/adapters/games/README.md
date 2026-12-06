# I Am Good · live Godot gameplay

[Current same-game host and standalone comparison](../../strategy/RAY_GAMES.md) separates this historical result from the current live policies.

Double-click [Play I Am Good](../../../Play%20I%20Am%20Good.command) on an Apple Silicon Mac with Python 3.10+, curl and Xcode command-line tools. Return runs [World hard rays](../../strategy/RAY_GAMES.md), **a** restores authored compatibility, **g** selects the original Godot Forward+ renderer, **p** adds experimental diffuse return and **s** tests direct shadows instead. The shadow experiment rebuilds only the disposable project, overrides the game’s intentionally disabled shadows and can hide important cues. Hard rays also override disabled shadows and can leave fixtures dark. Choose compatibility for original gameplay cues. Expect a dark horror game with sudden scares. Select Play and let the waking animation finish. Use WASD and mouse, Shift to run, Space to jump and E to interact. Move toward the table and jump to reach the flashlight. Open inventory with R, click the item, close with R and toggle with F. Esc pauses.

This is [Adrian Bednarek’s independently authored third-person escape game](https://github.com/AdrianBednarek1/I_am_good-horror3D_game/tree/6d3752547aafc8ec8cd935e08c65e5285e439fa0). The project carries [MIT terms](https://github.com/AdrianBednarek1/I_am_good-horror3D_game/blob/6d3752547aafc8ec8cd935e08c65e5285e439fa0/LICENSE) and [separate wood credit](https://github.com/AdrianBednarek1/I_am_good-horror3D_game/blob/6d3752547aafc8ec8cd935e08c65e5285e439fa0/iam-good/linkovi.txt). Verify individual asset rights before distributing. The launcher downloads the digest-pinned source and signed Godot 4.7.2 on first use into ~/Library/Caches/Aspect. Later launches work from that local cache. Godot reimports a disposable copy. Aspect builds the [generic plugin](../godot/HOST.md), consumes live scene resources and keeps Godot responsible for gameplay, physics, animation, audio, menus and HUD. No hand-built scene, converted asset pack or game-specific render path is required. The test house has textured interiors, triplanar surfaces, moving skeletal characters, inventory and a carried light. Its modest geometry and simple authored lighting leave outdoor, dense and production-scale games untested. Only the shared native viewport configuration enters both interactive projects. The original interactive control has no plugin.

## Reproduce

Run from the repository root. Keep the game visible. Avoid simultaneous tests and physical input during replay. Each call removes its working copy and captures. Choose a fresh output directory for the optional small comparison movie and stills. Delete exports after inspection. Add `--check-swap` to verify sampled native image agreement across both swap requests. This runs extra captures.

```sh
d=world/adapters/games
python3 -B "$d/play.py" --mode aspect --check-menu
python3 -B "$d/bench.py" --no-swap
python3 -B "$d/bench.py" --reverse
python3 -B "$d/bench.py" --block --no-swap
python3 -B "$d/bench.py" --block
python3 -B "$d/bench.py" --block --visuals /tmp/house-comparison
```

Use `--only aspect`, `--only physical` or `--only original` for a single timing. The probe checks the published gameplay fingerprint. A matching trajectory alone does not authorize comparing changed assets, hardware or optical configurations as equivalent.

Visual export requires Pillow and FFmpeg with libx264. It uses the same poses as timing in separate capture runs. Each panel is a 960 × 540 inspection copy of a native 3840 × 2160 root store including UI. The movie plays 296 frames at 30 Hz, independent of measured speed. With `--block`, four native frame-245 stills accompany a 2 × 2 movie. Without it, visual export compares the original three routes. No exposure lift. Use the [independent reference study](PHYSICAL.md) for optical scoring and reproduction.

### What the route measures

* Both paths use Metal, a 3840 × 2160 viewport, scale 1 and a 1280 × 720 host window. Output scales down for inspection. No upscaling, interpolation or generated frames. Authored Godot Forward+ settings are retained. QA bypasses the menu and uses 30 Hz logical steps, 60 Hz physics, a fixed seed, dummy audio and a deterministic substitute for one audio clock. The pickup waits the original clip duration in simulation time instead of a wall-clock audio completion. Interactive play retains the original wait.
* The route wakes, moves, jumps, collects the flashlight through the game interaction, invokes the actual inventory button signal, equips, illuminates the room, turns, walks and switches off. Mouse movement enters the player’s input handler. The native inventory and enemy logic run. No camera or bone playback drives the game. The test covers one starting area. It does not validate an entire playthrough, unrelated projects or independently edited materials every frame.
* Explicit draws keep the physics route comparable across hardware speeds. There is one extra callback at physics step 353 during interaction. It has a distinct game state. The driver checks all 296 player, enemy, camera, inventory count, flashlight, timing index and joint-pose signatures across the three paths. These signatures cover selected fields only. The separate audit also translates the original scene and compares the shared optical pose payload after excluding the enhanced flag. The timed original disables the extension autoload. Capture, per-frame optical hashing and PNG/movie output are excluded from timings.
* Each interval runs to a synchronous four-byte Godot rendering-device read after draw. It includes work since the preceding checkpoint, game updates, host submission, synchronization, probes and gaps. The first interval starts at the first QA physics callback. Startup, asset import and build are separate. A no-swap request still renders the window viewport. Neither protocol measures panel scanout, uninstrumented queue depth or input-to-photon latency. Action measures the last injected button transition through the next checkpoint. This may precede visible response. FPS divides completions by the same elapsed interval. Checkpoints are fresh game states, with some visually static moments including inventory.
* RSS is macOS wait4 peak for the game process. RenderingDevice memory can overlap RSS and native Metal allocations. Never add those counters. Godot viewport GPU timestamps returned zero, so no original GPU service duration is inferred. Native GPU time excludes Godot composition. Read the [host audit](../godot/HOST.md) for remaining transfers, synchronization and limitations.

## Results

See the [later reflection replay](../../strategy/NOVEL.md) for repeated original and compatibility clocks with an additional Godot screen-reflection control. Keep the earlier physical model comparisons below separate.

These are the original measurements. They predate [SDK extraction](../../../sdk/README.md) and the animated bounds correction. On the revised source, compatibility and experimental shadows reproduced the 296-state fingerprints and each corresponding native RGB still at frame 245. The [remaining checks](../../OPEN.md#sdk-checks) include wider image agreement and current timing. No timing advantage follows from extraction.

4 December 2026, Apple M5 Pro, macOS 26.4 (25E246), AC, official Godot 4.7.2 ed1daf0bf, VSync disabled. Adapter SHA-256 begins a792915a9ccd and world.metal begins 3c453006887a. One traversal per cell, caches uncontrolled. No-swap ran Godot, compatibility and return. Swap reversed that order. The subsequent shadow experiment reused these matched controls. These are short serial checkpoint rates. Sustained panel delivery and a quality-matched advantage remain unverified. **Godot wins throughput and memory. All Aspect variants miss the former 4.167 ms threshold on every frame.** There is no comparable previous Aspect implementation or faster historical route for this game. The earlier unsynchronized capture skipped callbacks and is excluded.

The main distribution excludes the initial draw and covers the remaining 295 intervals. Times in ms. Late counts exceed 25/6 ms. The ratio is the original renderer’s throughput advantage. Optical effects differ.

| Swap requested | Renderer | Mean (FPS) | p50 / p95 / p99 / max | Late | Godot advantage | Peak RSS / sampled device MB |
|---|---|---:|---:|---:|---:|---:|
| No | Godot Forward+ | 5.512 (181.44) | 5.21 / 7.47 / 10.42 / 14.87 | 261 | 1 | 461 / 887 |
| No | Compatibility | 14.830 (67.43) | 14.85 / 15.84 / 18.73 / 21.89 | 295 | 2.69× | 1777 / 1695 |
| No | Return | 15.422 (64.84) | 15.05 / 17.82 / 24.82 / 26.59 | 295 | 2.80× | 1775 / 1721 |
| No | Direct shadows | 16.306 (61.33) | 15.95 / 18.87 / 26.49 / 29.67 | 295 | 2.96× | 1776 / 1721 |
| Yes | Godot Forward+ | 6.164 (162.23) | 5.65 / 8.76 / 14.36 / 21.50 | 293 | 1 | 461 / 948 |
| Yes | Compatibility | 15.652 (63.89) | 15.42 / 17.71 / 24.87 / 32.10 | 295 | 2.54× | 1777 / 1783 |
| Yes | Return | 15.615 (64.04) | 15.43 / 17.41 / 26.23 / 27.81 | 295 | 2.53× | 1777 / 1783 |
| Yes | Direct shadows | 16.842 (59.38) | 16.86 / 18.94 / 20.73 / 26.17 | 295 | 2.73× | 1776 / 1702 |

The next table separates the first draw, full 296-frame rate, active 155-frame player-controlled portion and 15 action probes.

| Swap | Renderer | First ms | Including first ms (FPS) | Active ms (FPS) | Action p50 / p95 ms |
|---|---|---:|---:|---:|---:|
| No | Godot | 21 | 5.565 (179.69) | 4.950 (202.01) | 4.01 / 6.08 |
| No | Compatibility | 4800 | 30.995 (32.26) | 14.890 (67.16) | 14.43 / 15.12 |
| No | Return | 4740 | 31.383 (31.86) | 15.398 (64.94) | 14.76 / 15.91 |
| No | Direct shadows | 4778 | 32.392 (30.87) | 15.735 (63.55) | 15.10 / 16.94 |
| Yes | Godot | 20 | 6.212 (160.99) | 5.934 (168.53) | 4.68 / 12.39 |
| Yes | Compatibility | 4742 | 31.621 (31.63) | 15.326 (65.25) | 14.46 / 19.39 |
| Yes | Return | 4731 | 31.546 (31.70) | 15.454 (64.71) | 14.92 / 17.71 |
| Yes | Direct shadows | 4802 | 33.009 (30.30) | 16.579 (60.32) | 15.25 / 16.96 |

The no-swap engine clock reached its first store at 0.905 / 5.691 / 5.619 s. The Aspect window can appear frozen while resources are prepared. Initial packet preparation alone took 3.72 / 3.67 s. The launcher repeats project import and native build before that clock. The command reports setup separately on reproduction.

### Where the time goes

The game activates 15–16 lights. Aspect starts with 1,086 placed surfaces, 101 prototypes, 51 materials and 44 maps. It deforms about 10,505 vertices and refits 4.88 structures per subsequent frame on average. The scene audit tracks 18 skinned surfaces and 98 palette bones. Godot’s authored route averages 48.19 visible draws, 82,523 visible primitives and zero shadow draws. With either Aspect setting, Godot reports **zero** visible and shadow 3D draws. Mean total host draws drop from 49.36 to 2.16 for canvas composition and UI. The separate Aspect renderer still averages 264 draws and 89,861 submitted triangles. Avoiding duplicate host draws does not eliminate host asset residency or scene updates.

No-swap compatibility / experimental average 3.44 / 3.35 ms translating live state despite only 5.69 changed placements. The synchronous bridge takes 8.89 / 9.45 ms including renderer update (1.20 / 1.18 ms) and GPU service (5.98 / 6.37 ms). No steady image bytes cross the CPU bridge. The subsequent host drain costs 0.78 / 0.88 ms versus 3.81 in Godot with outstanding rendering. Joint and counter probes cost about 0.20 ms in all three. Stage times overlap. GPU service alone exceeds budget. First replace full-scene polling and duplicated asset preparation with changed-resource updates and shared handles. Then profile draw count, overlapping lights and visibility inside the renderer. Keep the flashlight, character and dark-room reference checks active while changing optical work.

### What matched and what failed

All 296 sampled gameplay states and joint signatures matched across timed and visual runs. There were 247 distinct joint signatures. For the three original routes, fourteen sampled root stores per mode matched exactly between swap requests and no-swap, as did the 28 separate Aspect 3D stores. The ordinary menu click reached eight native frames in all four modes. No human full-playthrough or blind viewing claim follows.

The blue shapes and white wall panel are present in Godot. A final audit with the selected plugin matched all 296 optical pose fingerprints, including camera, transformed placements, light parameters, material factors and skin palettes. Only the lighting mode flag was excluded. The shadow candidate also matched the common payload across all 296 frames. Its capture used no-swap only. All 14 audit images matched native Godot. All three Aspect versions track the moving blue silhouettes most closely at zero offset among ±2 preview frames at 245, 260 and 275. Their preview bounding boxes match Godot. The flashlight and player broadly align in the turn. These checks cannot rule out local shading or animation errors. Across 14 native UI-inclusive stores, display RGB RMS against the original is 10.57 codes for compatibility and 10.29 for experimental lighting. Neither main route reproduces the authored image exactly. Dark floors, bulb response, wall texture contrast and illumination away from the beam need scrutiny. Consult [Cycles comparisons and uncertainty](PHYSICAL.md) before interpreting these as realism changes. Compatibility prioritizes authored settings including disabled light shadows. Experimental lighting adds coarse unoccluded diffuse return. Against the declared Cycles bulb-shell interpretation, flashlight spatial / temporal RMS was 31.76 / 18.59 for Godot, 26.15 / 15.10 for compatibility and 27.93 / 15.57 for experimental, with 10.78 / 9.69 half-split noise. The experimental return makes that comparison worse. This earlier comparison recommended compatibility for gameplay. The source launcher now offers it explicitly alongside the new hard-ray default. Neither earns a matched-quality speed claim.

### Optional direct shadows

Press **s** or use `play.py --mode shadows`. The [experimental patch](block.py) preserves compatibility lighting and changes direct visibility only. It probes six directions per previously unshadowed local source. Five agreeing hits can nominate an enclosing backlit surface. Each shadow ray may exit that surface once. Ordinary blockers still count. No game object names or manually fitted dimensions enter this decision. Test motion near seams, partial shells and overlapping or transparent fixtures. A binary point shadow still misses emitter extent, soft boundaries and bounced light.

Against the preceding compatibility implementation this **costs** another 1.48 ms per no-swap frame. GPU service rises from 5.98 to 7.09 ms. The bridge takes 10.36 ms inclusive and translation 3.39 ms. The shader prefix is d2779b00e59b. Godot remains substantially faster. Use `bench.py --block` to repeat just the candidate timing against the published trajectory fingerprint. Recheck controls if inputs or machine conditions change.

The candidate reduces flashlight spatial / temporal error against the independent shell interpretation to 16.40 / 12.00. Before pickup it scores 18.26 / 16.96, with worse temporal error than compatibility. Disagreement with the **authored** image rises to 22.13 RMS across the 14 native stores. In frame 245 much of the table and avatar becomes dark. This is useful evidence for geometric light visibility, with clear gameplay and performance tradeoffs. Keep it opt-in. The next experiment should preserve room illumination with finite source extent and visibility-aware return, checking both motion pairs and player readability.

### Remaining checks

Open checks include longer uninterrupted play, true presentation and response latency, transitions, save/settings behavior, other camera and material types, dense moving scenes, memory growth, independently varied materials and physical convergence. The original and adapted game both emit Jolt nonuniform ShapeCast scale substitutions, import diagnostics and resource warnings at exit. Verify physics and cleanup before treating the whole game as supported. Preserve the original as the fallback for unsupported content.
