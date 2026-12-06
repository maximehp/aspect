# How much time survives outside the game?

[Replay both games](../adapters/matched.py) · [First Gems](../adapters/comparison/README.md) · [I Am Good](../adapters/games/README.md) · [Live contract](../engine/LIVE.md)

## What crosses the boundary

These games already consume World directly through the [Apple adapter](../adapters/godot/native/extension.mm). Godot owns gameplay and composition. World renders native 3840 × 2160 into the host texture. The new [standalone executable](../adapters/godot/native/replay.mm) replays the identical serialized dynamic input on its own device queue and target, using the same decoder, update and draw calls. No project or host engine runs in that process. It includes parsing, a status record and completion waits. Reading the scene and creating pipelines enter the first call. Messages are preloaded. Do not compare this clock alone with a completed Godot game.

* **Old** reproduces the prior live policy on this build, including camera specialization, sparse transform updates, native texture exchange and full per-frame material overrides.
* **Delta** additionally omits identical complete factor arrays. The adapter still polls every material each frame. It reuses the previous complete value after an equality check, sends all factors on change and forgets them on reset. The full pose reaches World unchanged.
* **Simple** adds material specialization to Delta. The transferable part of O1 here is compiling away absent material operations. Bind a smaller shader for opaque, unmasked, ordinary UV draws without normal, ORM or emission maps or transmission, while metallic remains zero. Keep current base map, roughness, tint, emission, light types, visibility, dynamic transforms, skinning and display. Recheck metallic every draw. Other draws retain the full live shader. No gameplay identifiers enter the rule.
* **Both** adds World's stable nonzero donor packing. This only helps when diffuse return runs. The alternate inline zero test is available separately. No effect can be inferred from enabling either in compatibility House, where return is off.

**Simple was the default in this study.** See [current hard rays](RAY_GAMES.md) for the new policy. It reached both games without a new mode selection. It consistently improved First Gems integrated means in this small paired test. The House timing effect and isolated shader benefit remain inconclusive. Keep the older route for comparison. For this historical comparison first set `ASPECT_HARD_RAYS=0`. Set `ASPECT_LIVE_SPECIALIZE=0` to use Delta and add `ASPECT_FULL_MATERIALS=1` for Old. For Both use `ASPECT_LIVE_PACK_DARK=1`. Alternatively `ASPECT_LIVE_SKIP_DARK=1` tests inline omission. Leave both donor switches off normally. Reinstall copied plugins from source. The older socket path remains a separate control.

Packet O1's specific point-map equation would change live directional and spot lighting, fog, projection and alpha handling. The new beam paths assume flat geometry. A bound over those triangles cannot certify transformed skinned or masked instances. Keep live hardware traversal until bounds follow current geometry, ray semantics and light domains. O2's packet field and display assumptions need separate validation. No broad transfer or SDK claim.

## First Gems

M5 Pro, macOS 26.4, battery at integrated run endpoints and standalone finishes, native Metal, two runs in opposite order, no requested swap. Public pinned game and diagnostic inputs as [previously documented](../adapters/comparison/README.md). 321 measured intervals per run through the device checkpoint. Replay consumes two earlier initialization poses too, then measures exactly the 321 matching outputs. Mean ms (FPS). Last two columns average the two runs’ after-first p95 / p99 in ms. GPU service can overlap the wait.

| Route | In game | Isolated | Game tails | Isolated tails |
|---|---:|---:|---:|---:|
| Godot 4.7.2 Forward+ | 3.308 (302) | — | 4.24 / 6.04 | — |
| Old | 3.808 (263) | 1.571 (636) | 5.16 / 6.12 | 2.19 / 2.28 |
| Delta | 3.790 (264) | 1.537 (650) | 4.93 / 6.20 | 2.19 / 2.27 |
| Simple | 3.496 (286) | 1.549 (645) | 4.45 / 6.20 | 2.18 / 2.32 |
| Both | 3.643 (275) | 1.538 (650) | 4.58 / 5.16 | 2.15 / 2.35 |

**This cycle.** Old to Simple improves game throughput 1.089× and isolated throughput 1.014×. Godot still wins by 1.057× with different optics. Old game means were 3.828 and 3.789 ms, Simple 3.401 and 3.592. Simple's isolated mean slightly loses to Delta. Both adds no consistent gain. Timing variance, launch order, attachment ownership and queue pacing limit attribution. Do not infer a 9% shader speedup.

Simple after the first interval takes 3.482 ms. Translation uses 0.077, bridge 2.274 and remaining simulation, UI, probe and drain 1.132. Inside the bridge, 0.031 parses and expands the message, 0.055 updates and submits, 2.115 waits. GPU timestamps span 1.937 embedded vs 1.295 isolated. Isolated core from parsed pose to completion takes 1.512 vs 2.170 embedded. A standalone subtraction would conflate changed GPU service with host overhead. About 2.53 of 5.83 draws specialize. Material factors repeat throughout. Mean sampled peak RSS / RenderingDevice MB were 453 / 465 Godot, 470 / 183 Old, 474 / 183 Simple. Isolated Simple peak process / Metal approximately 40 / 80 MB. Counters overlap and have different scopes.

**Historical.** Native exchange already improved the AC copy result from 29.131 ms (34.3 FPS) to 3.695 (271), versus Godot 3.320 (301). That 7.88× is inherited. The earlier [physical comparison](../adapters/comparison/README.md) measured first-pair spatial / motion RGB RMS 7.03 / 5.69 Aspect, 9.46 / 7.84 Godot, split uncertainty proxy 3.15 / 2.68. A local tile reversed the ranking. These are earlier noisy Cycles comparisons, without fresh cross-build optical verification.

All four audit streams matched full pre-HUD RGBA hashes, expanded poses, draw and animation counters between embedded and isolated paths over all 321 reported states. The streams matched each other in poses, assets and native stores. A separate edit test changed material emission and metallic, forced fallback, restored the initial image, reused factors and reset the bridge. All seven resulting stores matched the full update path. This checks a short recorded sequence. It provides no bound on arbitrary materials or physical error.

## I Am Good

Same Mac and native viewport on AC at route endpoints, Godot Forward+ Metal. Two opposite orders, no swap. [Original gameplay protocol](../adapters/games/README.md) including deterministic pickup clock, motion, animation, flashlight and HUD. The first interval includes generation preparation in Aspect. The next 295 form the steady comparison. Mean ms (FPS), after-first p95 / p99.

| Route | Game steady | Isolated steady | Game tails | Isolated tails |
|---|---:|---:|---:|---:|
| Original | 5.517 (181) | — | 7.62 / 12.69 | — |
| Old | 15.110 (66.2) | 5.553 (180) | 16.99 / 23.72 | 6.24 / 8.70 |
| Delta | 15.175 (65.9) | 5.454 (183) | 17.46 / 24.29 | 6.12 / 8.62 |
| Simple | 15.149 (66.0) | 5.473 (183) | 16.87 / 21.31 | 6.23 / 8.69 |

**This cycle.** Game speed is effectively unchanged (0.997× Old), isolated 1.015×. The original wins by 2.75× in game with different optics. Original repeats span 4.945–6.090 ms steady. Comparing 5.473 with 5.517 would remove gameplay and host work from only one side. No portable shader advantage follows. Roughly 37 of 264 submitted draws specialize. Material arrays repeat throughout steady play. Parsing and expansion in game fell from 0.590 to 0.546 ms.

* Simple uses 3.384 ms translation, 9.254 bridge and 2.511 remaining simulation, HUD, probe and synchronization. The final host drain accounts for about 0.846 of that remainder. The bridge includes 7.565 from decoded pose through completion. This includes about 0.615 update, 0.127 encode and commit and 6.823 waiting. GPU service is 6.200 in game against 3.873 isolated. Isolated decoded pose through completion takes 4.797. Queue interference, memory traffic, native attachment differences and clock scaling need separate attribution. The CPU wait overlaps submitted work.
* Across all 296 intervals, Godot takes 5.570 (180), Old 31.213 (32.0), Delta 31.308 (31.9), Simple 31.314 (31.9). Isolated equivalents are 9.117 (110), 9.060 (110), 9.079 (110) for the three Aspect routes. Simple's first completion includes about 4.8 seconds in game or 1.07 seconds from the already exported packet. These exclude project import and external launch. Mean action-to-checkpoint ms were 4.44 Godot, 14.69 Old, 14.54 Simple. Hardware input, scanout and perceptual response are unmeasured. In First Gems corresponding means were 3.24, 3.75 and 3.31.
* Mean peak RSS / reported device MB were approximately 461 / 921 original, 1777 / 1721 in either principal Aspect game path. Simple isolated process / Metal about 943 / 1182. Scope differs. Godot keeps its resources while World builds its own. Replace repeated host polling and import conversion with invalidated native updates and shared resources. Measure synchronization separately by testing safe pipelining with lifetime and latency checks.

**Historical.** Compatibility previously took 15.411 (64.9) vs original 5.241 (191) in the [reflection comparison](NOVEL.md). Earlier faster compatibility took 14.830 (67.4) vs 5.512 (181). [Independent Cycles](../adapters/games/PHYSICAL.md) under one shell interpretation gave flashlight spatial / motion RMS 26.15 / 15.10 compatibility vs 31.76 / 18.59 original, split 10.78 / 9.69. Alternative occlusion scored 16.40 / 12.00 at 16.306 (61.3) but darkened a gameplay subject. Compatibility retains different shadows, indirect supply, reflection and material assumptions. These earlier results give context only. Repeat independent checks on the new source.

### Unresolved frame 165

Every recorded sequence matched the published gameplay fingerprint. The three audits shared static packet file hashes and all 296 expanded pose hashes. Delta and Simple matched every native RGBA8 store across host and isolated playback, and each other. Old embedded disagreed at exactly frame 165 with its own isolated playback and both newer embedded results. The driver correctly failed the all-store requirement after completing timings. Equal inputs and output agreement elsewhere cannot close this discrepancy.

The anomalous pre-HUD store SHA-256 in base64 starts `mNmGBOn8`. Both new embedded routes produced `VEvv46Gz`. Eight additional independent launches replaying the identical Old prefix, including its initial load and every prior update, produced the second digest. So did three further Old game runs reading the selected store. The exceptional store was discarded after hashing. Pixel count, amplitude, channel and root cause remain unknown. There is no support for calling it harmless or attributing it to the new shaders. Check first-contact ties, initialization and scheduling separately. The combined inspection command below now compares transient selected pixels on recurrence. It raises after printing timings if audit hashes differ. Never use a hash alone to infer visible error.

## Reproduction and limits

Use the [game prerequisites](../adapters/games/README.md) and [Marble prerequisites](../adapters/godot/README.md#setup-and-reproduction). This run used official Godot 4.7.2 ed1daf0bf, Xcode command-line tools, Python 3.12, NumPy 2.2.6 on Apple silicon. Keep the desktop visible and avoid input or concurrent profiling. Run both commands from the checkout root.

```sh
python3 -B world/adapters/matched.py marble --modes godot old delta simple both
python3 -B world/adapters/matched.py house --modes godot old delta simple --inspect 165
```

The [runner](../adapters/matched.py) acquires pinned public sources as needed, builds the native extension and isolated player, then runs instrumented audits separately from two timing orders. Inputs stay in disposable scratch. The audit hashes every pre-composite store and expanded pose, compares static packet files between policies, and checks recorded game state against the original. Timed routes use the gameplay checks without output readback. Store identity is tested at this boundary and can fail. It excludes final HUD pixels, independent physics correctness and scanout. The replay still measures adapter decoding to preserve inputs. Its private render target and isolated queue can change GPU service, memory pressure and frequency. Separate startup, setup, frame completions, GPU time, synchronization and action-to-checkpoint latency. Tail summaries are means of run quantiles. Two orders cannot establish general performance, long-session behavior or portability.

The timed World source digest printed by the runner began `2ae8fe773d0d`. Benchmarked a frozen source copy while other packet experiments progressed. The headless delta check, clearer diagnostics and failing exit status on differing hashes were assembled around the measured stages. The installed plugin built from the working checkout subsequently passed the editor and four-level [lifecycle test](../adapters/godot/check_install.py) without overrides. Existing resource leaks at shutdown persist. Both launchers build fresh from source. Existing external installations were untouched. Repeat the packaged driver on the current source independently. Rerun both host and isolated clocks before attributing any new changes. No GPU counters for original Godot, presentation comparison, converged path reference, blind playback or SDK promotion.

## Combined source replay

After the other shader changes, independently ran `python3 -B world/adapters/matched.py marble --modes simple --rounds 0` and the same command with `house`. Both succeeded on engine digest prefix `e60522f87fa0` on battery. Each audit included the headless material delta check. Simple explicitly selects the previous compatibility policy. All pre-HUD native RGBA hashes, expanded states, draw and triangle counts, enhanced flags, deformed vertex counts and refits matched isolated playback for the same recorded inputs. First Gems covered reported indices 2–322 (321), I Am Good 0–295 (296). Combined trajectory and store digest prefixes were `f8f1165f9266` and `a3aa96c07970` respectively.

This checks same-build host agreement. No timed comparisons, original Godot runs, Old policy, arbitrary edits, cross-build equivalence, final composition or physical acceptance were re-established. Keep the Old frame 165 failure and earlier independent quality limitations open.
