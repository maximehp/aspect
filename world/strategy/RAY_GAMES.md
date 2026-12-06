# Hard rays in real gameplay

Both [First Gems](../adapters/godot/README.md) and [I Am Good](../adapters/games/README.md) now start World hard rays on Return. Use **a** for the previous compatibility policy or **g** for original Godot. Reinstall existing copies from source to get this behavior. The installed native plugin selects hard rays when `ASPECT_HARD_RAYS` is unset or 1. Set it to 0 before launching to respect authored shadow flags and the previous bounce policy. Reopen the project after changing a switch. The old CPU copy bridge is a separate compatibility control.

**Lighting changes.** Hard rays turn on geometric blocking even for lamps whose artists disabled shadows. An opaque fixture around a point light can now block it. The House can become much darker. Choose compatibility when assessing gameplay readability. The old **p** control enables return while keeping authored shadow exceptions. The older **s** control substitutes a heuristic for escaping certain shells. Neither is the hard profile.

## Contract and controls

* World renders at native 3840 × 2160. Raster depth and material cutouts determine primary coverage. Direct and secondary illumination test actual finite segments to current point and spot lights, or forward rays toward directional lights. A hardware any-hit can prove binary blockage. Reopen the entire interval when that candidate fails alpha, including coincident surfaces. Closest reflected, refracted and donor landings use the shared ordered query, including equal-distance refinement. [Ordering](../compiler/SELECTIVE.md) remains numerically fallible. Keep current offsets and the level-zero UV ray mask approximation, including on triplanar materials.
* All native routes measured here, including prior compatibility, use hardware visibility. No light-depth map is prepared or sampled. The replay now checks the reported route during timed, isolated and audited execution. See [combined verification](RAY_REVIEW.md#combined-verification) for the latest audit. Compatibility can bypass disabled shadows. Its older masked traversal can skip coincident support and has a layer cap. The new route enables the existing 96 first-contact donors per lamp, including sources outside the camera. Their six-lobe interpolated redistribution still lacks second-segment visibility and can leak. This does not port flat-packet receiver experiments to deformed instances.
* Finite emitters, physically calibrated energy, multiple scattering and general transparent transport are missing. The existing shader only handles bounded dielectric paths when supplied, and the Godot material translator does not generally export physical glass. Live metallic return uses one mirror direction. Blends stay outside ray geometry and use the existing sorted camera approximation. Preserve those gaps when comparing to offline references.
* **Native ray control** uses the same hardware any-hit, ordered intersections, geometry, lights, unchanged-factor reuse, skin refits and full material path. **Hard default** adds specialization on eligible opaque draws. **Owner** additionally ports the [depth and identity pass](COVERAGE.md) to current live placements and skinned geometry. It keeps the sky, rejects hidden opaque fragments and draws sorted blends separately against the retained depth. Masked triplanar inputs reject that option because their coverage differs from plain UVs. Set `ASPECT_LIVE_OWNER=1` to test the extra pass. This conventional scheduling experiment provides no independent originality claim.

## First Gems

Apple M5 Pro, macOS 26.4, battery at route endpoints. Godot 4.7.2 Forward+ Metal. Mean ms (FPS), no requested swap, two opposite orders × 321 measured gameplay states. Gameplay includes simulation, HUD and a completion check. Isolated playback includes decoding preloaded pose messages and rendering into its own target on its own queue. Both omit two initialization poses in this game. Tail columns average the per-run p95 and p99 after the first measured state.

| Route | In game | Isolated | Game tails | Isolated tails |
|---|---:|---:|---:|---:|
| Original Godot | 3.345 (299) | — | 4.03 / 5.91 | — |
| Previous compatibility | 3.832 (261) | 1.609 (621) | 5.17 / 5.76 | 2.30 / 2.69 |
| Native ray control | 3.692 (271) | 1.940 (515) | 5.18 / 7.13 | 2.77 / 3.15 |
| Hard default | 3.692 (271) | 1.946 (514) | 4.75 / 5.45 | 2.80 / 3.18 |
| Owner | 3.626 (276) | 2.268 (441) | 4.76 / 5.62 | 3.26 / 3.65 |

Godot wins by 1.10× with different optics. The apparent 1.04× hard game gain over compatibility reverses in replay. Hard gameplay means ranged from 3.221 to 4.163 ms. No consistent specialization gain follows. The earlier [compatibility run](GAMES.md) reached 3.496 ms (286 FPS) vs Godot 3.308 ms (302 FPS). Keep Owner optional. It adds ~34 MB to 183 MB sampled game device use here. First Gems has only eight placements. Compatibility here retains the older subview diffuse return. The House compatibility root view disables it.

After the first measured state, Hard averages .081 ms translation, 2.433 bridge and 1.174 remaining host work. Decoded pose through completion costs 2.319 inside the bridge vs 1.904 isolated. GPU service takes 2.072 vs 1.674. Their difference cannot be assigned solely to host code. Waiting overlaps GPU execution. Mean action through checkpoint is 3.675 ms vs 3.352 Godot. Initialization, driver cache, scanout and physical input require separate treatment.

All 321 hard-state stores agreed across all three hardware-ray settings and with isolated playback, before HUD. Compatibility and its own replay matched. Against hard it differed at measured frame 146 only. A prefix replay found one green channel changing 98 to 97 at (3756,1164). Earlier [independent Cycles](../adapters/comparison/README.md) display spatial/change RMS on pairs 145 and 274 was 7.03/5.69 and 2.85/3.15 for earlier Aspect vs 9.46/7.84 and 4.50/4.06 for Godot. Split noise proxy was 3.15/2.68 and 1.40/1.51. This historical comparison does not establish current physical parity.

## I Am Good

The imported moving scene contains skinned characters, 51 materials including three blends, three triplanar materials and eleven normal maps. None supplies physical transmission. All fifteen lights at the initial pose explicitly disable shadows in the game. Forcing hard visibility therefore changes the lighting problem. The hard controls retain the same enabled visibility and return terms. In the two games no tested material exercises general triplanar cutout ray parity.

Same hardware and endpoint power as First Gems. Two opposite orders of 296 action-matched native checkpoints. Here steady means exclude the expensive first completion from both game and isolated clocks. Tails use that same interval. Rates in parentheses are completed FPS.

| Route | Steady game | Steady isolated | Game tails | Isolated tails | All game | All isolated |
|---|---:|---:|---:|---:|---:|---:|
| Original Godot | 5.547 (180) | — | 8.81 / 13.55 | — | 5.607 (178) | — |
| Previous compatibility | 15.326 (65.2) | 5.627 (178) | 16.89 / 22.50 | 6.35 / 7.99 | 31.635 (31.6) | 9.436 (106) |
| Native ray control | 16.142 (62.0) | 8.904 (112) | 17.37 / 22.69 | 10.10 / 10.92 | 32.396 (30.9) | 12.585 (79.5) |
| Hard default | 15.990 (62.5) | 8.909 (112) | 17.30 / 24.79 | 10.25 / 10.99 | 32.244 (31.0) | 12.598 (79.4) |
| Owner | 16.729 (59.8) | 9.672 (103) | 18.20 / 24.60 | 10.89 / 11.72 | 32.949 (30.3) | 13.404 (74.6) |

Godot completes steady game frames 2.88× faster under different lighting. Previous compatibility is 1.04× faster in game and 1.58× faster isolated with different work. Earlier [Simple](GAMES.md) achieved 15.149 ms (66.0 FPS), fastest recorded compatibility 14.830 ms (67.4 FPS). Against the same-work hardware control the current specialization of ~37 of 264 draws is inconclusive at 1.010× in game and 0.999× isolated. Owner raises draw count to ~527, adds 34 MB and loses on both clocks. Keep it optional. Test opaque visibility ordering and reduced material work where overlap warrants it before adding another pass.

All 296 native stores agree across hard settings, and each route agrees with its corresponding isolated replay. Every hard store differs from compatibility. First hard completion averages 4.83 s in game and 1.10 s isolated from already exported geometry. This excludes project import and process launch. Hard action to checkpoint averages 15.09 ms vs 14.80 previous and 4.16 Godot.

* Hard steady game averages 3.436 ms translation, 10.126 bridge and 2.428 other host work. The bridge includes 0.548 pose parsing and 8.489 decoded pose through completion. That last clock includes 0.140 encode and submit and 7.736 blocking completion. GPU service takes 6.968 in game vs 7.177 isolated. Decoded pose through isolated completion takes 8.202. Compatibility GPU service takes 6.235 vs 3.939. A hosted clock can obscure a substantial change in isolated rendering cost. Check queue occupancy, traffic and clock scaling.
* Average sampled peak process / reported device MB are 461 / 921 Godot, 1777 / 1721 compatibility and 1778 / 1721 hard. Hard isolated uses 943 / 1188 process / Metal. Counters differ in scope and can overlap on unified memory. Focus integration work on invalidating changed resources directly, sharing host assets and reducing synchronization while preserving pose identity.

### Why the House darkens

The game deliberately lets point lights shine through fixtures and walls. Hard visibility removes both paths. An [independent geometry check](../adapters/games/ray_check.py) on the translated input found all 14 omnidirectional centers inside opaque, nonemissive backlit meshes at frames 145 and 275. Each mesh has absolute winding ≈1 about its point. Each blocks all 1,024 spherical test directions within 0.2 scene units. This sampled diagnosis excludes the spots and does not prove watertightness. A white backlit surface can remain visible without delivering the corresponding exterior light.

**Gameplay risk.** At 245, 87.34% of pixels below the top 120 rows have display gray ≤8 under hard, vs 60.49% compatibility and 58.45% original. At 275 those shares are 76.97%, 39.73% and 37.16%. The room, player and wall cues become hard to read even with the flashlight. Use **a** for compatibility or **g** for the original. The launcher warns before starting.

Two [Cycles interpretations](../adapters/games/PHYSICAL.md) bracket a modeling decision. Solid retains opaque bulbs around point emitters. Shell transfers their flux to outward emitting surfaces. Both use six bounces, inverse-square falloff, the translated packet, approximate materials and shared camera fog. Neither is the game's artistic lighting. Native display RGB spatial / signed-change RMS out of 255 below the top 120 rows follows. Two eight-path seeds per frame, undenoised. Half split estimates noise with shared seeds across adjacent frames. Do not read a small difference as significant.

| Reference and gameplay pair | Godot | Compatibility | Hard | Half split |
|---|---:|---:|---:|---:|
| Shell 145–146 | 24.97 / 23.10 | 23.03 / 21.60 | 29.86 / 22.48 | 16.80 / 17.64 |
| Shell 275–276 | 34.18 / 20.27 | 28.90 / 17.32 | 19.88 / 14.27 | 13.80 / 11.38 |
| Solid 145–146 | 33.87 / 15.61 | 28.83 / 15.21 | 14.09 / 15.64 | 0.19 / 0.27 |
| Solid 275–276 | 40.26 / 15.01 | 34.41 / 12.98 | 9.28 / 4.31 | 1.37 / 0.92 |

Hard's pre-pickup spatial ranking reverses with source interpretation. Against Shell its worst 120-pixel square reaches 192.2 RMS near the bulb at (240,240). Even after pickup 45 tiles worsen by over one code versus compatibility while 290 improve. Against Solid the hard route still has local errors up to 173.2 and misses pre-pickup motion. Registration favored unshifted frames and the audit reproduced five original game stores exactly. The independently rendered interpretation shares upstream import omissions.

Earlier [isolated Cycles controls](../adapters/games/PHYSICAL.md#where-the-difference-comes-from) put the frame 275 wall tile mean at 97.21 with authored attenuation and blocking off, 25.41 with room blocking and bulb escape, 5.65 with opaque bulbs. Shell gives 19.46, falling to 16.57 without bounce. Visibility and source interpretation dominate that patch. Missing indirect and material differences remain unresolved elsewhere.

Next test a general, explicit finite-emitter conversion that conserves exterior flux, retains physical fixture and room blocking and feeds both direct and visibility-aware indirect paths. Require a declared source interpretation or report ambiguity. Check shadow shape, leakage and motion against the same two reference assumptions before optimizing. Preserve exact authored replay separately. Never infer universal shell transparency from these probes.

## Reproduction

Follow the [game prerequisites](../adapters/games/README.md) and [Marble setup](../adapters/godot/README.md#setup-and-reproduction). Use a quiet Metal Mac with Python 3.12, NumPy 2.2.6, Pillow 11.2.1, Xcode command-line tools and Blender 4.5.2. Leave game windows visible and avoid input. Run from checkout root. The scripts keep captures and temporary projects in disposable scratch.

```sh
python3 -B world/adapters/matched.py marble --compare-frame 146
python3 -B world/adapters/matched.py house
python3 -B world/adapters/games/ray_check.py --samples 8
python3 -B world/adapters/godot/check_install.py
```

The [runner](../adapters/matched.py) pins game motion and checks each in-game renderer's full native pre-HUD SHA-256 stream against standalone playback of its serialized poses, plus state, optical route, geometry and skin counters. It compares same-policy hard outputs across implementations and reports differences across deliberately different lighting policies. Captures, selected frame replay and audits are untimed. The hardware control keeps the ordered visibility contract. Native material specialization and prepass scheduling can be ported to conventional engines. No independent original algorithmic gain follows.

The frozen World source digest printed by the runner began `4ae7ee071f8a` for First Gems and `a2bbb02e9ccc` for House. During a concurrent packet change the former copy retained the preceding seven-argument acceleration initialization with the same live behavior. The timed First Gems driver explicitly selected hard in a build whose unset switch still meant compatibility. The current installation defaults to hard. The selected frame measurement, clearer profile checks and cross-policy grouping were integrated around the measured runs. Repeat the full packaged timing independently before claiming cross-build reproducibility.

Untimed rechecks on newer sources repeated every hard pre-HUD trajectory and store digest in game and isolated, including First Gems compatibility and the single changed code. First Gems used source prefix `1abb43678da2`, House `75e782634cee`. A clean install passed editor toggles, default hard route checks, four level loads, pause, resume, restart, exit and uninstall. Godot reported glow omission and resource leaks at exit. These checks cover source installs. The earlier heuristic shadow control also passed eight gameplay frames from the House menu. Rebuild cached copies. Add `--plate /desired/path.png` to the Cycles check for a reduced contact sheet. The enclosure diagnostic was checked on the same translated inputs separately.

Open work includes the [older House frame 165 mismatch](GAMES.md), transmittance, exact contacts, triplanar alpha parity, visibility-aware diffuse redistribution, finite emitters, import and resource lifetime, closure of retained Godot shutdown warnings, cross-device timing, matched physical and perceptual comparisons and blind motion review. Preserve the original game's Jolt unsupported shape-scale warning and its effect on physics as an upstream caveat. Measured store equality at a renderer boundary does not cover those claims.
