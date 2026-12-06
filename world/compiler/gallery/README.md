# Meridian · a kinetic observatory

[Play Meridian](../../../Play%20Meridian.command) on Apple Silicon with Metal ray queries, Xcode command-line tools, Python 3.10+, NumPy and Pillow. Space starts the eclipse. Drag to look, WASD moves, Q/E changes height, Tab selects an assembly and arrows translate it. N selects a light, IJKL moves it. Esc exits. This uses the ordinary World player. The launcher selects 20-sector continuous geometry and the new packet option `--query-landings`. Other workloads keep their previous default.

[Source](meridian.py) constructs 1,352 [affine disks and annuli](../AUTHORING.md). Parametric wreaths, intersecting orbital planes, twisted elliptical petals, fluted piers, a transit dial and a rippled mirror pool share three procedurally generated finish maps. A 240-state loop varies the observer, three point lights, tint and translations of twelve assemblies against the fixed hall. There is no baked image or imported mesh. This tests composed planar domains. General curved solids, Boolean intersection, rotation of individual axes and continuous area illumination remain open.

## What the representation buys

A thin ring with inner radius ratio r uses only π(1−r²)/4 of its rectangular carrier. Rejecting thousands of empty hits can dominate the few triangles saved. Optional `carrierSides=N` in [World](../../engine/ellipses.h) replaces that box with N strips. At each angular knot the outer radius is 1.00001/cos(π/N) and the inner radius is 0.99999r. In real arithmetic the shell covers the exact annulus. World still evaluates both quadratic edges at the sample, including on reflected paths. This sidesteps silhouette tessellation error. Carrier rounding, sampling, depth ties and texture gradients remain. Use 6–128 strips on annuli with r ≥ .25. Meridian applies them at r ≥ .65. The ordinary automatic map cost estimate counts only two triangles per authored domain. Force the same layered map method for this comparison.

A second issue affects masked optical queries. World normally finds the closest geometric hit and restarts beyond rejected opacity. Advancing by even one representable distance can skip a valid coplanar candidate. [Candidate traversal](../../engine/world.metal) keeps all triangle depths eligible until a covered hit is committed. It returns that triangle's attributes to traced diffuse donors, reflection and other users of `land`. This option changes neither camera rasterization nor point shadow construction. It does not amend separate direct occlusion ray modes. Two simultaneously accepted materials at identical depth still have ambiguous ownership.

The [mirror regression](../check_ellipses.py) unfolds a moving reflected disk inside a coplanar annular hole, in both submission orders. Away from the narrow numerical exclusion bands, restart misclassified 51,994–174,339 native centers per frame. Full query missed zero in all four tests. In the gallery, raising the landing cap from 64 to 512 changed no tested frame-zero pixel. Switching to query reduced box versus 20-sector RMS from 5.420 to 0.591. At (1778,634) the box changed from RGB (254,254,245) to (50,39,23), agreeing with the sector. This identifies a serious restart failure and leaves other disagreement unresolved.

## Native comparison

4 December 2026, Apple M5 Pro, macOS 26.4, AC. Every row uses two opposing orders of the first 64 fresh poses, native 3840 × 2160, depth one, no swap. Measure first begin through last completion including gaps, excluding setup, capture, physical reference and display. Every interval exceeded 4.167 ms. No prior Meridian results exist. The restart column is the original World route. The original analytic input used box carriers. Fixed N inscribes N segments per circular boundary. Adaptive A100 and A10 choose N per surface using the largest singular value times 1−cos(π/N), limiting geometric sagitta to 100 or 10 micrometres. They retain identical affine UVs, normals, materials, light motion and holes up to the geometric approximation.

World settings for every row include layered 512² point shadow faces, the ordinary diffuse field with traced donors, normals, reflections, glass support and material specialization. Full and restart differ in landing traversal alone within the final build. The Godot 4.7.2 Forward+ Fast control uses the [existing adapter](../../../benchmarks/aspect-world/third-party/README.md) with A100. Its command drain, attenuation, shadows, material implementation, missing equivalent diffuse return and missing pool mirror differ. No equivalent Godot analytic input is available. Ratios below divide Godot time by full query time and are descriptive only. Above one favors World. MB is sampled World Metal allocation, excluding other process storage.

| Geometry | Triangles | Restart ms (FPS) | Full query ms (FPS) | Godot/full | Full p95 / p99 ms | GPU ms | MB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Box | 2,704 | 131.14 (7.6) | 39.10 (25.6) | .27 | 43.16 / 60.30 | 38.25 | 116 |
| 20 sectors | 14,750 | 12.30 (81.3) | 16.68 (59.9) | .62 | 17.02 / 38.50 | 15.86 | 118 |
| 64 sectors | 42,646 | 11.67 (85.7) | 15.85 (63.1) | .66 | 16.08 / 37.20 | 15.03 | 127 |
| 32 | 53,408 | 5.15 (194.3) | 8.52 (117.4) | 1.22 | 8.39 / 29.77 | 7.74 | 128 |
| 128 | 213,632 | 6.70 (149.3) | 11.08 (90.2) | .94 | 11.07 / 32.37 | 10.29 | 153 |
| 512 | 854,528 | 12.14 (82.3) | 19.75 (50.6) | .53 | 20.85 / 42.29 | 18.96 | 248 |
| A100 | 279,977 | 9.26 (108.0) | 14.93 (67.0) | .70 | 15.45 / 35.86 | 14.15 | 163 |
| A10 | 883,849 | 23.62 (42.3) | 37.11 (26.9) | .28 | 42.07 / 54.74 | 36.27 | 255 |
| Godot A100 | 279,977 | 10.40 (96.1) | — | — | 11.01 / 28.15 | unknown | — |

Godot was 1.60× faster than the gallery setting. A100 can retain the opaque restart path, which was 1.12× faster than Godot and 1.80× faster than the gallery. A10 restart was 1.42× slower than the gallery. None qualifies as a matched optical win. Unlike the questionable original box route, 20 sectors with full query fix the coplanar failure. They are 2.34× faster than box with the same fix. They cost 16.68 ms despite using nineteen times fewer triangles than A100. Candidate processing, coverage and ray work still matter.

Gallery generation took ~200 ms including textures versus ~258 ms A100. Stored packets are 3.4 and 15.5 MB. Both issue 1,352 geometry draws before pass expansion. Full query internal launch through first completion averaged 120 and 130 ms, pose updates .124 and .127 ms, peak process RSS 61 and 84 MB. The generation saving (~58 ms) is spent after roughly eight frames against opaque A100 at steady cost. Godot process RSS peaked at 332 MB. These counters overlap. No structural recompile occurs during rigid motion. Import times are single observations.

The [selective screen](selective.py) adapts the SDK depth strategy to retain hit attributes. It tries closest first, reopening one representable step before rejection for candidate continuation. It passed the mirror test and matched both full-query captures exactly on the three analytic layouts. It took 45.78 ms (21.8 FPS) on box, 17.04 (58.7) at 20 and 16.06 (62.3) at 64, slower than full query in each case. A100 took 11.29 (88.6), slower than ordinary opaque traversal. Its output differed from full query by over 16 codes on 569 observations, peaking at 233. Keep this experiment disposable. Test alternatives that can classify actual coverage without paying for empty ring centers or repeating traversal.

## Quality and limits

Independent double ray/plane intersections compare first domain identity under exact circular and regular polygon support on 48,000 uniformly sampled native pixel centers per pose, frames 0 and 1. These counts measure ideal geometry, excluding GPU errors. The image comparison uses actual GPU output. Before scoring, set diagnostic limits of ≤0.1% owner differences, ≤0.1% pixel observations differing by over 16 codes in any channel and ≤3 RMS in every 120² tile, both spatially and in signed frame change. The comparator is World 20-sector, same traversal. This is a strict consistency screen. It does not define perceptual equivalence.

Cycles 4.5.2 Metal independently integrates A100 with Principled materials, six events, two eight-sample seeds, box filter, no denoise, common exposure after averaging linear radiance. The gallery adapter extends the shared importer to all lights and tangent normals. Full-frame half-split RMS is 14.49 spatial / 15.69 temporal codes. Physical scores remain noisy and share tessellation, input translation and material conventions. There is no convergence or normal-view blind equivalence claim.

| Geometry | Ideal wrong / 96k | vs 20, % >16 space / change | Worst tile RMS space / change | Cycles RMS full space / change | Cycles RMS restart |
|---|---:|---:|---:|---:|---:|
| Box | 0 | .008 / .016 | 2.97 / 3.60 | 34.97 / 33.21 | 35.03 / 33.37 |
| 20 sectors | 0 | — | — | 34.97 / 33.21 | 34.98 / 33.21 |
| 64 sectors | 0 | .010 / .020 | 2.82 / 3.61 | 34.97 / 33.21 | 34.97 / 33.21 |
| 32 | 6,076 | 8.801 / 10.766 | 80.27 / 97.00 | 40.54 / 40.48 | 40.54 / 40.48 |
| 128 | 416 | .867 / 1.522 | 17.80 / 24.70 | 35.05 / 33.38 | 35.05 / 33.38 |
| 512 | 25 | .291 / .482 | 7.20 / 9.02 | 34.97 / 33.21 | 34.97 / 33.21 |
| A100 | 32 | .313 / .503 | 7.09 / 9.12 | 34.97 / 33.20 | 34.97 / 33.20 |
| A10 | 5 | .275 / .414 | 7.29 / 8.82 | 34.97 / 33.21 | 34.97 / 33.21 |
| Godot A100 | 32 | 28.99 / 15.51 | 141.22 / 107.65 | 46.13 / 24.43 | — |

No tessellation passes all three tests. Even 64 sectors miss the temporal tile gate. The apparent agreement in physical global scores hides edges, highlights and reflection errors. On the central dial and lower pool, gallery RMS is 38.40 and 53.51 vs A100 38.38 and 53.51, Godot 43.04 and 75.09, split noise 15.95 and 20.59. Godot's lower full-frame change error coexists with the missing reflection. Next separate filtering, coincident accepted owners and sampled point-depth errors with local converged references. Check longer motion, disocclusion, presentation and input latency before adoption.

## Reproduce

Use the prerequisites above plus the [benchmark dependencies](../../benchmark/README.md), official Godot 4.7.2, Blender 4.5 and FFmpeg with libx264 for optional media. Run these commands from the checkout root.

```sh
export GODOT="$HOME/Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot"
python3 -B world/compiler/gallery/study.py --media /tmp/new-meridian-export
./Play\ Meridian.command --window-check
```

Omit `--media` for aggregate output only. The still and inspection crops use frame 0. The 4K movie shows every second native pose at 30 Hz, encoded separately from timing. It demonstrates content independently of display delivery. Remove exports after viewing. The study uses disposable builds and several GB of temporary reference storage. It tests the landing cap, selector and whole frame separately. Run [the mirror regression](../check_ellipses.py) against a fresh World build for the exact ownership control.

The reported runs used those operations separately during development. The assembled wrapper needs an uninterrupted clean replay. Restart measured build digest prefix 530d2a0586838812, full query 253201165f317e8f (SHA-256 of sorted engine filename/hash JSON). The ordinary option remains the restart control. Both prior captures matched the final restart build exactly for all eight representations. Window exercise and decoding of the refreshed query movie passed. A10 and 64 restart were added in a separate opposing pair. Spatial and motion scores cover only two adjacent poses. No new SDK component, general speed advantage or joint speed and accuracy advantage follows.
