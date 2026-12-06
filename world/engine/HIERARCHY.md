# Geometry and optical hierarchy screens

Keep full prototype geometry as the common fallback. The compressed chart, layered projection and camera-following depth experiments below failed different tests. No accepted speedup at matched fidelity. [Current integrated comparison](../RESULTS.md) and [external configuration](../../benchmarks/aspect-world/third-party/RESULTS.md) own the release clocks.

## Complete dynamic frames

M5 Pro, macOS 26.4, AC, 3840 × 2160, 48 mixed trail requests including first and gaps through serial completion. No loading, setup or display. There are 33 distinct poses. One pass per screen, so small clock differences are uncertain. Metal MB are sampled, excluding host buffers. Camera submissions are mean millions of triangles including a few depth-launch triangles. Map / return / camera are GPU ms on a separate split run over requests 1–31 after first, with extra waits. Map includes instance acceleration update. Smooth and jump columns are display RGB RMS in codes for space / signed change against the common two Cycles draws at 0–1 and 31–32. Lower is better. Reference half disagreement is 11.28 / 15.47 and 11.17 / 15.76. Captures are separate. Godot has different optics and synchronization, with no matched stage counters.

| Route | ms (FPS) | Metal MB | M tris | Map / return / camera | Smooth | Jump |
|---|---:|---:|---:|---|---|---|
| Earlier flat default | 15.27 (65.5) | 5551 | 18.01 | – | 36.69 / 39.85 | 35.38 / 41.81 |
| Earlier fast restart¹ | 13.34 (75.0) | 5551 | 18.01 | – | 37.89 / 41.43 | 36.64 / 44.09 |
| Compact full | 14.33 (69.8) | 789 | 18.01 | 4.17 / .15 / 10.15 | 36.69 / 39.85 | 35.38 / 41.81 |
| Loose optical charts | 13.18 (75.9) | 701 | 15.25 | 4.17 / .15 / 8.88 | 39.97 / 44.42 | 39.01 / 47.63 |
| One-pixel screen | 14.23 (70.3) | 788 | 18.00 | – | 36.69 / 39.85 | 35.38 / 41.81 |
| Camera focus | 14.37 (69.6) | 791 | 18.01 | 3.33 / .15 / 10.63 | 34.43 / 38.29 | 33.43 / 40.30 |
| Loose plus focus | 13.10 (76.3) | 704 | 15.25 | 3.45 / .15 / 9.42 | 38.22 / 43.42 | 37.63 / 46.76 |
| Camera focus at 256 | 13.15 (76.1) | 780 | 18.01 | – | 37.26 / 41.07 | 35.95 / 43.44 |
| Godot Fast | 42.56 (23.5) | – | – | – | 38.04 / 45.13 | 37.34 / 52.24 |
| Godot Indirect | 76.07 (13.1) | – | – | – | 34.36 / 42.91 | 34.18 / 47.80 |
| Earlier [alpha ray control](../lighting/FOREST.md) | 203.85 (4.91) | 5538 | – | – | 29.12 / 30.63 | 27.89 / 32.60 |

¹ Before optical and gradient corrections. Another run reached 13.28 ms (75.3 FPS). Godot Fast took 2.97× compact full time, 3.25× loose plus focus and 2.96× camera focus. Loose plus focus saved 8.6% over compact while losing quality. All missed every historical deadline. The initial compact screens used the instance implementation before flat-record packing and stricter input validation. Repeat against the latest host before claiming small differences.

A disposable flat control traced native primary rays through the same hardware hierarchy used by light, donor and reflected visibility. It used analytic UV gradients from each triangle and a candidate query after the first alpha rejection. Only winning hits shaded. Nonmetal, nontransmissive trail only. Camera submissions fell to a single triangle but camera GPU service took 12.28 ms over requests 1–11, complete mean 16.98 ms (58.9 FPS), slower than the earlier default. Fast took 2.51× as long. Both paired scores rounded to earlier flat default. This failed to justify retaining the variant.

## Prototype-local geometry

For each connected chart of 8–512 triangles within one material, build an alternative from local grid representatives. Keep real extreme vertices and original optical assets. Estimate occupied area from three alpha taps per triangle. Gate replacement on change in six one-sided projected areas, the first occupied position and normal moments, and total area, normalized by occupied area. This measures summed support. It cannot resolve overlapping depths, gaps, normal distributions or boundary positions. Transform and shade the selected geometry normally in every consumer. No illumination is baked. The current screen chooses a common cut offline. Independent runtime camera, light and reflected cuts with full-detail fallback remain missing.

Three bins per longest extent and moment tolerance .55 dropped 36.08M to 30.27M triangles in 2.34 s packet conversion. The optional displacement screen kept 36.077M in 3.86 s. It rejects changes exceeding approximately one pixel of angular displacement for any sampled camera or light origin across all placements using local enclosing boxes. This is an opportunity estimate sensitive to the known trajectory. It gives no silhouette guarantee and cannot guard arbitrary edits or secondary views. Large charts, disconnected sheets and unsupported cases stay separate. Some small openings inside one chart can disappear. Rejected.

### Can opacity or more depth layers rescue the reduction?

CPU geometry diagnostics only. No corresponding Godot, Cycles or whole-frame rate exists for these isolated prototype projections. They do not enter the frame comparison.

* The dominant prototype draw contributes 25.21M transformed triangles. At base mip, a vertex above cutoff proves at least some admitted support on nondegenerate triangles by continuity. At most 2.88% can be entirely empty. Opposing vertex witnesses prove at least 72.88% mixed. Testing the entire bilinear UV bounding box certifies 9.63% solid, zero empty, rest unresolved. At mip 4 those figures are at most 2.25% empty, at least 63.20% mixed, 8.81% certified solid and zero certified empty. Ideal fixed box mips, independent of actual native gradients and mip rounding. Only 6.01% certify solid across levels 0–4. Subtriangle opacity lookup could reduce individual ray work. Whole-triangle deletion has little headroom here.
* Project the same local draw along each axis into 512². Store all alpha-passing centre depths. Occupied rays have 2–3 median layers, 8–9 at p95 and up to 31. Reproject unit cells at constant depth to an oblique parallel view within the same bounds. Compare against fresh triangle rasterization with bilinear opacity. All three axes match at zero turn. At 1° on Z, one layer misses 17,213 of 92,751 occupied samples. Four miss 5,304. Even all layers miss 4,460, add 4,430 false hits and return first depth wrong by more than one texel length at another 22,834. At 5° one layer misses 28,398 of 94,057. At 1° and doubled target density even all layers miss 25,845 of 371,130. These are unlit coverage and depth errors. Normal and material agreement could only add requirements. Test smaller local domains with continuous support and depth gradients, retaining exact geometry at ambiguous transitions, before expanding direction tables.

## Two-tier angular depth

Both tiers traverse the same per-prototype geometry hierarchy. Use six 256² broad depth charts plus a 512² perspective chart per point light. Overlap the last ninth of its angular span with the broad estimate. Both read original level-zero bilinear opacity before accepting depth. This is a single directional sample per cell, with biased filtered comparisons. Neither tier preserves arbitrary subtexel openings. Reuse first depth for point visibility in primary and secondary material reads. Donors and reflected geometry still traverse the original acceleration structures. The screen allocates seven full-sized slices and rejects unused fragments before traversal. It trades angular support for density without discovering receiver pages per frame.

To separate the two changes, replacing only shadow alpha with level zero on the original flat uniform maps cost 14.47 ms (69.1 FPS), against 14.46 (69.2) with camera focus and 15.27 (65.5) earlier default. Fast took 2.94× the level-zero time. Level zero improved smooth to 35.31 / 39.21 and jump to 34.14 / 41.04. Different run conditions limit speed inference.

Camera focus points toward the eye plus .35 lamp distances forward, tangent half-width .45. On compact, top and bottom fifths improved from 37.43 / 43.26 to 34.16 / 41.06 smooth and 36.55 / 44.93 to 34.04 / 42.79 jumping. Worst smooth 120-pixel tile change RMS still rose from 65.07 to 67.17. A more decisive counterexample holds the entire frame fixed while shifting **only** the eye used by focusBasis +3 cm on X. 416,270 pixels change over 30 codes, peak 223, RGB RMS 11.03. That is artificial dependence on camera motion. Reject camera following.

### Light-locked follow-up

Keep as an opt-in benchmark transform only. Estimate one fixed axis per light slot from pose zero. Weight directions to each draw centre by squared bounding radius divided by squared range plus squared radius. Use a .72 tangent half-width. Project all later geometry and lamps afresh into these fixed world axes. Construction is one scan per initial lamp, with no per-frame direction search. Draw subdivision affects the estimate. New slots default to +Z. Large travel can leave the fine tier aimed at empty space.

On the later compact instance build, using level-zero opacity alone on uniform charts took **14.71 ms (68.0 FPS)**, smooth 35.31 / 39.21, jump 34.14 / 41.05. Light locking with that same opacity took **15.04 ms (66.5 FPS)**, smooth 34.98 / 39.02, jump 34.06 / 41.03. Fast took 2.89× and 2.83× those times. See earlier default, fastest and Godot comparisons above. Neither met the former deadline. Locked p95 was 19.01 ms, first 46.32, worst later 37.43, mean GPU after first 13.70. Split map / return / camera were 3.37 / .15 / 10.96 ms, sampled Metal 791 MB. Most of the quality gain comes from opacity evaluation. The additional change in jump error is small relative to reference disagreement. At pose zero the best native 480 × 270 tile improves from 54.06 to 43.18 and the worst regression rises from 30.80 to 31.51 against the same noisy draw pool.

With only camera inputs advanced one step all 14 full depth slices matched exactly. Advancing only lights changed the depths. Restoring pose zero restored both depths and image. However, prepending mixed pose 32 before the identical pose zero changes the chosen basis and shifts over 30 codes at 529,996 pixels (RMS 12.44, peak 220). There is no matched Godot replay control or independent light-only reference here. Stability through arbitrary edits and off-axis traversal remains unverified. Next use a scene-independent light-space address system and refine partial alpha support within it. Compare against cheap uniform fine-alpha sampling before paying for page discovery. Test moving emitters beyond the initial focus.

Kitchen packet 0–63 forced uniform query 4.07 ms (246 FPS), camera focus 4.03 (248), locked 4.25 (235). Earlier automatic layered took 3.54 (282), older specialized 3.21 (312), Fast 5.61 (178), or 1.32× locked time. See common indoor scores in World results. No matched physical or Godot component captures for the focused variants. No indoor speed justification.

In the two-screen slit control the analytic centre ray is open, closed, reopened and open at close range. Uniform 512 missed all openings. Both focused variants returned red 135, 0, 135, 135. Loose chart selection retained full slit geometry. This tests only the centre. Godot has no matching scripted slit, and coverage away from centre remains unverified.

## Repeat in disposable storage

Use Python with NumPy and Pillow, macOS Metal tools and the existing [World inputs and scoring instructions](../benchmark/README.md). Start a shell in disposable scratch with `python3 world/benchmark/scratch.py /bin/zsh`. Set W to the absolute World source directory and CACHE to the existing pinned asset cache. The scripts accept trusted packets only. Keep all output inside scratch. Export only compact summaries, then exit the shell to delete it.

```sh
B=$W/benchmark/optical
python3 "$W/workloads/garden.py" forest full --instances --cache "$CACHE"
python3 "$W/benchmark/common.py" "$PWD/full" . frames mixed > mixed.json
python3 "$B/layers.py" full 2
python3 "$B/opacity.py" full 2
python3 "$B/charts.py" full loose --bins 3 --tol .55
python3 "$B/charts.py" full guarded --bins 3 --tol .55 --pixels 1
python3 "$B/slit.py" slit
python3 "$B/focus.py" locked
python3 "$B/focus.py" following --camera
for build in locked following; do
  sh "$build/build.sh"
  "$PWD/$build/world" --scene "$PWD/full/scene.json" --frames "$PWD/mixed.json" \
    --out "$PWD/$build-rate" --count 48 --reflect --normals --glass \
    --specialize-camera --query-maps
done
```

Use an unmodified disposable engine build as control. Replace full with loose or guarded to test geometry independently. Repeat with `--stages --count 32` to isolate GPU costs, and separately with `--capture --count 33 --save-frame 0 --save-frame 1 --save-frame 31 --save-frame 32`. Always supply a fresh output directory. Score against the **flat** mixed Cycles packet with identical poses. The geometry screen chooses its optional displacement guard using the original 480 poses before timing the mixed subset. For the slit omit the mixed override and use four captures with `--bypass`, keeping query maps. To repeat the pure alpha screen use the unmodified query build and substitute `if(false)` for `if(footprint)` inside covered only. The experimental transform changes the six-slice layout and supports only query maps with traced donors. It has no general launcher or benchmark-default status. Regenerate it when the underlying engine changes.
