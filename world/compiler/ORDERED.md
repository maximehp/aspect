# Ordering reflected contacts

Use **O1** as the practical specialization control. For repeat and omission checks add **`--ordered-landings`**. It selects the candidate path even without `--query-landings`. Ordinary, first-covered and ordered modes are different experiments. Keep the older clocks and [failed optical replay](OPTICAL_RESULTS.md) labeled accordingly.

**Scope correction.** [New contact tests](SELECTIVE.md) show that this replay rule can prefer a farther surface when candidate depths differ by a single float spacing. Keep it for historical paired replay. Physical ordering remains unresolved.

## What switched in Kitchen

A primary ray inside extractor hood draw 65, primitive 6 at pixel (617,1143), pose 62 reflects toward two neighboring faces of the window frame. Eight independent original prefix runs produced both RGB (97,115,108) and (58,73,72). In a disposable shader probe we recorded the mirrored ray and the candidate returned by Metal, including its distance, primitive, barycentrics, world position and normal. Filter the nearest hood surface by x > −2.475 and normal x > .99 if repeating that probe in `metalReturn`. Other fragments at the same screen address can run before depth rejection.

With **the same ray and identical returned float distance 3.859935284**, the native closest hit changed between primitives 457 and 452 in the batch starting at index 3,119,100. Their normals after orientation are approximately (−.028,0,1) and (−.960,0,−.281). Their diffuse coefficients agree. The different normal changes secondary shading before any final display omission. This explains the 42-code switch even with the optical compiler off.

[The regression](../benchmark/ordered.py) independently solves the two plane intersections from the recorded binary32 ray. Both are interior. The distances are 3.8599346643 and 3.8599352572. Primitive 457 is physically first for that ray. The ordered path returns its brighter result, including after reversing triangle storage and draw order.

## Scope of the fix

[World landing selection](../engine/world.metal) forces programmable candidates and keeps traversal open. Committing a provisional hit could prune equal distances. Rejected analytic or masked coverage never owns a ray. Skip shading farther candidates. For identical native distances compare local plane corrections n·(v−p)/(n·w), with p the common ray point, w the ray direction and v a triangle vertex. Evaluating near contact avoids adding a small correction back into the rounded distance. If still equal, prefer the earlier source triangle index, then placement and batch. This arbitrary last convention is stable for a fixed packet. Reauthoring genuinely overlapping materials can change it.

This affects `land`, including traced donors, reflection and refraction. Primary raster ownership and direct shadow queries have separate rules. The refinement uses float arithmetic and falls back to zero for singular or nonfinite corrections. It cannot recover a missing hardware candidate, certify grazing rays, repair unequal rounded distances or guarantee identical results across vendors. It ranks ownership only. Ordinary hit attributes and distance still feed transport. Full enumeration can be expensive on long rays. It disables hardware opaque pruning and the optional first-landing shortcut.

## Native costs

4 December 2026, M5 Pro, macOS 26.4, AC at both endpoints of all 24 timed processes. World engine digest starts `812b9a2b3869b0b1` using the benchmark hash. Later first-landing integration changed source. These are earlier isolated clocks. Four processes per route, alternating order, 64 native 3840 × 2160 fresh poses each. O1 with unchanged materials, motions and layered shadows. Time first begin through last serial completion including gaps. Exclude scene setup, captures and display. Pooled p95/p99 and historical counts over 25/6 ms. RSS and device memory overlap. Candidate commits the closest covered hit. Ordered retains candidates until tie ranking is complete.

| Room | O1 traversal | ms (FPS) | p95 / p99 | Late / 256 | GPU ms | Peak RSS / Metal MB | World throughput ÷ Godot |
|---|---|---:|---:|---:|---:|---:|---:|
| Grey | Original | 1.913 (522.8) | 2.17 / 21.47 | 4 | 1.57 | 73 / 143 | 2.35 |
| Grey | Candidate | 2.115 (472.8) | 2.32 / 23.52 | 4 | 1.77 | 74 / 143 | 2.13 |
| Grey | Ordered | 2.184 (457.8) | 2.44 / 23.28 | 4 | 1.85 | 74 / 143 | 2.06 |
| Kitchen | Original | 3.364 (297.3) | 3.43 / 23.21 | 4 | 2.88 | 161 / 336 | 1.67 |
| Kitchen | Candidate | 4.545 (220.0) | 4.83 / 25.55 | 92 | 4.09 | 161 / 336 | 1.24 |
| Kitchen | Ordered | 5.882 (170.0) | 6.31 / 28.07 | 256 | 5.42 | 161 / 336 | 0.95 |

Reuse [Godot Forward+ Fast](../benchmark/BASELINES.md) at 4.496 ms (222.4 FPS) Grey and 5.614 ms (178.1 FPS) Kitchen. Its lighting, reflections and synchronization differ. Earlier O1 took 1.890 (529.1) and 3.328 (300.5), earlier automatic 2.046 (488.8) and 3.514 (284.6). Older faster 1.8304 (546.3) and 3.2099 (311.5) configurations change optics. None establishes equivalent quality.

On frames 0–1 and 31–32, the new ordinary and ordered O1 agree to 0.001 code in paired spatial / adjacent-change RMS against fresh Cycles draws. Grey gives 15.18/12.47 and 15.49/19.63, Godot 24.50/15.43 and 28.98/27.75. Kitchen gives 16.98/14.82 and 17.97/22.18, Godot 35.61/16.73 and 40.76/33.84. [Same protocol and noise limits](OPTICAL_RESULTS.md#image-checks), about 6–11 codes disagreement. These pairs cannot test the pose-62 owner. Its independent comparator is geometric.

A disposable alternative took a native first hit. For covered opaque hits with minimum barycentric component above 1/256 it stopped. Other opaque hits reopened a ±4 representable distance window and applied the ordered reduction. A masked first hit searched the full interval. This recovered the brighter sample in six cold starts. Two opposing runs put it at 2.077 ms (481.5 FPS) Grey and 3.915 ms (255.4 FPS) Kitchen, vs paired original 1.835 (544.9) and 3.287 (304.2). That is 2.16× and 1.43× the Godot rates, respectively, with unresolved quality. Either winner can trigger a different branch, and overlapping interiors can tie too. We discarded this heuristic. Test structural exclusion of unambiguous interiors or a narrow second query around every nearest covered depth. Prove candidate completeness before replacing the reference.

## Reproduce

From the checkout root with the [benchmark prerequisites](../benchmark/README.md), use the following commands. The harness builds a disposable player. `check` captures full native images separately from timing. Allow several GB of temporary space. No application startup, Godot or reference generation is needed for replay.

```sh
python3 -B world/benchmark/ordered.py check
python3 -B world/benchmark/ordered.py time
python3 -B world/benchmark/ordered.py history --rooms second
python3 -B world/benchmark/ordered.py physical
```

For a direct packet run append `--legacy-packet --auto --reflect --normals --glass --optical-effort 1 --ordered-landings` to World’s scene and output arguments. The physical action invokes Blender for two draws per pose in scratch. Pass `--refs DIR` instead to reuse paired Cycles caches from [the optical sweep](../benchmark/compiler.py) before cleanup. The action verifies input hashes, seeds and sample counts, then reports both primary pairs. It does not retime Godot.

To inspect the original nondeterminism, omit both landing flags. In a disposable shader build add distance, barycentrics and `h.primitive_id` to `Landing`, copied at `s.hit=true`. Pass a shared storage buffer through `shade` to `metalReturn`, binding it in the camera pass. At the filtered hood fragment above, copy p, w, those hit fields and the oriented s.n after `land`. Read after command completion. Run separate processes with `--start 62 --count 1 --save-frame 62` and with `--count 63 --save-frame 62`. The original hood position was (−2.474581957, 1.683567166, −0.05870242417) before adding the 0.0003 +X bias. Direction was (0.7052673101, −0.02574504353, −0.7084738016). A single observed state does not disprove a scheduling-sensitive tie.

## Acceptance boundaries

The isolated mirror test places two exactly coincident sheets behind the eye, reverses their submission and checks both an accepted tie and rejection of the first sheet. The real edge test reverses both primitive storage within the window batch and draw submission. RGB (97,115,108) is a regression sentinel for the pinned inputs and host. A legitimate future shading change needs a fresh ownership check.

An initial disposable build reproduced the nearer result on ten cold runs. On the earlier timed revision, ordered runs returned the nearer side. Historical-style rough 4 contact, shared and query-map routes on Kitchen matched two cold repetitions each at 0, 1, 31 and 32 against the prefix. This narrow success cannot attribute earlier defects to the same tie or close replay on all paths.

The primary omission test uses **ordered visibility on every arm**, including O1, O2 with zero omission, and O2 with budgets 1 and 4. It requires repeated independent 64-frame runs to agree, checks five cold poses and a ten-pose jump sequence against the corresponding prefix images, and rejects any budget exceeded by either absolute channel error or signed adjacent-change error against ordered O2 zero. The latter is deliberately stricter than the sum of two frame allowances. A failed run cannot certify even this sampled comparison. Use the separate legacy sweep only for historical diagnostics.

## Integrated verification

An intermediate edit extracting candidate coverage removed a shader-local binding still needed for ordered ties. The native test caught the compile failure before any acceptance result on that edit. The binding was restored. The full sequence uses the corrected engine `41303e03906b1eb4`. The two rooms ran independently, concurrently for untimed image checks. The isolated signed-interval and movement checks in [check_optical.py](check_optical.py) also passed with ordered traversal in every arm. Later receiver changes yielded engine `e0c55bcb063b8fbc`. Its isolated coincident and reversed-storage checks passed. Its RGB matched the preceding corrected build at poses 0, 1, 31, 32 and 62 for all four ordered arms in both rooms, 40 images. This does not transfer timing or untested replay history to the later build.

**Passed on both imported rooms.** Every arm repeated the 64 RGB images exactly, including the five cold poses and ten jumps. The reversed-storage and coincident-sheet tests passed. The largest channel changes below are identical for space and time in each cell. Counts are changed pixels across 530,841,600 spatial observations and 522,547,200 adjacent-change observations per room.

| Ordered pair | Peak codes | Grey changed space / time | Kitchen changed space / time |
|---|---:|---:|---:|
| O2 zero vs O1 | 1 | 972 / 1,922 | 754 / 1,489 |
| O2 one vs zero | 1 | 6,620,403 / 11,052,109 | 5,115,580 / 8,483,413 |
| O2 four vs zero | 2 | 28,941,461 / 38,230,689 | 12,792,640 / 18,325,092 |

The final harness additionally rejects O2 zero arithmetic drift over one code against O1. The observed maxima above pass. The physical action used existing paired draws. Automatic regeneration is provided for convenience and awaits a fresh full replay.

The geometric owner test establishes a specific reflected contact. Neither the reference nor its measured display differences prove a general perceptual bound. Quantify an efficient tie-safe route in ordinary gameplay, test changes of topology and materials, independent GPU implementations, thinner gaps, cancellation at large coordinates and exact ambiguity policies. Keep previous nonordered defects open on their own paths.
