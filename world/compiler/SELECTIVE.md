# Refining only the nearest depth

**Use O1 as the practical control. Retain exhaustive ordering for validation.** A tight second traversal preserves the tested reflected contacts, including the tested coplanar interiors, relative to exhaustive replay. Both policies fail an independently ordered near-depth test below. It recovers part of the Kitchen ordering cost on one GPU. Grey shows no useful gain. This is an optional World implementation, with no SDK or originality claim.

## What runs

Add `--window-landings` to an O1 packet command instead of `--ordered-landings`. [World](../engine/world.metal) considers the same triangle geometry, opacity and landing attributes as [ordered visibility](ORDERED.md). The native closest-hit instruction first looks for the nearest geometric candidate.

* A miss finishes immediately.
* On rejected coverage, reopen the entire original interval and apply the exhaustive rule. Advancing the minimum can skip a coplanar accepted surface.
* On a covered finite hit, keep that candidate and search only from the preceding through the following representable positive binary32 distances, clipped to the original interval. Never commit early. For distinct candidates reporting the same minimum, compare the plane depth residual at that point, then source identity as in the reference. A failed finite seed check falls back to the full interval.

Assume finite nondegenerate input and consistent candidate distances and enumeration across the two hardware operations. Under that assumption nothing farther can beat the accepted seed in the reference ordering, and the reopened interval admits all tied candidates even on triangle interiors. No barycentric threshold gates refinement. The one-step expansion makes the tested distance an interior point except at the original limits. It does **not** bound intersection or hierarchy rounding. A backend that misses candidates or changes their distances across interval or traversal modes can disagree. Neither route corrects true depth order across different rounded distances or defines a unique physical material on coincident surfaces. Keep degeneracy, grazing rays, finite ray ends, other backends, deformation and cross-build behavior open. Native procedural solids and live gameplay are outside this test.

## Complete frames

Apple M5 Pro, macOS 26.4, battery reported at both endpoints of every run. Native 3840 × 2160. Engine digest prefix `1a2e5fe661cc98fb` under [the comparison hash](../benchmark/comparison.py). Each World route uses default arguments plus O1, with only landing traversal changed. Four opposing process orders per room. Each renders the same 64 changing poses including jumps. Means and FPS include first use and gaps through serial completion. Setup, image capture and display are separate. Tails pool 256 intervals with nearest-rank percentiles. RSS and sampled Metal MB overlap.

| Room | Route | ms (FPS) | p95 / p99 / max ms | GPU ms | RSS / Metal MB | Godot time / World |
|---|---|---:|---:|---:|---:|---:|
| Grey & White | O1 | 1.928 (518.7) | 2.27 / 16.39 / 19.13 | 1.58 | 73 / 143 | 2.30× |
| Grey & White | Exhaustive | 2.171 (460.7) | 2.46 / 18.21 / 18.52 | 1.84 | 73 / 143 | 2.04× |
| Grey & White | Window | 2.197 (455.2) | 2.54 / 18.22 / 18.43 | 1.87 | 73 / 143 | 2.02× |
| Kitchen | O1 | 3.294 (303.6) | 3.70 / 18.69 / 18.99 | 2.85 | 161 / 336 | 1.69× |
| Kitchen | Exhaustive | 5.876 (170.2) | 7.18 / 21.16 / 23.34 | 5.42 | 161 / 336 | 0.95× |
| Kitchen | Window | 4.500 (222.2) | 5.19 / 19.83 / 21.30 | 4.06 | 161 / 336 | 1.23× |

Godot 4.7.2 Forward+ Fast on battery took **4.435 ms (225.5 FPS)** Grey and **5.555 ms (180.0 FPS)** Kitchen. Repeated because earlier [AC controls](../benchmark/BASELINES.md) differ in power state. Two opposing room orders through the same 64 native poses, rate drain, player hash `c4bdda1379a904f7`. Grey means 4.453 and 4.418, Kitchen 5.538 and 5.572. Godot differs in synchronization, shadows, ambient, reflections and glass. Earlier [weighted sweep](WEIGHTED_RESULTS.md) O1 on AC took 1.899 (526.7) and 3.472 (288.0). Earlier fast configurations reached 1.8304 (546.3) and 3.2099 (311.5) with different optics. No equal-quality external speedup or joint win established.

Window improves Kitchen throughput over exhaustive by 1.31×, winning in all four orders. Incremental cost over ordinary O1 remains 1.206 ms. Grey regresses by 0.026 ms on average. The shader adds no persistent scene data or per-pose binding work. Mean internal launch through first including pipeline setup was 185 / 299 / 185 ms Grey and 197 / 200 / 200 ms Kitchen for O1 / exhaustive / window. Driver caches are uncontrolled. Warm frame means excluding first were 1.685 / 1.915 / 1.945 and 3.050 / 5.423 / 4.246 respectively.

## Why the crossover occurs

Separate atomic diagnostics over 64 poses count operations, excluding traversal internal to hardware. Never time these shaders.

| Room | Landing calls | Finish on miss | Requery narrow | Requery full | Reported candidates exhaustive → window | Residual comparisons exhaustive → window |
|---|---:|---:|---:|---:|---:|---:|
| Grey | 19,433,867 | 482,133 | 18,919,577 | 32,157 | 38,769,816 → 19,089,529 | 2 → 2 |
| Kitchen | 110,186,033 | 5,708,924 | 104,477,109 | 0 | 598,275,863 → 104,477,873 | 8,223 → 765 |

Only ambiguities trigger residual arithmetic, but **every native hit pays a second traversal**. Kitchen avoids many distant candidates. Grey has only about two candidates per original query. Even a perfect cheap bypass reducing the entire window premium to zero at O1 cost would recover only about 0.27 / 1.21 ms respectively. Neither reaches the 3× joint objective through this change alone.

The transfer unit is a traversal policy over native triangle queries and an existing coverage predicate. It needs stable primitive identity, access to triangle positions and transforms, consistent arithmetic and all tied candidates before pruning. Existing [Vulkan candidate and commit rules](https://docs.vulkan.org/spec/latest/chapters/raytraversal.html) and [Metal intersection queries](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf) already provide related mechanisms. Potential value is cheaper reproducible contact resolution in deep overlapping scenes. Require a second backend, comparison against native custom intersection filters and independent precision validation before suggesting a standalone component.

## Can structural isolation avoid the second query?

A [disposable screen](../benchmark/isolation.py) stores empty, one triangle ID, or ambiguous in a uniform grid in each rigid translation group's coordinates. At the native hit it checks for exactly that primitive in its group and emptiness in every other current group. No test relies on barycentrics. Box occupancy alone at 128³ bypassed only 346 / 46 queries in Grey / Kitchen. Rejecting cells by the triangle plane and nine edge cross axes changed the result materially. The setup cost below is one diagnostic load. It excludes other setup and must be amortized. Timing pairs reverse order, same first build as above on AC, 64 native completions each.

| Room | Grid | Queries skipped | Setup ms / added MB | ms (FPS) | GPU ms | AC Godot time / World |
|---|---|---:|---:|---:|---:|---:|
| Grey | None | 0 | 0 / 0 | 2.190 (456.6) | 1.843 | 2.05× |
| Grey | 32³ | 4.96 M | 4 / 0.52 | 2.204 (453.8) | 1.819 | 2.04× |
| Grey | 128³ | 9.10 M | 31 / 33.55 | 2.176 (459.6) | 1.775 | 2.07× |
| Kitchen | None | 0 | 0 / 0 | 4.629 (216.1) | 4.176 | 1.21× |
| Kitchen | 32³ | 7.31 M | 18 / 0.79 | 4.668 (214.2) | 4.191 | 1.20× |
| Kitchen | 128³ | 20.23 M | 67 / 50.33 | 4.504 (222.0) | 4.050 | 1.25× |

Decline. Even crediting the small two-run mean deltas entirely, 128³ takes roughly 2,200 / 540 frames to pay setup. Work per lookup scales with moving groups. Dense storage scales cubically. Padding by scene coordinate scale / 8192 is empirical. A safe exclusion needs bounds on localization, cell classification and all possible tied hits. Both resolutions changed channels by up to one code against the unmodified exhaustive build at 0, 1, 31, 32 and 62. Exhaustive in the modified builds agreed there. Cause unisolated. No certificate or quality claim.

## Can the exhaustive comparator itself choose the wrong depth?

Yes. Two parallel opaque emissive interiors viewed by mirror reflection have an independent answer from their plane order. Move one by ±1 or ±8 spacings of binary32 at 5 units. Reverse submission. In the 120 × 120 common interior, both exhaustive and window incorrectly choose the farther material on 11 samples at −1 and 22 at +1 in **each** order. They agree across every pixel. Both pass ±8. Resolving only identical hardware distances misses some close contacts.

The optional `--local-landings` follows a different ordering. Obtain a nearest covered seed, including a committing masked search if needed. Reopen nine binary32 steps each way, clipped to the ray. Rank the returned covered candidates by signed plane residual at **one fixed seed point**. Avoid pair-dependent comparisons and avoid rounding back to an absolute depth. This corrects every tested patch above. The radius is empirical. It can exclude a true winner and the anchor still rounds. Near-parallel planes, residual cancellation, inconsistent hardware candidates and out-of-range or degenerate inputs need independent bounds or an exact fallback. A finite seed check alone cannot supply those bounds. Retain the exhaustive policy for prior replay and track its physical defect.

Final engine digest `6a07aa1b453018f9`, AC throughout sampled endpoints. Same four-order protocol. Reuse [AC Godot Fast](../benchmark/BASELINES.md), 4.496 ms (222.4 FPS) and 5.614 ms (178.1 FPS), with the mismatches above. Earlier automatic World 1.98 (505.1) and 3.54 (282.5). Fast historical alternatives above. Local is a changed ordering, so these rates do not imply matched fidelity.

| Room | Route | ms (FPS) | p95 / p99 / max ms | GPU ms | launch through first ms | Godot time / World |
|---|---|---:|---:|---:|---:|---:|
| Grey | O1 | 1.901 (526.1) | 2.20 / 20.73 / 22.16 | 1.55 | 186 | 2.37× |
| Grey | Exhaustive | 2.169 (460.9) | 2.40 / 23.35 / 24.68 | 1.80 | 134 | 2.07× |
| Grey | Window | 2.202 (454.1) | 2.43 / 23.22 / 24.49 | 1.84 | 136 | 2.04× |
| Grey | Local | 2.251 (444.3) | 2.49 / 23.39 / 24.25 | 1.89 | 135 | 2.00× |
| Kitchen | O1 | 3.458 (289.2) | 3.77 / 24.22 / 24.86 | 2.99 | 202 | 1.62× |
| Kitchen | Exhaustive | 6.102 (163.9) | 7.48 / 26.76 / 28.80 | 5.64 | 209 | 0.92× |
| Kitchen | Window | 4.608 (217.0) | 5.23 / 26.60 / 27.46 | 4.17 | 213 | 1.22× |
| Kitchen | Local | 4.860 (205.8) | 5.53 / 26.89 / 28.10 | 4.39 | 209 | 1.16× |

Across policies peak RSS / sampled Metal ≤75 / 143 and ≤162 / 336 MB. Launch includes cache effects. Local trades a measured physical fix for extra work over window. Neither warrants default promotion.

## Replay and external quality

First build window matched exhaustive RGB on both 64-frame native sequences including repeats, ten reordered poses and five isolated starts. Both preserved the independently nearer Kitchen pose-62 edge, including reversed primitive and draw order, and passed coplanar mask checks. Final build repeated the Kitchen window counts above. At 0, 1, 31, 32 and 62 its window RGB again matched exhaustive. Ordinary O1 differed by up to 1 code Grey and 10 Kitchen in that run. No O2 omission inference.

Final local passed the same coplanar and reversed-edge checks and exact self-replay through the ten jumps. Relative to exhaustive in all 64 native frames, local changed three Grey pixels across three frames, peak 41 display codes (pose 60, x1014 y579). Kitchen changed 12 across ten frames, peak 71 (pose 35, x1790 y1280). None of these changes touches the common reference pairs. Independent adjudication below rejects promotion.

Reuse [earlier Cycles context](ORDERED.md), two independent 16 spp draws. For 0→1 then 31→32, display spatial/change RMS was 15.18/12.47 then 15.49/19.63 Grey and 16.98/14.82 then 17.97/22.18 Kitchen for O1 and exhaustive. Godot Fast had 24.50/15.43 then 28.98/27.75 and 35.61/16.73 then 40.76/33.84. Reference halves disagree by about 6–11 codes. These are historical scores. They do not adjudicate changed contacts or establish matched quality. Test on other GPUs, against higher precision ray ownership, finite limits and near-grazing geometry before any bounded claim. The implementation substitutes zero for parallel or nonfinite corrections. This can affect order. No robust exact predicate is implemented.

## Independent contact adjudication

The two policies disagree on **15 real frame-pixel samples**. Local wins six, loses seven and both choose an invalid contact on two. This is conditional on the actual binary32 ray entering traversal. It does not decide the integrated pixel colour. The external Godot controls and Cycles comparisons above have no matched individual secondary-ray records. No new frame clock is attributed to this correctness check.

[The replay](../benchmark/contact_order.py) instruments a disposable shader copy. At each disputed pixel it verifies the original output for each policy and compares returned camera secondary rays by the bits of origin and direction. Each sample had the same set of returning rays and exactly one disputed ownership. Independently search all source triangles translated by their binary32 pose offsets. Cull against the object-space ray segment box, rounding bounds outward. Solve containment and depth with exact integer determinants and rational distances from the original coordinates. Stop beyond 1.01 times the farther reported contact, requiring a strictly interior first hit before the limit. Reject masked intersections needing a separate coverage oracle. The shader's reported barycentrics, normals and acceleration structure are never the oracle.

* Grey favours local on all three. At the largest change, pose 60, first index 90297 at 2.4800504842 precedes 90306 at 2.4800508472 despite the opposite hardware distance order.
* Kitchen favours exhaustive on seven, including the **largest change** at pose 35. Tile index 255957 at 0.9601617598 precedes grout 2892615 at 0.9601619137. Local overrides seven representable steps of hardware separation and makes ownership worse. Kitchen favours local on three.
* Both are wrong at Kitchen pose 9 (763,1073) and 37 (726,1137). Each chosen triangle lies outside the ray at the plane crossing. The smallest barycentrics for exhaustive / local are about −0.00000784 / −0.00003038 and −0.00000285 / −0.00000849. These are static untranslated objects. The first genuine intersections are indices 3120441 at 3.880951693 and 3916209 at 4.310523943 respectively. Ranking the near pair more carefully cannot recover either answer. Reject invalid candidates and **continue the search** past their depth range.

Keep local diagnostic. Precise refinement must handle triangle containment as well as depth and preserve a way to recover missed or farther support. The trace does not prove the cause of hardware disagreement, test pixels where both policies agree, resolve all other rays contributing to the pixel or establish perceptual accuracy. Test those separately before claiming a general fix.

## Repeat

Follow [World benchmark setup](../benchmark/README.md). From the repository root run each action below separately. Use `--engine DIR` for one frozen engine source copy built by `run.build`. No retained captures needed. The grid scripts rewrite only disposable copies. Measurements exclude their diagnostic atomics. Use `edges` once with the first room as it creates a correctness fixture.

```sh
for action in time check counts boxes isolate local
do
  python3 -B world/benchmark/selective.py "$action" || exit 1
done
python3 -B world/benchmark/selective.py edges --rooms first
python3 -B world/benchmark/contact_order.py
```

For Godot use the [external runner](../../benchmarks/aspect-world/third-party/RESULTS.md), Fast rate with explicit poses 0 through 63 in order. Reuse matching records. Recheck source hooks when changing landing code.
