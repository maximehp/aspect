# World 201 comparison and open work

[Replay, controls and clock definitions](README.md) · [shared acceptance](../PROTOCOL.md)

## Decision

**Godot is a useful interactive control. Neither room passed the historical deadline.** Pipelining moves both fast means above 240 Hz with sparse checks over 1024 changing poses. That route omits bounced light, has no per-frame completion clock and can miss incorrect stores. With full RGB fingerprints the kitchen falls below 240 Hz. Depth one misses individual deadlines in both. Keep Hybrid as the primary analytic player. The imported worlds are development inputs shared with the mesh player. Do not transfer these times to the analytic scenes.

[All timings, tails, memory and repeats](TABLES.md) · [Verification](evidence/comparison.json) · [Independent review](../review/) · [Smoke failures](evidence/smoke/README.md)

Measured 4 December 2026 on Apple M5 Pro, macOS 26.4, native 3840 × 2160. The coordinated rate window began 14:56 Eastern. AC power was sampled at process endpoints. Other scheduled heavy work was held during rates. No thermal stabilization or OS isolation was imposed. Settings were [frozen](evidence/frozen.sha256) before the matrix. Each process loads its inputs and prepares the scene. Driver and OS caches persist. The 64-pose order is fast, quality, indirect with first then second in each tier. Repeat reverses both orders. Poses advance in the same order on both runs.

### Completion and harness cost

| Fast, milliseconds per completed output | Grey & White Room | Country Kitchen |
| --- | ---: | ---: |
| Depth one, 64 including first | 4.448 | 5.476 |
| Depth one, 1024 including first | 4.044 | 5.178 |
| Depth one, late intervals out of 1024 | 183 | 1024 |
| Pipelined, 1024 with grid | 3.473 | 4.049 |
| Pipelined, 1024 with full fingerprint | 3.568 | 4.260 |
| Serialized, 1024 with full fingerprint | 4.323 | 5.486 |
| Warm 960, pipelined with grid | 3.461 | 4.035 |
| Warm 960, pipelined with full fingerprint | 3.548 | 4.238 |

Each long queued trial drains after pose 63 and at the end. All 1024 input poses are distinct. With the same full check, allowing overlap saves about 0.76 and 1.23 ms per frame in these runs. This combines avoided waits, readback and command overhead with overlap across generations. It cannot identify a pure fence cost. Changing the full check to a grid saves another observed 0.095 and 0.211 ms. Single-run differences include noise. In the short kitchen runs removing the grid actually costs 0.057 ms. A fixed subtraction would be misleading.

At depth one the 64-pose fast mean update costs 0.031 and 0.035 ms, the manual draw call 0.533 and 0.749 ms, and the final drain 3.875 and 4.684 ms. GPU work overlaps host calls. The drain includes outstanding engine work. No isolated render GPU time is available. Approximate launch to first completion is 653 and 1153 ms. First quality in the living room costs 528 ms on the initial run and 33 ms on repeat. Preserve both. The quality tier remains slower after removing first use. Adding screen effects raises after-first means to 12.47 and 13.38 ms. The exterior fast smoke also misses two of 64 intervals despite a 3.425 ms mean. Its two saved frames and timing are a separate development check.

### Presentation

The [first](results/first/fast/present/presentation.csv) and [second](results/second/fast/present/presentation.csv) probes each returned 64 callbacks. Pose zero has zero presented time in each. The remaining 63 reports per room have distinct positive times, spaced 8.33 ms apart on average. Mean synthetic request to positive presentation is 38.63 and 39.21 ms, p95 40.26 and 40.40 ms. Excluding missing first delivery is conditional. The separate native copy consumes about 0.21 and 0.19 ms GPU. The desktop reports 120 Hz and 2× backing scale for the fitted window. A 4K drawable does not prove physical 1:1 display. The stock Godot swap route has only completion observations. Preserve the [earlier zero-time failures](evidence/smoke/README.md), deliberate startup gap, scaling and missing key-to-visible checks.

### Stored output and motion

See [living room still](results/first/fast/capture/000000.png), [motion](results/first/fast/capture/motion.mp4), [kitchen still](results/second/fast/capture/000000.png) and [motion](results/second/fast/capture/motion.mp4). Every primary tier has native stills, jumps and a short ordinary-exposure clip under its capture directory. These eight-pose clips are playback aids at 24 Hz. Timing comes from the separate raw runs.

### Development diagnostics

The signed 4.7.2 stable editor executable ran the project in game mode with Metal 4 Forward+ on Apple M5 Pro. Both rooms rendered at 3840 × 2160 in preliminary checks. Those overlapping smoke runs are excluded from rate decisions. Independent [chart results](../review/calibration/godot.json) resolve alternating native rows and columns, both asymmetric emission patches and the alpha opening. Point centers at two distances gave 190 versus the target 188. Preserve that radiometric difference. The chart covers selected samples only.

An early manual draw skipped pending scene-tree transform propagation. The translated diagnostic sheet incorrectly retained RGB (125,137,70) at the image center, and the first imported room showed an incorrect camera. Explicit transform propagation restored the expected exposed background (0,0,100) at that point and the room framing. Keep arbitrary edits, queue reuse and independent whole-store validation open. The regression script changes each input family in isolation and restores the initial pose.

## Outstanding acceptance

* The measurements close the named runs only. Keep exact restoration failure, partial stored verification, full motion, independent physical scores and reference convergence, actual interaction and visible delivery open. The central list is maintained by 203.
* Physical limitations include finite shadow resolution and range, bias and leakage, ambient without visibility, absent offscreen transport and incomplete screen-space history. Resolve energy, geometry, alpha, texture, penumbra, reflected and indirect differences against independent converged motion. No still, digest or mean establishes general fidelity.
* Missing device-only render service on this backend, accurate backing peaks, matched invalidation and replacement, independent rebuilds across all poses, broad layouts, growth, sustained thermal and power repeats, idle and contention, fault injection, and portability remain open. Separate engine, script, fence, validation and display cost. No intrinsic engine ceiling follows from this harness.
* Retain actual input, drops, repeats, scanout, 1:1 viewing, calibrated human assessment, unseen evaluation and complexity headroom. The [comparative objective](../../../world/benchmark/README.md#comparison-protocol) supersedes the historical fixed deadline. Synthetic callbacks cannot close those gates.

## Queue verification and failures

Across the six original room and tier combinations, every long run recorded exactly 1024 requested IDs, one compositor callback at native size per request, 1024 distinct grids and 1024 distinct full-image fingerprints in the audited route. The 64-point grids agreed between sparse and full queue runs at every generation. This supports fresh output throughout these batches. It cannot prove every destination pixel was correctly written.

**Exact queue replay failed.** Full fingerprints agree between audited queue and serialized control in 6142 of 6144 long comparisons. Kitchen fast differs at poses 1 and 693. At pose 1 all 256 words differ. The short audited and short serialized runs and the saved PNG agree with long serial there. At 693 seven words differ. The grids miss both. The fingerprint folds spatially distributed pixels, so differing word counts do not measure visibility. Recover the divergent images, trace shadow allocation, pipeline readiness and synchronization independently, and rerun with fault injection. Do not use a passing short replay to erase these misses. The ordinary timed depth-one and bare runs lack independent stored checks on their actual outputs.

The [diagnostic restoration failure](evidence/smoke/README.md) is separate. Exact restoration fails on four pixels even though the center and grid return to their original values. All original and control images remain available.

## Follow-up on shadow quality

The original settings waste two shadow quadrants for these point lights. [Allocation details and separate replay](README.md#separate-shadow-allocation-follow-up) document the limit. Keep all three initial settings as measured. The separately frozen atlas trial gives the two lights larger eligible tile pairs while retaining one primary sample. It was selected after source inspection and preliminary images. It is a development adjustment. Actual tile selection, leakage, alpha edges and offscreen transport still need independent checks.

Atlas depth-one means were 4.496 and 5.608 ms, with 25 and 64 misses out of 64. The corresponding grid-checked queue means were 3.747 and 4.307 ms. This modest measured cost change accompanies large local image differences. In reduced ordinary previews the living-room plant shadow and kitchen chair shadows look sharper. The amplified maps show changes across the sofa and cabinet faces, including stripe patterns, and around thin edges in motion. These observations come from downsampled, uncalibrated static inspection. They do not establish which result is more physical or how motion looks at native scale.

| World | Atlas still | Ordinary clip | Signed spatial change | Signed temporal change |
| --- | --- | --- | --- | --- |
| Grey & White Room | [PNG](results/first/atlas/capture/000000.png) | [MP4](results/first/atlas/capture/motion.mp4) | [PNG](evidence/changes/first-space.png) | [PNG](evidence/changes/first-change.png) |
| Country Kitchen | [PNG](results/second/atlas/capture/000000.png) | [MP4](results/second/atlas/capture/motion.mp4) | [PNG](evidence/changes/second-space.png) | [PNG](evidence/changes/second-change.png) |

Maps encode 128 plus four times atlas minus fast at pose zero, or four times the change in that difference from 0 to 1, clipped per channel. [Frame-zero differences](evidence/changes.json) reach 124 and 135 codes. Reproduce with Pillow using `python3 third-party/changes.py third-party/results NEW_DIRECTORY`. Independent reference error, uncertainty and paired quality comparisons belong to the [common review](../review/README.md). Keep atlas long replay, presentation, independent repeats and adverse physical changes open.

## Final capture reconciliation

The [comparison file](evidence/comparison.json) retains individual frame IDs, decoded fresh differences and all mismatches. The [eight clip checks](evidence/clips.txt) decoded eight 3840 × 2160 frames each. Across all eight short runs the paired full queued and serialized fingerprints match for 512 generations. Each sequence has 64 distinct fingerprints. Sparse grids also agree. The independent CPU traversal of the saved RGB agrees with both full routes on **111 of 112** images. **Kitchen atlas pose 1 fails against both.** Withhold its 0/1 queue quality join. Investigate startup, rendering order and allocation with paired copies of the differing stores. Even where fingerprints match, quality joins to the ordinary rate route remain conditional on separate replay.

**Every isolated pose 32 differs from its sequential counterpart.** In room order, maximum channel differences are 123/145 for fast, 5/6 for quality, 229/144 for indirect and 122/145 for atlas. The indirect per-channel RMS is 12.68/12.97/13.67 in the living room and 12.43/12.88/12.37 in the kitchen. History is a substantial dependency there. Separate screen history, shadow state, pipeline readiness, stochastic effects and numerical differences before attributing causes. Rebuild and check more smooth and jump poses. An isolated first render and a continuous history answer different quality questions.

These findings leave the product, exact and bounded claims open. They close only execution of the documented comparisons. The [central work list](../../../OPEN_WORK.md) and [independent review](../review/OPEN.md) carry the wider gates.
