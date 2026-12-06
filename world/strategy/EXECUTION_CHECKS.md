# Public verification of the execution study

Use the [World setup](EXECUTION_RUN.md) and [pinned Cycles host](HOST_EXEC.md) on the reviewed M5 Pro. From the project root run

```sh
python3 -B world/strategy/check_signed.py imports --domain second
python3 -B world/strategy/check_signed.py execution --domain second
```

Use repeated `--part` for individual checks. Inputs come from the explicit public staging list. Scratch, private kernel trees and full images expire on exit. No check runs the failed compute lane instrumentation. Keep [both compiler interruptions](EXECUTION.md#counters-and-limits) open. No new timing is inferred from verification.

| Part | Criterion |
|---|---|
| cpu | Verify receiver and edge bounds and decode distinct consecutive comparison images |
| review | Reproduce aggregate arithmetic and inspect external comparisons |
| sequence | Decode four native Kitchen L256 frames and compare the ordered RGB8 digest |
| region | Recheck first-state Town D64 and E64 receiver counts, both opaque signs and contradictions |
| device | Run the independent OpenCL geometry fixture on the same Apple GPU |
| overlays | Verify both public packets and the pinned kernel assembly for representative layouts and diagnostic code |
| host | Render one Grey pose in actual Cycles using stock, previous Forward and Fused |

Read the [World study](EXECUTION.md), [spatial tests](SPATIAL_OPT.md), [external host](HOST_EXEC.md) and [outstanding checks](../OPEN.md#strategic-tests) together. A digest tests reproduction on these inputs. It cannot prove continuous accuracy, ordered ownership, matched visual quality or another device's behavior.

## Independent replay

At review the 737-file public staging list includes the earlier source and compact comparison dependencies. Context links can refer to the parent checkout. All checks use the explicit public list in [check_signed.py](check_signed.py). The unchanged production tree fingerprints to `4c11174ae76a0ce768ec5ceb7f762022de2b6cb7eba9815fd69b5bb722d53a40`. Public imports and historical restoration checks passed. Keep earlier default, 36 and fallback results at their [prior scope](POSITIVE_CHECKS.md). Only disposable generated trees ran here. No default or SDK change.

* The 240-row L256 Kitchen sequence produced exactly four 3840 × 2160 images. Concatenated top-origin decoded RGB8 in pose order gave `190022648a19c7e3dd5c9e6c3eae37c0b0530adcdc9f1c401193f8b88ae353c8`, matching the [band replay](execution_bands.csv).
* All 9,924 receiver, endpoint and edge checks passed. The three spatial panels each decode as two distinct 1024 × 324 frames. Town state 0 repeated all selected D64 and E64 counters in [the original audit](spatialopt_audit.csv). Both admitted 6,256,897 of 13,713,227 requests. D assigned 55,896,086 additional clear and 36,470,243 dark sites. E assigned 31,787,516 and 2,620,313. All three conflict counters stayed zero for both tested paths. Only 7/542 and 0/391 sampled narrow lit sites respectively were certified. This explicitly limits the positive result.
* Same M5 Pro, OpenCL 1.2. Of 65,536 geometry cases the double test hit 44,059. The line and ring exclusions repeated 21,214 and 15,459. This tests a second API on one device. Assembly checked pinned Blender, original kernels, both packets and representative overlays. Existing source rows were compared where present. Both authored-key variants and their activity probes also matched their recorded source rows. Aggregate review reports the known failed closure checks at eight paths (32 Grey, 96 Kitchen). Reproducing the failure table leaves both obligations open.
* Actual Grey pose 0, one sample, stock / Forward / Fused, same calibrated lamp settings. All three complete native linear RGB and display comparisons to stock returned zero peak change. Each reported 7,717,064 shadow and 48,465 forward-light threads. Surface counts changed from 15,059,319 to 7,817,202 and closest from 15,942,667 to 8,399,633 in both alternatives. These untimed replay checks cannot settle higher-sample changes, convergence, edited material support or lifetime cost. See [host qualification](HOST_EXEC.md).

## AC confirmation protocol

This is a separate post-study power check. Select Kitchen because it supplied the original material counts. Freeze the comparison before this additional run. Use the same direct-only packet, M5 Pro, nominal 256, native resolution, four dynamic states starting empty and both mode orders, on AC throughout. No other active benchmark. Preserve one aggregate per variant. Compare complete elapsed means and both order means, the first two states separately, startup and Metal allocations. Require improvement in both order means to call a repeatable direction within this short pair. Flag incompatible executable or power changes. Carry earlier image gates only within their actual pose and build coverage. Do not infer equivalence or rank external hosts from matching power alone.

From `world/strategy` using the fresh `$out` in the [run instructions](EXECUTION_RUN.md)

```sh
python3 -B execution.py second --frames 4 --modes '_256 X256 L256 v256 w256' --table "$out/ac.csv"
python3 -B execution_summary.py "$out/ac.csv" v256
```

Compare fragment strict to full-plane deferred strict X for schedule, X to 240-row L for layout and against deferred Q (w) for material on the same schedule. Conventional deferred adaptive (v) changes sampling. Compare with the [AC fragment repeat](execution_baseline.csv), [battery schedules](execution_second.csv), [initial counts and reference tests](PAYABLE.md), [independent host](HOST_EXEC.md) and [Godot context](EXTERNAL_RAY.md) separately.

### Additional comparisons across scenes

Separate follow-up after the spatial screen, with no changes to the Kitchen confirmation. Freeze an AC comparison of the conventional adaptive ZG and spatial ZD using [the same driver](SPATIAL_OPT_RUN.md), states 0–3 in both method orders, in all three rooms. Reuse that study's AC ZS and ZO for context. Use the Kitchen X result above, plus two standalone four-state X launches per remaining room as a prior reference. Those standalone launches have no order control. Match power, source, inputs and image scope explicitly when transferring earlier quality evidence. These are short independent blocks. Only ZG and ZD are paired here.

```sh
for room in town second sponza; do
  python3 -B spatialopt.py "$room" --modes 'ZG256 ZD256' --table "$out/sp-$room.csv"
done
for room in town sponza; do
  python3 -B execution.py "$room" --frames 4 --modes X256 --table "$out/x-$room.csv"
done
```

For Sponza both drivers accept `--packet` with the [public source](SPATIAL_OPT_RUN.md) already imported. Use a fresh output directory.

## Paid results on AC

M5 Pro, 64 GB, macOS 26.4, 5 December 2026. All six blocks used the staged public sources, AC at block boundaries and each launch boundary, battery 88→90%, with no simultaneous benchmark. Each row aggregates eight completions. Reported means include updates and inter-frame gaps after first begin, through output completion. First delivery is timed separately from launch. No presentation, long steady run or independent replications on a second device. Eight values are a short check. The p95 is descriptive.

[Kitchen confirmation](execution_confirmation_ac.csv). Times in ms, rates in completed FPS, allocation in decimal MB. The two-state column restricts the same runs to the original material census poses.

|Method|Mean / FPS|First two / FPS|p95|GPU|First delivery|Metal MB|
|---|---:|---:|---:|---:|---:|---:|
|Previous strict fragment|611.85 / 1.63|617.37 / 1.62|652.40|610.76|3621|628|
|X strict compute|248.63 / 4.02|262.15 / 3.81|288.14|247.58|4497|1421|
|L compact band|248.58 / 4.02|259.01 / 3.86|276.01|246.96|5237|695|
|v adaptive compute|614.36 / 1.63|628.06 / 1.59|647.27|613.20|1899|1153|
|w explicit material compute|284.60 / 3.51|299.62 / 3.34|325.72|283.42|4837|1422|

X improves both orders against strict fragment (2.46× mean), w (1.145×) and v (2.47× cost only). Restricting to two states gives 2.35× for schedule and 1.143× for material. The earlier 8.25× count uses **O** as denominator, including a visibility change. It cannot be assigned to w→X. The original 1.06× O→strict frame comparison and the later AC reversal against Q remain separate [historical results](EXECUTION.md). The schedule result survives the change from battery. AC strict fragment varies across blocks, including 543.15 / 1.84 in the prior AC repeat. This experiment cannot isolate a power effect.

L saves about 726 MB against X for the same mean within order reversal. Startup matters. Projecting measured pre-begin plus N times these short means, X takes nine frames and L eleven to pay back versus v. That assumes the short means persist and ignores restarts. Keep the actual first delivery and earlier independent native image checks alongside any amortization. Neither timing nor packing guarantees optical agreement.

### What the strongest earlier comparisons change

Native direct-only opaque, nominal 256. Means in ms / completed FPS. First two columns use the present paired block in each room. The last three are **separate AC blocks**. X is the strict compiler, ZO the earlier learned compiler on the same detached schedule and ZS ordinary dense. See [prior paired results](spatialopt_clocks.csv) for the actual ZO and ZS controls alongside their corresponding ZD and whole-clear-only ZA.

|Room|Adaptive ZG|Spatial ZD|ZD over ZG|Strict X|Earlier ZO|Dense ZS|
|---|---:|---:|---:|---:|---:|---:|
|[Town](execution_confirmation_sp_town.csv)|467.80 / 2.14|395.64 / 2.53|1.18×|[640.45 / 1.56](execution_confirmation_x_town.csv)|442.95 / 2.26|629.81 / 1.59|
|[Kitchen](execution_confirmation_sp_second.csv)|612.90 / 1.63|254.84 / 3.92|2.41×|[248.63 / 4.02](execution_confirmation_ac.csv)|308.34 / 3.24|732.05 / 1.37|
|[Sponza](execution_confirmation_sp_sponza.csv)|825.11 / 1.21|344.13 / 2.91|2.40×|[345.42 / 2.90](execution_confirmation_x_sponza.csv)|428.06 / 2.34|894.55 / 1.12|

Both paired orders favor ZD on cost in each room. ZG uses adaptive observations. The comparison changes optics. Against X across blocks ZD looks promising in Town, slightly slower in Kitchen and effectively tied in Sponza. Do not select between close results without pairing and a common accuracy gate. Reusing **within-block** means for ZS→ZD gives 1.60×, 2.89× and 2.62× respectively. Earlier ZO→ZD gives 1.12×, 1.21× and 1.24×. Use the [spatial analysis](SPATIAL_OPT_COST.md) to separate fitting already-clear support from new coverage. No measured ratio here establishes 3× with higher accuracy.

### Accuracy, external renderer and interpretation

ZG inherits the G256 launch options and matches the generated v256 source digest. X and ZD likewise match their respective prior source fingerprints. Reuse the earlier explicit-sphere comparisons only for the tested states. There was no fresh physical acquisition in these timed blocks. [World images](EXECUTION_RESULTS.md) and [spatial images](spatialopt_wide_images.csv) give early 240² RGB spatial / motion RMS in display codes. In room order, X gives 5.65 / 7.63, 2.44 / 3.23 and 1.96 / 2.74. Adaptive v gives 5.65 / 7.63, 2.44 / 3.23 and 1.97 / 2.75. ZD gives 5.65 / 7.63, 2.44 / 3.23 and 1.96 / 2.75. Independent split proxies are about 0.67 / 0.95, 1.01 / 1.35 and 0.21 / 0.30. Sponza reference samples differ slightly across studies. Similar rounded averages obscure severe local errors, including real light replaced by black. Same-rule comparisons against ZO and ZA stayed within one code at these widths in both poses. Changing schedule from O failed the spatial study's local screen in Town and Kitchen. Local and temporal equivalence against conventional adaptive, higher physical accuracy and reliable longer motion remain unverified.

[Actual Cycles results](HOST_EXEC.md) compare stock, previous Forward and the new variants **within that integrator**. AC aligns power only. Path counts, camera sampling, material semantics, scene support and completion scope differ from World. [Godot application controls](EXTERNAL_RAY.md) are respectively 8.31 / 120.35, 10.23 / 97.78 and 9.18 / 108.99 with point lights and different shadows. Neither supplies these same 256-site rays at matched optics and accuracy. The corresponding external cost ratio is missing.
