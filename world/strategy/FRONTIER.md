# Where the comparison reverses

**No equivalent-accuracy advantage is established.** On adapted Truck Town, World has lower average display error. Godot has smaller worst local motion errors. None of the eight complete settings meets every error ceiling of any setting on the other side. Measuring more precise timestamps alone cannot resolve this tradeoff. Preserve the [simultaneous objective and separate equivalence protocol](../benchmark/README.md#equivalent-accuracy).

## Native Truck Town screen

See [hardware study](HARDWARE.md), [settings and replay](town.py), [times, tails, memory and reference errors](town.csv) and [perceptual metrics](town_flip.csv). Apple M5 Pro on AC, 3840 × 2160, four runs of 64 changing packets. Complete serial means include first draw and gaps. Launch, asset preparation, presentation and live gameplay are separate. World and Godot Forward+ differ in lighting, visibility and completion overhead. These timings compare implementations on the adaptation. There is no earlier matched Town release here. The unchanged World default supplies the previous control. Exclude the direct-only ablation because it removes return illumination.

| Configuration | ms | FPS | Display RGB RMS smooth / jump | Worst change RMS smooth / jump | Mean FLIP smooth / jump |
|---|---:|---:|---:|---:|---:|
| World default | 1.435 | 697 | 8.41 / 10.19 | 30.79 / 47.26 | .104 / .114 |
| World O1 | 1.356 | 738 | 8.41 / 10.19 | 30.79 / 47.26 | .104 / .114 |
| O1 small | 1.230 | 813 | 8.65 / 10.27 | 30.77 / 46.58 | .105 / .115 |
| O1 large | 1.258 | 795 | 8.38 / 10.21 | 30.72 / 47.40 | .104 / .113 |
| O1 hard | 5.199 | 192 | 8.32 / 10.22 | 29.27 / 47.13 | .103 / .113 |
| Godot Fast | 3.575 | 280 | 15.82 / 16.08 | 29.04 / 38.67 | .205 / .197 |
| Godot Quality | 5.309 | 188 | 14.06 / 14.60 | 26.08 / 37.22 | .184 / .176 |
| Godot Indirect | 9.947 | 101 | 14.07 / 14.15 | 26.67 / 32.69 | .183 / .171 |

Each pair (0→1, 31→32) contributes seven separate errors. Against independent Cycles draws use display RGB RMS, signed frame-change RMS, worst tile of each, and LDR-FLIP mean, p99 and worst tile at 67 pixels per degree. The display comparisons are proxies for physical accuracy. FLIP scores individual images. Independent 16-sample halves themselves disagree by mean FLIP .0275 / .0304. These are noisy estimates with no simultaneous uncertainty bounds. Linear convergence, longer motion, feature parity and a blinded equivalence study remain open.

**Same-host calibration.** O1 and default differ by at most one code on the four poses. Pairwise mean FLIP is below 0.000001 on each pair. Default/O1 is 1.059× with repeat envelope 0.795–1.295×. These four runs leave the timing direction unresolved even with this close image agreement. The later [alternating paired calibration](CALIBRATION.md) found O1 faster in all eight pairs at each of three map sizes. Keep its clock separate from the original frontier. Fast/O1 is 2.637× with different errors. Neither comparison proves a transferable speedup.

## Sensitivity over measured settings

The examples below are exploratory. Hold every limit at the largest observed value and tighten one. A loose common ceiling allows very different images. Brackets show repeat sensitivity, without a statistical confidence claim.

* **Physical-reference motion proxy.** For smooth worst change RMS ceilings ≥30.76542 codes, small beats Fast by 2.906× [2.719, 3.104]. From 30.72228 up to that breakpoint large wins by 2.842× [2.661, 3.048]. From 29.26767 up to 30.72228 only hard remains on World. Fast/hard falls to 0.688× [0.652, 0.726], so Godot is 1.45× faster. Tighter still, World has no sample. Below 26.08458 neither side qualifies.
* **Perceptual spatial proxy.** At a jump mean FLIP cap of .18 the fastest pair is small and Quality, ratio 4.316× [4.007, 4.717]. At .175 only Indirect remains on Godot, yielding 8.087× [7.829, 8.395]. At .16 Godot has no sample. Conversely a worst jump FLIP tile cap of .60 excludes all World settings and admits Indirect. The impressive mean-based ratios cannot support a local accuracy claim.
* **Equal cost ceiling.** Below 3.57506 ms there is no Godot point. At that mean budget World can choose small, large or O1 without one dominating the others. Each improves mean FLIP over Fast and loses on worst jump change. At 5.30896 ms World adds hard and Godot Quality dominates Fast on observed errors. At 9.94673 ms Indirect adds another tradeoff. More budget requires new measurements to show any further improvement.

## Repeat or extend

From the checkout root run

```sh
python3 -B world/benchmark/test_frontier.py
python3 -B world/benchmark/frontier.py
python3 -B world/benchmark/frontier.py --csv comparable.csv --targets tiers.json
```

The second command reads the compact Town aggregates and prints diagnostic JSON. No GPU or private inputs are needed. The last command is a template. Supply one reviewed native workload at a time. Exclude feature deletions, unsupported inputs and mismatched clocks before comparison and list exclusions alongside the report. Use unique mode names and CSV columns `mode,side,best_ms,mean_ms,slowest_ms`, followed by lower-is-better `phys_*` and `percept_*` errors. Side is `aspect` or `control`. Time columns describe whole-run mean intervals across repetitions including any required amortization. For confirmation add simultaneous `lower_<metric>` and `upper_<metric>` columns for every error.

Targets name complete vectors in the same units. For example a two-axis input accepts `{"tier":{"lower":{"phys_rgb":2,"percept_tail":0.08},"upper":{"phys_rgb":2.1,"percept_tail":0.09}}}`. Real studies need motion and localized limits too. Omit lower for a ceiling alone.

* `targets` tests every requested limit. Bands require the entire supplied interval to fit. Also inspect the ceiling result so a faster, more accurate competitor excluded by the lower edge stays visible. Missing support yields null. Unmeasured settings never fill gaps.
* `ceilings` evaluates every observed error vector and every cross-side component maximum (23 distinct Town ceilings). This covers every attainable pair of fastest **mean costs** under any upper limits. Tightening feasible limits to the component maximum of the two winners retains both. Ties and timing envelopes can change under looser limits, so use explicit targets for confirmation.
* `control_over_aspect` gives adverse, nominal and favorable ratios. Each side minimizes best, mean and slowest independently over eligible modes, then divides opposite extremes for sensitivity. Different settings can define those endpoints. Above one favors World.
* `cost_budgets` returns all nondominated error vectors by mode at every observed mean cost, using upper errors when available. Inspect `points` for magnitudes and timing spread. These are descriptive rankings. Confirm cost eligibility under repeat uncertainty before claiming a winner.

Use the protocol for new measurements. The tool cannot establish equivalence, detect omitted defects or certify workload parity. Keep compact reviewed rows and coverage gaps only.
