# Weighted incident light · native measurements

**Keep O1.** The [boundary identity](WEIGHTED.md) survives first-owner selection and heterogeneous response for this reconstruction. Direct cell integration already compiles the same moments. Shared jumps do not repay the ray work. The new probe estimator is less faithful here. Neither a portable speed advantage nor physical acceptance is demonstrated.

## Reproduce

Use the [World benchmark prerequisites](../benchmark/README.md#adaptive-scene-compiler), including Blender, Godot and Python dependencies. From the checkout root run

```sh
export GODOT="$HOME/Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot"
python3 -B world/benchmark/weighted.py --receiver
```

Optionally pass `--plate /absolute/new.png` to inspect the largest changed native 120² tiles at ordinary exposure and 4× amplification. The script prints aggregate JSON rows, uses disposable builds and separates timing, diagnostics and scoring. See the [moving baffle and overlap checks](WEIGHTED.md#where-ownership-stops) before interpreting visibility. The constituent stages ran separately during development. We discarded and repeated series without confirmed AC power. The complete wrapper needs a clean uninterrupted replay.

4 December 2026, M5 Pro macOS 26.4, AC, native 3840 × 2160. Both [external inputs](../benchmark/BASELINES.md), same 64 poses with camera, translations, tint and lights changing independently. Four fresh processes per route alternating order. No motion reuse. Depth-one completions include first draw and gaps, exclude loading, display, capture and separate diagnostics. No presentation or latency claim. All routes missed the former strict 4K240 target. Source fingerprint prefix `6e9d2eeebca0559c`. Later receiver tests use a different frozen build. Keep the two series separate.

[Previous O1](OPTICAL_RESULTS.md) was 1.890 ms / 529.1 FPS Grey, 3.328 / 300.5 Kitchen. Earlier default 2.046 / 488.8 and 3.514 / 284.6. Earlier fast 1.8304 / 546.3 and 3.2099 / 311.5 used cheaper optics. The digest-checked Godot 4.7.2 Metal Forward+ Fast control reuses 4.496 ms / 222.4 FPS and 5.614 / 178.1 with different shadows, return, glass and synchronization. G/W divides Godot time by current World time, so above one favors World. No equal-quality ratio follows.

Default is ordinary World. O1 is the practical material baseline. Ordered changes the landing traversal and retains ordinary O1 lighting. All remaining rows start from ordered O1 and replace donor redistribution with 12³ probes. Flat uses constant cells. Cell adds interior slopes. Jump and sparse are mathematically equivalent rewrites of cell. Dense quadruples rays per probe. Links adds the neighbor screen to cell. Return is a separate split GPU mean after first, with additional waits. Launch through first completion reflects uncontrolled driver caching. RSS and sampled Metal MB can overlap.

| Room / mode | Mean ms (FPS) | G/W | p95 / max ms | Late /256 | GPU / split return ms | Launch ms | RSS / Metal MB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey default | 2.061 (485.2) | 2.18 | 2.33 / 22.12 | 4 | 1.726 / 0.101 | 187 | 73 / 143 |
| Grey O1@0 | 1.899 (526.7) | 2.37 | 2.17 / 22.47 | 4 | 1.531 / 0.123 | 185 | 73 / 143 |
| Grey ordered | 2.205 (453.5) | 2.04 | 2.51 / 25.27 | 4 | 1.837 / 0.133 | 187 | 74 / 143 |
| Grey flat | 2.762 (362.1) | 1.63 | 3.03 / 23.94 | 6 | 2.412 / 0.767 | 219 | 74 / 141 |
| Grey cell | 2.726 (366.8) | 1.65 | 2.94 / 23.63 | 4 | 2.368 / 0.756 | 190 | 74 / 141 |
| Grey jump | 2.736 (365.6) | 1.64 | 2.95 / 23.86 | 4 | 2.374 / 0.763 | 226 | 74 / 141 |
| Grey sparse | 2.765 (361.7) | 1.63 | 3.01 / 23.98 | 4 | 2.373 / 0.799 | 224 | 74 / 141 |
| Grey dense | 4.252 (235.2) | 1.06 | 4.29 / 23.03 | 18 | 3.899 / 2.373 | 222 | 74 / 141 |
| Grey links | 3.558 (281.1) | 1.26 | 3.81 / 24.71 | 7 | 3.210 / 0.801 | 283 | 74 / 141 |
| Kitchen default | 3.711 (269.5) | 1.51 | 4.06 / 25.31 | 7 | 3.199 / 0.099 | 215 | 161 / 336 |
| Kitchen O1@0 | 3.472 (288.0) | 1.62 | 3.82 / 25.13 | 4 | 2.992 / 0.099 | 215 | 161 / 336 |
| Kitchen ordered | 6.076 (164.6) | 0.92 | 7.36 / 30.23 | 256 | 5.568 / 0.126 | 218 | 161 / 336 |
| Kitchen flat | 6.671 (149.9) | 0.84 | 7.78 / 30.84 | 256 | 6.175 / 0.813 | 215 | 161 / 334 |
| Kitchen cell | 6.710 (149.0) | 0.84 | 8.02 / 28.60 | 256 | 6.194 / 0.766 | 214 | 162 / 334 |
| Kitchen jump | 6.852 (145.9) | 0.82 | 8.40 / 30.68 | 256 | 6.333 / 0.770 | 220 | 162 / 334 |
| Kitchen sparse | 6.520 (153.4) | 0.86 | 7.81 / 28.82 | 256 | 6.026 / 0.782 | 210 | 161 / 334 |
| Kitchen dense | 7.897 (126.6) | 0.71 | 8.64 / 34.33 | 256 | 7.376 / 2.256 | 219 | 162 / 334 |
| Kitchen links | 7.708 (129.7) | 0.73 | 8.60 / 30.68 | 256 | 7.210 / 0.783 | 212 | 161 / 334 |

## Attribution and amortization

Each 12³ probe volume costs 82,944 logical bytes (six RGBA16F fields) vs 1,572,864 at O1's 32³. Reported allocations above include unrelated buffers and allocator rounding. One 4² angular plan stores 96 × 48 bytes. Construction including upload took 50–71 μs in diagnostic launches. At 8² the plan has 384 entries and took 115–136 μs. Camera and lamp state remain fully dynamic. Preparation recurs only if the basis or expression changes. No weighted route has a lower mean warm time than ordinary O1, so no scene lifetime repays the change here.

* The ordered comparison isolates the high traversal premium, particularly in Kitchen. Switching ordered O1 to cell changes both the incident-light model and its cost. It traces 165,888 probe rays each frame plus up to two lamp rays per hit. Dense traces 663,552 plus lamp rays. Dropping all moment work would still leave visibility discovery and field reads.
* Across 64 poses, nonzero cell samples → nonzero jumps were 8.10M → 6.85M and 7.75M → 6.63M. Interior slopes remained nonzero at 120,411 and 600,025 cells. These are separate diagnostic counts. A zero jump alone cannot skip a nonzero interior. Sharing only extends over half rows of two cells here. Testing longer runs by doubling resolution multiplies ray cost even before exploiting cancellation.
* Against cell, split return time for jump moves 0.756 → 0.763 ms and 0.766 → 0.770 ms. Sparse takes 0.799 and 0.782. There is no convincing win on this device. Prefer cell **if** this estimator is required. A device selector should minimize measured launch plus (expected poses − 1) times warm cost among representations satisfying downstream quality, including rebuilds and support discovery. Do not infer profitability from nonzero counts or a single device.

The script implements a retrospective device-specific selector over **cell, jump and sparse only**. All use identical ownership, reconstruction and downstream readers. Reject candidates exceeding the measured spatial or adjacent-change code threshold versus cell on either pair. Among survivors minimize total time from startup through the projected lifetime, reporting paired wins to expose uncertainty. This cannot guarantee unseen poses.

| Eligible threshold | Lifetime | Grey mean winner / paired wins | Kitchen mean winner / paired wins |
|---|---:|---|---|
| 0 codes | 64 | Cell, 341 ms, 2/4 | Only cell, 615 ms |
| 0 codes | 14,400 | Cell, 34.76 s, 3/4 | Only cell, 91.87 s |
| 1 code | 64 | Cell, 341 ms, 2/4 | Sparse, 600 ms, 2/4 |
| 1 code | 14,400 | Cell, 34.76 s, 3/4 | Sparse, 89.22 s, 2/4 |

Long projections assume unchanged cache and workload behavior. No alternate expression wins consistently enough to justify automatic deployment. A comparison with a different reconstruction, material consumer or visibility policy must start over.

## Fidelity

Two fresh independent 16-sample Cycles 4.5.2 draws per pose, averaged in linear space. RGB spatial / signed adjacent-change RMS in display codes. Smooth 0→1 and jump 31→32, same motion prefix. Half-split disagreement estimates noise, excluding shared translation/model bias. These are sparse, noisy checks. Independent higher-sample local references, more disocclusions, replay stability and normal-exposure review remain open.

| Route | Grey smooth | Grey jump | Kitchen smooth | Kitchen jump |
|---|---:|---:|---:|---:|
| O1 and ordered | 15.18 / 12.47 | 15.49 / 19.63 | 16.98 / 14.82 | 17.97 / 22.18 |
| Flat, cell, jump, sparse | 21.19 / 13.57 | 22.49 / 21.68 | 30.62 / 14.39 | 32.34 / 23.13 |
| Dense | 21.15 / 13.55 | 22.47 / 21.73 | 30.11 / 14.31 | 32.03 / 22.84 |
| Links | 26.86 / 14.71 | 29.33 / 26.01 | 39.60 / 15.66 | 42.43 / 26.93 |
| Godot | 24.50 / 15.43 | 28.98 / 27.75 | 35.61 / 16.73 | 40.76 / 33.84 |
| Half split | 5.97 / 5.77 | 6.21 / 8.39 | 8.27 / 7.25 | 8.14 / 10.58 |

Cell vs jump and sparse was identical on all four Grey images. Kitchen differed by at most one code spatially and temporally. The larger change is the estimator itself. Cell shifted channels by up to 163 and 161 codes vs O1. The largest changed 120² regions lost considerable brightness, at Grey (0,1800) frame 31 and Kitchen (2880,1800) frame 1. Ambient appears only on escaping probe rays. Surface hits use emission and direct diffuse response. This loses indirect energy that additional orders could supply. Coarse placement, support, interpolation and model changes confound the absolute comparison. No general optical benefit is established.

## Direct receiver diagnostic

Later engine `e0c55bcb063b8fbc`, two opposite orders × 64, same clocks and controls. These results include newer optional shader arguments and unrelated engine edits. AC power was confirmed at all process endpoints in the retained series. Repeat the full sweep before transferring the first series to a later binary. `--weighted-receiver` checks every positive surviving probe link from each actual receiver, rejects back-side and too-short links and renormalizes. This fixes the tested baffle centers at considerable cost. **Absence of a supported estimate remains a failure.**

| Room / route | ms (FPS) | G/W | GPU ms | RSS / Metal MB |
|---|---:|---:|---:|---:|
| Grey O1@0 | 1.963 (509.5) | 2.29 | 1.598 | 74 / 143 |
| Grey ordered | 2.180 (458.7) | 2.06 | 1.794 | 73 / 143 |
| Grey cell | 2.783 (359.3) | 1.62 | 2.380 | 74 / 141 |
| Grey links | 3.667 (272.7) | 1.23 | 3.261 | 74 / 141 |
| Grey receiver | 34.062 (29.4) | 0.13 | 33.657 | 74 / 143 |
| Kitchen O1@0 | 3.444 (290.4) | 1.63 | 2.964 | 161 / 336 |
| Kitchen ordered | 6.003 (166.6) | 0.94 | 5.524 | 161 / 336 |
| Kitchen cell | 6.333 (157.9) | 0.89 | 5.856 | 161 / 334 |
| Kitchen links | 7.499 (133.4) | 0.75 | 7.003 | 161 / 334 |
| Kitchen receiver | 67.965 (14.7) | 0.08 | 67.436 | 162 / 332 |

For frames 0→1 the repeated controls retain the rounded Cycles scores above. Receiver tests give Grey 20.77 / 15.16 and Kitchen 29.24 / 14.71. This weakens motion relative to cell in both rooms despite slightly lower spatial error. Only these adjacent frames have physical scores in the follow-up. Godot is 7.58× and 12.11× faster than this reference, with different optics.

Separate atomic counts on frame 0 report withheld support in 6,407,606 / 17,162,859 primary and 34,304 / 241,813 secondary reads in Grey. Kitchen loses 19,675,346 / 37,635,514 and 974,041 / 1,519,188. Counts include overdraw and differ from visible pixel fractions. A black diagnostic result can reflect this refusal. Neither testing individual segments nor signed cancellation establishes a correct general field. A useful successor must provide actual supported light at the reader, preserve visibility through motion and amortize discovery across many reads. Compare it with the direct cell expression and retain ordinary fallback.
