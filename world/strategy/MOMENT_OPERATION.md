# What if the visible arcs are already known?

This historical study predates [the integrated queue](COLLECTIVE.md), [workload coverage](REACH.md) and [the equal-input comparison](FAIR.md). Its statements about missing integration refer to that earlier source.

See [complete costs and independent comparisons](MOMENT.md). This prices a replaceable illumination operation in isolation. No result here includes discovery, receiver validation before entry, queue formation, allocation, synchronization with a downstream renderer, structural amortization, failed paths or scatter to an image. Separate complete dynamic tests pay for all inline work and fallback. Neither free aperture descriptors nor an isolated queue establishes commercial advantage.

**Keep transformed partial visibility and the angular moment as experimental operation candidates.** The same 64-ring trig reduction beats 4,096 spiral sites on measured mean time, RMS and peak on both selected queues. Repeating with a different conventional sequence and error weighting preserves that comparison. A stronger spiral improves absolute accuracy at more cost. Previous aperture sampling captures much of the benefit already. The additional moment is most useful at moderate ring counts in Kitchen. Admission covers less than 0.2% of eligible calls. Independent physical accuracy and net gain after discovery are open.

## Population and measurement

Take the two original moving native development packets, poses 0 and 6. Kitchen uses the explicit direct correction. After method 36 has applied earlier analytic shortcuts, select unresolved material integrals **with** a complete partial support predicate and the broad roughness / horizon conditions in [arcEligible](moment_arc.metal). Hash the current launch coordinates and light number. Append approximately one in 16 accepted calls atomically. Every kernel in that pass reads the same list, dynamic material, displaced geometry, light, acceleration structure and compiled one-to-four-plane angular support where applicable. Hardware traces the full source without seeing the answer. Both scenes have two light entries. There are 359 and 956 sampled jobs in Town, 1,410 and 2,042 in Kitchen. Their order can change with the scheduler. Even within this subset the ordinary hardware reference is a sampled estimate of the common World endpoint model. No proof of complete physical exposure or matching a box-filtered camera follows.

Town admits 5,858 / 13,713,227 and 16,172 / 13,466,826 eligible calls in the two poses. Kitchen admits 22,518 / 14,513,639 and 31,796 / 14,291,617. Combined reach is **0.081% / 0.189%** respectively. The queue strongly oversamples predictable partial support relative to a whole scene by design. It excludes clear and dark shortcuts, many difficult unsolved overlaps, unsupported highlights and horizon crossings. It does not select on reference error or number of rays actually saved. A hash sample of launches need not be independent or representative. The retained supports can be physically wrong. Prior full-image misses remain relevant.

By retained one / two / three / four edge functions, Town admits 11 / 12,194 / 4,766 / 5,059 and selects 0 / 709 / 295 / 311. Kitchen admits 26,936 / 4,495 / 8,726 / 14,157 and selects 1,738 / 286 / 548 / 880. These proportions are close on large classes, but all eleven Town one-edge calls are absent. The experiment says nothing about errors on them. No scan of ordinary brightness was used to oversample hard jobs within the admitted population.

The [replay](moment_arc.py) retains its input and outputs only inside disposable scratch. The diagnostic append uses a count and an intentionally oversized queue in the existing 200,540,160-byte recorder. Each 288-byte prepared record carries the full source chart, all four potential edge vectors, truth table and lamp identifier. That representation favors controlled paired comparisons. Copying it or even finding these jobs just to dispatch a kernel can dominate a tiny batch. The comparative harness also holds separate linear result arrays for every route. Neither allocation belongs in production. The 131,072-byte spiral angle table and later Sobol table are prepared on the host once. All angular tests, ray queries, per-job reading, material evaluation, summation, source scale and one result store occur inside each measured GPU command. A real consumer still needs to combine returned contributions.

Each pose executes one warm-up of every kernel, then forward and reverse orders. Report mean GPU service across four observations, with min and max in the table. Ranges span two different queue sizes. Fractions of a millisecond include scheduling and are noisy. There is no presentation or complete-frame FPS for this operation. The machine is the same M5 Pro. Apple Metal is the only tested backend. Godot Fast point, historically 8.31 ms (120.35 FPS) and 10.23 (97.78) on the separate four-state comparison, cannot express this operation. See [external rays](EXTERNAL_RAY.md) for a different finite-emitter application comparison with Cycles.

## What changed independently?

* S uses ordinary opaque hardware on the deterministic equal-solid-angle spiral. N is previous method 36 on these exact jobs. N uses the one/two-edge inverse transform where supported and the general uncertainty-band transform otherwise. It still evaluates material on a representative at each occupied radius and on uncertain support when needed.
* Band always uses the general transform, matching Trig's angular partition and representative check. Trig instead integrates the clear angular first moment and evaluates its varying coefficient at the combined centroid. The same empirical band still goes through hardware. Compare S → N for predicting visibility, N → Band for using the general support rule everywhere, Band → Trig for reducing material work, and Trig → A for the specialized algebraic rewrite. Small floating differences can also change near-boundary support. None of these rules certifies admission at every angle.
* The original serial modes assign one GPU thread per job. After their first results, the new kernels assign one 32-lane SIMD group per job. Lanes consume interleaved radial indices, including any band queries. Reduce either RGB or the total moment and signed correction in registers. Only the final writer stores RGB. N and S receive the same optimization. This changes work scheduling and summation order. It does not lower the number of nominal sites. Report maximum numerical differences against the paired serial path.
* The unguarded serial ablation removes the representative decision only. It keeps band rays. A timing delta includes compiler-dependent register, occupancy and branching changes. A changed float is not a count of validation failures. Serial E keeps A's screen with only eight radial strata. No later result changes the original [extension](MOMENT_EXTENSION.md) gates.

## Two reference precisions

Use physical linear RGB after lamp scaling, before combining lights, display and camera filtering. References use independent hash salts for shifted rank-one hardware rules in the same endpoint convention. Shared geometry, finite precision and sampling may correlate the errors. Half-difference is an uncertainty diagnostic. Lost means both draws have positive support but candidate RGB is exactly dark. Added means both draws are dark but candidate is positive. An added call may be a narrow real opening. Neither count certifies continuum support.

The original two 1,024-site draws give half-split RMS .000121 in Town and .00163 in Kitchen. RMS of the pooled reference itself is .0976 / 1.823. Here are the paired follow-up serial and lane clocks at 64 except E. Errors below are serial. The largest linear change under parallel reduction was 2.4e−7 / 7.7e−6.

| Scene | Route | Serial ms | SIMD ms | RMS | Signed mean | Peak | Lost / added |
|---|---|---:|---:|---:|---:|---:|---:|
| Town | S | 0.329 | 0.029 | 0.001577 | -0.000238 | 0.01689 | 12 / 0 |
| Town | 36 | 1.000 | 0.095 | 0.0001628 | 0.00000474 | 0.001351 | 0 / 0 |
| Town | Trig | 1.067 | 0.086 | 0.0001329 | 0.0000104 | 0.001414 | 0 / 0 |
| Town | A | 2.018 | 0.093 | 0.0001567 | -0.0000323 | 0.001349 | 0 / 0 |
| Town | A unchecked | 1.440 | — | 0.0001329 | 0.0000104 | 0.001414 | 0 / 0 |
| Town | E | 0.264 | — | 0.0006681 | 0.000250 | 0.005422 | 5 / 0 |
| Kitchen | S | 0.259 | 0.047 | 0.01559 | 0.000846 | 0.3262 | 10 / 0 |
| Kitchen | 36 | 0.911 | 0.073 | 0.003094 | 0.000169 | 0.05776 | 0 / 0 |
| Kitchen | Trig | 0.955 | 0.114 | 0.001807 | -0.000132 | 0.04421 | 0 / 0 |
| Kitchen | A | 1.599 | 0.179 | 0.001792 | -0.0000983 | 0.03709 | 0 / 0 |
| Kitchen | A unchecked | 1.200 | — | 0.001807 | -0.000132 | 0.04421 | 0 / 0 |
| Kitchen | E | 0.209 | — | 0.01141 | 0.00211 | 0.1683 | 2 / 0 |

The earlier serial-only screen gave S / 36 / Trig / A of .336 / .965 / 1.019 / 1.944 ms and .261 / .898 / .956 / 1.600 ms respectively. E appeared faster than S in both but still lost positives. The new schedule reverses that speed verdict against S. It accelerates S itself by 11.3× / 5.5× and Trig by 12.5× / 8.4× against their paired serial kernels. These are **small-queue utilization gains** available to conventional traversal too. In Town the SIMD 36 range was .034–.243 ms. Do not read tiny differences as stable rankings. Even before queue costs, Trig and A lose to S64 on time. The accuracy gain over S at this nominal count is substantial and largely explained by the earlier transformed sampling. The apparent incremental difference against 36 needs a less noisy target. A's algebraic specialization costs more here. Reassociation and representative handling change RGB by up to .00039 / .0282 versus Trig. No exact equivalence follows.

The [later sweep](MOMENT_PACKED.md) keeps the original comparison and increases to two 16,384-site shifted references with lane reductions. Its [compact table](moment_packed.csv) records clocks and all joint comparisons, including unresolved and intermediate points. Use `python3 -B moment_arc.py moment_packed.csv` to print the automatic competitors. For each target row, read the cheapest hardware, cheapest previous 36 and cheapest *other* compiled candidate meeting or beating all four criteria (RMS, peak, lost, added). The printed ratio divides competitor time by target time. A dash means no eligible measured row. Repeat in the same order for each half as sole numerical target, retaining the two-draw support test. Intermediate crossings remain intervals. Equal thresholds do not establish statistical or perceptual equivalence.

**First high-precision pass.** Town half-split RMS / peak is .0000150 / .000157. Kitchen is .000193 / .00346. Both are large enough to affect nearby orderings. Values are RGB errors in linear light. The rows below all lose and add zero calls under the two-draw test. Trig choices are illustrative, selected after measuring the curves. The table deliberately shows a stronger and a weaker hardware point.

| Packet | Method | GPU ms | RMS | Peak |
|---|---|---:|---:|---:|
| Town | Hardware 4096 | 1.03 | .0000561 | .000698 |
| | Hardware 8192 | 2.18 | .0000344 | .000382 |
| | Previous 64 | .0446 | .000101 | .000593 |
| | General sampler 64 | .0484 | .0000915 | .000593 |
| | Integrated Trig 64 | .0624 | .0000391 | .000665 |
| | Previous 128 | .0783 | .0000503 | .000299 |
| Kitchen | Hardware 4096 | 1.56 | .000866 | .0152 |
| | Hardware 8192 | 3.09 | .000494 | .00912 |
| | Previous 64 | .0725 | .00257 | .0372 |
| | General sampler 64 | .0882 | .00104 | .0220 |
| | Integrated Trig 32 | .0686 | .000823 | .0130 |
| | Integrated Trig 64 | .111 | .000799 | .0108 |
| | Previous 128 | .121 | .00119 | .0193 |
| | General sampler 128 | .155 | .000587 | .00842 |

Against the weaker 4,096-site spiral, the selected Trig64 / Trig32 cost **16.5× / 22.7× less** in this first pass. Both RMS and peak are lower against each half alone as well, but their margins can be smaller than half disagreement. Compare also 8,192 sites, which win both errors at 34.9× / 45.1× the queue time. These are two measured brackets, with no interpolation, confidence guarantee or claim against every conventional method. Matching the full shaded accuracy of an independent physical integrator remains untested.

In Kitchen the change from previous 36 to Band already lowers both errors. Even at 32 rings, the integrated version beats Band64 and previous 128 on both errors, with speed factors 1.29× and 1.76×. At 128, Band beats Trig on peak, RMS and cost in Kitchen. At 256, Kitchen Trig RMS stays near .00077 while Band falls to .00047. Frozen material becomes a limitation. In Town Trig64 gives less RMS than previous 64 or Band64, but higher peaks. Earlier aperture sampling captures much of the opportunity. Integrating the material is a further tradeoff on a subset. The data do not support always taking it.

### Robustness repeat

After the first crossover, add two shifted Sobol hardware controls at 1,024–8,192. Generate the first two base-2 coordinates using Gray-code direction numbers with the second dimension's primitive polynomial x+1. Pretabulate radial coordinates and unit azimuth vectors. Rotate and wrap by a distinct hashed torus shift per job and seed. This isolates the cost of another conventional angular distribution with full hardware visibility. It leaves adaptive geometry-aware sampling, scene-independent MIS and temporal methods open. The retained compact table is the expanded repeat. All shared pooled RMS, peak and support counts reproduce the first high-precision pass exactly to table precision. Clocks vary. The competitor command now prints **hardware / previous 36 / other compiled including 36** for each reference. It excludes serial rows.

Use the **same Trig64 in both** as a sensitivity check. The figure highlights those two rows. Here each 4,096 comparison loses on RMS, peak and time, with no dark/positive reversals by the two-draw rule. The rankings by those absolute errors also favor Trig64 against both separate reference halves. Near-tied errors and the timing spreads in the table still require care.

| Packet | Queue | GPU ms | RMS | Peak | Response RMS | Relative RMS |
|---|---|---:|---:|---:|---:|---:|
| Town | Trig64 | .0620 | .0000391 | .000665 | .0000382 | .00312 |
| | Spiral4096 | 1.038 | .0000561 | .000698 | .0000559 | .01166 |
| | Sobol4096, two shifts | 1.04–1.05 | .0000777–.0000792 | .000859–.00114 | .0000748–.0000776 | .0244–.0468 |
| | Spiral8192 | 2.037 | .0000344 | .000382 | .0000347 | .00648 |
| Kitchen | Trig64 | .1124 | .000799 | .0108 | .0000647 | .000962 |
| | Spiral4096 | 1.576 | .000866 | .0152 | .000112 | .00392 |
| | Sobol4096, two shifts | 1.61–1.62 | .00111–.00113 | .0236–.0283 | .000142–.000145 | .00469–.00525 |
| | Spiral8192 | 3.410 | .000494 | .00912 | .0000646 | .00169 |

Thus 16.75× / 14.02× against the weaker spiral bracket **on these queues only**, with the more accurate absolute 8,192 point at 32.86× / 30.34× the cost. Response RMS divides each channel by its positive lamp scale, removing light power and distance scaling. Relative RMS averages squared per-job RGB L1 error divided before squaring by the reference RGB L1 sum floored at .0001. The Trig64 comparison against 4,096 also holds with floor .001. Relative RMS can reward recovering dim openings and favors Trig64 even over 8,192 here. Conversely the attractive Kitchen Trig32 absolute result is sensitive to weighting. Its response RMS .000125 **loses** to spiral4096 .000112 and previous 128 .000070. Do not report the larger selective ratio as metric-independent.

Incremental advantage is much smaller than the comparison to hardware. In the repeat, Kitchen Trig64 improves both absolute errors over previous 128 at a similar price (.112 vs .117 ms), but previous 256 and general Band128 already supply stronger points on parts of the curve. In Town previous 128 has the better peak and worse RMS. These results support keeping both laws. Spatially varying material still needs residual treatment near highlights. The measured algebraic alternative in the completed images is A, whose specialized expression is slower here than Trig and changes some outputs. There is **no measured full-frame SIMD Trig64 result**.

## Interpretation

**What a usable implementation can afford.** Against the weaker 4,096-site point in that first precision sweep, all additional discovery, validation before admission, queue formation, dispatch and delivery combined must fit .281 / .451 ms for a 3× operation and .144 / .243 ms for 5×, per measured Town / Kitchen hash queue. These allowances subtract the mean moment dispatch from one third or one fifth of the corresponding hardware dispatch. They are conditional budgets, with noisy clocks and no paid queue implementation meeting them yet. Even these compare only admitted jobs. In the application the reader has to find them and handle all other receivers. Import alone can cost seconds in Kitchen. Screen discovery serves many more calls. Charging all of it to these jobs overstates incremental cost when a functioning contour reader already exists. Charging none understates standalone adoption cost. See measured discovery, fallback and frame comparisons in [the integrated study](MOMENT.md).

At 64, replacing every ordinary spiral for the admitted population in both sampled poses would avert at most 1.41 / 3.48 million nominal sites before any correction. Much of that work is already gone in previous 36. A broad whole-frame improvement would require discovering cheap useful descriptions over far more actual support. This test cannot show that will happen. It also does not price a conventional adaptive shadow solver using blocker information, a stronger reusable angular parameterization or temporal estimation at these local errors. All remain comparisons to make before transfer.

A useful next test would emit a small queue **only from the already running classifier**, with explicit measured gather, scatter and rejection costs. Reuse common edge structure in registers, choose lower-cost Band or the moment according to a predeclared coefficient and radial error estimate, and retain full hardware fallback. Count all losses and compare with the fastest conventional and 36 controls using the same grouping, including high-precision strata on a new development workload. Do not spend heavily on that path without increasing admitted coverage or finding a consumer that already needs very high angular precision there. Spatially varying first-contact materials, hidden receivers, cutouts, radiance propagation and temporal support require separate proof.
