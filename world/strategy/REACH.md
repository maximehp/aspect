# Where the prepared integral can actually run

Keep 36 as the comparison. The [prepared operation](MOMENT_OPERATION.md) selects complete angular masks **after** previous shortcuts. The main loss occurs before the integrator sees an input. A ten-record cell limit strands 83% and 96% of actual shadow rays in Town and Kitchen. The most useful next output of construction is an inexpensive partition into certified open, certified dark and small unresolved regions. Merely supplying a plausible opening to a signed correction reaches millions of calls here and often saves no work.

See [prospective scope](REACH_PROTOCOL.md), [reproduction](reach_replay.py), [matched-input competitors](FAIR.md), [bounded sector compilation](REACH_SECTOR.md) and the [integrated queue study](COLLECTIVE.md). This screen measures where to focus development. No new quality tier, component promotion or exclusive invention follows.

## Count and cost of every exit

Native 3840 × 2160 Apple M5 Pro, 64 nominal directions per moving spherical lamp, primary direct only, opaque, ordered landings, camera owner, no reflection, glass or diffuse return. Public moving Town and Kitchen use poses 0 and 6 for counts. Grey and Sponza use poses 0 and 1 of the [external packets](EXTERNAL_RAY.md), including their opaque-card adaptation. The denominator counts each receiver and lamp reaching the source operation after trivial skips. This counts shader atomics and excludes any helper execution that cannot commit side effects. No extrapolation to indirect or secondary consumers.

Counts below partition previous 36. Each triplet gives requests, actual hardware shadow traversals and material evaluations entering the BRDF after visibility and horizon checks, in millions across two frames. A ray count omits both traversal complexity and non-ray costs. See [exact breakdown by pose and overlapping tests](reach_census.csv).

| Exit | Town | Kitchen |
|---|---:|---:|
| Already blocked | .069 / 0 / 0 | .419 / 0 / 0 |
| Existing full-source shortcut | 8.766 / 0 / 8.766 | 3.725 / 0 / 3.725 |
| Existing single edge or strip shortcut | .012 / 0 / .012 | .002 / 0 / .002 |
| Clear, still sampling material | .002 / 0 / .113 | 10.672 / 0 / 682.895 |
| Remaining complete mask, admitted | .022 / .728 / 1.484 | .054 / 1.037 / 3.698 |
| Remaining complete mask, material declines | .007 / .367 / .395 | .294 / 6.175 / 19.942 |
| Receiver inside emitter | .023 / 1.445 / 1.445 | 0 |
| Receiver outside stored domain | .153 / 9.430 / 7.559 | 0 |
| Ten records exhausted | 15.237 / 937.315 / 389.266 | 12.954 / 821.361 / 288.453 |
| Launch plane uncertain | 2.871 / 176.518 / 118.145 | .024 / 1.445 / 1.439 |
| Source endpoint uncertain | .007 / .313 / .312 | .151 / 7.142 / 6.298 |
| Four predicates exhausted | .012 / .373 / .251 | .424 / 15.555 / 12.050 |
| Degenerate predicate | 0 | .001 / .082 / .082 |
| 640-node walk exhausted without an earlier exit | .0007 / .047 / .014 | .084 / 5.381 / 3.931 |
| Total | 27.180 / 1126.536 / 527.763 | 28.805 / 858.179 / 1022.514 |

Finite record, predicate and walk caps, receiver-box misses and numerical handling are implementation limits. A fixed four-sign truth table cannot encode arbitrary independent boundaries. More boundaries can share the same exposed support. A crossing at launch or lamp makes a plane-only shadow test mathematically inadequate **without additional ordering information**. Neither that ordering nor an interior receiver requires all constituent rays in principle.

For incomplete reads with several observed failures the order is launch, endpoint, predicate capacity, degeneracy. The CSV overlap bits 1/2/4/8 preserve simultaneous failures on the inspected path. Launch and endpoint uncertainty co-occur at 1,771,439 / 18,643 unresolved readers. An early cell overflow can conceal every subsequent cause. The separate material bits 1/2/4/8 indicate shading horizon, geometric horizon, grazing view and lobe width. Admission requires **all four bits zero** and a complete nonconstant mask remaining after earlier shortcuts. All 6,827 rejected complete Town masks cross the shading horizon. All 293,656 rejected complete Kitchen masks fail the conservative lobe screen, including 53 with both horizons and five grazing. Clipping can restore horizon support. A single linear moment cannot encode a sharply varying material exactly. A lobe residual or another basis could cover it. Relaxing every material gate alone reaches at most 28,857 / 347,970 masks. Conversely 12.216M / 7.270M overflow requests would pass the material screen but lack complete visibility. They spend 781.79M / 465.29M rays and 357.66M / 144.93M material entries. Existing admissions consume just 0.065% / 0.121% of all rays and 0.281% / 0.362% of all material entries. Neither counterfactual measures actual time savings. Of Kitchen’s clear-but-sampled material entries, 592.62M fail the lobe-width test.

**The 0.2% observation is workload-specific.** Town admits 22,030 of 27,180,053 and Kitchen 54,314 of 28,805,256. Grey admits 97,672 of 30,133,009 (0.324%). Sponza admits 816,959 of 30,328,042 (2.694%). The same ten-entry limit rejects 8.04M / 12.40M in those last two scenes. Grey and Sponza are transfer counts only in this survey. See the separate [Grey](QUEUE_CHECKS.md) and [Sponza](COLLECTIVE.md) comparisons for complete rendering. Admitted calls consume 1.624M / 25.266M rays and 6.061M / 55.519M material entries respectively. No claim of superior accuracy or time there.

## What the rejected work costs

[Deletion control](reach_cost.csv) changes one runtime uniform after a warm pair. For each deletion render the two poses in four passes alternating deletion order. Keep setup, classification and every other category. Suppress selected subsequent contributions. The resulting black omissions deliberately invalidate images. The clock measures total GPU service in this diagnostic shader. Deletions are nonadditive because other lanes can still execute, and some small deltas reverse sign. Compiler dead-code effects and thermal drift remain possible.

| Retained evaluation | Tag | Town ms | Kitchen ms |
|---|---:|---:|---:|
| All | 0 | 120.77 | 160.91 |
| All except ten-entry overflow | 8 | 27.41 | 37.14 |
| Only ten-entry overflow | 16 | 98.30 | 147.19 |
| None | 17 | 6.90 | 13.69 |
| All except ambiguous launches | 9 | 96.61 | 164.62 |
| All except complete nonconstant masks including prior shortcuts | 4 | 111.72 | 159.24 |
| All except clear including prior shortcuts | 3 | 112.90 | 160.93 |

Suppressing overflow removes about 77% of service on either workload. For scale, tag 7 deletes an empty class yet measures 112.90 / 159.86. Read the per-pair spread before inferring small savings. Tags 1/2 suppress the final shading of prior full/partial shortcuts, 5/6 interior/outside, 10–13 endpoint/capacity/degeneracy/visit budget, 14/15 split tag 4 by material eligibility before shortcuts. Unchanged setup and branch interactions mean even a large deletion offers no guaranteed attainable speedup.

What filled those records? Weight the first eleven entries by every affected reader, including the first overflowing face. Mean counts Town / Kitchen are ordered side .017 / .276, outline .009 / 1.188, possible launch contact 1.598 / 3.443, possible source contact 4.228 / 1.553, remaining convex face 5.148 / 4.541. Launch takes priority for dual plane overlap. Entries count instructions before clipping, including repeated outline storage. This says nothing about the unseen suffix.

A [separate hardware probe](reach_probe.csv) hashes approximately one in 128 launches, casts 256 shifted full-source opaque directions and bins clear, dark, one to four visible, other mixed and mixed after both material horizon tests. Groups use deletion tags before shortcuts (0 dark), passes marks the material gate. In overflow, 69,512 of 118,364 Town probes and 64,662 of 101,423 Kitchen probes have mixed binary support. Of these 1,602 and 2,281 have only one to four observed openings. A constant binary visibility shortcut cannot represent these calls. Zero observed openings cannot certify darkness. Samples share geometry and may miss thin support.

## Transform support before integrating

See [all counts](reach_variants.csv). These transformations run inside fresh World, with ordinary hardware fallback. Labels identify disposable source variations. None changes the production selection.

* **j** reuses joint bundle rejection. **c** increases storage to 32 with a conservative fallback on visit exhaustion. c admits 46,491 / 59,366 requests. Larger slots alone leave most work unresolved. This counterfactual changes buffer layout and visit sentinels.
* **s** [restricts blocker discovery](reach_shell.metal) to the reachable near cap. For emitter vector D, receiver offset bounded by b and near hit Q relative to center, tangency implies D·Q ≤ br − r². Pad b for launch displacement. Support along any axis comes from either the sphere extremum or the limiting circle. Reject separated depth, transverse and opposed edge signs over the whole receiver box. **p** additionally retries overflowing cells at the [actual launch](reach_point.metal) with a 384-node cap, including clipped endpoint distances. A failed retry can still supply one-sided blockers.
* **pu** incrementally [minimizes Boolean support](reach_reduce.metal). Each convex blocker intersects half-spaces. Maintain sign words for prior darkness, surviving new blocker and remaining support. Eliminate infeasible sign pairs by extremizing sums and differences over the cap. Project away a sign whenever the three labels remain disjoint. This can cancel seams, redundant inequalities and overlap before the next face consumes the fixed budget. A fifth sign may exist transiently. Exact contact, floating signs, grazing and nonuniform opacity remain uncertified. Only binary occupancy survives. Different returning radiances need ordered regions and weighted jumps.
* p admits 53,631 / 56,334 (2.43× / 1.04× previous). pu admits 51,507 / 58,030 and can move work to cheaper shortcuts. Its Kitchen traversal count drops 22.6% but it is expensive to rediscover support at every launch. p admits 100,625 / 854,648 on Grey / Sponza. The effect varies strongly with geometry. Comparing nominal and retained binary predictions to hardware on extra directions found zero disagreements in 17.80M / 30.64M predictions for previous, 19.91M / 35.55M for p and 20.04M / 36.77M for pu. This excludes undecided predictions. The historical s/p/pu sphere-interior cull needs a guard for the 0.0003 shifted ray near grazing. Suffix **d** contracts its exclusion accordingly. The paired pd replay has the same rounded image RMS, changed counts and extreme sites as p against previous in both scenes. Exactness and ordered replay remain open.

**What remains after moving from the entire tile to the exact receiver?** [Instrument pd](reach_retry.py) at its first still-unresolved test. Each entry is millions of failed retries / actual residual rays / material entries. The retry starts after the tighter tile screen, so this is a new conditional population. A first failing predicate can still hide another cause. The same per-row launch-before-endpoint priority applies. This explicitly separates excessive tile extent from problems that survive at a point.

| First unresolved cause | Town | Kitchen |
|---|---:|---:|
| Source endpoint | 7.350 / 448.876 / 273.093 | 3.567 / 213.356 / 62.161 |
| Launch | .248 / 11.757 / 8.892 | .010 / .470 / .225 |
| Predicate capacity | 6.506 / 393.531 / 55.624 | 6.545 / 366.005 / 91.904 |
| Degeneracy | 0 | .002 / .147 / .071 |
| Retry walk limit | .004 / .274 / .274 | 1.406 / 86.543 / 67.455 |
| Total | 14.108 / 854.438 / 337.884 | 11.529 / 666.521 / 221.816 |

Thus widening the ten records is unlikely to recover most of the work by itself. The source-contact cases motivate carrying a clipped emitter endpoint predicate instead of insisting the entire source lie beyond a blocker. The many capacity failures motivate factoring simple reusable portions out of a larger expression before union.

## Integrate a partial prediction and both corrections

**t** retains the ten records when a tile overflows and accepts only one-sided exclusions through the prior mask machinery. Every unexcluded direction still pays hardware cost. A full blockage can terminate. It saves 13.87M / 101.29M rays compared with 36 and no material entries. Earlier methods also exploited retained blockers. This isolates their value on the current shortcut path.

**tr** additionally processes *incomplete* masks with at least one retained predicate passing the material screen, including unresolved cases outside the overflow class. Treat every surviving direction as a predicted opening. For each shifted stratum uniform in 1−cos θ on the exterior source cone, sort azimuth sign events. Evaluate a Boolean union once per interval. This partitions overlapping support into predicted open A and complement B without double counting. Normalize total azimuth length to one. Write a = |A| and b = |B|, F for actual hardware visibility times World material response, and L(w) for the center-direction response divided by center cosine times N·w. The [GPU implementation](reach_residual.py) evaluates

    integral_A L + a (F(u) − L(u)) + 8 I b F(v)

where u and v are uniform inside A and B respectively and I has probability 1/8. Empty terms vanish. Integrate L by endpoint sine and cosine differences plus constant axial weight. The sign of the correction can vary. **tb** removes L at fixed directions and hardware visibility tests. **trw** replaces the signed A term with one projected importance trial. Accept a uniform draw proportional to positive cosine divided by an enclosing ring maximum. On acceptance weight F by integrated cosine divided by local cosine. On rejection draw a fresh uniform sample in A weighted by a. Each branch then targets the same A integral under ideal independent draws and positive horizons. All retain complement support.

This identity holds in expectation with uniform marginals and the stated conditional laws. Shifted finite hash sequences, correlations between lamps and between hashed draws, approximate roots, near-zero cosine, drift under motion and nonlinear display clamping can affect realized means. Existing shortcut and certified-dark exits upstream are unchanged and never corrected by this identity. There is no unbiased pipeline claim. This diagnostic traces both signs because the predictor is untrusted. Spending that work repeatedly inside a truly proven blocker is avoidable.

**More admission without useful prediction.** tr reaches another 7,508,020 / 4,449,565 (27.62% / 15.45%) and 1,800,835 / 8,985,779 Grey / Sponza. None of those calls has complete visibility. Town / Kitchen now issue 1,126.78M / 810.36M rays, worse than t. On a second 1-in-4096 hash of those extra launches, only 501/1,900 and 699/1,095 show mixed predicted visibility on 256 shifted directions. Of these, 309 and 563 also have mixed hardware support. **1,391 and 391 show no predicted blocker at all.** A syntactically nonempty mask can describe an empty blocker. No sampled hardware opening there was marked dark. Unresolved occluders in the predicted opening remain the larger problem.

Compare the same sampled calls against the pooled mean of two 4,096-site shifted World hardware evaluations. These errors are linear RGB RMS in normalized response before emitter power and cone scaling. They cannot be combined numerically with the scaled prepared queue errors. Half-split RMS .000049 / .000112 measures disagreement between draws. The same primary, geometry, endpoint bias, material and hardware remain shared.

| Evaluation | Town RMS | Kitchen RMS |
|---|---:|---:|
| Conventional spiral 64 | .001509 | .003796 |
| tb 64 | .001948 | .003554 |
| tr 16 / 64 / 256 | .005845 / .001921 / .000602 | .010639 / .003569 / .001269 |
| trw 16 / 64 / 256 | .007726 / .003133 / .001419 | .011813 / .004475 / .001859 |
| Mean of 16 shifted tr64 estimates | .000489 | .000936 |
| Same without moment | .000499 | .000934 |

At 64 the incremental signed correction versus tb ranges from −.00193 to +.00180 and −.00152 to +.00154 by channel. Mean tr error is −.000035 / −.000108, changing to +.000004 / −.000015 over 16 shifts. One-draw estimated SD is .00190 / .00362. A negative channel occurs at 367 / 163 calls. Positive contributions appear in 359 / 126 where both references report zero. Noise in the signed prior survives even when all sampled paths are blocked. Clamping cannot recover the intended mean. trw avoids negative channels here but increases variance and misses 29 / 30 positive references. The moment barely helps over conditional sampling on these unresolved masks. No projection of the earlier prepared speed ratio to this population is justified.

## Dynamic cost and independent checks

[Complete clocks](reach_times.csv) use two orders of the first eight changing states each, AC power endpoints. Charge all GPU work including discovery, frame update, fallback, host gaps and output to offscreen completion. Mean FPS is reciprocal pooled frame time. No presentation, sustained or input latency claim. See pass means, p50/p95, GPU service, update, first-use time, sampled Metal and RSS MB (may overlap), and structural assembly ms. Driver and thermal effects remain. The first paired screen gives these mean ms (FPS).

| Path | Town | Kitchen |
|---|---:|---:|
| H ordinary hardware | 161.48 (6.19) | 235.16 (4.25) |
| o previous 36 | 114.61 (8.72) | 163.90 (6.10) |
| j joint exclusion | 114.58 (8.73) | 165.49 (6.04) |
| s cap exclusion | 116.40 (8.59) | 166.23 (6.02) |
| p receiver retry | 145.27 (6.88) | 266.20 (3.76) |
| pu Boolean reduction | 175.97 (5.68) | 357.02 (2.80) |

Before quality matching, previous beats H by 1.41× / 1.43×. Relative to previous, pu costs 1.54× / 2.18×. It pays repeated discovery, larger private state and conditional logic. The timings do not isolate register pressure. Shared 36 assembly itself averages 51.5 / 2,883 ms once per imported structure. Add assembly divided by lifetime in frames, e.g. .80 / 45.05 ms at 64. Rebuilding that structure every frame would erase even the previous advantage in Kitchen. This charge excludes other first-use costs. Launch to first completion already includes both assembly and one frame. It averages 443 / 3,243 ms for previous. Sampled previous device allocation is 149.5 / 562.6 MB versus hardware 130.1 / 357.4. The trials move existing groups and change light, tint and camera. New topology may require fresh import.

A second paired sweep isolates retention and incomplete predictions. Compare only within this sweep. In particular the sign of t's small apparent gain is uncertain in both environments. Town order means for previous are 136.98 / 131.80 versus t 133.26 / 130.78. In Kitchen previous drifts from 197.28 to 171.86 versus t 171.50 / 170.44. Re-measure sustained throughput and full motion before choosing retention. tr costs 2.79× / 2.18× as much as t.

| Path | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| o previous 36 | 134.39 (7.44) | 184.57 (5.42) |
| t retain prefix | 132.02 (7.57) | 170.97 (5.85) |
| tb conditional hardware | 331.30 (3.02) | 345.21 (2.90) |
| tr with moment | 368.77 (2.71) | 372.40 (2.69) |
| trw projected | 380.78 (2.63) | 386.55 (2.59) |

Against 256-site World hardware on the two complete display frames, spatial / inter-pose difference RGB RMS in display codes follows. Pose delta is a diagnostic across six updates. Hardware 256 remains noisy, shares the optical model and can miss the same contribution. No physical equivalence follows.

| Route | Town | Kitchen |
|---|---:|---:|
| o and t (identical tested display) | .491 / .679 | 3.262 / 4.504 |
| p | .490 / .677 | 3.262 / 4.504 |
| pu | .488 / .675 | 3.262 / 4.504 |
| tr | .538 / .750 | 3.351 / 4.684 |
| tb | .519 / .722 | 3.232 / 4.515 |
| trw | .635 / .889 | 3.450 / 4.825 |

pu changes 73,116 / 16,807 pixels against previous, peak 18 / 41 codes. tr changes 2.82M / 3.00M, peak 62 / 185. To check large changes independently, [recreate the four postselected details](reach_sites.py) against CPU Cycles 4.5.2, two 256-path direct draws at pose zero. Coordinates are top-left native pixels. Reference red ranges are the two draws. Cycles also samples pixel area and differs in material, clipping, bias and ties. No confidence interval or motion equivalence from these points.

| Detail | Previous RGB | pu | tr | trw | Pooled Cycles RGB (red range) |
|---|---|---|---|---|---|
| Town 1761,1357 | 0 0 0 | 13 15 5 | 12 13 3 | 13 16 5 | 16 19 6 (16–16) |
| Town 1211,1446 | 27 48 22 | same | 0 0 0 | 0 0 0 | 16 28 13 (11–20) |
| Kitchen 1917,1116 | 8 6 5 | 49 26 15 | same as previous | same as previous | 55 30 18 (50–59) |
| Kitchen 2173,902 | 0 0 0 | same | 126 106 83 | 124 104 81 | 67 55 41 (49–80) |

Ordinary H64 matches previous at all four points. pu recovers important positive contributions in these examples. tr introduces noise including missed or exaggerated illumination. Retain the local failures even where average differences shrink.

**External context.** Reuse the [four-state external comparison](EXTERNAL_RAY.md) and [current source replay](EXTERNAL_CURRENT.md) on the same machine. Godot 4.7.2 Forward+ Fast takes 8.31 / 10.23 ms (120.35 / 97.78 FPS) in Town / Kitchen, roughly 14× / 16× faster than the first previous-36 sweep above, with point lights, different optics, drained completion and shorter motion. Godot fails every early finite tier. Cycles MetalRT 8 takes 703.14 / 960.02 ms (1.42 / 1.04 FPS), including host synchronization and linear film, with different material and camera sampling. This gap includes ordinary implementation differences. See the same external table for Grey / Sponza, including Sponza's prior physical loss. In the [longer prior study](MOMENT.md) pooled Q64 reached 66.52 / 150.47 ms (15.03 / 6.65 FPS) with weaker support. Neither that historical route nor this diagnostic establishes an equivalent-quality lead. Keep faster prior paths on the frontier where they qualify.

## Decision and next tests

The expensive failure is establishing the complement of a blocker union cheaply. A partial mask alone cannot prove an opening. That implication is mathematically inadequate. Point retries and incremental truth minimization are insufficiently optimized. Test a shared traversal that emits conservative **residual footprints** for each unprocessed subtree. Outside their union an opening can be certified and integrated once. Inside, retain full support and charge correction. Merge terms only across equal depth ownership or carry signed material jumps. Reject degenerate contacts. Estimate savings using exposed angular mass, material width and reuse before dispatching extra work. Compare to ordinary one-sided hardware exclusion at fixed precision. Kitchen's large clear-material population separately deserves a higher-order full-cap BRDF reduction.

Standalone value remains inconclusive. Boolean restriction, support functions, azimuth integration, stratification and control variates are established tools. A transferable candidate would compile only the remaining exposure needed by the consumer, with an inexpensive GPU layout and conservative invalidation. Binary first moments can serve diffuse angular transfer. Sharp lobes, spatially varying indirect radiance, finite-depth reflections, glass and transmissive layers need ordered ownership, additional basis functions or ordinary fallback. No evidence here for SDK promotion, originality, a fundamental economic limit, or a cumulative 3–5× win. Require ordered and independent support checks, moving gaps, unbiased linear diagnostics, full motion tiers, a second implementation, equal-information adaptive and temporal alternatives, and real reuse lifetimes before changing defaults.

## Reproduction

From world/strategy on an idle ray-capable Mac, follow [external dependencies and scene terms](EXTERNAL_RAY.md). Use Python 3.12, NumPy, Pillow, the public World assets, Blender 4.5.2, Apple build tools and Sponza importer dependencies. Run `python3 reach_replay.py --check-source` to verify disposable restoration of the original 65921d670f10 source. Run `python3 reach_replay.py` to regenerate the five aggregate CSVs in the working directory. Add `--packet /path/to/public/sponza` to reuse an imported packet or let the external helper fetch it. Add `--plate /path/to/comparison.png` for the optional selected image. Respect distribution restrictions. Temporary builds, logs and captures expire with the run. The individual scripts print the remaining diagnostics. Pass a restored source directory as `--src` for isolated replays. The scripts use text hooks for exact attribution and should fail closed on other engine revisions. Do not pool clocks across machines, cache states or versions.
