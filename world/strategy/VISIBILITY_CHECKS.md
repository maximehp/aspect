# Independent visibility checks

Use the [shared walk](SHARED.md), [policy variants](POLICY.md) and [external consumer](VISIBILITY_TRANSFER.md) for the main experiments and external comparisons. The checks here address preservation, routing and sensitivity. They cannot select an accuracy frontier or establish equal physical error.

## Higher requested site count

Decision fixed after the 64-site study and before the new measurements. Run the same native direct-only Town and Kitchen packets at 256 nominal directions. Compare ordinary hardware, previous 36 and shell on restored 55245898 in opposite orders over the four shared poses. Verify the actual nominal count in every launch. Adaptive and analytic branches need not spend the full count. Compare fresh images at poses 0 and 1 against 36 in display RGB. Even one changed code defeats exact agreement on these captures. Only two pairs of short completions, no new independent reference and no sustained, temporal or perceptual gate. Preserve the registered 64 results separately.

```sh
cd world/strategy
python3 -B shared_run.py town high --table /tmp/new-town.csv
python3 -B shared_run.py second high --table /tmp/new-kitchen.csv
```

Use fresh table paths and remove the temporary copies. Startup covers launch through the first begin. Complete mean and FPS include the first draw and subsequent gaps. First includes startup. Assembly overlaps startup. Peak Metal and RSS overlap. The coordinate is a first maximum in pose, x, y order. Ignore it when the difference is zero.

## Public regression checks

Follow the [same setup](SHARED.md#reproduction). From the repository root these actions stage public dependencies only in disposable scratch.

```sh
python3 -B world/strategy/check_signed.py imports --domain second
python3 -B world/strategy/check_signed.py policy --domain second
python3 -B world/strategy/check_signed.py policy-route --domain second
python3 -B world/strategy/check_signed.py policy-route --domain second --part peaks
```

Use `--part baseline`, `guards`, `secondary`, `overlap`, `drift` or `low` on the routing action to isolate a failing family. Before running, require identical stored RGB to the previous source on the default, 36 and queue regression pose. Require actual guard rejection and real fallback including eye-blocked and offscreen calls without primary policy admission. Treat instrumented differences, material variants, rebind deltas and the chain suppression check as diagnostics. Inspect every discrepancy. These checks carry no comparative clocks.

The folded fixture forces unresolved input, rotates the tested folds and counts chain activity. It is only a correctness probe. The Kitchen edit sequence compares each store with 36 on that same state. Home recurrence tests repeatability. A separate cold construction of the same rule on every edited pose remains necessary for invalidation acceptance.

On Town, the hidden diagnostic adds an opaque eye segment from the actual secondary point before shading displacement, separately counting unprojectable origins. It instruments visibility calls that reach the domain response. A store delta compares each instrumented source to its own uninstrumented form. Counts on that altered shader cannot establish production speed or exhaustiveness.

For the postselected Town drift site compare 36, the visibility chain and a variant retaining discovery but applying the resulting bits only when the high bit of the small top index is set. This condition is false on the packet. Suppression changes compilation itself. A discrepancy that persists needs more than the returned bits to explain it.

## Economic comparison

Read [the registered 64-site series C](SHARED.md#comparison-on-the-same-sweep) separately. Its previous 36 → shell comparison was 130.76 → 156.57 ms (7.65 → 6.39 FPS) in Town and 193.92 → 221.68 ms (5.16 → 4.51 FPS) in Kitchen. Ordinary H gave 172.49 and 270.57 ms (5.80 and 3.70 FPS). No route changes the World default.

The new count test uses the same Apple M5 Pro, native 3840 × 2160 and states 0,1,5,6 in that order. Each mode runs twice with reversed mode order. Pooled complete times include the first draw and gaps through offscreen completion, without startup or display. All profiling endpoints were on battery. Columns below give mean ms (FPS), mean GPU service ms, mean startup ms and maximum reported Metal MB. See [Town](shared_high_town.csv) and [Kitchen](shared_high_second.csv) for both order means, tails, host updates, first completion, process memory, assembly, charge and image differences. All clocks in these tables are milliseconds.

| Packet | Previous 36 (o) | Shell | Ordinary H |
|---|---|---|---|
| Town | 596.67 (1.68), 595.77, 1025, 150 | 647.24 (1.55), 646.04, 1268, 150 | 814.55 (1.23), 813.64, 230, 130 |
| Kitchen | 908.96 (1.10), 907.92, 4397, 563 | 914.19 (1.09), 913.08, 5085, 563 | 1285.76 (0.78), 1284.00, 187, 357 |

**No established crossover.** Every run confirmed the 256-site setting. Shell takes 8.48% more complete time than 36 in Town and 0.57% more in Kitchen. Both relative penalties shrink from the earlier 64-site comparison. The Town absolute penalty grows. Kitchen reverses by order, with shell 23.10 ms slower then 12.65 ms faster. Pricing startup over L frames adds startup/L to the mean. In either scene at the observed means the shell never repays its additional startup against 36. Cache state and dynamic frequency were uncontrolled. A new regime beyond 256, the executable limit, is unverified. Do not infer a mathematical floor.

Shell matches both complete early RGB pairs and their displayed changes exactly. Against H, shell is 1.26× and 1.41× faster including the substantial pre-existing advantage of 36. H uses a different estimator. It changes 56,187 Town and 179,388 Kitchen pixel occurrences against 36. The peaks are five and 34 codes. Independently trace Kitchen pose 0 (2706,1007), where 36 and shell give 37/21/10 versus H at 3/2/1. Higher nominal count is a cost stress, without proof of higher physical quality or of matched accuracy.

Use the [independent lower-count failures](SHARED.md#physical-and-external-context) and [external application table](VISIBILITY_TRANSFER.md#reproduction-and-comparison-scope). On this Mac the historical AC four-state Godot point comparison took 8.31 / 10.23 ms (120.35 / 97.78 FPS). Cycles MetalRT eight paths took 703.14 / 960.02 ms (1.42 / 1.04 FPS). Differences in exposure pipeline, optics, sampling, motion states, power and clock prevent any matched external ratio.

## Staged execution

Staged 327 distinct public files including live World `4c11174ae76a0ce768ec5ceb7f762022de2b6cb7eba9815fd69b5bb722d53a40`. The Python sources compiled, the extended import and historical restore checks passed, the standalone C++17 reader passed syntax checking and the compact policy review ran. The separate double checks exercised 262,144 signed half spaces and 206,768 line certificates including 94,889 negative winding cases. These test finite examples, without certifying arbitrary GPU arithmetic. The staged moving fold fixture exercised all three tested angles, including actual bent exclusions. See the [fixture results](POLICY.md#measurement-contract-and-replay) for the earlier failed variant.

Native Kitchen at 64 sites. The columns give largest absolute RGB code differences against previous 36 per edit, in order, and changed pixel occurrences over the sequence. Both endpoints are included. Separate pose 6 inputs replace their pose 0 counterparts. Zero sets the lamp radii to zero, retaining point lights. Each mode returns exactly to its own first stored RGB. Zero-radius outputs all match 36. Equal counts and maxima alone cannot show different routes match.

| Route | Home, zero, lights, offsets, tint, eye, all, home | Changed |
|---|---|---:|
| 36 | 0 0 0 0 0 0 0 0 | 0 |
| Tile B | 5 0 4 5 5 6 8 5 | 180 |
| Gated C | 3 0 1 0 3 3 2 3 | 11 |
| Forced F | 3 0 1 0 3 3 2 3 | 11 |
| Combined E | 5 0 4 5 5 6 8 5 | 527,576 |
| Combined + shell R | 5 0 4 5 5 6 8 5 | 527,576 |

No matched external or independent physical reference exists for that edit sequence. Preserve the [separate paired comparisons and local losses](POLICY.md#accuracy), including the Kitchen pose 7 regression outside this edit sequence. Independent frame and motion accuracy under edits remain open.

An initial QA wrapper reused a packet directory as output and was correctly refused. Separate disposable paths fixed the wrapper. The requested F64 Kitchen still at pose 6 decoded at native dimensions. All intermediate frames were disposed. The standalone reader has its own [exported subset tests](VISIBILITY_TRANSFER.md#independent-decisions). Those and this live World diagnostic cover different calls.

### Town dispatch, fallbacks and local differences

The live source and the restored immediate predecessor matched every displayed RGB code on Town pose 0 for the implicit point default, direct 36 at 64 sites and the earlier fused queue at 16. This preserves those checks only. Rejected an unknown selector, the persistent compiler, a separate queue, an explicit integral override and missing camera ownership in combination with the new policy. A cutout was also rejected. A deliberately overlapping draw span disabled proposal links and matched prefix-only at 32. At four sites E/Q/V/D/B skipped link construction and matched P on this pose. This low count does not require new lookup or material work.

**Ordinary fallback can change the image even here.** The postselected `--part low` control compares N, M, P, rejoined r and conventional S. On pose 0, M and P agree, differing from N on 11 pixels with peak 42. At (1867,1126) N is black, while M, P and S give 42/38/32. The rejoined loop recovers all N codes. This implicates evaluation order or compilation, without identifying the differing launch or contact. S also differs in estimator and changes 2,023,881 pixel occurrences against N with peak 100. See the two targeted independent crops below. This four-site diagnostic cannot choose a quality route.

At Town pose 5, suppressing C's returned bits reproduced all C codes, including its four changed pixels versus N. At (1866,1159) C and suppressed C give 55/49/41 versus N at 57/50/42 and independent 26/23/19. Using the omitted-site answers is unnecessary to reproduce this discrepancy. Different shader arithmetic remains a hypothesis. Investigate both controls with operand and ordered-hit replay.

### Hidden use

A live Town pose-zero donor test with four surface directions, donor sky, 32 finite sites and metallic and dielectric returns disabled exercised 13,713,227 primary and 7,211,398 onward domain calls per route. Of the latter, 4,490,168 projected with an unobstructed eye test, 978,697 projected behind geometry and 1,742,533 fell outside. Neither E nor R routed an onward call through the primary-only policy. Each instrumented store matched its own ordinary build exactly.

| Untimed event | E | R |
|---|---:|---:|
| Onward calls without complete shape | 7,201,352 | 7,199,135 |
| Onward calls carrying one or more mask edges | 48 | 10,992 |
| Onward calls entering shell overflow | Inapplicable | 35,647 |
| Ordinary onward visibility segments in the counted fallback loop | 220,297,171 | 220,170,044 |
| Primary residual dark decisions at final mask test | 2,533,777 | 3,022,178 |
| Primary residual segments requiring the final hardware test | 278,632,657 | 240,055,941 |
| Primary reads with nonzero signed proposal count | 85,748 | 85,748 |

Categories overlap. Counts in a loop exclude queries made by other branches. A secondary launch can lie in its inherited camera tile box. R can then use the shell in ordinary evaluation despite the primary policy guard. These observations do not establish useful answers for the eye-blocked subset, correct continuous support, throughput, or agreement between E and R. Retest the actual admitted onward segments against independent geometry and compare a camera-independent domain index. Keep offscreen indirect and ordered material cases open.

### Independent checks of two maxima

`--part peaks` runs the same direct-only CPU Cycles procedure as the [policy comparison](POLICY.md#measurement-contract-and-replay). Each postselected site is the centre of a 240-square native-film crop. Use 256 paths for each of seeds 2031 and 2032. Pool the halves before display. Compare RGB by equal-channel RMS in display codes. The split shows variation between two draws. It is not a confidence bound. These isolated results close only the requested point comparisons. The box footprint, contact conventions and material models differ. Neither is a timing comparison or evidence of global superiority.

| Site | Independent pooled RGB | Independent halves | Comparison |
|---|---|---|---|
| Town 0 (1867,1126) | 31/42/12 | 31/41/11 and 32/43/12 | M4, P4 and ordinary 42/38/32 have pooled RMS 13.38. N4 and rejoined black have 30.92. |
| Kitchen 1 (3367,1147) | 88/50/27 | 86/49/27 and 90/52/28 | N64 86/50/27 has pooled RMS 1.15. Rejoined 95/55/30 has 5.26. |

Each ordering holds in both halves. In Town agreement with 36 would discard the closer answer. In Kitchen the rejoin repairs the previously identified pose 7 contact while retaining a separate local loss against 36. No global choice between loop placements follows. Repeat across time, compare operand histories and independently verify the high-count discrepancy.
