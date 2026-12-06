# Finite-source comparison before collective dispatch

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

“Live” in this report identifies the then-current build below. See the [integrated comparison](COLLECTIVE.md) and [fourth public check](QUEUE_CHECKS.md) for the later source.

Use this follow-up with the [registered external screen](EXTERNAL_PROTOCOL.md), [external measurements](EXTERNAL_RAY.md) and [physical scores and split errors](external_ray.csv). Compare the final World source `65921d670f105309` against the earlier `8de637499cf6970e` on the same four public packet adaptations. Both use native 3840 × 2160 on the Apple M5 Pro. No held-out claim. The [persistent compiler](PERSISTENT.md) separates geometric work from ordinary allocation improvements. The [material study](MOMENT.md) tests longer trajectories and different reference draws.

## Contract

Run each World configuration through four fresh states in two opposite orders. The order of configurations reverses. The camera, translations, tint and both spherical emitters follow the original motion every time. The direct profile disables diffuse and metallic return. The transmission flag stays on to run both versions through the same interface. No packet has a transmissive material, normal map or cutout on this common path. Grey and Sponza therefore differ from the authored masked environments. The live compiler verifies that its hidden chart bank is unnecessary in methods 44–46. Earlier code still builds that bank. Count eliminating it as ordinary specialization. The earlier Town table retains a reflection switch with no eligible metal. Paired toggles were identical there.

World 0 uses ordinary opaque hardware rays. Method 36 is the previous conditioned contour sampler. Method 44 builds fresh predicates after tighter bundle exclusion. Methods 45 and 46 reuse validated expressions in expanded domains, with a cheaper first pass in 46. Suffixes denote nominal directions per light. None of these rows applies the experimental neighboring-pixel material reduction. Timing a lower ray count or a changed approximation does not establish matched quality.

Measure from the first frame update through final completion, including first draw, gaps, all GPU work and output. No readback, presentation or latency measurement in these clocks. Mean FPS covers the same eight frames. Startup through first completion overlaps the first frame. For a lifetime of L frames, add (launch_first − 4 mean_ms + 3 after_first) / L to the measured mean. This prices one launch over repeated use at the observed short-track rate. Structural assembly is already inside that startup. The separate column identifies how much of that time is compiler construction. Sampled Metal allocation and process RSS can overlap. Eight completions are insufficient to characterize sustained tails.

Reuse the same-machine Godot 4.7.2 Forward+ Fast point-light and Blender 4.5.2 Cycles MetalRT rows from the external screen. Godot drains frames with different lighting. Cycles includes synchronization and returns a linear film. It also samples camera coverage, chooses lamps differently and uses a different material implementation. Neither clock isolates the price of the same visibility kernel. Keep matched hardware and reference comparisons separate from those application rates.

## Complete comparison

Keep tight fresh construction as the comparison to beat. Maintaining broader expressions did not establish a reliable advantage. Even the best current 46 improvement over hardware here falls short of 3×. Some faster routes change local support. Keep the experimental methods opt-in.

The [compact table](external_current.csv) contains both order means, pooled frame percentiles, service, host update, allocation, startup, assembly and paired image differences. All power endpoints were AC. Tables give mean ms (completed FPS). Ratios above one favor current 46. Compare 0, 36 and 46 within the live sweeps. Frozen 46 is historical context from a different session. The timing shift across sessions includes drift even for unchanged controls.

| Scene and count | Hardware 0 | Previous 36 | Current 46 | Frozen 46 | 0 / 46 | 36 / 46 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Grey 16 | 50.29 (19.89) | 40.98 (24.40) | 40.34 (24.79) | 41.02 (24.38) | 1.25× | 1.02× |
| Grey 64 | 217.06 (4.61) | 118.87 (8.41) | 123.30 (8.11) | 109.89 (9.10) | 1.76× | 0.96× |
| Town 16 | 43.90 (22.78) | 38.54 (25.95) | 38.26 (26.14) | 38.91 (25.70) | 1.15× | 1.01× |
| Town 64 | 178.36 (5.61) | 128.54 (7.78) | 126.61 (7.90) | 121.50 (8.23) | 1.41× | 1.02× |
| Kitchen 16 | 62.62 (15.97) | 55.49 (18.02) | 56.49 (17.70) | 56.52 (17.69) | 1.11× | 0.98× |
| Kitchen 64 | 273.19 (3.66) | 191.87 (5.21) | 209.88 (4.76) | 197.28 (5.07) | 1.30× | 0.91× |
| Sponza 16 | 62.98 (15.88) | 73.36 (13.63) | 72.64 (13.77) | 74.31 (13.46) | 0.87× | 1.01× |
| Sponza 64 | 263.50 (3.79) | 220.18 (4.54) | 255.03 (3.92) | 231.06 (4.33) | 1.03× | 0.86× |

| Scene at 16 | Fresh 44 | Persistent 45 | Godot point | Cycles 8 | 44 / 46 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Grey | 41.87 (23.88) | 41.13 (24.31) | 9.43 (106.08) | 832.47 (1.20) | 1.04× |
| Town | 37.35 (26.77) | 38.56 (25.93) | 8.31 (120.35) | 703.14 (1.42) | 0.98× |
| Kitchen | 55.31 (18.08) | 57.34 (17.44) | 10.23 (97.78) | 960.02 (1.04) | 0.98× |
| Sponza | 70.76 (14.13) | 73.96 (13.52) | 9.18 (108.99) | 1414.66 (0.71) | 0.97× |

At 16, tight fresh 44 is faster than 46 except in Grey. The entire observed range is small against order variation and first-use costs. The [paired allocation control](MOMENT.md#direct-persistence-comparison) removes most of 46's apparent advantage over 36 in the longer Town and Kitchen tracks simply by charging both banks. Holding support fixed and proving a history gain remain separate tests. At 64, earlier 36 beats 46 except in Town. Sponza favors ordinary hardware at 16 and earlier 36 at 64 on time alone, with the latter failing even broad on the corresponding physical screen. Do not choose either compiler by nominal count alone.

Godot finishes 4.3–7.9× faster than live 46/16 under point lighting. It misses every early finite tier. Cycles 8 takes 17.0–20.6× as long, with different sampling, completion and quality. Most of that separation is already present on ordinary World hardware. The external ratio does not measure the value of mathematical compilation.

## Assembly and working set

The short-life estimate charges the pre-frame startup once using the formula above. The last columns extend that assumption to 3,600 frames. No long sequence was measured here.

| Scene and count | 0 at 64 frames | 36 at 64 | 46 at 64 | 0 / 46 at 3600 | 36 / 46 at 3600 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Grey 16 | 51.60 (19.38) | 46.82 (21.36) | 49.31 (20.28) | 1.24× | 1.01× |
| Grey 64 | 218.39 (4.58) | 124.55 (8.03) | 154.63 (6.47) | 1.75× | 0.96× |
| Town 16 | 44.95 (22.25) | 40.42 (24.74) | 40.10 (24.94) | 1.15× | 1.01× |
| Town 64 | 179.32 (5.58) | 130.42 (7.67) | 128.49 (7.78) | 1.41× | 1.02× |
| Kitchen 16 | 65.27 (15.32) | 102.06 (9.80) | 103.19 (9.69) | 1.09× | 0.98× |
| Kitchen 64 | 275.81 (3.63) | 238.74 (4.19) | 256.84 (3.89) | 1.30× | 0.91× |
| Sponza 16 | 66.52 (15.03) | 83.53 (11.97) | 82.86 (12.07) | 0.87× | 1.01× |
| Sponza 64 | 266.77 (3.75) | 230.26 (4.34) | 265.27 (3.77) | 1.03× | 0.86× |

Grey 46/64 startup through first completion averages 2.14 s despite only .28 s of assembly. Keep that observed first-use penalty with cache effects unresolved. In Kitchen 46/16 spends 2.81 s in structural assembly and reaches 593 MB of sampled Metal allocation. The 64-frame comparison there reverses once startup is included. Check both full and amortized costs on actual edit lifetimes.

Fresh 44/16 under the same 64-frame charge costs 51.01 (19.60), 39.21 (25.50), 101.86 (9.82) and 81.02 (12.34) in Grey, Town, Kitchen and Sponza. The measured choice between 44 and 46 stays the same at both lifetimes. Method 46 adds about 31–33 MB of sampled device allocation over 44 here. No 44/64 sweep was made.

## Accuracy

The live runner compares the first two complete display images for hardware, 36 and 46 at both counts against a newly restored frozen build. Each field prefixed `delta_` measures the difference between these renders. It is **not** an error against physical truth. Spatial and signed-change RMS, worst disjoint tile RMS and peak differences bound the change in the corresponding error norm against any fixed reference by the triangle inequality. This applies only to those two actual draws. No archived images are required or retained. Earlier scores remain contextual where repeated launches or numerical drift could change an older store. Blank deltas mean the pair was never captured. Methods 44 and 45 receive clocks only in this screen.

All 24 paired two-image comparisons ran. Both stored images agreed in 22 pairs. Sponza 46 differed at seven pixel-frames at 16 and four at 64, by at most one display code. Its comparison crop still agreed. This isolates the size of observed build changes on the common input. It does not bound differences between estimators.

For interpretation, the independent direct Cycles reference from the [frozen comparison](EXTERNAL_RAY.md) gives the following spatial / motion RMS in display codes. Split is the half-difference RMS between reference draws.

| Scene | World 46/16 | Cycles 8 | Godot | Reference split | Peak crop error of 46 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Grey | 7.47 / 9.45 | 4.90 / 5.93 | 15.32 / 16.32 | 1.90 / 2.42 | 147 |
| Town | 6.58 / 8.45 | 4.97 / 4.23 | 14.33 / 9.44 | 1.88 / 1.79 | 148 |
| Kitchen | 14.65 / 15.37 | 22.48 / 20.02 | 49.88 / 32.67 | 8.95 / 8.37 | 129 |
| Sponza | 4.29 / 5.33 | 4.74 / 5.10 | 11.47 / 12.92 | 1.96 / 2.23 | 73 |

Cycles 8 reaches strict in Grey and Sponza. In Town it wins full-image errors but loses on the crop against 46/16. Kitchen 46 beats Cycles 8 on the two listed errors, with substantial reference uncertainty and local failures. Cycles 32 reaches broad there at 3,043.11 ms (0.33 FPS), with lower motion error than 46/64. Sponza 46/64 misses broad on worst spatial tile. Keep those decisions on the original comparison. They do not certify equivalence of a new draw.

The [direct companions](MOMENT.md#direct-persistence-comparison) do test current 44–46 at 16 in Town and Kitchen against separate physical draws, explicitly suppressing both return features. Their small score differences do not resolve the common misses. Repeat with converged coverage, local motion, full materials, eligible secondary work and competitive adaptive and temporal hardware before deciding transfer. There is no independent real-time finite-ray implementation at matching quality in this screen.

## Routing and actual hidden consumers

Separate untimed [checks](check_persistent.py) ran on both public Town and Kitchen packets in the staged source. The default and explicit point hard-ray stores agreed at pose zero. At four sphere sites, method 46 skipped secondary construction when diffuse, reflection and transmission were disabled. Leaving glass enabled but ineligible changed neither routing nor store. A modified positive transmission factor kept the secondary bank enabled until explicitly disabled. Each packet rejected six incompatible profiles including cutouts. These are eligibility tests only.

Legacy bypass left reflection eligible in Kitchen and changed 106,451 pixels, peak 253. Town stayed identical. Enabling just four diffuse donor samples kept physical lookup active on both packets. Pose-zero repeated and instrumented stores agreed in these tests. Suppressing only physical lookup changed 20 Town pixels by one code and 288,521 Kitchen pixels by up to 195. At Kitchen (2670,396), lookup supplied 195/157/92 and disabling it gave black. Different angular integration and limited fallback sampling can change the estimate. Neither result has independent truth here. Preserve earlier repeatability failures on their own profiles.

The diagnostic counted actual secondary lighting calls across poses 0 and 1. The eye-blocked class passed the geometric screen projection but had an opaque blocker toward the camera. Outside failed projection. The other projected class and all camera calls are excluded below. The nominal column counts eligible ordinary sample segments in these invocations. The checked column counts nominal decisions supplied without uncertain support, replayed against hardware. Traced counts the production shadow queries inside the instrumented evaluator including mapped corrections, excluding diagnostic probes. It need not equal nominal minus checked.

| Scene and secondary class | Addressed calls | Nominal segments | Checked | Traced |
| --- | ---: | ---: | ---: | ---: |
| Town eye-blocked | 1,044,821 | 7,068,977 | 48 | 7,068,929 |
| Town outside | 1,757,010 | 14,072,806 | 37,936 | 14,034,558 |
| Kitchen eye-blocked | 8,398,984 | 51,117,803 | 8,876,635 | 42,457,373 |
| Kitchen outside | 80,279,797 | 326,527,681 | 198,775,828 | 127,460,271 |

No checked nominal binary disagreement survived in the four buckets. The uncertainty test flagged 10 Town and 862 Kitchen nominal decisions across all readers, including one Kitchen disagreement. A nominal check cannot verify the distinct transformed draws or moment integrals. Kitchen reaches many real offscreen calls while Town barely reduces this work. Require full onward physical and temporal checks including that bright Kitchen difference. Godot point and direct Cycles above provide no matched diffuse-return control.

## Reproduce

For the local public subset, run `python3 -B world/strategy/check_signed.py list --domain town`. Preserve paths and the three relative SDK links. Both native routing tests used this subset. The 208-file stage also passed imports, adapter generation, the material frontier sensitivity review, packed comparison and source restoration. This checks local dependencies. The live sweeps used the working checkout and an existing public Sponza conversion. A clean independent download, installation and end-to-end reproduction on another machine remain open. Check [provenance](../../sdk/PROVENANCE.md) before redistribution.

Follow the [external setup and adaptation details](EXTERNAL_RAY.md#reproduction). From checkout root, run `python3 -B world/strategy/external_current.py /path/to/new.csv --previous` on an idle ray-capable Mac. The flag restores this report’s source in scratch. Omit it only to reprice current code. The wrapper runs `external_ray.py SCENE --action current` for first, town, second and sponza in sequence. It checks packet fingerprints, restored source, power endpoints and expected rows, then writes only aggregates. An optional `--sponza-packet` accepts the existing pinned conversion. Otherwise the last scene downloads public upstream inputs on demand. CPU reference generation, Godot and prior Cycles controls are reproduced separately by the external screen. Exact restoration deliberately stops on source drift. Preserve previous configuration identifiers when repricing a later build.
