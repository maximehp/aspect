# Repeat World comparisons

**[Emitter calibration](../strategy/SPHERE_LIGHTS.md) applies throughout this benchmark and its roster.** Historical Blender 4.5.2 finite point defaults produced receiver-facing disks. Read affected scores, screenshots, thresholds and prices as disk comparisons. Reopen any interpretation requiring spheres. Preserve zero-radius comparisons and independent near-sphere geometry checks. Explicitly record executed light shape, normalization, sampling measure and endpoint behavior before qualifying new rows. Recheck local failures, motion, matched cost and all affected references. Changing shape does not erase a recorded failure.

For the two-scene moving aperture comparison, use the [public reconstruction commands](../strategy/README.md#moving-apertures), [predeclared protocol](../strategy/DOMAIN_PROTOCOL.md) and [complete scores](../strategy/DOMAIN_FRONTIER.md). Keep later thresholds and diagnostics separate.

Start with the [hard-ray controls](../strategy/RAYS.md). The [combined review](../strategy/RAY_REVIEW.md) records current selectors, checks and limitations. With no mode list, `run.py` compares `default` (production hard rays), `ordered-hard` (exhaustive ordered hardware contact on supported triangle inputs) and `mapped-o1`. Named hard trials check reported coverage selection, point visibility, nearest and indirect policy and zero submitted map work, including capture runs. These checks identify the route. They cannot prove segment correctness. Use the [sampled receiver control](../strategy/RAY_PHYSICAL.md) and [finite emitters](../strategy/FINITE.md) separately. The historical mode named `hard` selects an older diagnostic. Use `mapped-o1` for conventional maps and retain earlier experiments under their documented optics. The routine AC lookup can provide historical context on matching inputs and hardware. For attribution, use paired native hardware rays with the same opacity, first-contact order, receiver transport, source geometry, updates and camera schedule. Compare the fastest verified equivalent implementation including fallback and preparation. Measure Godot separately and assess both against the same independent physical reference.

Select an external workload that exercises the [operation under test](../ADVANTAGES.md). Use World to isolate the contribution and [live gameplay](../adapters/games/README.md) to measure integration. Standalone measurements may use the two externally authored interiors with the documented changes. Internal triangle environments are retired, including the generated trail. Keep small synthetic tests to isolated correctness. Historical methods describe old results only.

[Ordered contact and sampled budgets](../compiler/ORDERED.md) · [Weighted transfer](../compiler/WEIGHTED_RESULTS.md) · [Foundry geometry and traversal](../compiler/gallery/FOUNDRY.md)

[Adaptive compilation sweep, current controls and reproduction](../compiler/RESULTS.md) · [Automated comparison](compiler.py)

[Geometry competitors, instancing checks and split costs](GEOMETRY.md)

[Godot measurements](../../benchmarks/aspect-world/third-party/RESULTS.md) · [Comparison protocol](#comparison-protocol)

Use a Metal Mac with Xcode command-line tools, Python 3.11+, NumPy and Pillow. From the checkout root run

```sh
python3 world/benchmark/test_routine.py
python3 world/benchmark/test.py
python3 world/benchmark/routine.py check
python3 world/benchmark/routine.py check --world second --mode return --mode detail
python3 world/benchmark/routine.py time --world first
python3 world/benchmark/routine.py time --world second
python3 world/benchmark/routine.py full
```

Each routine builds current source in temporary storage. Results go to stdout. Success, errors, Ctrl-C, TERM and HUP release scratch. A crash or forced kill can interrupt cleanup.

* **Check** compares native decoded RGB from a moving sequence and separate fresh processes for poses 0/1 and, indoors, 31/32. Any mismatch fails. The default fixture and jump variant are generated offline. Repeat to investigate intermittent differences. This tests replay consistency only.
* **Time** measures 64 changing native completions without capture. Review first use, maximum and count above 25/6 ms alongside the mean. Keep the device quiet. Window delivery is separate.
* **Full** runs only the two external interiors and also needs Blender with Cycles Metal (tested importer for 4.5.2 LTS, set BLENDER for a custom path). Allow substantial time and temporary space. It regenerates paired 16-sample references with seeds 2031 and 2032, compares settings in both timing orders and prints spatial and temporal RGB errors. Compare both draws and the planar tangent convention sensitivity. Half-difference estimates noise. Shared bias and path truncation remain.

For longer runs build with `world/engine/build.sh`, then use the scratch wrapper. Supply absolute inputs and relative outputs. It runs in a new temporary directory and deletes that directory on exit.

```sh
python3 world/benchmark/scratch.py python3 "$PWD/world/measure_default.py"
python3 world/benchmark/scratch.py python3 "$PWD/world/measure_default.py" --window
python3 world/benchmark/scratch.py python3 "$PWD/world/check_window.py"
```

Run `python3 world/budget.py` for live logical bytes, or add `--additional N` before retaining N bytes. It fails above 2,000,000,000 bytes or on an unreadable count. It counts regular checkout files once per inode, including source and docs, without following links. [Explicit exclusions](../budget.py) cover active inputs, private custody, Git, IDE metadata and installed dependencies. Keep research outside input directories. External storage and transient scratch are outside this checkout count.

## Comparison protocol

**Joint objective.** Demonstrate a reproducible 3–5× computational advantage **and higher visual accuracy** on most independently authored environments. Count the fraction reaching at least 3× and separately at least 5×. A majority means more than half. Faster than 5× qualifies. Native 4K remains the standard workload. The former 25/6 ms deadline has no acceptance role. Legacy fields such as `late`, `misses` and fixed-time quality curves remain useful diagnostics.

1. Freeze a representative roster, target hardware, common configuration policy, workload mix and expected lifetimes before testing. Count each independent environment once. Variants, frames, motion sequences, repeated views and related ports cannot inflate coverage. Keep missing, unsupported, failed and ambiguous cases in the denominator. Internal continuous scenes can test mechanisms but cannot qualify. Report development and independent holdout results separately. The current development roster is small and selected and cannot establish generality.
2. Select the strongest relevant conventional alternatives. Include tuned native techniques in the same host and established external engines where applicable. Sweep competitive settings and compare frontiers. Identify the strongest comparable control and justify exclusions before scoring. An intentionally slow reference or a cheaper image with missing optics cannot establish a joint win. Report matched-quality speed and matched-cost accuracy separately too.
3. On the same Aspect configuration require a reproducible complete cost ratio (conventional elapsed time divided by Aspect elapsed time for equal work) and better visual accuracy than the control. Compare on identical hardware, native resolution, assets, animation and delivery boundary. Charge structural setup over the stated lifetime, updates, integration and fallback. Report steady state, startup, memory, latency, tails, thermal conditions and sensitivity to rebuilds. Do not combine speed and quality from different settings or count a subsystem gain as a frame gain.
4. Support higher accuracy with independent physical comparisons including motion, local defects and normal viewing. Show reference uncertainty, repeated timing spread, translation and feature differences. Predeclare how conflicting measures are resolved. Leave the joint result unverified if the gain is within uncertainty, replay fails or critical regressions remain unexplained. Reproduce externally before claiming transferability.

Under that [calibration rule](../strategy/SPHERE_LIGHTS.md), the [current public development roster](roster.csv) has **zero demonstrated joint wins in five environments**. This records missing proof and measured shortcomings. It is not a pooled benchmark of one release. Replace each status with reviewed evidence as coverage improves. Run `python3 world/benchmark/coverage_score.py` to count the rows, or supply a separately frozen CSV. Use `verified` only after reviewing the requirements above, with a conservatively supported speed ratio at higher accuracy. Other statuses receive no credit. The counter trusts review and cannot judge images or roster completeness. Keep evidence in the linked compact reports.

[Blender Classroom](../strategy/STRESS.md) is a development stress screen outside this frozen roster. It lacks paired complete rendering. Include it or document its disposition when freezing the next broader roster. A failed screen stays visible and cannot silently leave a roster after selection.

[Khronos Sponza](../strategy/RESIDUAL.md) and [Glass Vase with Flowers](../strategy/RAYS.md) entered public development after the freeze. Report both Godot timing wins alongside the five rows. Optical differences include opaque Vase in Godot. Each adapted environment counts once across all views and variants. Include each or explain its disposition at the next freeze. All three exposed additions are development inputs.

### Equivalent accuracy

Separately measure advantage at equivalent **physical and perceptual** accuracy along the entire performance–quality frontier. A simultaneous win at one setting leaves this requirement open. Follow the same native complete cost, lifetime, feature, uncertainty and roster safeguards above. Use the [discrete comparison and worked example](../strategy/FRONTIER.md) per environment, hardware, motion and lifetime. Count shared, missing and unresolved tiers explicitly.

1. Freeze workloads, comparable features, evaluation regions, cost tiers and physical **and** perceptual equivalence margins before confirmation. Tune both sides on separate inputs. Sweep each from the cheapest complete configuration through high sample counts and converged appearance where achievable. Include the strongest hybrid, temporal and traced competition available. Sample more densely around reversals and missing overlap. Keep substitutions, disabled effects and unmatched clocks in separate diagnostics.
2. Use independent linear radiance references. Increase path depth, samples, resolution of pixel integration and independent replicates until bias sensitivity and uncertainty fit the margins. Include absolute and relative errors across brightness ranges, direct and indirect components, leakage, boundaries, transmission, highlights and reflection regions. Retain adverse local tails. Compare signed changes and moving features through smooth motion, unpredictable edits, occlusions, resets and subsequent transport. Check replay and registration. Use identical display transforms for perceptual spatial and video metrics.
3. Run powered, blinded and randomized comparisons against the reference at native size, normal exposure and specified distance, luminance and cadence. Balance observers, order and clips. Include known degradations and duplicates. Estimate paired accuracy differences and intervals accounting for repeated observers, scenes, reference noise and multiple tiers. Require simultaneous intervals inside preregistered margins on **all** critical measures, or containment in common bands narrow enough to imply those margins. A non-significant difference or a similar mean alone leaves equivalence unverified. Report higher accuracy separately.
4. For each supported tier compare the fastest eligible measured complete paths on each side, including any cheaper control delivering better quality. Repeat in balanced order, report uncertainty after selection with independent confirmation, and separate the narrow equivalence band from the no-worse ceiling. Reverse the comparison at each common frame budget, retaining competing error vectors. Show changes of winner, losses and coverage gaps without interpolation or extrapolation. Leave ties within uncertainty unresolved. Record which tiers are qualified and which are diagnostic. The joint roster counter scores only the simultaneous objective.

### Report contents

For each report, even an interim result, give a row per scene and motion with current Aspect, previous Aspect and an external renderer (prefer Godot). Start on a new machine by establishing external coverage. Reuse verified rows while their conditions hold. Give the date, build or source identity, device, OS, power, native dimensions, scene revision, ordered poses and prefix, changing inputs, settings and substitutions. Mark historical summaries and unavailable checks explicitly. Record the blocker and next measurement in [open work](../../OPEN_WORK.md). Keep compact results and reproduction commands. Dispose of generated records and images.

* Measure the same complete fresh output at the same queue depth. For depth one use first begin to last completion divided by count, including first use and gaps. Report count, late intervals, tails and startup separately. Distinguish host, GPU, queued throughput, audits, actual presentation and input latency. Isolate timings from capture and other load. Give previous/current and external/current time ratios only on compatible clocks. Above one favors current Aspect. Label different settings, overhead and missing parity.
* Compare separate native captures with the same history against common independent draws. State conversion, sampling, display transform, seeds, spatial RGB RMS and signed frame-change RMS, seed disagreement and adverse regions. Check smooth and jump motion separately. Inspect normal exposure and amplified errors. Keep replay failures visible and withhold affected joins. A changed adapter or regenerated draws need a fresh common comparison or demonstrated equivalence.
* Compare quality at stated cost and cost at matched quality only where measured. List missing counterparts and reasons beside the result. Link the reusable table for configuration. A link alone cannot replace the comparison. Apply this to diagnostics and non-World work too.
* Give mean ms and completed FPS together for each player and configuration. Compute FPS as 1,000 divided by the unrounded mean interval in ms, including gaps. Averaging instantaneous FPS biases the estimate. Never convert isolated stage times into delivered FPS. Preserve the previous default and faster verified options separately. Identify changes in the optical model and quality uncertainty before attributing speedups.

### Attributing an SDK advantage

Track a component at its own accuracy and feature contract across callers and hardware. A transferable gain can be substantial even when the frame gain is small. The [roster](roster.csv) scores only combined application results. It places no floor on a component's share or speedup. Keep setup, edits, fallback, resource ownership, synchronization and buyer integration costs in the component comparison. Classify unsuccessful claims under the [four scoped outcomes](../../AGENTS.md#scope-every-rejection).

Measure a competent conventional substitute in the same renderer with the same native resources. Swap one operation, then combine promising changes to expose interactions. Keep driver, compiler flags, resource formats, filtering and scheduling fixed or isolate each change separately. Count eligible work, rejected cases, fallback, preparation and live bytes alongside elapsed times. Report where total cost crosses over as geometry, lights, motion or overlap change. Repeat in a host adapter to expose translation, transfers and waits. Avoid summing overlapping timings. The external renderer remains the application comparison. A difference between applications alone cannot identify an algorithmic cause.

### Routine comparisons

`time` follows the launcher preset and prints previous automatic, faster option and Godot Fast context. `full` adds ratios for eligible first-order means. [The lookup](comparison.py) reads the [reusable rows](BASELINES.md) and checks eligible flags, the serial clock, AC endpoints, device and OS, count and full packet manifest. Other modes need a separate comparison. The lookup checks the historical Godot version label and local player digest. It does not run Godot or verify an installed binary. If the runner, clock, conversion or hardware changes, recheck applicability and replace affected rows before reuse. Store parity and current fidelity need separate evidence.

For matched specialization and map comparisons run the following from the checkout root using the externally authored interiors. The scratch wrapper removes the build and per-frame data. Each mode uses the same current executable and its own process. `accelerated` reproduces the former layered settings. `specialized` adds material specialization, `restart` and `query` use specialized camera and alternative point maps, and `default` follows the launcher. The printed comparison uses historical builds. Read the engine's selected route on the corresponding launch if the policy changes.

```sh
B="$PWD/world/benchmark"
P="$PWD/benchmarks/aspect-world/assets"
for w in first second; do
  python3 "$B/scratch.py" python3 "$B/common.py" "$P/$w" . clock "$w" packet 64 accelerated specialized default
  python3 "$B/scratch.py" python3 "$B/common.py" "$P/$w" . clock "$w" jumps 128 default
done
python3 "$B/scratch.py" python3 "$B/common.py" "$P/second" . replay packet query
```

For a fresh common comparison, work inside one [scratch wrapper](scratch.py) invocation. Set B to this directory and S to the packet directory. Prepare one native capture directory per player using the exact same frames.json, rendering through 32 and saving 0, 1, 31 and 32 as six-digit display PNGs. Supply the packet in its original indoor location for the historical conversion. Use 16 samples indoors. Run within the same disposable directory as the captures.

```sh
python3 "$B/common.py" "$S" . draw --spp 16
mkdir crops
python3 "$B/common.py" "$S" . score previous current godot --panels crops
```

Draw verifies native linear planes against the transient Cycles manifest and pools radiance before display conversion. Score checks the cache and scene, reports both draws, half disagreement, worst disjoint 120-pixel squares and their noise. Verify player settings, prefixes and store identity separately. Panels show each endpoint beside the reference and amplified error, then signed changes and their residual. Delete scratch even on failure.

## Adaptive scene compiler

Both the geometry and optical sweeps in this section reproduce historical mapped studies. In these scripts `legacy` selects the former automatic mapped baseline. Older output names such as `default_over_ms`, `tile_vs_default` and references below to differences from default all use that baseline. Keep these ratios separate from [current ray comparisons](../strategy/RAYS.md).

Run the [precision × search sweep](compiler.py) from the checkout root. See [measurements and caveats](../compiler/RESULTS.md). Use Blender 4.5 with Metal and the official Godot 4.7.2 macOS executable. Set `BLENDER` if it is outside Applications. Keep the desktop available and GPU idle before starting. Allow several GB of disposable working space.

```sh
export GODOT="$HOME/Library/Caches/Aspect/Godot-4.7.2/Godot.app/Contents/MacOS/Godot"
python3 -B world/benchmark/compiler.py
```

The default Cartesian product uses `--efforts 1 2 --errors 0 .0005 .005` in packet distance units. Use `--rooms first second` or one of them. The included controls are unmodified layered shadows, ray maps and grouping alone. Four processes per point alternate forward and reverse order. `--repeats` accepts even counts. Each process renders the same changing 64-frame prefix. The script checks inputs, compiler bounds, source identity and native output. It reports JSON aggregates to stdout. Align cost and error by room and mode. Read full interval tails and separate warm GPU splits. The payoff model divides extra construction by mean warm savings, reports paired wins and returns null when warm savings are nonpositive. It excludes other startup changes. It never chooses the renderer.

The historical lookup reuses eligible Godot timings. Verify the unchanged adapter, official binary, driver, source scene and settings before interpreting a ratio. Missing eligibility requires a new external clock. The sweep regenerates captures to compare exactly the same motion and reference draws, including local adverse tiles. Reference noise, common translation error, replay differences and incompatible optics limit comparisons. The optional `--plate new.png` exports one inspection plate with enlarged native crops selected by largest RGB RMS tile change against default among compiler settings. The last column is compiled minus default, scaled by four and centered at 128. `--panels new-directory` exports per-pair diagnostics. Remove exports when finished. All ordinary scratch is disposable.

Add `--lifetimes 64 1000 --limit 0 --max-code 0` for a retrospective choice among default, grouping and compiler cells. Each candidate must satisfy the realized geometry limit, match its own two replayed endpoints and stay within the peak display-code limit against default for every sampled image and signed change. This screen can miss other poses and lighting errors shared with default. It ranks mean internal process start through first completion plus the remaining count times mean warm cost. Camera, mesh and material preparation outside the player are excluded. Treat differences within timing variation as unresolved. This diagnostic cannot select settings safely for a new scene on its own.

## Optical operations

For an empirical omission check run `python3 -B world/benchmark/ordered.py check`. This uses ordered visibility in both arms, checks all 64 poses twice in fresh processes and tests independent cold and jump replay. An unstable pair fails the check. See [equal-depth ownership](../compiler/ORDERED.md) for interpretation and cost. No empirical check proves a global bound.

For ordinary speed and the historical unordered replay diagnostic, use the same prerequisites and Godot path as the geometry sweep above. Run

```sh
python3 -B world/benchmark/compiler.py --optical --check-sequence \
  --lifetimes 240 14400 144000 --limit 4 --max-code 4
```

[Optical measurements](../compiler/OPTICAL_RESULTS.md) give settings, exclusions and remaining checks. The unchanged automatic camera already specializes materials. Compare it with the generic shader, prebound material laws (O1), additional optical identities (O2), and optional bounded omissions (O2 with positive display budgets, default 1 and 4 codes). Geometry alone and both combinations with O1 or O2 use zero displacement. Change `--errors` to customize positive optical budgets. Both zero controls remain. Operation counts use a separate instrumented traversal. Atomics can alter execution, including early depth rejection. Do not use that clock for performance.

The optional **legacy diagnostic** sequence check captures every pose and tests each channel and adjacent change against O2 at zero. A budget e tests ceil(e) and ceil(2e) codes respectively. Other routes are checked for equality only. It also compares O1 to default and repeats the prefix to frame 62 to screen for instability. This compares displayed samples, independently of the four-pose physical score. The retrospective lifetime filter above still uses the four physical poses and excludes geometry combinations. In optical mode `--limit` caps the requested omission budget. `--max-code` also caps sampled deviations from World default, including signed changes. Neither filter establishes physical or perceptual equivalence. Inspect sequence results separately before selecting a route.

Payback includes both the isolated compiler counter and a separate model charging observed internal launch through first output. The latter extrapolates the remaining warm rates over 240, 14,400 and 144,000 frames (illustrative lifetimes). It assumes one load, continued validity, no recompilation and similar view mix. Driver caches can change launch costs. Repeat on the intended host before reuse.
