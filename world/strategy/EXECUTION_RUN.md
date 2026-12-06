# Running the World execution comparisons

Use the [public packet setup](SURVIVOR_RUN.md), Python dependencies and Blender 4.5.2 from the existing study. Run from `world/strategy` on a Metal ray-capable Mac. Sponza can be imported once with the public recipe and supplied as `--packet PATH` after `sponza`. No old measurements or private assets are inputs. The runner compiles local variants in managed scratch. Use fresh destination files, run clocks exclusively on one power source, and remove generated outputs. [Protocol](EXECUTION_PROTOCOL.md) and [results](EXECUTION.md) define the limits.

```sh
# In a fresh temporary shell, keep the allocated path fixed for cleanup.
out=$(mktemp -d "${TMPDIR:-/tmp}/aspect-execution.XXXXXXXX") || exit 1
readonly out
clean_execution() {
  python3 -c 'import pathlib,shutil,sys
p=pathlib.Path(sys.argv[1])
if p.name.startswith("aspect-execution.") and p.is_dir() and not p.is_symlink(): shutil.rmtree(p)' "$out"
}
trap clean_execution EXIT
clang++ -std=c++17 -O2 -fobjc-arc -framework Foundation -framework Metal execution_device.mm -o "$out/device"
"$out/device"

# Render the first four dynamic Kitchen poses in one native launch.
# L256 (default) uses one 240-row workspace. Select --mode X256 to
# use a full plane, or --mode _256 for original fragment strict.
python3 -B execution_sequence.py second "$out/sequence"
open "$out/sequence/000001.png"

# One actual 4K image. Replay all preceding dynamic edits before saving pose 6.
python3 -B execution.py second --modes L256 --still 6 --plate "$out/view.png"
open "$out/view.png"

# Paired completion clocks. Each command also runs reverse order.
python3 -B execution.py second --frames 4 --modes 'O256 o256 _256 X256 Q256 w256 S256 u256 G256 v256 J256 F256 H256 g256 d256 z256' --table "$out/second.csv"
python3 -B execution.py town --frames 4 --modes 'O256 o256 _256 X256 w256 u256 v256 2256 4256' --table "$out/town.csv"

# Untimed output and independent sign comparisons
python3 -B execution_check.py second --groups '_256 X256 J256 W256 h256 t256' 'O256 o256' 'S256 u256' 'G256 v256' --table "$out/pair.csv"
python3 -B execution_witness.py second --table "$out/peak.csv"
PAYABLE_CHECK_DARK=1 python3 -B execution.py second --audit X256 --table "$out/delivery.csv"
python3 -B execution_witness.py second --actual --table "$out/edge.csv"
python3 -B execution_check.py second --lanes --groups _256 --table "$out/lanes.csv"
EXEC_LIGHT=1 python3 -B execution_check.py second --lanes --groups _256 --table "$out/issue.csv"
python3 -B execution.py images second --modes 'O256 o256 X256 w256 u256 v256 9256 X8 S8 u8 X64 o64 u64 v64 R1024 X1024 u1024 v1024' --table "$out/images.csv" --focus 1245 354 --show 'O256 X256 u256 v256' --plate "$out/crop.png"
```

## Local mode names

Only these scripts use the following names. The first character chooses a lowering. The rest gives nominal finite-source sites per eligible point and light. For example `2256` means mode 2 with 256 sites. Compares opaque direct spherical packets only. Leave all other optical settings at runner defaults. No live, reflected, indirect, transmissive, layered or general authoring support is added to these experimental variants.

|Fragment|Detached|Work|
|---|---|---|
|S|u|Dense conventional spiral, binary native hardware queries|
|G|v|Conventional adaptive, same earlier adaptive pilot and fallback|
|q|9|Conventional one of four locally grouped sites, changed sample law|
|O|o|Earlier six learned contacts and original contour compiler, full positive response|
|Q|w|Shared 62-record support with actual per-positive response|
|_ up to 256, R above|X|Same shared geometry and empirical six-term positive fit with exact fallback. At high width use the earlier 64-site pages|
|h|z|Run the four-plane classifier on complete face lists too|
|H| |Explicitly return from helper lanes after interpolating the input footprint|
|n|a|Visibility-only diagnostic. Output the population of all final positive bits with original lamp scaling|

Other detached variants:

* g stores 76 bytes per covered pixel, omitting reconstructible view, output alpha and redundant map choice. L and P reuse this storage over 240 or 720 rows, resubmitting all draws under a scissor. They retain full depth, native ownership and the complete history until the last row. d changes 8 × 8 groups to 32 × 1.
* J writes all eight 32-bit positive words per active light and reads them in a separate pricing dispatch. W assigns an entire SIMD group to a receiving pixel. Queries inside each word issue together. Only ordered winning contacts update future words, including publication. N runs ordinary S with a whole SIMD group and parallel summation.
* F sends residuals with no remaining directional predicate to indirect dispatch. Each job holds two eight-word sets and the pixel/light key. Sparse and dense jobs grow inward from opposite ends, partitioned at 128 unresolved sites. One slot per possible input bounds storage. Other requests finish inline. The display pass reads linear per-light outputs.
* 5 shades the same detached records on one full-screen triangle. i emits population diagnostics after the initial support proof. j reads all material fields, combines them into an observable colour and displays it. Neither i nor j updates useful contacts. Compare their first state separately.
* 2 adds connected outline compilation to z. A retained outline beyond the cheap truth representation triggers ordinary unresolved work. 4 adds a one-sided exclusion to X. For a near receiver plane, the minimum outward displacement at the trimmed start is at least 0.0002 times the minimum outward directional numerator over the full sphere divided by the maximum segment length. Reject only if this puts every start outside the plane reserve and the rays continue outward. This keeps the prior empirical floating-point reserve. It needs independent validation.

All deferred versions retain existing coverage, sampled texture gradients, point coordinates, geometry normal, material normal and direct terms. The first pass writes once at the depth-selected owner. Read the original owner mask to preserve background. Rebind history by the original native pixel, tile, quadrant and light. Only aggregate current verified hit proposals affect later frames. Skinning, cuts, transparent ownership, MSAA, cutouts, additional lights beyond two, non-spherical lights and live composition are outside these tests. Keep the original renderer available.

Use `execution_check.py --stages` with explicit groups to force waits for phase attribution. Use `--lanes` only with the instrumented scalar variants above. `execution.py --stages` is the earlier three-boundary reader and would omit extra waits in detached paths. `execution.py --audit` supports the original strict and direct scalar detached strict paths. Compare the instrumented and actual images. Diagnostic builds change shader generation. Each source transformation asserts its required anchors. Missing or changed inputs require a fresh review.

## Additional controls

Use these alongside the commands above. The baseline AC repeat used the original `payable.py` with Kitchen, `--frames 4 --modes 'O256 Q256 _256 S256 G256' --stages 'O256 Q256 _256'` and a fresh table. Stage clocks in those earlier controls use the original trajectory length. On Sponza add `--packet PATH` everywhere if using a local public import.

```sh
python3 -B execution_check.py second --groups '_256 F256 g256 L256 5256' 'S256 N256' --table "$out/variants.csv"
python3 -B execution.py sponza --frames 4 --modes 'O256 o256 _256 X256 Q256 w256 u256 v256 9256' --table "$out/sponza.csv"
python3 -B execution.py second --frames 4 --modes 'X256 5256 L256 P256 a256 i256 j256 n256 9256' --table "$out/cost.csv"
# Separate n and N on case-insensitive file systems.
python3 -B execution.py second --frames 4 --modes N256 --table "$out/dense_wave.csv"
python3 -B execution_check.py second --groups 'X256 J256 F256 a256 i256 5256' --stages --table "$out/stages.csv"
python3 -B execution_check.py second --groups j256 --stages --table "$out/stages.csv"
python3 -B execution.py second --frames 2 --modes 'R1024 X1024 w1024 u1024 v1024' --table "$out/wide.csv"
python3 -B execution.py second --frames 4 --modes 'S8 u8 X8 O64 o64 _64 X64 u64 v64' --table "$out/low.csv"
python3 -B execution.py second --frames 2 --modes 'X256 W256' --table "$out/wave.csv"
python3 -B execution.py town --frames 4 --modes 9256 --table "$out/short.csv"
python3 -B execution.py images town --modes 'O256 o256 X256 2256 w256 u256 v256 9256' --table "$out/town-images.csv"
python3 -B execution.py images sponza --modes 'O256 o256 X256 w256 u256 v256 9256' --table "$out/sponza-images.csv"
```

When X256 is requested without _256, the image runner prepends the same-estimator original _256. The first image in each comparison group is the reference for **incremental** differences. Compare independent physical errors separately. Exit the temporary shell after inspecting results. The phase reader forces command completions around jobs, unlike normal delivery. It reports final-pass GPU time in `gpu_ms`. Add only distinct sequential intervals. Counts and resource rows have their own units. Local mode names can overlap unrelated previous trials and case matters.

For example, `python3 -B execution_summary.py execution_second.csv v256` reproduces the aligned first-pair timing, both-order comparisons and projected crossover against detached adaptive on the shipped short table. Use only tables known to contain both orders. The same flags with `--orders 1` are a debugging convenience and do not qualify. Tags starting with a lower-case letter are local names. Only the explicit empty-history flag disables reuse. An inherited “cold” directory prefix does not change the renderer.

The initial witness used a 32 KiB diagnostic allocation. Both commands now allocate 40 KiB so the optional in-loop export fits. Without `--actual` the extra block is untouched after zeroing. Keep numerical disagreements between the two forms visible. The device probe uses only public API calls. Full-event instrumentation is available for fragment strict. Both attempted compute lane probes failed in compilation. The runner rejects compute lane instrumentation. Do not retry on this toolchain. The detached sign replay is a distinct working diagnostic.

`execution_sequence.py` exports a requested short dynamic prefix from the original public packet. For Sponza use `sponza OUTPUT --packet PATH`. The filenames are original pose numbers. Within one invocation the same compiled geometry, dynamic updates and contact state are used as in clocks. Capture includes additional host work, so use the timing commands for rates. These routes do not run a window. The example temporary output is removed when its shell exits.

The image tables include same-schedule fingerprints, all measured error components and separate `.pair.csv` rows for changed schedules. The physical screen checks those fingerprints against the clocks supplied and uses the first two state costs from both orders, even in longer runs. Supply the public tables as below or substitute matching fresh paths. A pass here only screens the physical aggregate numbers.

```sh
python3 -B execution_frontier.py second execution_images.csv execution_second.csv execution_cost.csv execution_low.csv execution_wide.csv
python3 -B execution_frontier.py town execution_town_images.csv execution_town.csv execution_short.csv
python3 -B execution_frontier.py sponza execution_sponza_images.csv execution_sponza.csv

python3 -B execution_check.py second --frames 4 --seams --groups 'X256 g256 L256 P256' --table "$out/bands.csv"
python3 -B execution_check.py second --frames 1 --groups '_256 a256 i256 j256' --table "$out/ablate.csv"
python3 -B execution_check.py town --frames 4 --seams --groups 'X256 L256' --table "$out/townbands.csv"
python3 -B execution_check.py sponza --frames 4 --seams --groups 'X256 L256' --table "$out/large-bands.csv"
```

For the separate postselected Kitchen crop, use `python3 -B execution_focus.py --table "$out/focus.csv" --plate "$out/focus.png"`. This records both 240 × 240 native states around the largest early spatial disagreement between grouped conventional and previous strict. It repeats three ordinary World executions and traces new CPU reference halves. The reference row reports split error. Each half row instead compares to their displayed combined result.

The same focused command generates a `.width.csv` neighbour check. It traces one further CPU crop for the largest early X64 and X1024 changes against strict 256. The six numbers per field are RGB at state 0 followed by RGB at state 1. For all media, decode both frames. Playback intentionally slows motion for inspection. APNG thumbnails may show only the first state.

### Adapter contract

The 96-byte record holds packed float32 position, shading normal, view, geometric plane normal, diffuse colour, specular F0 and pre-light base, followed by roughness to the fourth power, output alpha and a reserved map tag. The 76-byte path removes the view and final two scalars under fixed eye and output conventions. Compute reads only when the native owner texture is nonzero. Material gathering must preserve texture derivatives, the exact owner check, camera orientation and the host’s linear colour convention. All world positions, source centres, radii and bias lengths must use the same units. See [the lowering](execution_schedule.py) and [consumer](execution_schedule.metal).

A host already producing equivalent buffers can bind them directly only after matching those semantics and ensuring producer completion. Otherwise charge a gather pass. The ordered encoder sequence and tracked Metal resources protect packed reads, previous band writes and the frame’s publication state. Explicit APIs need matching hazards and resource barriers. Keep per-view geometry, inputs and contact state alive through the final reader. Serialize reuse or provision disjoint scratch for overlapping work. Rebuild for topology changes. Route unsupported consumers to a compatible renderer. The public direct packet is the tested boundary. These study transforms are reference code, with no stable SDK ABI.

To check the other grouped extrema, run `python3 -B execution_local.py town 1207 1444 --table "$out/town-local.csv"` and `python3 -B execution_local.py sponza 2108 83 --table "$out/sponza-local.csv"`. These CPU rerenders price no performance and retain only the specified locations. They are selected after observing the images. The full-frame records keep local coordinates, previous and new RGB at both poses and the corresponding GPU reference values. Pair and band hashes are SHA-256 over concatenated native, row-major, top-origin RGB8 frames in pose order, excluding PNG metadata and alpha.

To isolate packing from banding, rerun each Town and Sponza seam command with `--groups 'g256 L256'` into another table. This changes the first operand to a full-plane record with the same 76-byte fields as the strip. The four-state checks compare final display, with a subcount of the two rows on either side of each interior 240-row boundary. They provide no guarantee for unrelated geometry, ordered visibility or longer histories.
