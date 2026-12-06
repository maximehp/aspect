# Reproduce the spatial screen

Use the [World benchmark environment](../benchmark/README.md), the Apple command-line toolchain, supported Metal hardware and Blender 4.5.2. Python 3.12.6, NumPy 2.5.5 and Pillow 13.0 were used. Work in `world/strategy` on a fresh, writable checkout. Use an empty output directory and record power, hardware and source identity. Run clocks alone. No external game, SDK installation or private input is required.

```sh
python -B spatialopt_verify.py
python -B spatialopt.py town --modes 'O64 A64 D64' --table "$out/town.csv"
python -B spatialopt.py second --stages 'O64 D64' --table "$out/cost.csv"
python -B spatialopt.py second --audit 'O64 D64 E64' --table "$out/work.csv"
python -B spatialopt.py second --images 'O64 D64 h64 E64' --show 'O64 D64 E64' \
  --plate "$out/kitchen.png" --table "$out/physical.csv"
```

For Sponza use only the public, pinned Khronos conversion. To reuse the same imported source during a session, put it in a disposable directory. In this example `$out` must resolve outside the disposable directory. Use the extra `--cross` annotation on the Sponza sign audit.

```sh
(
  d=$(mktemp -d) || exit 1
  trap 'rm -rf "$d"' EXIT
  python -B -c 'import external_ray as x,residual,sys; p=x.Path(sys.argv[1]); residual.packet(residual.fetch(p),p/"raw")' "$d" || exit 1
  python -B spatialopt.py sponza --packet "$d/raw" --audit 'O64 D64 E64' --cross --table "$out/public.csv"
)
```

Actual scene keys are `town`, `second`, `sponza`. Images and audits use states 0 and 1 unless `--audit-frames 1` selects only the first. The benchmark uses states 0–3, followed by a second pass in reverse **method** order. Each pass starts from empty history and plays motion forwards. The table gives the mean, FPS, p50/p95/p99, means by order, GPU service, CPU update, launch to first completion, Metal allocation and process RSS (decimal MB), structural domain compilation, elapsed time before first begin, power and sample count. Times are milliseconds. Source fingerprints describe the generated World tree, excluding input assets. Ordinary and generated builds use the same compiler flags. To amortize repeated development builds feed lines of these arguments, omitting the executable name, to `python -B spatialopt_batch.py`. It reuses identical native inputs in a session-scoped temporary directory. Driver caches remain system managed.

## Method keys

Suffixes count nominal directions per eligible launch, with no guarantee they are all generated. Prefix Z uses the [detached compute schedule](execution_schedule.py) on the same estimator. The detached path is a separate numerical comparison. Direct-only diagnostics use raster delivery unless marked. All changes are generated on disposable copies. [Driver](spatialopt.py), [spatial constraints](spatialopt.metal), [event specialization](spatialopt_events.py), [candidate scheduling](spatialopt_fused.py), [ring rules](spatialopt_rings.py) and [serialized stages](spatialopt_phases.py).

|Key|Geometry, support and response|
|---|---|
|G|Conventional four-pilot positive-flat adaptive hardware as in [survivor](SURVIVOR.md), changed estimator|
|S|Ordinary full hardware traversal, no optical compiler|
|O|[Prior contact compiler](SURVIVOR.md), full spiral with previous shortcuts|
|A|O plus just the fitted response on the previous whole-clear class|
|n|O plus local-margin spatial support and fits on newly visible sets, one guard conjunction|
|B|As n with separately failing guards by direction|
|C|As B plus summed predicates for overlapping unconnected edges|
|D|As C plus the whole-clear fit of A|
|F|C with explicit material on every positive|
|t, u, r|Alternate construction tries spatial discovery first and only restores the previous gather on failure. Respectively no guard or hinge, fused guards, then guards and hinges. Explicit material. One 32-direction word per lane pass.|
|y, p|As r, two words per pass. y retains explicit material, p uses fitted terms|
|h, E|Same ring centres on prior O and joint continuous sectors on D|
|q|Ring version of p|
|x, J|Changed child rule under O and A|
|I, K|Same children under D. I proves 64 parent sectors. K classifies the children separately.|

`--capacity` sets the candidate limit before fallback (32, 128 default, 512). `--tolerance` changes the relative empirical material screen on fitted routes independently (default 0.002, zero disables fitting). Neither is a global physical error contract. Hold tile size, lamp radius, state and numerical route fixed for attribution. A changed rule can alter visibility risk even at identical quota.

[Audit instrumentation](spatialopt_check.py) replays each extra sign and counts paid rays separately. `--cross` identifies representative draw provenance. `--fine` adds two Gauss orders on sampled fitted sectors. The split-stage build inserts command boundaries. Read gather and bands separately, with pack for detached delivery. Last service includes consumption and output. Never add those perturbed timings to regular completion clocks. [Images](spatialopt_image.py) regenerate the calibrated sphere references and extract aggregate native paired differences. The same sample locations recur across methods. Optional plates are derived images subject to the original asset terms. Remove scratch and optional outputs after review.

## Exact benchmark blocks

Pass the scene key, optional public packet as above and a different output table path each time. The following are complete **ordered** option strings for primary clocks. Where multiple strings appear use separate invocations. Each includes both forward and reversed method order automatically.

|Scene|Primary|Detached attribution repeat|Additional|
|---|---|---|---|
|town and sponza|`--modes 'S64 O64 A64 D64 p64 h64 E64 ZS64 ZO64 ZD64'` then `--modes 'S256 O256 A256 D256 ZO256 ZD256'`|`--modes 'ZS256 ZA64 ZD64 ZA256 ZD256'`| |
|second|`--modes 'S64 O64 A64 D64 p64 h64 E64 ZO64 ZD64'` then `--modes 'O256 A256 D256 x256 J256 I256 K256 ZO256 ZD256'`|`--modes 'ZS64 ZS256 ZA64 ZD64 ZA256 ZD256'`|`--modes 'O64 t64 u64 r64 y64 p64 n64 B64 C64 D64 F64'`|
|all three, follow-up conventional adaptive control| `--modes 'G64 ZG64 ZD64'` | | |

For the original state 0 and 1 challenge and image records use `--audit 'O64 D64 E64'` and `--images 'O64 D64 h64 E64'`. Use `--cross` on Sponza only. For admission attribution and direct comparison use the following additional commands. On Town and Sponza omit the indicated Kitchen additions. D and ZD use exactly the same original sites as O and ZO. G and ZG use adaptive alternatives. Selecting Z changes dispatch and can change arithmetic, so include both numerical controls when reading errors.

```sh
--stages 'O64 A64 D64 E64'                    # append ZO64 ZD64 in Kitchen
--stages 'O256 D256 I256 K256'                 # Kitchen only
--images 'O64 S64 G64 ZG64 A64 ZS64 ZO64 ZA64 ZD64 O256 S256 A256 D256 ZS256 ZO256 ZA256 ZD256'
# In Kitchen also append x256 J256 I256 K256 to the preceding quoted list
--audit 'D256 I256 K256' --audit-frames 1 --fine # Kitchen only
```

The plate option exports native display crops. Aggregate files join the tables with their scene and block keys. Blank fields mean uninstrumented or inapplicable. Keep the phase and challenge runs separate from performance. See the [interpretation](SPATIAL_OPT.md).

### Reading the aggregate records

In the image CSV, sites are state, x, y and where present RGB channel index. Pixel coordinates are zero based from the top left. `rgbAtPeak` gives World, combined reference and the two split colours. `rgb*` is measured against the explicit-sphere crop. `delta*` compares full images against `paired`. `first*` uses the first method in the row's invocation. `worse*` is the largest increase of absolute physical error against the paired method on the registered crop. Motion fields compare state 1 minus state 0. The wider follow-up also prices D against O and A directly through `total*` and `increment*`. For ZD these use original O and ZA respectively. Fields recording a peak site locate the spatial extremum. Compare all peak, RMS and crop error fields to the [prospective vetoes](SPATIAL_OPT_PROTOCOL.md).

In the sample audits, counts are per pose. For the extra fine integration test compute `sqrt(E2 / (1e11 * fitSample))` independently for `centre`, `compiled` and `quad6`. Check each corresponding clipping counter first. All three use 12 × 12 as the common comparator. The earlier `fitDense` etc. use a different 4 × 4 diagnostic, a 0.1 clip and a 1e9 scale. Do not sum conditional errors across populations as though they compared identical apertures. Retest 32-bit atomic headroom when increasing width or scene scale.
