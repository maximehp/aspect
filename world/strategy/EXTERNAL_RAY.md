# Historical finite-source comparison with an independent hardware-ray renderer

> **Emitter correction applies throughout, including tables and the original protocol.** [Executed kernel checks](SPHERE_LIGHTS.md) show the historical Blender 4.5.2 finite points were receiver-facing **disks**. World used spheres. Equal radii and flux did not match the physical model. Keep these CPU and MetalRT controls for disk context. Every claimed agreement, physical gate and price comparison relying on sphere equivalence needs recalibration. The original scripts intentionally reproduce the old settings. See [explicit spheres inside Cycles](CYCLES_POSITIVE.md) for new work.

The [live follow-up](EXTERNAL_CURRENT.md) keeps these external controls and compares updated World execution against the frozen implementation below. The optical scope correction applies to both.

[Prospective screen](EXTERNAL_PROTOCOL.md), [runner](external_ray.py), [independent Lambert spots](external_lambert.py). Only public development inputs. These are additional tests alongside the [longer World comparison](CONTOUR_FRONTIER.md). A ratio against an offline renderer cannot establish intrinsic acceleration of the same ray kernel.

**Use the explicit direct-only comparison below.** This establishes a real external finite-source path on the same GPU and a closely aligned diffuse diagnostic. This screen shows no reproducible 3–5× advantage at higher accuracy over the tuned same-engine hardware path. Much of the large gap to offline Cycles occurs before these innovations. Prefer tighter targeting of actual partial support and material work over maintaining every chart eagerly.

### Four-pose native 4K results

Mean ms (completed FPS). B, W, C, S denote broad through strict **early pair only**. A dash fails every measured tier. The ratios divide comparator time by persistent time at fixed nominal World count. Above one favors persistence. They do not enforce equal quality. The Cycles and Godot columns repeat the same settings across World counts. See [all configurations, distributions, memory and error components](external_ray.csv).

| Direct setting | Godot point | Cycles 8 | World hardware | Previous 36 | Persistent 46 | Hardware / 46 | Previous / 46 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey 16 | 9.43 (106.08) – | 832.47 (1.20) S | 49.69 (20.12) W | 40.63 (24.61) W | 41.02 (24.38) W | 1.21× | 0.99× |
| Grey 64 | same | same | 197.40 (5.07) W | 116.74 (8.57) W | 109.89 (9.10) W | 1.80× | 1.06× |
| Town 16 | 8.31 (120.35) – | 703.14 (1.42) W | 43.42 (23.03) W | 38.95 (25.67) W | 38.91 (25.70) W | 1.12× | 1.00× |
| Town 64 | same | same | 170.21 (5.88) W | 124.12 (8.06) W | 121.50 (8.23) W | 1.40× | 1.02× |
| Sponza 16 | 9.18 (108.99) – | 1414.66 (0.71) S | 62.24 (16.07) B | 65.72 (15.22) B | 74.31 (13.46) B | 0.84× | 0.88× |
| Sponza 64 | same | same | 249.25 (4.01) B | 200.66 (4.98) – | 231.06 (4.33) – | 1.08× | 0.87× |
| Kitchen 16 | 10.23 (97.78) – | 960.02 (1.04) – | 63.15 (15.84) B | 57.05 (17.53) B | 56.52 (17.69) B | 1.12× | 1.01× |
| Kitchen 64 | same | same | 266.55 (3.75) B | 188.44 (5.31) B | 197.28 (5.07) B | 1.35× | 0.96× |
| Grey diffuse 16 | 9.28 (107.76) – | 734.52 (1.36) S | 50.28 (19.89) S | 38.56 (25.94) S | 39.87 (25.08) S | 1.26× | 0.97× |
| Grey diffuse 64 | same | same | 205.82 (4.86) S | 104.88 (9.54) S | 96.91 (10.32) S | 2.12× | 1.08× |
| Town diffuse 16 | 6.68 (149.62) – | 557.45 (1.79) B | 42.78 (23.38) W | 37.15 (26.92) W | 37.80 (26.45) W | 1.13× | 0.98× |
| Town diffuse 64 | same | same | 166.62 (6.00) W | 120.42 (8.30) W | 121.61 (8.22) W | 1.37× | 0.99× |

* **Grey and Town.** On the adapted materials the cheapest World points that pass working are already at 16. Increasing to 64 costs considerably more without passing a tighter tier. Town's C8 also passes working. It wins full spatial and change (4.97 and 4.23 versus M46/16 6.58 and 8.45), loses on crop (10.70 and 10.07 versus 6.93 and 8.68). Neither engine dominates. Grey C8 reaches a stricter tier.
* **Sponza.** At 16, ordinary hardware beats both compilers and passes broad. C2 passes broad at 552.70 ms (1.81 FPS), so even a large edge over an established external renderer does not identify a valuable compilation. At 64, the two compilers reduce time against hardware but both exceed the worst spatial tile ceiling (65.18 against 65), while hardware narrowly passes. Split-reference worst tile noise is 11.81. Preserve that failure and seek better convergence.
* **Kitchen.** No early Cycles 2 or 8 pass. A separate one-pass 32-path follow-up after this failure reaches broad at 3043.11 ms (.33 FPS). Reproduce with --modes C32 --runs 1. M46/64 is faster and scores slightly lower spatial error (12.19 vs 12.92) but higher signed-change error (12.27 vs 11.71), with a worse crop peak (129 vs 85). Full split spatial error alone is 8.95. All tested direct World points pass broad only. M36/64 remains faster at essentially the same errors.
* **Startup matters.** For a 64-frame lifetime including pre-frame launch, Kitchen /16 costs about 65.73 ms (15.21 FPS) on conventional hardware, 103.52 (9.66) on M36 and 103.49 (9.66) on M46. M46 spends 2.83 seconds in assembly and needs about 651 MB sampled device memory against 357 MB conventional. At /64 the advantage survives import but M36 still leads. The 64-frame extrapolation assumes the four-state mean persists.
* **Next adoption test.** Keep the conventional primary and cheap direct path. Price a sparse, consumer-selected mixed program against both the preceding compiler and adaptive hardware on the explicit direct profile. Preserve new entrants and support corrections. Repeat with unbiased per-pixel coverage, high-count independent path and material checks, actual cutouts and equivalent secondary transport. A target match on an early pair, especially under noisy references, cannot certify a common frontier. Competitive adaptive and temporal implementations under this corrected contract, a third-party real-time ray engine, and perceptual trials are still missing.

### Scope correction affecting earlier work

The historical hard profile silently enabled a metallic return even with --bypass, which disables diffuse redistribution. In the frozen build, hard sets reflection, normals and glass. For a positive sampled metallic coefficient above .001 and an eligible shader, World evaluates metalReturn through a secondary landing. Zero transmission and removed normal maps rule out those two other responses here. The diagnostic log's indirect=disabled alone is insufficient. Corrected clocks and images explicitly use --no-reflect and verify reflection=0. Glass remains enabled but no material can use it. The frozen version retains the hidden bank here. The [live version](EXTERNAL_CURRENT.md) checks material eligibility too.

Preserve the first, mismatched World rows as -return in the CSV. They are valid historical work and no longer describe the shared direct operation. --historical-return reproduces those rows. Reused external measurements and repeated their independent reference draws for scoring the corrected runs. The original and corrected batches were timed separately. Cache and power drift remain possible. Recheck earlier claimed direct results wherever metallic inputs were eligible, including Kitchen. The changed output is expected when a reflected path is removed and does not itself constitute an improvement in full physical lighting.

M46/16 paired toggles across the two full images change 344,131 Grey pixels (peak 252), 2,627,429 Sponza (234) and 215,990 Kitchen (251). Respectively 2, 24 and 18 materials have positive metallic factors, covering 9,162, 262,249 and 484,150 potentially eligible triangles before texture and visibility tests. In the original worst Grey tile at (1200,480), the World conventional /64 versus a two-seed 64-path CPU crop drops from RMS 97.82 to 4.96 on disabling metallic return. Toggling Cycles light MIS changes neither conclusion. A local 150-code error survives. Town and both Lambert variants have no metallic inputs. For those three inputs the M46/16 paired toggle changed zero pixels across both images. Retain their original rates with reflection enabled but ineligible. Use --historical-return on those three to reproduce their exact clock configuration. The corrected JPEG uses the rechecked direct World columns and original external columns. Repeated split metrics agree to the printed precision. Small differences in independently regenerated full thumbnails remain, so no bitwise claim is made for reference reruns.


## What is matched

Use the same indexed surfaces, poses, camera projection, two moving source records, black surroundings, global tint and direct-only transfer. World integrates the sphere. Historical Blender integrates a disk facing each receiver. Both use external radiance I/(πr²). Blender receives 4πI watts by channel at the packet radius. Check the actual stored powers, radii, positions, camera corners and object offsets each frame. Lamps are analytic light records. They add no opaque camera geometry. Source intersection, receiver side, clipping, launch bias, self-shadow handling, winding, nearest ties, footprint and internal precision can still disagree.

* Production material inputs use World GGX on centre raster coverage with hardware visibility and Blender Principled with box-filtered path samples. Keep identical adapted material inputs, including roughness and metallic textures. Omit normal maps. World and Blender differ in Fresnel, roughness response, sampling, shadow endpoints, texture filtering, camera edge coverage and which emitter receives each sample. Equal sample labels would not match work or quality.
* The separate common Lambert diagnostic assigns every surface reflectance .7 × tint and the face normal. Switch both World finite-response expressions to Lambert in a disposable build and Cycles to Diffuse BSDF with zero roughness and flat normals. Cycles Gaussian width .01 px targets the same pixel centre. This tests a shared direct physical integral. It does not validate general materials or exact floating-point hit agreement.
* Godot uses the matching point packet and Forward+ Fast. Its cube shadows, point attenuation and material response differ. Even with constant colour its ordinary shader retains dielectric response. Keep Godot separate.
* Preserve the [development asset credits](../../benchmarks/aspect-world/assets/README.md) including Wig42 and Jay-Artist CC BY 3.0 adaptation notices and the Godot Truck Town MIT terms. [Pinned Sponza](DOMAIN_SCENE.md) uses the public residual importer and its motion for the formerly masked group. Respect upstream restrictions. Do not distribute generated packets here. All cutout cards in Grey and Sponza become opaque on every route. This explicitly changes silhouette and visibility. Preserve the [masked comparison](RESIDUAL.md) separately.

## Clocks and reference

Use one Blender process per sequence. Keep persistent data, request only the Metal GPU and force MetalRT. Require actual Cycles runtime reports of Metal layout, mesh BLAS, instance TLAS and path tracing on Apple in addition to the setting. This verifies the active backend. It cannot count dedicated hardware instructions. Disable adaptive termination, light threshold culling, denoising and radiance clamping. Retain independent Cycles light selection and ordinary camera sampling. No indirect bounces.

World measures through native display-coded texture completion. Cycles wall includes Python pose binding, dependency update and blocking render through the linear film. Exclude EXR export and CPU display conversion, measured separately on verification runs. Its render interval excluding synchronization from the Cycles diagnostic log still includes camera, path integration, film handling and other work. It is a host-side interval, distinct from Metal GPU service. Debug instrumentation, synchronization, driver and host infrastructure remain charged and unresolved. Godot uses drained completion. No presentation or live input latency here.

Use independent seeds 7081 and 7082 to compare against linear means before display. These split checks estimate noise. Cycles shares its own integrator assumptions with the reference. The Lambert diagnostic adds a separate CPU integral using only packet input, independent camera rays, Blender mathutils triangle BVH and a stratified uniform solid-angle estimator. Use near sphere entry for exterior points and far exit inside. Integrate cosine times ρI/(π²r²), perturb origins by 10 μm along face normals and repeat at 300 μm as sensitivity. Test a fixed 4×4 grid per crop per pose and additionally every method's worst crop discrepancy against the CPU reference. Keep these postselected extrema out of general scoring. Two 8,192-direction draws per lamp and finite-precision triangle hits cannot certify zero support.

## Reproduction

Use the [World environment](../benchmark/README.md), Xcode command-line tools, Python 3.12 with NumPy and Pillow, Blender 4.5.2 and Godot 4.7.2. Set BLENDER and GODOT to executable paths. Sponza needs HTTPS access, curl and the glTF importer dependencies. Run from checkout root on an idle ray-capable Mac.

```sh
python3 -B world/strategy/external_ray.py --frozen first
python3 -B world/strategy/external_ray.py --frozen first --lambert
python3 -B world/strategy/external_ray.py --frozen town
python3 -B world/strategy/external_ray.py --frozen town --lambert
python3 -B world/strategy/external_ray.py --frozen sponza
python3 -B world/strategy/external_ray.py --frozen second
```

The script prints fingerprints, per-run diagnostics and aggregate rows. Temporary files expire on exit. No inputs from previous captures are required. Use --plate only for a selected comparison. For live host changes, --action current replays the same direct four poses, checks automatic primary-only selection on methods 44–46 and compares the first two complete native images to the frozen build on 0/36/46. A nonzero shift needs independent scores or conservative componentwise error headroom before reusing a gate. See measured configurations below for overrides.

**Prespecified extension.** Before the paired screen, add C32 on the common Grey diffuse control, then Town if time permits. Seek an overlapping tier. This separate point uses the same thresholds and seed policy, and is retained even when it loses. The primary protocol hash stays unchanged.

## Reading the evidence

[Aggregate records](external_ray.csv) use decimal MB. Each rate spans the four distinct state updates and completions, including first draw. Run twice in opposite mode order on AC, except Godot once. FPS is the reciprocal pooled mean. after_first excludes frame zero in each run. Tails are descriptive interpolated percentiles from four or eight frames. No sustained throughput or thermal claim. launch_first measures each program's own origin to first completion (Blender child launch, World internal startup, Godot runner launch), so it overlaps the first frame. The pre-frame increment to add over L frames is (launch_first − (4 mean − 3 after_first))/L. Do not double count World structural assembly already in launch_first. Godot also packs outside that clock. build_ms means this pack time or World structural assembly. Zero for Cycles indicates no separate structural clock. Blender imports and translates meshes anew at startup and synchronizes the scene each pose.

service is World GPU time or Cycles' render time **excluding** synchronization, neither a paired hardware timer nor an isolated ray kernel. Godot leaves it unavailable (zero placeholder). update measures application-side binding, excluding downstream acceleration updates and synchronization. RSS and sampled device accounting can overlap and differ across tools. For Blender report peak RSS and the Cycles device-memory counter (MiB interpreted as 2²⁰ bytes). Godot reports RenderingDevice memory. World samples Metal allocation. These cannot establish total residency parity.

0/N is conventional World hardware, 36/N the previous contour sampler, 46/N persistent bounds, all at N nominal directions per light. Cn denotes n Cycles camera paths. first means Grey, second means Kitchen, -diff marks the common Lambert diagnostic. The last seven errors are pooled spatial, signed change, worst tile spatial and change, native crop spatial, change and peak, in display codes. split is half-difference noise, not a contestant. tiers counts consecutive passed broad, working, close and strict screens on **only the first pair and one crop**. These use the registered numeric thresholds. They omit late poses, the second moving crop, independent cuts, shared-model checks, repeated timing uncertainty beyond two passes, native blind playback and downstream transport required for broader acceptance. Matching a tier does not imply perceptual equality.

Image coordinates use top-left pixel (0,0), centres offset by +.5. Flip Blender's bottom-up linear planes before display. Take a padded 244² native border, then the same 240² interior as World. Check nine one-pixel offsets against full reference. Blender [sets Box width to one](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/blender/sync.cpp#L521-L524). In the common diffuse control, its [Gaussian construction](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/scene/film.cpp#L28-L75) gives continuous σ=.0025 px at configured width .01, truncated at ±.015. The [symmetric table](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/util/math_cdf.cpp#L24-L40) and [camera](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/camera/camera.h#L435-L445) sample about pixel centre. Quantization, float transforms, edge ties and a finite footprint remain distinct from a single centre ray. This is a diagnostic of the same intended physical direct operation, with declared numerical and sampling differences.

**Separate late independent check, specified after the early Grey crop.** Use Grey common Lambert poses 2→3. Test the pixel at integer index (60+120i,60+120j) in every 120² tile, 32×18 samples. Estimate direct RGB with two independent CPU draws of 2,048 directions per lamp and centred primary ray. Compare C8, World hardware/16 and both compiled /16 routes. Report split noise, aggregate spatial and signed change, worst sampled channel and the subset with both positively weighted blocked and visible directions on one source. Keep the earlier ceilings fixed. This sparse grid cannot replace the missing late full and crop gates.

## Builds and interpretation

The frozen production code fingerprint starts `8de637499cf6970e`. The Lambert substitution gives `c0a1c2892ef1c7b6`. The --frozen option restores the measured expressions on a scratch copy and checks the full base fingerprint. This predates the subsequent guard. Reprice that change separately. Cycles 4.5.2 LTS build ab25eae04993 used adapter hashes 06cd588a977944d2 (production scene inputs) and f4faefda5158d49a (diffuse). Godot binary c7cccbf8fb143e34. M5 Pro, 20-core GPU, macOS 26.4. The four packets use the [existing direct tracks](DOMAIN_SCENE.md) for Town and Kitchen, with [Grey and Sponza adaptations](EXTERNAL_PROTOCOL.md). Geometry counts and packet fingerprint prefixes follow.

| Packet | Triangles | Made opaque | Input |
|---|---:|---:|---|
| Grey | 143,163 | 3,264 | a73eee917c75666d |
| Town | 30,477 | 0 | 0f2e5e18087f7438 |
| Sponza | 262,267 | 34,940 | 8d7a6edff6bb7593 |
| Kitchen | 1,443,509 | 0 | 1aca6a047410a956 |

Interpret relative speed using the previous M36 and same-engine conventional hardware alongside Cycles. An independent renderer now actually uses hardware rays on the same finite sources. Its wavefront scheduling, ray camera and local film differ. World rasterizes centres and keeps all per-source rays within a shading invocation. Driver acceleration structure choices and simultaneous ray counts differ. Common diffuse reduces the optical mismatch. It still cannot attribute a ratio against Blender to structural compilation. No direct comparison to an equally optimized third-party real-time implementation, native perceptual match, general masked integration, held-out evaluation, latency or cross-vendor evidence is established.

## Diagnostic commands

Use the same root and prerequisites. These runs are separate from the registered clocks. The first checks read-back settings, the cost of removing Cycles debug logging and a per-kernel counter run. The second tests grid transport. The third inspects postselected Grey near-edge discrepancies with perturbed primary rays. The fourth compares glossy source sampling in the worst registered Grey World tile. Use --action contrast for paired metal eligibility checks. The last two instrument persistent law use and disable cache retrieval on both direct and secondary domains.

```sh
python3 -B world/strategy/external_ray.py --frozen first --lambert --action diagnose
python3 -B world/strategy/external_ray.py --frozen first --lambert --action grid
python3 -B world/strategy/external_ray.py --frozen first --lambert --action footprint
python3 -B world/strategy/external_ray.py --frozen first --action glossy
python3 -B world/strategy/external_ray.py --frozen first --historical-return --action glossy
python3 -B world/strategy/external_ray.py --frozen first --historical-return --action revisit
python3 -B world/strategy/external_ray.py --frozen sponza --historical-return --action revisit
```

## What survives the common material test

**Grey.** Both M46/16 and C8 pass the strict early screen. M46 takes 39.87 ms (25.08 FPS), 18.4× faster through the application endpoints than C8 at 734.52 ms (1.36 FPS), but only 1.26× faster than World conventional and slightly slower than M36. The common ROI and full errors disagree. Against the split Cycles mean M46/16 full RMS and change are 4.57 and 5.74 versus C8 5.50 and 6.06. On the better sampled CPU crop M46 gives 1.44 and 2.03 versus .98 and 1.03. Peak errors are 91 versus 59. Godot point misses even broad. C32 improves full RMS to 2.71 at 2344.17 ms (.43 FPS).

The strict pass does not equalize camera coverage. At (1870,1089), pose 1, World gives (1,1,1). The separate BVH pinhole integral gives (2,2,2). Repeating with the Cycles footprint gives (78,84,91) and (74,81,87), consistent with CPU Cycles (76,84,92). Two full-pixel uniform estimates give (111,119,128) and (114,123,132). Each footprint draw uses 512 camera sites × 128 directions per source, averaged before display. The camera model changes the physical quantity itself at this boundary. At (3547,319), pose 0, M36/16 is black and M46/16 gives (20,26,32). Independent centre draws give (17,22,27) and (18,24,29), narrow Gaussian both (18,23,29), full pixel (23,30,38) and (25,32,39). Both low-count full reference halves give black. A genuine recovery would be penalized by scoring that reference alone.

**Where the application time goes.** The control sequence with Cycles debug disabled and MetalRT still selected takes 641.0 ms (1.56 FPS), 596.1 ms after the first. On a separate counter run Cycles reports 519.3 ms render excluding synchronization after the first, 592.6 ms to completion after the first. Each frame reads back GAUSSIAN and width .009999999776. Across four frames, Metal path kernel times sum to roughly 406 ms per frame. Surface shading consumes 183.2 ms (45%), closest intersection 98.3 ms (24%), camera initialization 57.7 ms (14%) and shadow intersection 29.1 ms (7%). Thread launches include scheduling overhead and inactive lanes. These instrumented sums are separate from an elapsed GPU timeline. Even deleting the shadow kernel alone could recover only a small fraction here. World conventional GPU service is already 49.3 ms, against M36 37.6 and M46 38.9. The majority of the apparent win exists without compiled apertures. Cycles local EXR round trip and CPU display mapping took another 129 and 139 ms in the C8 verification pair, excluded from rate and avoidable with a native output bridge.

**Town.** Common diffuse World passes working only, with a weaker full-image result than C8 and a better crop. The 32 fixed crop points scored against the independent centre integral give RMS 3.41 for all three /16 World routes, 9.72 for C8 and 2.31 for C32. The sampled crop extrema score 36.09, 79.35 and 21.75 respectively. This does not demonstrate a distinct persistent advantage.

The independent late Grey grid gives the following display-code errors. The mixed subset has 71 then 73 samples. Elementwise cosine sums repeated the initial matrix-product results after numerical library warnings. Peak errors remain large on both sides. In particular the late grid supports an advantage over this configuration of offline Cycles at a point footprint. It separates almost no new advantage from the preceding compiler. It cannot establish a whole-image or perceptual win.

| Grey grid | Spatial | Change | Peak | Mixed spatial | Mixed peak |
|---|---:|---:|---:|---:|---:|
| Split noise | .208 | .292 | 3 | .529 | 3 |
| Cycles 8 | 8.056 | 9.926 | 202 | 15.158 | 111 |
| World hardware 16 | 6.773 | 9.478 | 200 | 10.244 | 111 |
| World 36/16 | 6.763 | 9.463 | 200 | 10.199 | 111 |
| World 46/16 | 6.763 | 9.463 | 200 | 10.198 | 111 |

## Reuse outside the earlier two rooms

**Explicit direct retest.** Run --action revisit without --historical-return to force metallic reflection off. The camera counts below are unchanged. For the three warm poses, forced discovery versus reuse costs 10.12 → 9.83 ms Grey and 15.31 → 13.83 Sponza. Corresponding shading and output costs are 26.95 → 30.00 and 64.79 → 58.43 ms. Paired direct images differ by at most 1 and 9 codes respectively. Pose 2 Sponza changes 13,159 pixels. Unresolved signs, one stage sequence and the stronger previous route limit claims.

Additional stage diagnostics replay the original profile with metallic returns eligible. Prices are GPU stages in milliseconds averaged over poses 1–3, after the initial frame. Compare forced fresh then normal reuse at nominal 16. The additional return test enables four donor directions and donor sky. Neither Cycles nor Godot has a matched secondary replay here.

| Room | Camera bank reused / total | Surface bank reused / total on secondary sequence | Discovery | With donor discovery | With donor shading and output |
|---|---:|---:|---:|---:|---:|
| Grey | 99,597 / 246,640 | 147,985 / 259,096 | 9.99 → 10.16 | 10.13 → 9.95 | 223.73 → 251.76 |
| Sponza | 56,460 / 259,200 | 66,556 / 259,200 | 14.86 → 13.88 | 15.27 → 14.07 | 1078.57 → 1046.50 |

Counts cover all four poses including cold. Each entry is an active chart/light slot. Count successful prior broad group programs after containment, excluding broad overflow. New groups may still invalidate the assembled result. A chart can be hidden and unused. Sponza secondary reuses many domains yet only 739 slots end with mixed predicates among the reused broad successes. Ordinary eligibility shading/output changes from 29.24 to 29.37 ms in Grey, 124.79 to 131.02 in Sponza. A single instrumented sequence, changing envelope support and duplicate launch noise prevent attributing small savings. The two retrieval policies agree on both initial images. Through motion the largest paired channel shifts are 1 Grey and 7 Sponza, on both ordinary and secondary runs. Pose 2 Sponza changes 12,887 ordinary pixels and 12,835 with donors. Check ownership and residual sampling before claiming optical equivalence. No independent physical sign for these secondary differences yet. Count consumed expressions separately and compare a smaller selected working set to dense slot updates.
