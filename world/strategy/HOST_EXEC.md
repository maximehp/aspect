# Compiling upstream Cycles work

[Prospective screen](HOST_EXEC_PROTOCOL.md) · [Prior strongest host](CYCLES_POSITIVE.md) · [Current packet and lamp interpretation](SPHERE_LIGHTS.md)

**Carry the earlier directional rejection and material specialization forward as experimental candidates. Keep ordinary rendering available.** In native fixed 32-path direct Cycles, the combined Fused path costs 1639 ms / 0.61 FPS in Grey and 1770 / 0.57 in Kitchen. That is about 1.29× / 1.28× over the preceding Forward optimization and 1.65× / 1.71× over unmodified upstream on this Mac. The benefit grows with fixed path count and contracts under adaptive stopping. Aggregate reference errors are almost unchanged. Local replay and closure checks fail. No equivalence, higher-accuracy win or portable 3× result.

The strongest execution lesson comes from an apparently successful reduction. Kitchen shared evaluation removes 60% of counted table reads yet leaves the number of issuing groups unchanged to within 0.001%. Compiling actual authored coefficients instead serves every tested lookup and reduces issuing groups by 21%, but no useful complete advantage survives. [See the group and construction controls](#what-actually-disappeared).

## What is being priced

This is real Blender Cycles 4.5.2 MetalRT under a disposable source overlay, on two public edited scenes. World remains the primary renderer. These timings measure embedding techniques in a different GPU application. They cannot be multiplied by World gains. Every route retains the original camera samples, two actual spheres, moving transforms, material tint, source sampling, forward MIS and hardware fallback. The [pinned packet](EXTERNAL_PROTOCOL.md) disables indirect, glass, cutouts, motion blur and normal maps. Kitchen has roughly ten times the Grey triangle count. A speed difference also includes changed shading, hit distribution, materials and edits.

The [adapter](hostexec.py) checks a fixed hash of every admitted input, original executable and installed kernel sources. It accepts only the generated direct packet, one reviewed Apple M5 Pro, opaque graphs with fixed Principled settings and combined film, including its adaptive accumulator. An external integrator must query those dependencies or use ordinary execution on any doubt. This is a closed harness, unsuitable as a global shader override. Host ABI fields are borrowed only inside this run. Preserve upstream notices on temporary derived files, including Blender Foundation copyright and Apache-2.0 terms. No upstream source tree or application is redistributed. Release review remains necessary.

### Implementations

* **Stock** is upstream, unchanged. **Forward** is the previous strongest conventional control. It rejects the last continuation after all sampling, evaluation and ray setup if both finite source supports are unreachable. **Carrier** includes the runtime choices without using extra shortcuts. Selectors use otherwise inactive large lamp bounce limits in this zero-bounce packet. [Upstream sync](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/scene/light.cpp#L1281) passes them through.
* **Late** moves that omission between selected-closure sampling and mixture evaluation. **Cast** uses only the selected diffuse or isotropic GGX direction map on the host's original random dimensions. It can skip the remaining sample, response, mixture, self-offset and path setup. **Lane** requires agreement across the active SIMD lanes. **Radial** tests diffuse support even before azimuth. All retain ordinary decisions on failure and Forward on surviving paths. They are conditional on the last possible emission being restricted to the two spheres. A black termination after this test is invalid if further redistribution, transmission, nonblack background or another pass could consume the continuation.
* **Constant** lowers only uniform graphs. **Packed** also consumes the original host texture evaluation and lowers its tail. The dynamic host binds tint times base and roughness in object RGBA, graph and metallic tags in object pass ID, while retaining the original authored graph. No generated texture, mip chain or duplicate film. Neither field has another reader in this packet. The source constructor retains closure allocation order, normal handling, Fresnel, multi-scatter compensation and lower-layer attenuation. **Paired** combines Packed and Cast. **Combined** uses Radial. **Trim**, **Compact** and **Small** retain respectively ordinary response, Packed and Combined, but compile the BSDF switches for the two admitted lobes. A general host must send other lobes through unrestricted kernels.
* **Fused** also specializes the continuation choice to Cast. The dielectric is reflection only. Its view-dependent angular albedo appears first in sampling weight, then in attenuation of the diffuse layer. Hold the unweighted value once. Multiply it by the *updated* glossy weight after energy compensation for attenuation. This retains the original order. **Direct** additionally attempts the live flat-UV prefix directly, preserving the host attribute lookup, filtering and texture mapping, with the generic interpreter as fallback. An explicit out-of-line hint separates the interpreter stack. The pinned constructor restricts the textured graph to one ordinary UV image with unit base multiplier. This is no general instruction reordering rule.
* **Harvest**, **Latehit**, **Early**, **Tile** use Small plus the transferable [shifted support test](../../sdk/include/aspect/shifted.h). All retain the [opaque reset and compaction contract](CYCLES_CONTACT.md#spatial-follow-up). Each observed triangle can supply a packed 32-bit candidate. Harvest only publishes. Latehit retests at shadow dispatch. Early reconstructs the actual shifted shadow segment before light evaluation, BSDF, MIS or queue entry. A failed test pays the ordinary setup again. Tile changes the proposal address from adjacent pixels and direction octants to a 4×4 region and selected lamp. Atomic collisions lose opportunities. A hint must be rebound to the current mesh, both self exclusions, endpoints and transform. No hint certifies transparency, clearance or nearest ownership. The fixed packet excludes competing visibility masks. Audit renders retain ordinary hardware traversal for every actual proposed omission that survives to a nonzero query. A dropped proposal on an already-zero sample saves no traversal.

### Angular functions across receivers

The same authored roughness and angle law can span arbitrarily many disconnected meshes. Here the true material input is the cosine on the validated specular normal. A change of patch does not imply a new angular response. Conversely a smooth mesh crossing a lookup cell boundary needs a different law. Share coefficients, never the final cosine or the visibility outcome.

Cycles evaluates GGX energy on a 32² grid and the Schlick albedo on 16³ grids. In each angular interval the host interpolant is affine. Fix roughness and a table slice, evaluate the roughness axis at the two bracketing angular nodes, then consume those two numbers with each receiver's exact cosine. Retain the two adjacent IOR slices separately to preserve interpolation order. Zero-fraction and endpoint cases retain their host branches. This evaluates the *host's existing approximate integrated directional material tables*. It is no replacement for a directional visibility integral.

**Cellbase**, **Cell** and **Subset** compare scalar, whole active SIMD and sharing with matching active lanes only. One elected lane constructs both coefficients and broadcasts. The key includes both row addresses, width and exact float roughness. At a mixed key Cell stays scalar. Subset tries the first key and declines unrelated lanes. A masked single leader still occupies GPU execution resources. Counters give actual logical 2D calls, calls receiving shared coefficients and leader constructions. With C calls, S served and L laws, C−S+L pairs remain. A needed single endpoint may now cost two. This identity does not count executed instructions, hardware transactions or SIMD cycles.

**Idle**, **Prepare** and **Curve** compare reserved state alone, construction alone and construction with reuse. During existing GPU reset, compile 101 potential authored hundredths in parallel. Each key uses 32 energy coefficients, two 16-entry slices for each of the two albedo laws and one transformed roughness key. This is 9,797 words in a strided 12,928-word prefix, 51,712 bytes addressed. Use only on bit-identical transformed roughness and exact table dimensions and addresses. Other keys, including unmatched nearby roughnesses, use original reads. No rounding to a material bucket is accepted. Capacity below 12,928 disables the producer and consumer. Coefficients are immutable after reset and regenerated at each reset even if unchanged. This replaces the contact slot for this family. The existing capacity word and first-slot compaction exclusion remain. No additional kernel, copy or host readback. The [pinned shader manager](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/scene/shader.cpp#L572-L582) provisions both tables and the [Metal queue](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/device/metal/queue.mm#L688-L706) declares the underlying buffers. Ship with dedicated, versioned storage and explicit validity. An authored material dictionary could eliminate unused entries.

### Directional support and checks

For a unit continuation w, launch p and sphere center displacement v, a hit requires perpendicular distance to the line no greater than radius. Enlarge the radius by the distance to the host's only other possible offset origin. For concentric disk diffuse sampling, the z coordinate c is the square root of one minus the squared larger absolute input coordinate, after mapping inputs to [−1,1]. All azimuths share c. If a hit exists at t ≥ 0, both |t−|v|| and |n·v−tc| are bounded by the enlarged radius R. Thus |n·v−|v|c| ≤ R(1+c). Rejection outside that annular band can avoid drawing an azimuth. The code adds scale-dependent guard margins, which require numerical checks. NaNs cannot satisfy the strict exclusion.

The proof overlay recomputes the omitted sample through the actual host and intersects complete accepted offset rays with each finite light. Counts include proposals that would already terminate with zero throughput. Material checks compare actual compiled and original closure fields on the same arrivals, excluding pointers, unused storage and padding. Contact and angular counts are separate instrumented runs. The OpenCL check exercises the two actual support predicates with independent double geometry and both possible origins. This is a second API on the same hardware, conditional on supplied inputs. Neither check proves the entire renderer portable.

## Attribution and limits

The [patch generator](hostexec_patch.py) installs each family only into a temporary copy of the pinned host. [Directional](hostexec.metal), [material](hostexec_material.metal), [UV](hostexec_uv.metal), [contact](hostexec_contact.metal), [active cell](hostexec_cell.metal) and [prepared curve](hostexec_curve.metal) code show the operation contracts separately. Keep the component boundary small. A production host can supply its own tables, closure layouts and keys. A prepared scalar consumer needs the current exact law ID, a checked interval, two coefficients per slice, endpoint handling and a scalar fallback. Rebuild when the basis, table contents, interpolation order or precision changes. Editing a transform or normal changes the argument. Editing roughness may change the key. None of these tests justifies a new published interface.

The source predicate, active-group and constructor comparisons make different claims.

* A missed *possible direction* can remove expensive setup, even if Forward already saves the traversal. Do not count a displaced conventional omission twice. Direction reconstruction still pays sampling-map arithmetic for Cast survivors and misses, and repeats it on fallback. A ring exclusion can avoid that direction construction. A proposal count can also include invalid samples that ordinary evaluation would terminate.
* The observation dependency in Early is weaker than Latehit. A region can use earlier completed batches, never an answer promised by its own still-unissued queue. The fixed-count audit keeps full hardware traversal, tags each real proposal and records a hardware miss as a disagreement. It groups lanes at the actual test location. Whole groups can avoid that branch's later work. Partial groups retain scheduling even when they execute fewer useful lanes. Replaying a concurrent hint table can change which valid hint wins. No omitted query is assumed correct merely from an unchanged image.
* Per-lane load diagnostics count logical scalar fetch statements and elected issue groups inside material construction. Divide lane fetches by 32 times groups for utilization at those sites on this device. Multiplying fetches by four gives requested payload before caching, coalescing, compiler fusion, broadcasts or spills. Curve production additionally performs 9,696 single-axis interpolations of one or two floats and stores 9,797 words per enabled reset. The counters are a separate program with observable increments. They cannot measure final binary instructions, physical memory traffic, register pressure, resident waves or stall reasons. The upstream profiler exposes queue totals and kernel times. Do not substitute summed service for a whole-frame clock.
* [Checked closure fields](hostexec_check.metal) include closure count, flags, active type, weight, sampling weight, normal and active microfacet parameters, including F0. Pinned constants are checked at admission. Original evaluation is replayed separately on the same arrival. These counts include possible terminal shader arrivals after the primary surface. The initial one-arrival counter limit rejected a valid second arrival. The corrected check allows two arrivals, retaining integral counts. Coverage is measured in the counter build. Numeric replay in a separately optimized shader remains necessary.
* The [OpenCL test](hostexec_support.cpp) ran on Apple M5 Pro. Among 65,536 randomized correctness cases, 44,059 had an independent double forward intersection from at least one origin. None was rejected. The line rule excluded 21,214 cases and the ring rule independently excluded 15,459. These populations overlap. No second-vendor rate, dynamic scene conclusion or proof of all numerical inputs follows.

The source tests use ordinary line distance, concentric mapping, partial evaluation, piecewise interpolation and prior-contact retesting. The [upstream mapping](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/sample/mapping.h), [upstream angular model](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/closure/bsdf_microfacet.h), [table order](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/util/lookup_table.h) and [prior contact discussion](CYCLES_CONTACT.md) matter to attribution. The candidate contribution is the measured incremental value of compiling actual support and downstream expressions into a suitable host execution. Standalone adoption, originality and legal transfer require separate evidence.

## Measurement contract

Same external Blender binary, application initialization, public [Grey and Kitchen](EXTERNAL_RAY.md) inputs, explicit [sphere](SPHERE_LIGHTS.md) flux and geometry, private compiler cache, one device, 3840 × 2160. No upscaling or reused frames. Paired states 0–3 change camera, geometry, tint and lighting. Reverse order at 1 and 8 paths. One order at adaptive 4–32 with threshold 0.03 and fixed 32. Each rate includes first draw and completed linear film, with every intervening gap and pose binding. Application launch, graph validation and initial asset translation precede this interval. The separate process clock includes them. Lifetime estimates charge one full process, private source copy and further after-first means at the same edits. They assume a warm compiler cache. In overlapping untimed preparation, the first one-frame private Combined process including compilation took 51.6 seconds. An offline integration needs to amortize compilation or use a precompiled variant.

Separate image passes profile two frames. Counters are totals across both, kernel service is per image. Auxiliary profile clocks may overlap other diagnostics. Film conversion and file readback probes are reported separately. These runs do not measure display, gameplay, input latency, true GPU peak allocation or prolonged thermal stability. RSS and the host's allocator peak have different scopes.

Quality uses the [frozen joint checks](HOST_EXEC_PROTOCOL.md). Compare two complete moving images against independently seeded 16 + 16 stock and fixed 240² native 64 + 64 CPU crops, both explicit spheres. Average in linear space before shared display. Half-split RMS indicates noise. All these runs still share the Cycles optical model. They check an independently written implementation of the modified operations and convergence under that model, without verifying the host's shared physical biases. Tile, local, motion, signed mean, linear and peak regressions remain separate. [Image checks](hostexec_checks.py) also inspect a selected discrepant region at two independent 4,096-path CPU estimates per pixel, including the Kitchen Direct one-path smoke outlier. Those post-selected 12² patches cannot establish scene-wide quality. A common ceiling or small pooled error cannot erase a localized failure.

## Complete rates

Apple M5 Pro, 64 GB on AC. Each cell gives milliseconds/FPS for native 3840 × 2160 through linear film. Ratios below compare identical configured optical budgets. Numerical checks follow separately. **Forward** is the preceding optimized conventional path. **Fused** combines the compiled material and directional restrictions. **Cellbase** and **Idle** are the actual disabled controls for two further mathematical reductions. Latehit compares against Small. The four states run in the same animation order. Reverse means reversing variant order.

| Scene and paths | Upstream | Forward | Fused | Cellbase | Cell | Idle | Curve | Small | Latehit |
|---|---|---|---|---|---|---|---|---|---|
| Grey 1 | 284.8/3.51 | 270.6/3.70 | 251.0/3.98 | 269.2/3.71 | 256.6/3.90 | 269.3/3.71 | 261.8/3.82 | 251.0/3.98 | 253.5/3.94 |
| Grey 8 | 841.7/1.19 | 727.9/1.37 | 597.9/1.67 | 653.3/1.53 | 655.6/1.53 | 589.4/1.70 | 591.7/1.69 | 647.8/1.54 | 603.0/1.66 |
| Grey adaptive | 1830.1/0.55 | 1490.3/0.67 | 1488.2/0.67 | 1525.7/0.66 | 1552.5/0.64 | 1543.4/0.65 | 1534.1/0.65 | 1503.1/0.67 | 1512.3/0.66 |
| Grey 32 | 2708.9/0.37 | 2113.2/0.47 | 1639.0/0.61 | 1847.2/0.54 | 1681.7/0.59 | 1699.1/0.59 | 1734.0/0.58 | 1690.3/0.59 | 1712.8/0.58 |
| Kitchen 1 | 332.9/3.00 | 308.8/3.24 | 295.3/3.39 | 293.2/3.41 | 294.8/3.39 | 307.0/3.26 | 293.9/3.40 | 294.3/3.40 | 295.0/3.39 |
| Kitchen 8 | 971.5/1.03 | 773.1/1.29 | 650.0/1.54 | 778.2/1.28 | 781.3/1.28 | 659.1/1.52 | 661.4/1.51 | 667.9/1.50 | 667.7/1.50 |
| Kitchen adaptive | 2534.3/0.39 | 1929.0/0.52 | 1799.4/0.56 | 1902.8/0.53 | 1888.0/0.53 | 1987.7/0.50 | 1996.8/0.50 | 1833.4/0.55 | 1841.8/0.54 |
| Kitchen 32 | 3034.6/0.33 | 2267.1/0.44 | 1769.8/0.57 | 1788.3/0.56 | 1790.2/0.56 | 1904.4/0.53 | 1808.3/0.55 | 1819.0/0.55 | 1844.3/0.54 |

Eight uses the separate immediate repeats. Other levels have a preceding one-path pilot per family and order. Each paid measurement starts a fresh process. The eight-path columns exclude the independent pilot and launch outside the film clock. Here are the consequences of charging them.

| Scene | Variant | Paired means, ms | First / p95 ms | After first ms/FPS | Process plus pilot and patch per useful frame ms/FPS | Mean process peak RSS MB |
|---|---|---|---|---|---|---|
| Grey | Stock | 838, 845 | 1002 / 1003 | 788.3/1.27 | 2004.7/0.50 | 1582 |
| Grey | Forward | 714, 742 | 882 / 889 | 676.3/1.48 | 1294.6/0.77 | 1568 |
| Grey | Fused | 581, 615 | 765 / 772 | 542.1/1.84 | 2273.0/0.44 | 1561 |
| Kitchen | Stock | 972, 971 | 1162 / 1166 | 908.1/1.10 | 2838.1/0.35 | 2106 |
| Kitchen | Forward | 777, 769 | 959 / 964 | 711.1/1.41 | 2033.8/0.49 | 2107 |
| Kitchen | Fused | 647, 653 | 835 / 835 | 588.5/1.70 | 2932.1/0.34 | 2139 |

At eight Fused buys 1.41× and 1.49× relative to unmodified Cycles, but only **1.22× and 1.19× this cycle** over Forward. For these four-frame jobs the paid pilot reverses even the stock comparison. Compile once and reuse where the optical conditions persist. At one sample the incremental ratios fall to 1.08× and 1.05×. At fixed 32 they rise to 1.29× and 1.28×, or 1.65× and 1.71× cumulatively. Ordinary importance sampling and MIS are still present. At adaptive stopping the incremental ratios are only 1.00× and 1.07×. Fixed 32 is actually cheaper than adaptive on several routes. The host still generates a camera path per sample, chooses material and emitter samples and evaluates residual visibility. This does not approach sample-count independence. Four or eight draws give a sensitivity check, with no useful thermal or tail guarantee.

Earlier [Spatial and Forward](CYCLES_POSITIVE.md) are cross-run context only. At eight the former ran 860.6/1.16 and 975.9/1.02, Forward 713.4/1.40 and 788.1/1.27, stock 857.1/1.17 and 977.0/1.02. The [Godot point controls](RAY_REVIEW.md) run 9.43/106.08 and 10.23/97.78, with different optics, sampling and clocks. They cannot supply a matched finite-light ratio. World uses a different integration rule and its own primary visibility. Compare these techniques against stock and optimized **inside the host** before porting them.

### Original screen, sensitivity and failure

The complete first screen remains in [Grey](hostexec_first.csv) and [Kitchen](hostexec_second.csv). Reuse it alongside the follow-up. Original Stock, Forward, Cell were 1948.6/0.51, 763.0/1.31, 587.4/1.70 in Grey and 1511.2/0.66, 801.7/1.25, 663.7/1.51 in Kitchen. Some first draws took several extra seconds when switching shader families despite earlier warming. Compiler attribution remains unresolved. The apparent 3.32× against Grey stock disappears with either immediate priming or after-first accounting. Cell and the controls stayed in the budget sweep because the paired original screen favored Cell among actual sharing variants. Also carry Fused, the simpler low-cost combination. Never compare a primed winner against a stalled control.

The Kitchen reverse Tile launch exited reporting 3 of 66 kernels loaded, before completing a frame. No retained stack or demonstrated cause. Uptime was continuous, with no lingering Blender process, memory pressure warning or corresponding kernel reset found. One isolated retry passed. The interrupted order continued with the original successful first-order summaries. The resume helper recovers their four durations up to permutation after first from the unique first maximum, interpolated p95, median and mean. It rechecks those aggregates. The failed startup remains a reliability failure and has no frame rate. Reproduce under monitored shader switching before production use.

Eight-path **after-first** means in the original screen isolate continuing costs better. Include each route’s resource use, failed shortcuts, edits and ordinary fallback. First draws remain charged in the main comparison and tables. Values are ms/FPS.

| Change | Grey | Kitchen |
|---|---|---|
| Stock | 803.2/1.25 | 911.9/1.10 |
| Forward | 653.6/1.53 | 715.3/1.40 |
| Carrier | 652.9/1.53 | 716.5/1.40 |
| Late | 617.9/1.62 | 696.4/1.44 |
| Cast | 615.7/1.62 | 692.0/1.45 |
| Lane | 619.5/1.61 | 683.2/1.46 |
| Radial | 619.9/1.61 | 683.4/1.46 |
| Constant | 607.6/1.65 | 692.8/1.44 |
| Packed | 588.7/1.70 | 654.6/1.53 |
| Paired | 550.2/1.82 | 610.6/1.64 |
| Combined | 552.6/1.81 | 617.2/1.62 |
| Trim | 632.5/1.58 | 708.2/1.41 |
| Compact | 575.8/1.74 | 638.5/1.57 |
| Small | 550.6/1.82 | 597.4/1.67 |
| Harvest | 545.7/1.83 | 605.3/1.65 |
| Latehit | 544.6/1.84 | 607.8/1.65 |
| Early | 551.6/1.81 | 620.6/1.61 |
| Tile | 558.8/1.79 | 618.3/1.62 |
| Fused | 535.0/1.87 | 586.8/1.70 |
| Direct | 569.5/1.76 | 620.3/1.61 |
| Cellbase | 534.3/1.87 | 604.3/1.65 |
| Cell | 530.2/1.89 | 607.3/1.65 |
| Subset | 538.2/1.86 | 598.3/1.67 |
| Idle | 532.8/1.88 | 593.4/1.69 |
| Prepare | 533.6/1.87 | 598.8/1.67 |
| Curve | 533.4/1.87 | 609.6/1.64 |

The useful combination survives a less launch-sensitive comparison. Relative to original after-first Forward, Cast buys 6% and 3% shorter intervals, Packed buys 10% and 8%, and Paired buys 16% and 15%. Narrow dispatch helps substantially less on its own. Fused reaches 18% shorter intervals in both. A lossless-looking rearrangement can still change compiler behavior. Compare Carrier to the placement tests and the scalar build in the **same family** to Cell or Curve. Do not assign the full Fused gain to sharing. The precompiled response here uses ordinary specialization and one held angular value. No proprietary speed advantage is established by beating a general interpreter.

Cell changes after-first time by less than 1% against its own base in both rooms. Subset changes it by about 1%. Cell’s 32-path improvement in Grey includes a slower disabled build and leaves it behind simpler Fused. Curve does not improve consistently even though preparation is parallel. The extra closure and texture routing in Direct hurts relative to Fused. Harvest publishes in a separate family and Latehit does little beyond it. Early and Tile can remove real queues and still lose against Small. These are implementation outcomes. A lower bound excluding better schedules has not been demonstrated.

At eight, the Fused packet validates graphs once and binds current material values in about 0.27 / 1.01 ms per Grey / Kitchen frame. Total Python-side edits are 1.62 / 5.96 ms. Reported data sync is 1.64 / 7.63 ms. They are subsets of the pipeline. The allocator peaks around 2,971 / 3,091 MB at fixed counts and 3,038 / 3,159 MB at adaptive. The raw paired Fused interval including first is actually 1,158.5/0.86 and 1,181.4/0.85. First-start swings dwarf binding cost. Compare immediate priming, after-first and both observed order means when amortizing. Never add allocator and RSS totals.

## Native image and motion checks

The candidate in this table is Fused.

All display errors below use the same fixed exposure. Spatial / motion means RMS RGB code error over two poses / their difference. Crop is the physical comparison at the fixed native site. Peak is absolute crop error. The last column compares the new route directly with prior Forward across the full image pair. Split rows compare the two independent reference estimates at half scale, with two replications only.

| Scene | Paths | Full spatial / motion | Crop spatial / motion | Crop peak | Tier | Linear RMS / peak vs Forward | Display peak / pixels over eight vs Forward |
|---|---|---|---|---|---|---|---|
| Grey | split | 1.910 / 2.429 | 0.337 / 0.471 | 13.5 | — | — | — |
| Grey | 1 | 27.744 / 21.634 | 11.677 / 13.015 | 171.0 | 0 | 0 / 0 | 0 / 0 |
| Grey | 8 | 4.934 / 5.959 | 2.460 / 3.397 | 91.0 | 4 | 1.1e-08 / 7.63e-06 | 1 / 0 |
| Grey | adaptive | 2.763 / 3.516 | 1.121 / 1.519 | 59.0 | 4 | 1.9e-08 / 7.63e-06 | 1 / 0 |
| Grey | 32 | 2.582 / 3.360 | 0.878 / 1.213 | 34.0 | 4 | 2.2e-08 / 7.63e-06 | 1 / 0 |
| Kitchen | split | 8.965 / 8.401 | 2.747 / 3.468 | 43.0 | — | — | — |
| Kitchen | 1 | 64.377 / 37.511 | 47.214 / 35.990 | 187.0 | 0 | 0.00016 / 0.761 | 22 / 32 |
| Kitchen | 8 | 22.532 / 20.106 | 18.438 / 21.234 | 143.0 | 0 | 8.6e-06 / 0.0331 | 7 / 0 |
| Kitchen | adaptive | 12.872 / 11.800 | 7.985 / 9.705 | 100.0 | 1 | 4.6e-06 / 0.00761 | 4 / 0 |
| Kitchen | 32 | 12.928 / 11.709 | 6.799 / 8.549 | 100.0 | 1 | 2.5e-07 / 0.001 | 1 / 0 |

### Profiles

These are separate diagnostic runs of the two-pose pair. Counts are millions across both frames. Kernel service entries are ms per frame. All charged rates are above. Concurrent untimed checks can stretch service. Compare actual changes in routed work independently.

| Scene | Paths | Host | Closest / surface / shadow threads M | Closest / surface / shadow ms | Listed integrator ms |
|---|---|---|---|---|---|
| Grey | 8 | Stock | 255.05 / 240.91 / 123.45 | 127.10 / 402.55 / 84.25 | 750.0 |
| Grey | 8 | Forward | 134.36 / 125.03 / 123.45 | 45.75 / 356.10 / 31.95 | 527.7 |
| Grey | 8 | Fused | 134.36 / 125.03 / 123.45 | 66.80 / 335.70 / 92.70 | 646.4 |
| Grey | adaptive | Stock | 570.36 / 540.10 / 276.66 | 225.40 / 865.30 / 69.60 | 1436.0 |
| Grey | adaptive | Forward | 299.55 / 280.41 / 276.66 | 97.30 / 688.30 / 69.30 | 1078.6 |
| Grey | adaptive | Fused | 299.55 / 280.41 / 276.66 | 97.15 / 424.90 / 69.25 | 812.4 |
| Grey | 32 | Stock | 1020.20 / 963.64 / 493.80 | 384.95 / 1533.70 / 117.90 | 2407.6 |
| Grey | 32 | Forward | 537.44 / 500.14 / 493.80 | 175.85 / 1247.25 / 116.40 | 1863.9 |
| Grey | 32 | Fused | 537.44 / 500.14 / 493.80 | 170.55 / 745.95 / 119.75 | 1358.0 |
| Kitchen | 8 | Stock | 262.33 / 258.37 / 129.46 | 111.05 / 405.40 / 37.25 | 674.4 |
| Kitchen | 8 | Forward | 134.24 / 130.95 / 129.46 | 46.90 / 320.35 / 37.75 | 486.7 |
| Kitchen | 8 | Fused | 134.24 / 130.95 / 129.46 | 49.85 / 205.90 / 38.70 | 377.9 |
| Kitchen | adaptive | Stock | 779.32 / 769.70 / 386.05 | 332.65 / 1215.80 / 114.25 | 2062.2 |
| Kitchen | adaptive | Forward | 397.54 / 390.19 / 386.05 | 144.45 / 963.25 / 115.10 | 1488.2 |
| Kitchen | adaptive | Fused | 397.54 / 390.19 / 386.05 | 143.50 / 590.55 / 117.00 | 1115.7 |
| Kitchen | 32 | Stock | 1049.31 / 1033.46 / 517.83 | 438.45 / 1626.90 / 150.45 | 2699.5 |
| Kitchen | 32 | Forward | 536.97 / 523.79 / 517.83 | 188.65 / 1286.85 / 150.55 | 1941.9 |
| Kitchen | 32 | Fused | 536.97 / 523.79 / 517.83 | 190.75 / 791.35 / 150.35 | 1442.2 |

At fixed 32 in Grey, Forward removes most eligible terminal continuations. The surface dispatch falls from 964 million to 500 million arrivals across two images. Fused retains those counts within the table precision. The measured change at that point is inside the surface work. Surface service falls about 501 ms per image against a 474 ms complete mean reduction. Closest and shadow service are similar. The asymmetry matters. It would be incorrect to count another 464 million saved paths against Forward. Service and complete wall clocks are different runs. In particular the Grey eight-path stock and Fused profiles overlap other diagnostics and the adaptive service change does not translate to a similar complete improvement. The kernel summary cannot explain all host gaps.

### Grey failures and sensitivity

The fixed gate jumps from no tier at one path to tier four at eight. Fused differs by at most one display code from Forward in the acquired pairs. Against independent draws their physical errors are nearly identical. This does not imply accurate boundaries. At eight the Grey crop still differs by 91 codes at a pixel where both CPU estimates agree on the displayed code. Even unchanged Forward one-path repeats differ by 27 codes elsewhere.

Several eight-path rearrangements retain tier four while introducing large local differences. Against Forward the peaks include 82 for Tile, 21 for Direct, 12 for Cell and 84 for Subset. Forward and stock repeats at this budget differ within one code of their own initial draw. At (584,1334), pose one, Tile blue increases from 0.04043 to 0.22405. Simply discarding a positive path with other contributions fixed cannot cause that brightening. Even the aggregate count of shadow-shading arrivals is unchanged. Neither observation establishes the actual cause.

The post-selected Subset peak at (412,1526), pose zero, has CPU blue 0.005713 with half split 0.0000065. Both original and Forward yield 0.006404. Subset yields 0.114153. In the surrounding 12², display spatial / motion RMS rises from 7.27 / 8.03 to 9.26 / 11.33 with reference half split 0.22 / 0.32. Reject that delivered image. A single pair cannot identify whether the affected sample was routed incorrectly or changed for another reason. Replay with identical path, lookup grouping, sample order and accumulation.

### Kitchen failures and sensitivity

At fixed 32 the Kitchen profiles repeat the useful effect seen in Grey. Stock, Forward and Fused route essentially the same 518 million shadow arrivals across both images. Forward already removed about 510 million surface arrivals. The subsequent Fused surface implementation saves about 496 ms in listed service, and the separate complete reduction is 497 ms. This numerical agreement supports work inside shading as the main opportunity here. It does not measure a unique causal contribution for each rewrite.

The one-path peak difference between Direct and stock from the smoke test persists in linear red at (2355,648), pose zero. Independent CPU gives 53.641 ± 0.026 half split. Original and Forward give 37.069 and Direct gives 37.111. The missing radiance dwarfs the difference. The same 12² display error of 22.37 across the three illustrates highlight compression. Use linear evidence as well.

Subset again produces the most visible comparative discrepancy. At (2039,992), pose one, CPU green is 0.20134 ± 0.00029 half split. Stock and Forward give 0.18548. Subset gives 0.34561. Patch display spatial / motion RMS worsens from 10.64 / 11.97 to 10.88 / 12.47, against half split 0.18 / 0.24. Subset differs by up to 36 codes and Latehit by 17 against Forward at eight. Fused differs by seven. Own repeats at eight differ by up to seven for stock and two for Forward.

**Fused also fails exactness.** At one path the Kitchen stock and Forward repeats agree with their respective originals. Fused differs from Forward by more than eight codes at 32 pixels, peaking at 22 at (1312,1603), pose zero. In a supplementary post hoc CPU test of the retained *linear* red peak at (2384,1460), pose one, CPU gives 23.705 ± 0.005 half split. Forward yields 28.168 and Fused 27.407. The latter is closer there. This cannot explain the distinct displayed peak. Even the fixed 32 comparison crosses the linear investigation gate near 0.001004. Resolve sample identity before attributing changes to implementation or accepting equivalence.

Among the primed comparisons the earliest pass at every Grey tier is eight. The fastest at that setting is Idle, 589.4/1.70 versus Forward 727.9/1.37 and stock 841.7/1.19. Kitchen only passes the lowest tier. The fastest is fixed 32 Fused at 1769.8/0.57 versus adaptive Forward 1929.0/0.52 and adaptive stock 2534.3/0.39. The resulting 1.09× and 1.43× compare common ceilings. They are weaker than a same-sample speed ratio and do not certify equal appearance. Even the Kitchen half split is substantial. No frontier-wide victory.

The optional two-pose panels preserve one native sample location per output pixel. Left to right they compare stock, Forward, Fused (eight paths each) and the independent 64 + 64 CPU crop. Their 900 ms pose interval facilitates inspection and does not measure playback.

## What actually disappeared

Audit numbers below refer to separate two-state hardware replays. The instrumentation intentionally keeps paths alive, so it can change which prior contacts are available and which lanes run together. Use it to check opportunities and limits. Count actual queue changes again in the ordinary delivered images. A replay cannot certify an unobserved production omission.

### Moving contact rejection earlier

At eight, Early reaches 123.865 / 130.029 million light samples. Only 258,720 / 904,575 proposals pass. Of these 253,811 / 904,167 would have made nonzero queues. Delaying until Latehit exposes 1,672,120 / 10,578,848 proposals on those queues instead. Tile recovers only 242,591 / 688,719 before queue entry. All tested nonzero proposals across these replays agree with hardware blockage. The early producer cannot see contacts learned later in the same batch.

Whole active SIMD agreement on rejection is exceptionally rare. Early has 43 / 21 wholly rejected groups of 3.880 / 4.064 million at its proposal point. Tile has 38 / 18. At Latehit only 159 / 20,081 of 3.858 / 4.046 million agree, while 421,402 / 1,825,933 more are mixed. A lane can avoid a ray while its group still issues traversal. The counter sees the active mask at the test, which may exclude lanes. It does not measure hardware occupancy.

In delivered images Early actually removes 254,115 / 902,481 shadow queue entries relative to Small. Tile removes 242,760 / 685,607. Latehit leaves queue width intact. Positive shadow shading still runs 111.594 / 68.997 million arrivals across the pair in every placement. These losses explain why retiming the same sparse contact hints is insufficient. Price denser emitter-conditioned support before paying per-lane lookup on every possible event.

At fixed 32 the Latehit replay reaches 9.281 / 57.093 million accepted opaque omissions against 493.802 / 517.831 million queues, up from 1.35% / 8.17% to 1.88% / 11.03%. No observed clear conflict. Whole groups still number just 3,941 / 172,494 of 15.431 / 16.182 million. Full cost loses to Small on both 32-path pairs. This is a concrete example where improved relevance with sample count fails to improve paid execution.

### Terminal support and material checking

At 32 paths Cast proposes 493,091,319 / 516,673,793 omissions. The radial version proposes 493,151,249 / 516,905,929, including 191,929,343 / 188,604,158 annular rejections before azimuth. Zero detected sphere losses on surviving continuations after actual sample evaluation and origin setup. At eight, requiring active agreement still proposes 99.645 / 105.801 million. These checks exercise the reconstructed direction and original graph lowering in an instrumented build. They do not replay the exact Fused binary, prove tangent safety, check every weight or include an independent proof of every already-rejected continuation.

The independent flat-UV diagnostic and table counters initially needed separate source setup. A floating lamp field also needed an explicit integer cast for the traffic selector. Both setup failures were corrected before collecting those diagnostics. They did not change timed sources.

The material constructor runs on 124.176 / 130.062 million of 125.034 / 130.947 million eight-path surface arrivals. Textures remain active on 33.234 / 62.221 million. The separate Direct probe takes its flat UV prefix on every one of those textured arrivals. Its loss is not explained by failure to activate. An initial one-path diagnostic film range assumed at most one arrival per camera sample. A surviving terminal can shade again. The corrected check admits two integral counts in that diagnostic, without changing rendering.

**The same-arrival closure check fails.** Re-evaluation through the ordinary graph initially agreed at one path. At eight, 32 Grey and 96 Kitchen arrivals disagree in structure or by more than 0.000001 in a checked optical field. The checker restores the incoming flags and invokes the stock evaluator on the same state. It compares count, flags, recognized types, weights, normals, roughness, IOR, compensation and selected Fresnel fields, and declines unsupported layouts. It does not restore or compare all hidden fields. A mismatch could include state disturbed by observation. Run from separate full copies with per-field and weighted witnesses before trusting any exact closure claim. Even agreement here would not establish equivalence of subsequent fused rearrangements.

### Why fewer table reads did not speed up the host

Count logical scalar accesses in the original one-dimensional interpolation routine and in the held reader during actual graph evaluation. Count executing groups at each such read using a first-active-lane marker. Active fraction divides reads by 32 times those marker counts. Instrumented source activity can change scheduling. These are neither physical transactions nor device occupancy. Reset writes, producer reads, tag and address traffic, instruction fusion, caches and register pressure are separate.

| Scene | Form | 2D calls served M | Leader pairs M | Logical reads M | Issuing groups M | Active fraction |
|---|---|---|---|---|---|---|
| Grey | Scalar | 0 | — | 1738.46 | 54.351 | 100.0% |
| Grey | Cell | 204.55 | 6.40 | 945.63 | 54.351 | 54.4% |
| Grey | Subset | 280.95 | 11.65 | 661.67 | 75.332 | 27.4% |
| Kitchen | Scalar | 0 | — | 1820.87 | 56.933 | 99.9% |
| Kitchen | Cell | 283.88 | 8.88 | 720.66 | 56.933 | 39.6% |
| Kitchen | Subset | 336.63 | 12.20 | 523.19 | 70.221 | 23.3% |

Out of 372.53 / 390.19 million 2D calls, a coherent group can replace roughly 32 pairs by one. The elected lane still issues both endpoint interpolations. Grey Cell reduces logical reads 1.84×, yet issuing groups change by **14 out of 54,350,646**. Kitchen Cell reduces reads 2.53× and adds 56 groups. Partial matching does worse at this level. Unmatched lanes issue a second path. Subset reduces Kitchen reads 3.48× yet adds 23% more source load groups. This isolates a specific implementation obstacle, even without physical counters. Derive fewer expressions *per executing group* or precompute before that dispatch.

Reset-time Curve avoids per-group interpolation on accepted keys. The original dictionary serves just 7,034,991 / 42,861 calls. Many real roughnesses are transformed values such as the square root of 0.05. The exact-key lookup pays on misses. Combined scalar reads rise to 2,096.9 / 2,211.0 million with 65.56 / 69.13 million issuing groups. In addition, each of 16 resets constructs 9,696 coefficients and 101 keys. That is 156,752 writes across the pair plus producer reads. Geometric complexity gives a poor estimate of this problem. The source packets contain only seven / nine distinct material roughnesses.

### Remedy using the actual authored keys

This additional test followed the failed grid. Keep it separate from the prospectively selected sweep. [Grey](hostexec_keys_first.csv) and [Kitchen](hostexec_keys_second.csv) use the same rule. Read each referenced material at assembly. Emit the exact float bits for each uniquely occupied hundredth slot. Disable collisions and empty slots with a negative key. Recompute the host transform on the producer. Test the full key again in the consumer. Do not interpolate across material IDs. Changed light, camera, tint or transform leaves this dictionary valid. A new unmatched key immediately uses ordinary evaluation. A production implementation should bind the small live dictionary as data to avoid source recompilation.

The GPU serves **every observed 2D request** in the probe, 372,526,872 / 390,187,242. This includes 248,351,248 / 260,124,828 Schlick slice requests. Only seven / nine rows need construction. Each reset writes 101 keys plus 672 / 864 values. The measured consuming scalar reads fall to 1,365.93 / 1,430.69 million. Read groups fall to 42.70 / 44.73 million. This recovers about 21% of the counted group work. Each successful lookup still reads a key and usually two coefficients. A separate one-dimensional energy average remains. Equal access counts do not imply equal traffic at different cache locations.

**Full activation does not buy a useful frame gain here.** At eight paths Grey same-source disabled → consuming is 589.5/1.70 → 587.9/1.70, two order means 592.5→590.9 and 586.4→584.8 ms. Kitchen gets worse at 653.4/1.53 → 659.1/1.52, both orders slower. The enabled p95 is 769 / 858 ms and mean peak RSS 1588 / 2130 MB. Reuse the fixed-budget stock and Forward above. Assign no savings from the rest of this already specialized implementation to the dictionary.

Charge the first process of this shared family equally to both routes. It ran disabled first, including a one-frame pilot, and took 5.99 / 7.28 s on the existing system caches. This includes any necessary compilation and launch, without isolating compiler service. Source copying, key extraction and patching adds 37–43 ms per variant. Adding source cost, that common first process and each independent four-frame paid process gives 2262.2/0.44 → 2266.7/0.44 and 2990.9/0.33 → 3007.1/0.33 per useful frame. Extending by 60 observed after-first mean intervals gives 638.0/1.57 → 636.6/1.57 and 737.6/1.36 → 744.7/1.34 over 64. Raw launch columns retain actual order. The cheaper second pilot cannot be claimed as a dictionary gain.

Activation preserves the broad scores but fails exact comparison to its same-build idle control. Peak linear differences are 0.0152 / 0.00835. Against stock, enabled peaks are one / five display codes. Against Forward they reach one / eighteen. A supplemental Forward repeat itself moves twelve / eighteen. The post-selected discrepancies in this supplement both involve the disabled implementation. Grey pose one at (2649,1641) gives red 0.07347 disabled and 0.05834 stock against CPU 0.04906. Kitchen pose one at (1959,1070) gives blue 0.02936 disabled and stock, 0.05035 Forward, against CPU 0.04224. Do not assign a directional quality improvement to the dictionary.

The limiting question has changed. The admission failure is fixed on these packets. The remaining implementation still retrieves two endpoints and validates identity per request. Test binding the exact law once per compiled closure and deriving its slope directly, including accumulated precision effects, against an equally specialized scalar reader. Price source lifetime and ordinary fallback. An unavailable cached key is now only one of several possible costs.

## Decision and open checks

* **Keep the earlier supported renderer and ordinary fallback.** Fused is the lead host implementation for further testing. No production, public SDK or generic Blender default change. The stronger commercial lead is compiling an admitted closure graph with its actual terminal support, while preserving the host sample and MIS law. Conventional compilers can implement similar changes. Isolate distinct value against a production material compiler with identical last-bounce pruning.
* **Insufficiently optimized in these builds.** Independent first-contact hints and shared interpolation can replace real work without reducing the expensive portion of the executing wave. Try short terminal kernels selected by actual emitting domain and lobe, contiguous tables keyed by live material at shader build, and precompiled pipelines with straightforward scalar fallback. Reuse basis coefficients at the consuming closure, before repeated lookup control flow. Retest full shader loading and mixed dispatch costs. No lower bound demonstrates fundamental uneconomics.
* **Unresolved accuracy.** Repeat the exact divergent pixel and sample trajectories with forward direction, PDF, selected light, queue position, compacted state, launch offsets, first hit and unclamped weight recorded on *both* ordinary and compiled paths. Test ownership with independent high precision. Rebind proof checks to the actual production launch without changing proposal history. Check precision near tangency, table cells, degenerate lobes, transformed mesh edges and newly exposed light. Keep ordinary replay variation separate. Require convergence, moving local references and longer normal-exposure blind comparisons before asserting perceptual parity.
* **Unresolved generality and attribution.** No corresponding proof for area shapes beyond the tested spheres, nonblack world, alpha, volumes, additional passes, indirect or arbitrary lobe graphs. Expand only with checked support and equivalent fallbacks. Measure competitive temporal sampling, matched-quality crossings and cold-to-long use on more independent inputs. Repeat isolated profiling with actual instruction, memory transaction, residency, queue and synchronization counters where exposed. Resolve startup reliability and ownership under production APIs. Run a different vendor on the same admitted operation. No simultaneous higher-accuracy 3× result, original-method claim or portable advantage follows here.

## Reproduce

Use [the pinned prerequisites](CYCLES_CONTACT.md#reproduce-and-inspect), including exact Blender build, Apple M5 Pro MetalRT, public development packets, Python, NumPy and Pillow. From `world/strategy`, inspect the retained aggregates with `python3 -B hostexec_review.py`. For a new acquisition set `results` to an empty writable absolute directory. The following uses Bash on an idle Mac on AC. Each source group can cost a substantial first compiler launch. The optional panels go in the results directory. Delete them after inspection. Never point a private cache at existing user data.

```bash
(
  set -eu
  tmp=$(mktemp -d)
  trap 'rm -r "$tmp"' EXIT
  trap 'exit 1' HUP INT TERM
  export ASPECT_DISPOSABLE_CYCLES_CACHE="$tmp/cache"
  clang++ -std=c++17 -O2 hostexec_support.cpp -framework OpenCL -o "$tmp/check"
  "$tmp/check"
  modes='stock forward carrier late cast lane radial constant packed paired combined trim compact small harvest latehit early tile fused direct cellbase cell subset idle prepare curve'
  follow='cellbase cell idle curve small latehit'
  for s in first second; do
    run() { step=$1; shift; python3 -B hostexec.py "$step" "$s" --table "$results/hostexec_$s.csv" "$@"; }
    run check --kinds $modes
    run warm --kinds stock forward carrier small latehit fused direct cell curve
    run time --levels 8 --kinds $modes
    run stabilize --levels 8 --kinds stock forward fused $follow
    run primed --levels 1 adaptive 32 --kinds stock forward $follow
    run primed --levels 1 adaptive 32 --kinds fused
    run images --levels 8 1 adaptive 32 --plate "$results" --kinds $modes
    if [ "$s" = second ]; then run peak --kinds stock; fi
    run audit --levels 8 --kinds audit_early audit_tile audit_latehit
    run audit --levels 8 --kinds countcell countsubset trafficbase trafficcell trafficsubset
    run audit --levels 8 --kinds countcurve trafficidle trafficcurve
    run audit --levels 8 --kinds countdirect materials closurecheck prooflane
    run audit --levels 32 --kinds proofcast proof audit_latehit
    keys() { step=$1; shift; python3 -B hostexec.py "$step" "$s" --table "$results/hostexec_keys_$s.csv" --levels 8 --kinds "$@"; }
    keys stabilize keyidle keycurve
    keys audit countkey traffickey
    keys images stock forward keyidle keycurve
  done
  python3 -B hostexec_review.py --tables "$results"
)
```

The same workload can be grouped by step across both rooms, as in the recorded run. Compiler caches, thermal state, asynchronous specialization and queue order vary. Every source row pins the input and kernel tree. A matching hash across selectors is expected when a single compiled family uses live switches. A whole clock row uses the mode and level. The separate refresh rows are eight-path immediate pilot repeats. Image, repeat and audit rows are independent runs, never spliced into rates. The optional one-path activation checks in the original tables can be repeated with the same audit command and the listed mode names.
