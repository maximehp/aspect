# Partial spherical visibility with a signed hardware correction

[World integration](../engine/finite.metal) · [compiled controls](../engine/source_partial.metal) · [operation replay](signed_light.py) · [earlier aperture](COLLECTIVE_LIGHT.md)

Test whether predictable visibility can be integrated **before** resolving an arbitrary union of shadows. Actual hardware rays still query the entire scene for the residual. All changes are opt-in on flat opaque hard-ray packets with spherical sources. No change to default transport or claim of SDK readiness.

## Common estimator

For a sphere of radius R at distance d > R, write c = √(1−R²/d²), cap = 1−c and q = (1−cos θ)/cap. Uniform q and azimuth turns on the unit square give uniform solid angle. Let F include both material horizons, cosine, the varying World diffuse and GGX response and binary segment visibility at the displaced launch. In the shader F carries π times the BRDF. Its normalized expectation multiplies intensity by 2/[π d²(1+c)]. This follows by multiplying the source radiance I/(πR²) by the cone solid angle 2π cap and removing that extra π. Interior receivers use ordinary cosine sampling. Wide sources with R/d > 0.5 keep randomized conventional quadrature.

Condition on all data used to build a cheap prediction H and choose a positive production count n. With respect to the normalized source measure, p is the marginal sampling density of each production site. Evaluate

    integral(H) + mean[(F − H) / p].

Full support and fresh uniform random shifts conditional on the pilot give the desired expectation by linearity. Sites within a shifted lattice need no mutual independence. Negative residuals remove spurious light, positive ones restore missing support. Retain signed RGB until downstream display. Display clipping, tone mapping and adaptive history need separate checks. A zero pilot never certifies darkness.

This identity concerns the continuous linear expectation under ideal randomization. Actual Metal uses deterministic finite hash shifts and floating point. One seed and derived streams do not prove independence, exact zero bias, convergence at fixed seed or coverage below representable precision. Report observed errors, including clipping. The target inherits World endpoint offsets, material models, sampling of other effects and camera coverage. Binary visibility charges opaque overlaps once. An arbitrary pilot blocker need not be first. No transferable ordered ownership or wavelength-dependent transmission is inferred.

## Two ways to compile the same blockers

Each receiver-light call independently requests up to two distinct opaque pilot triangles using any-hit hardware. This also works when the older angular candidate list would overflow. The bounded representation refreshes from current transforms and materials every evaluation, including actual secondary consumers. All remaining geometry stays in the ordinary acceleration structure. No stale interval or light history survives an edit.

* Methods 10–13 compile four equal-area horizontal rows under a concentric square-to-disk map. In each row intersect the projected edge inequalities of each candidate at the row centre to get two horizontal intervals. This linearizes launch displacement and ignores the square warp in prediction only. Integrate their union by subtracting overlap. The resulting visible fraction multiplies the centre-direction material response. Method 10 samples the signed correction uniformly. Method 11 takes half the density from uniform sampling and divides the rest equally over four clipped windows around the interval ends. Sum **all** overlapping densities. Method 12 also reduces production on flat predictions. Method 13 adds [angular discovery](COLLECTIVE_LIGHT.md) to reduce counts on complete predictions. A constant control there cancels algebraically. These four methods use up to four pilot rays and a fixed sixteen scalar interval endpoints per receiver-light pair.
* Methods 14–15 replace row fitting with two triples of homogeneous edge equations. Conditional on azimuth, direction has form cos θ (k + t tan α e), t in [0,1], with α the cone angle and e a transverse unit vector. Intersect three linear inequalities in t for each triangle. Transform interval endpoints to q using cos θ = 1/√(1+t² tan² α). Union length in q gives the exact radial integral of the approximate binary mask at this azimuth. Method 14 takes a uniform radial correction. Method 15 moves a quarter of density into overlapping radial boundary windows, and halves production in partial cases above the minimum. Its timing and variance therefore conflate allocation and targeting. Both reduce effort after all-clear pilots or whole-block predictions. They integrate arbitrary continuous azimuth **in expectation**. Geometry projection and fixed material in the control remain approximate.

## Optimized surviving support, method 16

The first tests showed failures when undiscovered blockers darkened an apparently clear region. Subtracting a poor prediction can add noise to darkness. Method 16 uses two pilots, retains full production on unresolved no-hit results, and samples **conditional on the remaining radial support**. This evaluates the same kind of analytic interval union while avoiding the noisy additive estimate in predicted openings.

For each proposed triangle require the plane to separate displaced origin and entire sphere with endpoint margins. For an oriented edge normal e and endpoint distance l, require

    e·(k + t tan α direction) > e·launchOffset / (l cos θ).

On the near sphere, (d−R)c ≤ l cos θ ≤ d. Use the larger right hand side at those bounds. This shrinks the blocked interval inward. Triangles failing plane separation contribute no interval. The implementation guards approximate predicates with a repair estimator even when the real-arithmetic exclusion should hold.

At azimuth φ, let D be the predicted blocked union, S its complement, m the length of S. Integrate the radial constant contribution m H. Draw q uniformly on S by scaling by m then skipping the merged intervals. The signed term m(F−H) reduces algebraically with m H to **m F**, avoiding cancellation. Empty S generates no such query. Average over the shifted azimuth lattice. Add one original full-cap site times the indicator of D, evaluated with ordinary hardware if it lies inside D. Reusing the first fresh production site for this term is valid because it has the original marginal conditional on the pilots. A whole-block prediction retains one full-cap check. Even erroneous exclusions thus have support. A rare positive repair can have large variance, and a fixed single check can leave a variance floor as n increases. Increasing accuracy requires increasing that budget if disputed contacts occur.

For earlier list-certified clear small caps with smooth response and no horizon crossing, integrate constant material times the true cosine, whose cap mean direction is (1+c)k/2. Trace fresh signed full-scene corrections for varying material or visibility, at least two and otherwise floor(n/16). All other uncertain cases can use ordinary ray evaluation. Pilot triangles, interval coefficients and support predicates are receiver-dependent. No grid of prepared illumination or visibility values is interpolated.

## Reproduce

Use the public Truck Town dependencies from [moving lights](FINITE.md) and the pinned World Python environment. From the repository root, run each command separately. They discard temporary binaries, logs and captures.

```sh
python3 -B world/strategy/signed_light.py algebra
python3 -B world/strategy/signed_light.py paired --methods 102 116 117 --counts 64
python3 -B world/strategy/signed_light.py shutters --methods 1 10 14 15 16
python3 -B world/strategy/signed_light.py linear --methods -1 0 1 2 3 10 11 12 13 14 15 16 102 116 117 --counts 16 64 256
python3 -B world/strategy/signed_light.py operation --methods -1 0 1 2 10 13 14 16 102 116 117 --counts 16 64
python3 -B world/strategy/signed_light.py setup --methods 10 13 14 16 --counts 16
python3 -B world/strategy/signed_light.py subset --methods -1 0 1 2 14 16 102 116 117 --counts 16 64 256
```

Here −1 means tuned opaque hardware spiral, 0 the previous aperture, 1 randomized hardware, 2 adaptive independent production, 3 biased stopping. Actual engine flags are `--emitter-samples N --emitter-opaque --emitter-method M --emitter-seed S`. Omit method and seed for −1 and 0. Add `--emitter-aperture` for 0, 13 and 16. The optional `--emitter-coherent` shares the shift spatially. In this harness only, add 100 to the method number for that option. Method 17 (or coherent 117) exists only in a disposable ablation build. It retains method 16's angular lists, pilot discovery, whole classifications, no-hit fallback and nominal budget. At the remaining partial sites it substitutes ordinary hardware quadrature for the radial union and repair. The compiler can discard coefficients no longer consumed. This measures the marginal value of **the partial operation**, including its compilation and scheduling differences. New modes require opaque input. Unsupported configurations fail explicitly.

## Relation to prior work

[Line sampling for direct illumination](https://graphics.cs.kuleuven.be/publications/BD2016LSFDI/) already exploits analytic integration along a family of lines. [Combining point and line samples](https://cs.dartmouth.edu/~wjarosz/publications/salesin19combining.pdf) is particularly close prior work. [Monte Carlo visibility theory](https://www.cim.mcgill.ca/~derek/files/Ramamoorthi-ATO-2012-02.pdf) studies visibility sampling. [Control variates, stratification and importance sampling](https://pbr-book.org/4ed/Monte_Carlo_Integration/Improving_Efficiency) are established tools. The candidate implementation combines bounded hardware discovery, an inward radial union on a spherical light, explicit endpoint repair and a conventional hardware consumer. Originality is unresolved. Porting needs tagged triangle hits, a numeric light and BRDF convention, geometry access and efficient any-hit queries. The radial algebra itself is independent of Metal.

## What each measurement charges

See the [dynamic cost and physical frontier](SOURCE_FRONTIER.md) for complete 4K frames, independent Cycles image comparisons and temporal competitors. The following separate GPU diagnostics use the same public external packet, including its moving light radii. They preserve the ray origin rule, near sphere endpoint, material and opaque binary query semantics. They do not measure gameplay, presentation or input latency.

* **Operation.** Capture actual primary receivers at native 3840 × 2160, retaining one 16 × 16 square per 32 × 32 tile. As in [earlier aperture replay](aperture_replay.py), an overdrawn slot attempts to retain its first writer. No synchronized nearest-owner guarantee follows. Evaluate both lights in a separate compute dispatch, store linear RGB, charge all receiver-local preparation and all fallback. Report GPU command service averaged over states 1–16 after warming state 0. When a light-side index is involved, also rebuild it in that command. Common acceleration structure, receiver capture, camera, composition and host costs are charged in complete frames only. Shader scheduling differs from raster. No replay speedup implies a whole-frame speedup.
* **Setup.** Keep receiver preparation alive with an output checksum in a disposable shader, omit the main production loops at supported sites. This estimates pilot traversal, dynamic coefficients, branching and fixed dispatch cost including writes. Any unsupported ordinary fallback still runs, as does the direct list whole-block check in 16. Register pressure and compilation change. Do not subtract this clock from production.
* **Overlap subset.** On pose 0 an offline selection takes up to two distinct hits from four pilot sites. Require another actual displaced finite segment intersecting **both** triangles on a separate algebraic plane and barycentric-side test. No nearest order inferred. Select the two-light receiver record if either light qualifies. Freeze their exact floating-point inputs and replay those records in original order on an ordinary build that cannot use the selection proof for visibility. Report the mean of 24 commands after one warmup. This small fixed-pose subset is cache-friendly. Full light-index construction charged to it alone is the unamortized upper cost case. Neither subset selection nor compaction is a proposed production optimization.
* **Linear.** Freeze one exact receiver record per 32² tile at pose 0. Use 128 shifts per active record. The same-model reference averages 128 differently seeded randomized hardware evaluations of 256 sites each. Report per-channel RMS of linear RGB, distinguishing spread around each pixel's own mean from disagreement against this finite reference. A separate seed selects the overlap subset by observing the same two-triangle crossing in at least one replicate. The optional paired resampling interval resamples whole shifts, conditioned on these receivers and this reference. It estimates variability of this finite experiment. No independence across pixels, physical model validation or perceptual guarantee follows. Deterministic modes have zero replicate spread even when inaccurate. Shutter tests add an independent axial integral and [Cycles](SOURCE_FRONTIER.md) checks real images separately.
* **Inward predicate.** A double-precision check against displaced segment intersections and independent barycentrics covers 131,072 directions through 128 random pairs of triangles in parallel planes. Of these 6,333 cross both blockers. All 46,634 predicted exclusions are blocked. Four additional blocked samples remain for correction. This checks the algebra in that family, without establishing general floating-point safety.
* **Correctness only.** The synthetic two-shutter check fixes an axial receiver and shifts across 1,044,480 seed indices. It independently integrates the visible azimuth fraction at 262,144 midpoint cosines, retaining displaced segment endpoints and varying Fresnel. Width .165, width .003 and overlapping opaque shutters respectively exercise a broad opening, thin positive supply and physical darkness. Nominal standard errors describe the finite hash sample assuming independent draws. This fixture supplies no performance evidence.

Godot Fast point on this application previously measured 3.369 ms (297 FPS, battery). Different power, shadows, synchronization, material and source shape preclude a finite-source speed ratio. No matched external interactive sphere benchmark exists here. Compare the tuned in-engine controls and independent physical discrepancies separately.

## Measured costs

M5 Pro, native Truck Town. Paired frame runs checked AC at both ends. Operation and setup runs checked AC at each start. Compared source fingerprint starts `d892de527dd28401` before disposable instrumentation. Use the linked frontier for full-image fidelity and its own build identity. In this additional same-pilot comparison, two fresh traversals of the same 24 dynamic states (0–7, 25–32, 48–55) reverse the configuration order. All three routes use coherent shifts and seed 37. The clock spans first update to final offscreen completion, including gaps. It excludes prior loading, display and gameplay.

| 64-site budget | Complete ms (FPS) | Two means ms | p50 / p95 / p99 ms | GPU ms | Peak Metal MB |
|---|---:|---:|---:|---:|---:|
| Conventional adaptive | 53.243 (18.78) | 52.49 / 54.00 | 39.17 / 88.33 / 107.23 | 52.84 | 130.2 |
| Same-pilot ablation | 129.796 (7.70) | 128.22 / 131.38 | 125.62 / 153.92 / 166.75 | 129.37 | 134.1 |
| Surviving support | 143.186 (6.98) | 145.57 / 140.80 | 139.79 / 160.21 / 169.58 | 142.76 | 134.1 |

The radial branch costs 10.3% more overall than removing it at this budget. Adaptive hardware completes 2.69× faster, with different allocation. Godot point is 42.5× faster than surviving support under the incompatible conditions above. The additional storage comes chiefly from the same 3.87 MB angular index as the earlier aperture. The pilots and intervals add no persistent scene storage. Compiler spill traffic and occupancy remain unmeasured.

Across the replay's mean 1.773 million active records per state, the setup checksums take 2.308 ms for method 10, 2.536 ms for 13, 2.253 ms for 14 and 2.201 ms for 16. For 16 the checksum without rebuilding the index takes 1.867 ms. Setup touches at most four pilot rays per eligible receiver-light evaluation (two for 16), independent of target count. Dynamic geometry and lights invalidate the angular index every frame. Work there scales with triangle-light pairs and projected footprints. All local coefficients are freshly bound and evaluated in registers or compiler-managed temporary storage. The structural shader is specialized at startup. Nothing amortizes radial clipping over the increasing number of azimuths.

| Two-light operation, discovery included where applicable | 16 sites GPU ms | 64 sites GPU ms |
|---|---:|---:|
| Tuned opaque spiral | 9.72 | 38.22 |
| Earlier aperture | 7.78 | 29.91 |
| Randomized hardware | 11.08 | 43.05 |
| Adaptive | 8.90 | 27.21 |
| Four rows, uniform correction | 14.18 | 49.73 |
| Adaptive rows plus aperture | 9.84 | 30.40 |
| Radial signed | 9.80 | 31.77 |
| Surviving support | 12.52 | 41.67 |
| Coherent adaptive | 7.80 | 22.11 |
| Coherent surviving support | 10.18 | 33.42 |
| Coherent same-pilot ablation | 9.85 | 32.36 |

Only setup remains roughly fixed by construction. For each additional nominal site from 16 to 64, measured operation cost rises by 0.30 ms for coherent adaptive and 0.48 ms for coherent surviving support over this workload. No measured savings from radial integration at the same budget. These are one traversal each and the subset of receiver inputs is regenerated per build, unlike the frozen overlap and variance inputs.

### Independently detected overlap

One pose-zero selection found 3,747 records with a verified two-blocker crossing. Timing below uses those same compact records, including both lights. The 64- and 256-site rows started on AC. A temporary battery transition during the earlier 16-site sweep excludes that sweep from comparisons. No continuous frequency or power trace is available.

| Method | 64 GPU ms, prepared / rebuild | 256 GPU ms, prepared / rebuild |
|---|---:|---:|
| Randomized | .710 / same | 2.827 / same |
| Coherent adaptive | .526 / same | 1.935 / same |
| Radial signed | .711 / same | 2.729 / same |
| Coherent surviving support | .986 / 1.396 | 3.814 / 4.236 |
| Coherent same-pilot ablation | .955 / 1.345 | 3.700 / 4.175 |

Even charging the index elsewhere, the surviving-domain implementation costs more here than either ablation or adaptive. This mask detects some real overlap, including blockers irrelevant to the visible boundary. It does not isolate all penumbrae or imply two-blocker complexity everywhere.

### Linear agreement and local risk

Pose zero yielded 6,969 active fixed records. The independent-shift hardware reference has half-split RMS .000121. The repeated overlap search identified 663 records. This is a broader mask than the timing selection, which uses one realization. Both charge the second light's error as well. Of all records, 4,159 have two distinct pilot hits in over a fifth of realizations on at least one light. Distinct triangles often occupy different parts of the source. Merely finding two hits does not certify overlap.

At 16 sites, four-row uniform correction gives total RMS .01734 versus randomized .01634. Moving half the density to predicted edge windows raises it to .02143, even at the same production count. Aggressive flat allocation raises it again to .03308. Adding angular discovery gives .03326. Signed radial yields .02666 and radial edges with lower allocation .03040. Thus sharper proposals and more geometric information can increase variance on real workloads. Prediction error matters most when the estimator downweights support absent from its pilot. In the four-row uniform run the per-light **sum** of signed corrections is negative in some channel on average 1.345 times per two-light record, positive .430 times. These are overlapping events. A large volume of negative corrections suggests missing occluders or overbright material surrogates.

For ordinary spatial shifts, method 16 at 16 nominal sites scheduled 21.62 production candidates per active two-light record, before horizon rejection and excluding pilots. Over 128 shifts, the instrumented run classified 421,120 receiver-light calls for the clear cosine control, 537,320 for radial integration and 132,875 for a whole-dark check. No positive contribution appeared in those whole-dark checks or 41,870 excluded-domain repairs. Repeated shifts of the same geometry do not certify exceptional contacts elsewhere.

Total linear RGB RMS × 1,000, all / observed overlap. Smaller is better.

| Method | 16 | 64 | 256 |
|---|---:|---:|---:|
| Opaque spiral | 9.2501 / 3.2649 | 3.9850 / 1.4798 | 1.2959 / 0.5347 |
| Earlier aperture | 9.1959 / 3.2539 | 3.9832 / 1.4737 | 1.2958 / 0.5348 |
| Randomized hardware | 16.3377 / 4.2940 | 5.6231 / 1.4671 | 1.8006 / 0.4492 |
| Coherent adaptive | 26.1271 / 10.3809 | 11.0500 / 4.7086 | 9.3505 / 4.6651 |
| Radial signed | 26.6558 / 9.3823 | 9.2188 / 3.0282 | 3.0660 / 0.9989 |
| Surviving support | 16.3260 / 4.1535 | 5.6195 / 1.4461 | 1.7991 / 0.4223 |
| Coherent surviving support | 16.1962 / 4.2116 | 5.7530 / 1.4505 | 1.8581 / 0.4321 |
| Coherent same-pilot ablation | 16.2009 / 4.2562 | 5.7545 / 1.4623 | 1.8587 / 0.4374 |

At 256, the ratio of randomized hardware mean squared error to surviving-support error has a paired 2.5–97.5 percentile range of .999–1.004 overall and 1.014–1.251 in observed overlap. Thus the overlap gain warrants investigation, though uncertainty in the finite reference and choice of mask remains. On coherent shifts, removing radial integration raises the overlap RMS only from .0004321 to .0004374. The nominal 64-site adaptive comparator is much faster but less accurate. The earlier 64-site aperture beats coherent surviving support on overall RMS while narrowly losing on the overlap subset. A single ordering by cost or average error would hide this crossing.

For an illustrative simultaneous linear ceiling of .006 overall and .0015 in observed overlap, the earlier aperture at 64 qualifies at 29.91 ms of dynamic replay. Coherent surviving support also qualifies at 33.42 ms, as does its 32.36 ms ablation. Coherent adaptive at 64 fails both. These are the tested settings only. The errors come from one separate frozen pose. This comparison cannot establish equal physical or perceptual quality over the moving sequence.

### Narrow opening and display clipping

At 16 nominal directions the independent broad and thin references are .09812231 and .001758168. The third reference is exactly zero. The table gives linear standard deviations across shifts, followed by the mean that would result from clipping each thin or closed estimate to zero before averaging.

| Estimator | Broad SD | Thin SD | Closed SD | Thin clipped | Closed clipped |
|---|---:|---:|---:|---:|---:|
| Randomized hardware | .011871 | .004554 | 0 | .001757 | 0 |
| Four rows | .010919 | .006054 | .000997 | .002977 | .000082 |
| Radial signed | .006856 | .002645 | .001565 | .001968 | .000108 |
| Radial edges, lower budget | .011507 | .005037 | .003085 | .002189 | .000188 |
| Surviving support | .009311 | .002165 | 0 | .001758 | 0 |

Method 16 returned .09812622 and .001758402 (nominal SE .00000911 and .000002119), and zero for every closed realization. The thin variance is **4.42× lower** than randomized hardware at the same nominal direction count, before charging pilots, repairs and GPU cost. Method 14's thin mean before clipping was .001757448. Its signed draws range from −.02583 to .02665. Clipping raises the apparent mean by about 12%. The additive representation is mathematically inadequate as a guarantee of zero displayed leakage after rectification. Its linear identity remains valid under the stated assumptions. Conditional resampling avoids this particular failure on the fixture. A single shift can still miss a thin contribution. No corresponding Godot finite source exists here.

## Decision and open checks

Keep the experiments opt-in and the previous continuous aperture as a competitive control. Representation size stays fixed with accuracy. Runtime still pays projection and clipping for each azimuth on partial support. The real-scene ablation shows insufficient execution benefit. No economic lower bound excludes better implementations. The general transfer claim remains inconclusive.

The most useful next test is to distinguish **exposed** opening boundaries from buried overlap before paying for radial work. A compact analytic mass and sampling transform shared across neighboring receiver origins could remove per-direction clipping. Require evidence that the discovered boundary actually determines delivered light. Retain full-support repair, increase its quota where disagreement occurs, compare preparation against both coherent adaptive and the older aperture, and test on an external scene with substantial moving positive slits. More fixed-width edge windows alone have no support here.

Still missing or unverified are exact finite-shift independence, floating-point contact safety, error through repeated transport and clipping, same-binary ownership at the previous four-site black pixel, hidden and reflected moving boundaries, masked and instanced geometry, live game inputs, other lights and materials, angular-list scaling, hardware portability, perceptual matching and independent reproduction. Check direct plus receiver transport on the same dynamic path before combining gains. Keep earlier [aperture obligations](COLLECTIVE_LIGHT.md) open. No joint 3–5× or standalone commercial advantage is established.
