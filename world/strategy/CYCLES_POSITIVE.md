# Positive contributions in the Cycles direct-light kernel

[Prospective protocol](CYCLES_POSITIVE_PROTOCOL.md) · [SDK contract](../../sdk/RADIANCE.md) · [Prior host study](CYCLES_CONTACT.md)

**Keep stock sampling. Investigate terminal ray rejection separately.** The strongest complete improvement here came from removing forward paths with no possible remaining emitter. It removed nearly half the closest queue and reached 1.27–1.34× unmodified Cycles at 32 paths. Previous Spatial was near stock. Integrating a prediction helps some deliberately thinned estimators, yet none beats ordinary rejection on the tested combined error gates. Extreme differences and sampling uncertainty still matter. No simultaneous 3× higher-accuracy win.

[Rates](#charged-host-results) · [Images and costs](#what-reaches-the-image) · [Open checks](#open-tests-and-disposition) · [Reproduce](#reproduction)

This is a private runtime overlay for the exact upstream host and public packets in the prior study. There is no installation change, shipped Blender tree or persistent render cache. Keep upstream Blender Foundation Apache-2.0 kernel notices on disposable derivatives. The adapter and reproduction scripts stay outside the independent component.

## Contribution contract

Use the direct-only camera packet, zero clamping and no denoising, custom passes, alpha, transmission or indirect bounces. The stock engine evaluates actual camera geometry, textures and closure construction before these hooks. The cheap basis adds diffuse closure weights and integrates a complete uniformly emitting sphere on the active normal, then modulates the result by a nearby strip's observed visible frequency. This ignores glossy peaks, MIS, horizon clipping and visibility detail in the *predictor*. The paid residual still executes the host's full direct path with those terms and all of its own termination cases. Errors in the predictor change noise. Do not export a predictor as a physical certificate.

## Source placement and ownership

* [sphere_lights.py](sphere_lights.py) selects actual spheres before launch. See [the physical correction](SPHERE_LIGHTS.md). The adapter requires the earlier binary and source fingerprints, exact public packet, default one Apple M5 Pro device and factory direct-only settings. Its source copies are temporary. No replacement of the installed application, user preferences or ordinary Blender cache is required. OS driver caches remain uncontrolled.
* [cycles_moment_patch.py](cycles_moment_patch.py) instruments a private source copy. A test-only selector travels in each lamp's maximum-bounce field, 201 and above. In this reviewed zero-bounce packet that field only rejects a bounce count above the supplied value. Every compared path is below all those limits. Both lights receive the same code. No production API should overload this property. The shared diagnostic implementation pays its branches. Use the unchanged application as the practical comparator and explicit implementation controls for attribution.
* The [opaque epoch contract](CYCLES_CONTACT.md#spatial-follow-up) and its private-state limitations apply. No additional allocation or synchronization is hidden in the headers. A 4×4 pixel tile and lamp select one bounded atomic word. A sentinel and at most four recent outcomes approximate visibility. Concurrent replacements can lose observations. A reader cannot observe a torn record and never uses it as a geometric proof. The scheduler resets the complete usable prefix before the next batch, including after edits. Bounds depend on the allocated reset extent and never on surviving queue size. Opaque self still uses the final slot. The compaction exclusion protects the reserved first slot. This is a private version-specific prototype. Ship only with explicit host allocation, reset, scheduling and negotiated feature contracts.
* Only the combined film and its adaptive auxiliary accumulation are supported. Each signed term reaches the same sample and output before any display transform. Blocked or failed residuals contribute zero while their signed correction is already present. Separate surface emission and camera work stay unchanged. No conventional negative clamping is compatible with this split. This packet disables sample clamping. The path weight enters both predictor and paid result once. There is no assertion about signed labels, arbitrary auxiliary passes, indirect paths, linked lights, volume, transparency, animation blur or host denoising. The scripts reject packet drift. The runtime overlay must stay inside this controlled harness.

## Estimators

Let Y be the complete conventional direct sample. Its light selection, conditional direction, BSDF and MIS factors, shadow transmission and all possible zeros belong in Y. The selected branch keeps the upstream tree choice, then hooks before sampling the actual endpoint. Other surface emission never enters the predictor. A mixed integer hash of pixel, sample and seed supplies separate streams for residual survival and the randomized lamp comparison. Uniformity and independence are assumptions. The hash, scheduling, finite precision and adaptive stopping do not prove them.

1. Thin uses zero as B. Total adds approximate visible contributions from both lamps before any light draw. Pick conditions on the chosen lamp and divides its integrated term by its original selection probability. Each writes B on half the samples. The rest write −B plus twice Y. The signed split applies even before light rejection, a terminator, a failed BSDF or a blocked shadow. Under independent survival the conditional mean stays Y for any B. Extra conditional variance equals (Y−B)², hence thinning can only pay via reduced work. Safe retains full evaluation except when at least three recent observations agree and either all were dark or the cap is small and wholly above the horizon.
2. Sum treats lamp identity itself as a source of variance. Let Bᵢ be each approximate visible cap integral. Compute the true Cycles tree probabilities qᵢ and retain those inside its ordinary MIS and throughput. On a valid pair draw lamp i with probability pᵢ on an explicitly rounded 24-bit grid. Deliver ΣBᵢ − Bᵢ/pᵢ plus qᵢYᵢ/pᵢ. Conditional on prior observations and the other random dimensions, averaging the fresh draw leaves ΣqᵢYᵢ. Unlike pure thinning, this can reduce variance at fixed sample count. Set Bᵢ=0 for weak or unsupported qᵢ below 0.04. Reject unsupported probability tables, mismatched lamp IDs, invalid moments and excessively small positive selection mass. Execute ordinary tree sampling on rejection. Random keeps the same randomized selection without the signed term. Less samples a residual on half the admitted requests and doubles both selected terms when active. Guide mixes estimated positive magnitude with the original distribution, retaining support. Proposal isolates that importance change without the signed term.
3. Fast shares the host tree admission and the two extrema evaluations across both probabilities. It recognizes a pair in a common leaf or two singleton children under the same parent, possibly below an empty distant sibling. It computes maximum-importance and minimum-importance probabilities together, with a uniform fallback among strictly positive upper bounds when all lower bounds vanish. Other tree layouts keep the separate full PDF walks. The caller restricts this operation to two finite lamps, no emissive surfaces or background energy. Generalization requires explicit remaining emitters and their selection mass. Cold disables learned visibility. Shrink halves both integrated predictions.

The two-lamp specialization exploits a shared host computation. The moment identity, control variate, independent thinning and importance mixture are standard mathematics. A transferable advantage would require measured savings beyond competent use of those methods. The current interface never claims an opening is dark solely from history.

## Intersect a contact with the selected spherical light

The [lens operation](../../sdk/RADIANCE.md) returns an integrated angular vector, independent of the host material. The private `cycles_lens.metal` consumer retains the real two-emitter tree. A paid opaque MetalRT query can leave one packed triangle identity for later launches. For the actual current receiver, rebind its three vertices, require a separating plane before the emitter, and orient its edge normals towards the blocked interior. For a spherical lamp wholly above the normal horizon, an edge can contain the whole cap, miss it or cut it. Skip an empty or completely blocked prediction. A single crossing gives the ideal exposed moment *for that triangle*. When multiple edges cross, use only the strongest restriction as a model. The real ray still sees every triangle and Cycles' own offset.

Let q be the selected lamp probability, Ω its solid angle, W the product of current throughput, diffuse closure weight and lamp radiance divided by q. Let n be the shading normal and V the angular halfspace predicted to survive. Define B as W times the dot of n and the SDK's normalized angular vector. For an ordinary uniform direction ω define C as W (Ω/π) max(0,n·ω) on V and zero elsewhere. Its integral in expectation is B. Y is the *complete* ordinary selected next-event result, including the possibility of zero. Add B−C immediately and leave Y on its normal path. Thus obstruction overlap, ignored cuts, MIS, gloss and actual material differences remain in the signed correction. An absent law leaves the host evaluation. No positive visibility certificate is required.

* Angular uses new uniformly hashed angles with the same terminal test and contact export. Arc adds the model. Whole keeps the admission test but substitutes the complete cap. Polynomial changes the angle primitive. Queue keeps original host angles without the correction. Sobol keeps those angles with correction and can correlate history with the next draw.
* Halfarc writes B and omits endpoint generation, directional material evaluation and the actual shadow on half the admitted draws. The rest contribute B+2(Y−C). Halfzero uses identical survival without the predictor. These do not eliminate the host camera sample, surface construction, lamp choice or forward BSDF sample.
* Redraw replaces a predicted dark draw once with probability one half. The density relative to uniform becomes g=1+(d−D)/2 where d is the integrated dark fraction and D the final dark indicator. Thus g is at least one half, retaining support even when the prediction is wrong. Use B+(Y−C)/g and preserve nominal densities inside the host's complementary MIS terms. Importance makes the same proposal without B or C. The redraw branch assumes a valid normalized uniform sphere draw on every admitted lamp. Any future API allowing a stochastic early rejection there must disable or rederive that branch.
* Learn can construct a cut even without a satisfactory triangle. Retain the latest quantized dark and open directions in the local axial frame, normalize to the current lamp and bisect on the unit sphere. A poor, stale or colliding suggestion affects variance and has no authority to skip the residual. Mixed prioritizes one-crossing geometry and halves the approximate predictor otherwise. Models, ordered specialization and redraw are optional controls. The tables identify those measured.

These identities concern fixed-length estimation with fresh independent random dimensions and ideal arithmetic. Philox-class stream independence, exact discrete cone probabilities, correct rounding of geometry, history independence with host sequence reuse and unbiased adaptive stopping have **not** been established. The compact 32-bit avalanche mixer uses the conventional lowbias32 multipliers associated with Chris Wellons. The cut and coin salts avoid deliberately reusing a coordinate. They are deterministic approximations to distinct uniforms. The regular fixed-length signed film is the relevant quantity. Negative contributions must survive accumulation. Display clipping, filtering, pass clamping, adaptive termination or denoising can change means.

### Host limits and the ordinary control

Forward tests the *actual queued* reflective ray only after continuation generation in the terminal opaque bounce. If its supporting line misses both padded spheres by the same perpendicular-distance test as upstream, no forward emitter can be hit. Other intersections and background return black in this pinned packet. Terminate before the next closest queue. Retain all possible lamp hits with ordinary occlusion, BSDF/MIS and light evaluation. The 10⁻⁵ world-scale pad is a numerical precaution without a general rounding proof. This is conventional specialization for direct-only work, separate from an integrated prediction. Only the lens family combines it with contact acquisition.

Use the exact binary, source digest, direct packets, private copies, single-device Apple M5 Pro scheduler and build checks of [the integration](CYCLES_CONTACT.md). Reject active extra film outputs (the factory Cryptomatte accuracy switch alone requests no output), nonzero ambient or emitter surfaces, masks, transmission, denoising, clamping or extra bounces. The lamp bounce ceiling carries a mode number well beyond this packet's reachable depths. Camera-path combined radiance includes a separate signed write and the ordinary surviving contribution. Adaptive film sees those writes. Never enable this overlay in a general project. Other passes, categories, light groups, minimum-bounce effects, shadow catchers, linking, volumes and transparent traversal would need different accounting. Keep original forward MIS weights. Scaling only the downstream throughput of retained corrections leaves original sample admission unchanged.

The opaque epoch, reset, immutable capacity and compaction exclusion are inherited from spatial contact reuse. At most 1,048,576 existing slot-zero object words are repurposed. The first primitive word remains capacity. In the cut overlay reset also clears primitive words 1 through capacity−1. Only the optional directional model writes those extra words. Cell index is floor(pixel/4) in both axes, then lamp, modulo capacity (or modulo capacity−1 plus one for extra words). Queries and updates use relaxed atomic whole words. Races can lose an observation without tearing its fields. No unvalidated hit is promoted to ground truth. In the triangle model a reset precedes every new geometry binding, including new animation states. Unrepresentable IDs leave history unchanged. Transparent and unsupported paths require stock operation. For shipping, own explicit versioned buffers, pass an independent selector, preserve full film semantics, validate reset/compaction on every host and implement independent residual dimensions. No application or project preference change is needed here.

## Charged host results

[Grey](cycles_moment_first.csv) and [Kitchen](cycles_moment_second.csv), stock Blender 4.5.2 Cycles, MetalRT on the same Apple M5 Pro on AC. Both are adapted public packets with two finite lamps, edited materials, changing geometry, materials, camera and light. Opaque direct-only, including complementary forward MIS. **Explicit spheres on every side.** See [shape correction](SPHERE_LIGHTS.md) before reusing any historical result. Stock is the upstream control, Spatial the preceding Aspect contact implementation, Forward a conventional specialization and Angular its contact-harvesting, randomized-angle control. Arc and Pick use integrated predictions. Only paths incorporating Forward can claim its savings.

Complete mean ms (FPS) through native 3840 × 2160 combined linear film, including the first draw and subsequent host updates. Fixed 1 and 8 camera paths average opposite four-state sweeps. Adaptive (threshold 0.03, minimum 4, maximum 32) and fixed 32 use one sweep each. Separate processes per route with a shared disposable warm kernel cache. Application launch, external EXR export, inspection and independent references are outside this rate clock. No presentation, input latency, sustained-play or cold-driver claim. System activity was uncontrolled. No other coordinated benchmark competed for these clocks.

| Room and paths | Stock | Previous Spatial | Forward | Angular | Arc | Pick |
|---|---:|---:|---:|---:|---:|---:|
| Grey 1 | 298.6 (3.35) | 300.6 (3.33) | 275.8 (3.63) | 280.5 (3.57) | 281.6 (3.55) | 296.1 (3.38) |
| Grey 8 | 857.1 (1.17) | 860.6 (1.16) | 713.4 (1.40) | 722.2 (1.38) | 734.1 (1.36) | 856.8 (1.17) |
| Grey adaptive | 1,850.5 (0.54) | 1,868.7 (0.54) | 1,504.6 (0.66) | 1,514.2 (0.66) | 1,550.2 (0.65) | 2,153.4 (0.46) |
| Grey 32 | 2,709.3 (0.37) | 2,720.3 (0.37) | 2,129.6 (0.47) | 2,194.6 (0.46) | 2,218.9 (0.45) | 2,709.0 (0.37) |
| Kitchen 1 | 343.2 (2.91) | 342.3 (2.92) | 318.8 (3.14) | 319.7 (3.13) | 319.4 (3.13) | 352.7 (2.84) |
| Kitchen 8 | 977.0 (1.02) | 975.9 (1.02) | 788.1 (1.27) | 800.9 (1.25) | 804.1 (1.24) | 954.0 (1.05) |
| Kitchen adaptive | 2,566.1 (0.39) | 2,536.9 (0.39) | 1,943.9 (0.51) | 1,987.6 (0.50) | 2,046.9 (0.49) | 2,718.8 (0.37) |
| Kitchen 32 | 3,071.9 (0.33) | 3,040.9 (0.33) | 2,299.0 (0.43) | 2,363.0 (0.42) | 2,411.6 (0.41) | 2,964.1 (0.34) |

Against stock, Forward goes from 1.08× at one path to 1.27× Grey and 1.34× Kitchen at 32. Against previous Spatial it reaches 1.28× and 1.32×. This removes unsupported continuation, an ordinary specialization. Arc is faster than stock but **slower than Forward** in both rooms at all four settings. Its two 32-path rates are 0.96× and 0.95× Forward. Even compared only with Angular, the extra cut model costs time at fixed 32. Pick keeps the original forward queue. Its runtime is close to stock on fixed counts and worse under adaptive stopping. No complete operation here approaches sample-count independence. A single supplied cap moment has constant cost. Camera sampling, geometry, closure construction, history access, residuals and downstream work still grow.

Each table preserves setup, per-order mean, first draw, updates, reported synchronization, p50, p95, after-first, process, source preparation, memory, inspection and split controls. An optional compact queue missing from the profile is marked separately and counted as zero listed service. Dispatch times are diagnostics, potentially with other checks active. They cannot be subtracted from isolated complete rates as disjoint wall components. The 64- and 3,600-frame lifetime columns extrapolate after-first service, charging one observed four-frame process and private source copy. They assume warm shader caches and similar edits. In a concurrent untimed preparation the first new lens overlay process alone took 199.52 seconds including compilation. This startup cost is absent from steady estimates. A true deployment needs precompiled or much smaller variants and fresh paired cold tests.

Godot point context remains [9.43 ms (106.08 FPS) Grey and 10.23 ms (97.78 FPS) Kitchen](RAY_REVIEW.md) on different optics and clocks. It cannot price this finite-source operation.

At eight paths, stock / previous Spatial / Forward / Arc p95 is 1041 / 1050 / 908 / 900 ms in Grey and 1157 / 1171 / 976 / 1000 in Kitchen. Arc reaches first film after process launch in 1496 / 2932 ms. Its Python-side updates average 1.68 / 5.11 ms and reported data sync 1.61 / 7.47 ms. These cover only part of preparation. For a 64-frame warm-cache lifetime, Arc projects 693.5 ms (1.44 FPS) and 775.5 (1.29), versus Forward 664.8 (1.50) and 762.4 (1.31), Spatial 814.4 (1.23) and 947.9 (1.05), and stock 812.0 (1.23) and 953.5 (1.05). Blender peaks remain about 2971 / 3091 MB across these routes. Arc process RSS peaks are 1595 / 2125 MB, compared with stock 1588 / 2117. They overlap. Driver allocations, traffic and occupancy remain unmeasured.


## What reaches the image

Display spatial / signed two-frame motion RGB RMS, lower is better. Compare states 0 and 1 at native resolution with unchanged explicit-sphere Cycles. The full target averages two separately seeded 16-path GPU frames per pose, in linear light before display. The fixed 240² region averages two independent 64-path CPU estimates. Split is the display half difference between the two estimates. It indicates finite sampling noise without bounding shared bias. This is independent physical evidence for the other renderer. Within Cycles it measures convergence to the same material model.

| Room | Full split | CPU crop split | Stock 1 | Stock 8 | Adaptive | Stock 32 | Arc 32 | Pick 32 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Grey | 1.91/2.43 | 0.34/0.47 | 27.74/21.63 | 4.93/5.96 | 2.76/3.52 | 2.58/3.36 | 3.26/3.94 | 8.76/7.58 |
| Kitchen | 8.96/8.40 | 2.75/3.47 | 64.38/37.51 | 22.53/20.11 | 12.87/11.80 | 12.93/11.71 | 16.56/14.54 | 29.14/18.29 |

Eight paths with opposite timing orders. Cell groups give complete ms (FPS), full display spatial/motion and full **signed linear** RMS against the independent-seed target before display. Only Forward, Angular, Arc and the angular descendants contain terminal rejection. Compare Arc with Angular and Whole, Halfarc with Halfzero, Redraw with Importance, Sobol with Queue and the lamp sum with Random. Compare every proposed shortcut with competent original sampling.

| Route | Grey rate | Grey display | Grey linear | Kitchen rate | Kitchen display | Kitchen linear |
|---|---:|---:|---:|---:|---:|---:|
| Stock | 857.1 (1.17) | 4.93/5.96 | 0.0541 | 977.0 (1.02) | 22.53/20.11 | 0.1974 |
| Spatial | 860.6 (1.16) | 4.93/5.96 | 0.0541 | 975.9 (1.02) | 22.53/20.11 | 0.1974 |
| Forward | 713.4 (1.40) | 4.93/5.96 | 0.0541 | 788.1 (1.27) | 22.53/20.11 | 0.1974 |
| Thin | 836.9 (1.19) | 22.34/11.39 | 0.1312 | 936.8 (1.07) | 40.92/27.94 | 0.9616 |
| Total | 854.7 (1.17) | 14.10/11.54 | 0.0794 | 950.4 (1.05) | 43.46/26.81 | 0.6782 |
| Pick | 856.8 (1.17) | 13.75/11.56 | 0.0755 | 954.0 (1.05) | 43.44/26.83 | 0.6783 |
| Safe | 871.3 (1.15) | 5.52/6.47 | 0.0575 | 994.1 (1.01) | 23.54/21.35 | 0.2114 |
| Random | 919.8 (1.09) | 7.78/7.09 | 0.0622 | 1036.6 (0.96) | 22.75/20.22 | 0.1979 |
| Sum | 922.9 (1.08) | 8.03/7.70 | 0.0570 | 1040.1 (0.96) | 23.51/20.28 | 0.1983 |
| Fast | 872.2 (1.15) | 8.03/7.71 | 0.0570 | 994.9 (1.01) | 23.51/20.28 | 0.1983 |
| Queue | 723.1 (1.38) | 4.93/5.96 | 0.0541 | 799.0 (1.25) | 22.53/20.11 | 0.1974 |
| Sobol | 731.3 (1.37) | 5.19/6.33 | 0.0542 | 815.7 (1.23) | 22.75/20.96 | 0.1981 |
| Angular | 722.2 (1.38) | 5.78/6.57 | 0.0560 | 800.9 (1.25) | 29.04/21.93 | 0.3553 |
| Whole | 729.3 (1.37) | 5.80/6.58 | 0.0560 | 807.6 (1.24) | 29.00/22.05 | 0.3554 |
| Arc | 734.1 (1.36) | 6.05/6.96 | 0.0561 | 804.1 (1.24) | 29.30/23.25 | 0.3554 |
| Polynomial | 729.0 (1.37) | 6.05/6.96 | 0.0561 | 804.4 (1.24) | 29.31/23.27 | 0.3554 |
| Halfzero | 730.7 (1.37) | 5.88/6.72 | 0.0564 | 807.1 (1.24) | 29.59/22.59 | 0.3613 |
| Halfarc | 729.4 (1.37) | 6.36/7.36 | 0.0566 | 800.4 (1.25) | 30.04/24.41 | 0.3586 |
| Importance | 734.2 (1.36) | 5.77/6.55 | 0.0560 | 805.9 (1.24) | 29.00/22.00 | 0.3550 |
| Redraw | 730.1 (1.37) | 5.96/6.84 | 0.0561 | 805.7 (1.24) | 29.18/22.94 | 0.3553 |
| Learn | 732.1 (1.37) | 6.27/7.21 | 0.0570 | 807.2 (1.24) | 29.42/23.25 | 0.3682 |

### Where computation went

Two moving images at eight paths. Counts below are millions of profiled dispatch threads over the pair, **not** a count of useful paths at every stage. Queue padding, misses and resets matter. Profile times are cumulative kernel service per image, sampled separately from the isolated clocks. Some diagnostics overlapped other work. Use these as attribution clues.

| Route | Grey closest / surface / shadow | Kitchen closest / surface / shadow | Grey service ms in those stages | Kitchen service ms |
|---|---:|---:|---:|---:|
| Stock | 255.05 / 240.91 / 123.45 | 262.33 / 258.37 / 129.46 | 97 / 389 / 29 | 111 / 410 / 39 |
| Spatial | 255.05 / 240.91 / 123.45 | 262.33 / 258.37 / 129.46 | 97 / 384 / 32 | 131 / 447 / 39 |
| Forward | 134.36 / 125.03 / 123.45 | 134.24 / 130.95 / 129.46 | 46 / 312 / 30 | 49 / 325 / 39 |
| Arc | 134.36 / 125.03 / 123.45 | 134.24 / 130.95 / 129.46 | 46 / 343 / 31 | 49 / 340 / 38 |
| Pick | 255.05 / 240.91 / 61.73 | 262.33 / 258.37 / 64.74 | 99 / 412 / 15 | 111 / 427 / 19 |

The shadow dispatch includes Spatial's retest and fallback. Its thread count does not reveal internal traversal. Forward instead eliminates subsequent **whole** closest and surface work. Remaining camera initiation costs about 63 ms in each room. Arc still invokes the material path and adds prediction there. Pick removes conditional samples, directional BSDF evaluation and shadow work, but leaves surface construction. Its roughly halved shadow service saves little once it pays for prediction and poorer convergence. At one path Total can even omit lamp selection on 7.76M and 8.13M requests. Opposite coins on frozen predictions, averaged in signed film, recover stock to linear peaks 0.00000763 and 0.000122, within the prespecified check. This verifies the split on those samples without proving a general estimator or adaptive guarantee.

* Equal-work thinning reveals genuine but limited prediction. Pick reduces linear RMS relative to Thin by 42% and 29%. Stock still wins by a wide margin. At eight paths Pick produces at least one negative channel at 515,046 and 2,351,449 pixels across each pair. Mean signed errors of +0.000016 and +0.000321 conceal large tails. Even where spatial RMS improves relative to Thin, motion need not improve. At 32 paths Pick still has 410,184 and 1,459,211 negative pixels. Adaptive can spend extra paths correcting noise. Its Pick clock is worse than stock in both rooms.
* Fusing tree probabilities works as a specific implementation improvement. At one path the separate and fused draws' paired PDF checks found zero absolute differences above 10⁻⁶ in 15.48M and 16.25M fusions. At eight, surface dispatch service drops from 443 to 399 ms Grey and 464 to 420 Kitchen. Fast is 1.058× and 1.045× Sum in complete frames. This is shared host probability work, distinct from integrated transport. Sum improves Grey linear RMS over Random but raises displayed error. Neither model beats original Cycles. Extend the fused operation only where multiple actual consumers need the distribution.
* The hit-based model admits 381,659 of about 123.87M selected requests in Grey (0.31%) and 3,705,205 of about 130.03M in Kitchen (2.85%). Only 167,867 and 874,417 use one crossing. Others use an approximate single side. A separate counter sees both signs of the immediate correction B−C, 192,008 positive and 189,491 negative Grey, 1,266,522 and 2,438,363 Kitchen. These counts exclude the later real Y. Order-dependent contact history varies across runs. The two-direction learned model expands admission to 3.25M and 5.09M, with 1.60M and 2.46M minority caps. Its image quality still loses.
* Halfarc displaces only about 0.15% and 1.43% of Angular shadow dispatches. Both it and the full Arc worsen displayed errors against their respective controls. Replacing atan2 barely changes complete cost. The cut also loses to modeling a full cap on the same admitted set. Redraw's integrated correction loses to proposal-only Importance. Preserving ordinary low-discrepancy angles in Queue is especially important in Kitchen. Adding the history model to those angles in Sobol still increases display error and opens a conditioning question. Reducing angle precision or spending more work on the same single edge misses the demonstrated limitation.
* A native crop reveals what averages miss. At Grey (1975,1094), pose 0 blue, Pick gives 6 against CPU 129 with a split of 2.5 codes. At Kitchen (626,518), pose 0 red, Pick gives 200 against 17 with a split of 12.5. Arc also misses a Kitchen contribution, pose 1 red at (640,525), 0 against 147 with split 15.5. Stock itself has large local misses, including Kitchen (628,511) pose 1 red, 0 against 143 with split 0.5. These are selected extrema. In the tables cropSite uses pose, x, y, channel while full displaySite and terminal witness indices use array order (pose, y, x, with channel where recorded). At eight paths Pick's worst tile RMS is 68.38 and 122.11 versus stock 28.04 and 91.16. The supplied reproduction command generates the inspected moving crop pairs at native scale.

Across the four predeclared ceilings, Forward at eight is the fastest qualifying Grey candidate even for the tightest combined thresholds. Polynomial also meets them but costs more and has worse continuous scores. In Kitchen only the loosest tier is reached and adaptive Forward is fastest. No integrated prediction qualifies there. Numerical and noise uncertainty, finite motion coverage and local failures prevent an equivalence claim. **Keep ordinary rendering as fallback.** The useful next operation would remove repeated primary closure and illumination work across paths while retaining stratification, with a domain validated against actual visibility and response. Price it against Forward. A faster moment alone has little leverage here. This is insufficient implementation benefit on these two packets and inconclusive for broader transfer.

### Does terminal rejection lose forward light?

The ordinary control preserves all measured forward-light dispatch totals relative to stock at each tested level. One-path pairs are exactly equal in linear film. Later comparisons trigger the numerical investigation gate. Original pair peaks reach 0.005384 Grey and 0.249176 Kitchen in linear units, with worst display differences 4 and 6 codes. The paired whole-frame spatial and motion scores are nearly unchanged. **Exact film equality fails.**

Two fixed-32 diagnostic runs per room keep the actual continuations and count the proposed omissions rather than omitting them. At every such queued ray, execute upstream `point_light_intersect` separately for each lamp, with its actual ray interval, before ordinary geometry traversal. Suppress normal film writes and record integer counts instead. Adaptive stopping is disabled. In each run neither lamp could be hit on **any** of 482,757,930 proposed Grey eliminations or 512,341,203 Kitchen eliminations. The independently measured reduction in closest threads was 482,757,930 and 512,341,204. The one-thread difference stays visible. Even the two Kitchen diagnostics differ by two closest and one forward-light threads. These counts come from separate executions without a per-path identity guarantee.

For every triggered level, a fresh stock / Forward / Forward / stock sequence localizes variation. At Kitchen (1621,900), pose 0, eight paths, the peak red discrepancy first reads 132 versus 140 display codes. Both later renders read 140, so unchanged stock also moves there. At (3507,1271), pose 1 adaptive, the four red values are 145, 151, 145, 145. At (3759,2100), pose 1 fixed 32, they are 66, 71, 71, 71. In Grey the fresh eight-path between-route peak is only 0.00000763 linear while identical stock repeats differ by 0.009495. Reordering and within-route variability are plausible. These repeats do not explain all original extremes, prove hardware determinism or exclude every numerical difference. Check per-sample paths, ordering, accumulation and adaptive histories at disputed sites before stronger acceptance.

### Corrected external reference for the independent native host

Rebuilt and verified matching pair digests before rescoring the [native comparison](CYCLES_CONTACT.md). Reuse its unchanged rate clocks. On the two inspected poses the historical hardware H, prior inline I and extracted F share display output. Against explicit-sphere Cycles the native full / crop spatial and motion errors are now Grey **7.31, 9.32 / 8.11, 11.38** and Kitchen **12.14, 12.28 / 4.55, 5.75**. Crop channel peaks remain 147 and 136, well above split peaks 13.5 and 43. Better lamp agreement does not establish material, offset, camera sampling, integration or perception equivalence. See [the separate shape test](SPHERE_LIGHTS.md).

Original native H / prior I / F complete texture rates are Grey 129.16 (7.74) / 78.15 (12.80) / 78.49 (12.74) and Kitchen 208.66 (4.79) / 125.52 (7.97) / 117.95 (8.48) ms (FPS). Earlier azimuth Z reached 79.36 (12.60) and 117.19 (8.53) on its own schedule. The historical F/H advantages of 1.65× and 1.77× include earlier techniques. They are **not** new gains or matched-quality speedups over Cycles. Neither these clock boundaries nor the optical models are interchangeable.

## Open tests and disposition

* **Missing comparison.** Reproduce all materially different historical finite-disk leaders with explicit sphere settings before updating a cross-cycle ranking. Spatial is the paired earlier contact control here. The historical [Shifted](CYCLES_CONTACT.md) low Grey 294.68 ms (3.394 FPS) and adaptive Kitchen 2579.90 ms (0.388 FPS) remain different geometry. Do not pool disk-only gains with this cycle. Recover corrected references for every still-relevant older claim. CPU crops share Cycles' transport model. Independent geometry, a second integrator, converged high-dynamic-range references, longer motion, adaptive reset, temporal reuse and blinded native playback remain open.
* **Mathematical limitation.** Independent thinning alone adds conditional noise unless its prediction is exact. It cannot improve fixed-count variance by itself. The negative result does not rule out integrated angular or categorical controls. Reconsider thinning when actual work removed at fixed accuracy exceeds prediction, state and scheduling costs. A cut with several crossing edges is only a surrogate here. Test multiple cuts with signed overlap handling and a better local response before crediting visibility compilation with a full integral.
* **Unverified portability and implementation.** No second hardware architecture was available. Run the [portable tests](../../sdk/RADIANCE.md) and a complete consuming kernel elsewhere. Check compiler resource use, field precision, traffic, occupancy, setup and competitive substitutes on each target. The private overlay multiplexes modes and uses spare storage under one host layout. Specialize only a validated route and price dedicated memory, binding, migration, bounds and fallback in a maintainable host integration. Avoid inferring an intrinsic lower bound from this implementation.
* **Missing generality.** Verify true multi-bounce transport, many lights, moving cutouts, ordered transparency, mixed closures, rough highlights, coupled hidden receivers and unrelated external games. Keep full reachable support when transferring a signed correction through later interactions. Test finite random-stream errors, exceptional directions, narrow dark and bright slivers, signed tail stability, adaptive bias, pass attribution and precision versus search cost separately. No stock replacement, production default, ownership proof, originality, shipping rights or commercial readiness follows here.

## Reproduction

Use the [pinned host prerequisites](CYCLES_CONTACT.md), including its active public assets and Python dependencies. No reserve is involved. From `world/strategy`, set `results` to an empty writable directory. The aggregate reviewer uses only Python's standard library. Replaying rates requires an idle Mac and explicit Apple MetalRT in the pinned host. Cold driver state is uncontrolled. Never point the disposable cache variable at personal data.

```sh
python3 -B cycles_moment_review.py
(
  set -eu
  tmp=$(mktemp -d)
  trap 'rm -r "$tmp"' EXIT
  trap 'exit 1' HUP INT TERM
  export ASPECT_DISPOSABLE_CYCLES_CACHE="$tmp/cache"
  core='stock spatial forward angular arc pick'
  more='thin total safe random sum fast halfzero halfarc whole polynomial learn redraw importance queue sobol'
  for s in first second; do
    table="$results/cycles_moment_$s.csv"
    run() { step=$1; shift; python3 -B cycles_positive.py "$step" "$s" --table "$table" "$@"; }
    run branch
    run algebra
    run counts --levels 1
    run warm --kinds stock spatial forward angular pick
    run time --kinds $core
    run time --kinds $more --levels 8
    run images --levels 1 adaptive 32 8 --kinds $core $more --component-table "component_$s.csv" --plate "$results"
    run arccount --levels 8
    run terminalproof
    run proofrepeat
  done
  python3 -B cycles_moment_review.py --tables "$results"
)
```

Images evaluate only modes with a corresponding clock row, plus stock. Supply the unchanged previous component CSV for source-checked reconstruction and rescoring of its two native images. Omit `--plate` to avoid writing two small comparison panels. All full frames, private kernel copies and process logs are disposable. `source-*` rows identify exact kernel trees. Several modes share a hash because their route is a dynamic lamp field. Timing rows use the short route and level. `image-*` rows use separate instrumented captures. Read dispatch counts over the full pair and profiler service milliseconds per image there. Concurrent diagnostics, shader smoke tests, raw counters and disk checks are excluded from rate claims.

Review eligibility, sample probabilities, MIS and the current scene gate in [the adapter](cycles_positive.py), [lamp amendment](SPHERE_LIGHTS.md), [early light path](cycles_positive.metal), [terminal test](cycles_terminal.metal) and [contact equations](cycles_lens.metal). Keep all disposable derivatives subject to their upstream notices. No upstream source package or renderer is included.


