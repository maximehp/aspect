# Where execution time went

Companion to [the World execution study](EXECUTION.md), including its frozen gates, hardware, external comparisons, open obligations and short trajectory limits. All rows here are battery. Complete rates use native dynamic offscreen completions on the same Mac. A shorter schedule can change optical outcomes. A stage duration cannot be converted into delivered FPS.

## Cross-scene evidence

[Sponza](execution_sponza.csv) supports a scheduling gain but gives a smaller incremental material gain than Kitchen. O changes from 727.43 ms (1.37 FPS) to 426.42 (2.35), Q from 610.55 (1.64) to 366.82 (2.73), strict from 591.77 (1.69) to 347.85 (2.87). Under compute the material change alone gives 1.055×, and the combination gives 1.226× against O. Dense and adaptive there cost 890.66 (1.12) and 829.67 (1.21). Strict beats both on cost in both orders. The closer competitor by time, grouped conventional at 248.37 (4.03), uses fewer observations. Keep that changed estimator on the comparison frontier, subject to the quality gates.

## Accounting controls

These tests use identical incoming geometry in Kitchen. Treat them as interventions. Compilers can remove unused branches and reschedule unrelated work. In particular, changing the arithmetic form of a direction can move a ray across a near tie, and publishing different contacts can change later masks.

* **X** first resolves raster ownership. A normal depth-tested pass packs the receiver at the actual owner's interpolation and derivatives. A full compute grid handles unresolved queries and delivery. Every opaque owner is evaluated independently. There is no upscaling or reconstruction.
* **5** reads exactly this same buffer from a full-screen triangle in a second raster pass. This removes the original distribution across primitive fragments while retaining a raster consumer. Moving further to X changes compute scheduling, texture destination writes, pipeline specialization and attachment handling.
* **a** emits the population of the final support through ordinary light scaling. This retains construction, classification, adaptive hit proposals, unresolved visibility and proof consumption. Only the final material computation is bypassed. **n** makes the same substitution in the original fragment.
* **i** emits normalized counts for initially clear, blocked and possible support. Possible includes initially blocked sites. It omits traversal, final pricing and publication, so subsequent discovery also loses historical contact seeds. **j** outputs an observable combination of the receiver fields without the light loop. It retains host-side preparation and the independently encoded compiler. Neither is a valid cheaper lighting solution.
* **J** writes two 256-bit support masks per pixel and separately applies the actual material response. **F** classifies, handles resolved jobs immediately, forms an indirect queue split by unresolved population, retrieves its remaining ordered answers, publishes contacts, prices the resulting signs and gathers both light terms. It spends substantially more memory. Its queue is bounded by the two-lamp direct contract. Investigate on-chip or strip-local passing before extrapolating to wider masks or more lights.

[Paired measurements](execution_cost.csv), Kitchen four states. Only the first four rows are complete strict renderings. The rest emit diagnostic images and cannot qualify.

|Consumer|ms (FPS)|First state only, ms (FPS)|
|---|---:|---:|
|X repeat|247.73 (4.04)|285.91 (3.50)|
|Full-screen triangle 5|359.26 (2.78)|401.76 (2.49)|
|240-row L|248.04 (4.03)|274.64 (3.64)|
|720-row P|244.52 (4.09)|272.31 (3.67)|
|a, final signs|237.03 (4.22)|274.70 (3.64)|
|n, fragment final signs|573.97 (1.74)|614.60 (1.63)|
|i, initial proof|48.96 (20.42)|77.50 (12.90)|
|j, unpack and display|22.44 (44.57)|50.78 (19.69)|

Three observations matter. First, moving away from the original geometry fragments recovers about 225 ms even when a raster pass still evaluates the same detached receiver. Switching the detached consumer to compute recovers another 112 ms. Native RGB matches between those two detached consumers at the tested early pair. Explicit helper suppression alone did little. This narrows the likely causes to how the large visibility shader executes in each context. It cannot resolve register, occupancy or cache attribution.

Second, replacing **all** final strict pricing with population output buys only 10.70 ms in X. Keeping the initial proof only changes that diagnostic by another 188.07 ms. The difference includes late classification, generation, traversal, learning and changed compiler behavior. Even on the first state with no previous proposals it is 197.20 ms. This agrees with the separate split-kernel experiment below. Making the already cheap response arithmetic cheaper has limited potential in this implementation. Target unresolved visibility across receivers, count **actual** fallback displaced and compare with efficient similarly deferred queries. On this fixed rule, 24.05 million integrated responses still consume resolved nominal support. Avoiding individual material evaluations does not establish the support for free.

Third, reuse receiver storage. L uses one 3840 × 240 × 76-byte allocation (70.04 MB decimal) and nine scissored draw/compute pairs. P uses 210.12 MB and three pairs. Depth and owner textures persist. Band starts align to whole 16-row compiler cells. Previous colour is loaded within this frame to preserve earlier bands. The new pass reconstructs view from the same eye and packed position, keeps global light keys and indices and retains full float coefficients. It changes floating-point execution. L takes 694.5 MB sampled Metal against 1,420.8 MB for X, with no consistent loss in rate here. P uses 834.6 MB. Its small lead over X held in both short orders, but its observed additional startup cost takes approximately 412 frames to recover under constant measured costs. A real adapter can face very different overdraw, repeated geometry submissions and memory constraints. No peak or end-user rate guarantee follows.

### Synchronized phase evidence

[Separate phase runs](execution_stages.csv) force completion at pass boundaries. Mean GPU milliseconds, Kitchen states 0–1. The owner pass and discovery precede packing. The final column includes ordinary display delivery except in the indicated diagnostic substitutions. The CSV also retains small preparation and empty boundaries. These waits and separate runs prevent adding the numbers to predict the completion distribution above.

|Path|Owner|Discovery|Pack|Visibility or queue preparation|Queued work|Final|
|---|---:|---:|---:|---:|---:|---:|
|X|0.60|4.61|4.34|fused|–|229.24|
|5|0.59|4.62|3.87|fused|–|347.59|
|J|0.59|4.80|4.22|216.73|–|8.60|
|F|0.59|4.74|4.08|85.77|158.96|2.88|
|a|0.93|4.71|4.03|fused|–|227.58|
|i|0.58|4.60|3.99|initial only|–|29.57|
|j|0.60|4.70|3.90|none|–|2.95|

In J the visibility kernel alone costs **25.2 times** the kernel that rebuilds the cap, reads the mask, prices it and outputs the frame. The latter includes both fallback material and integration. This isolates one actual implementation. Caching all J masks occupies an extra 530.84 MB. A 32-byte mask write and read for each of the roughly 14.5 million calls is about 928 MB of logical payload per frame before redundant stores. Supplying the support efficiently is far more consequential than reducing a few more arithmetic terms at this consumer.

F dispatches a mean 2.453 million sparse and 2.648 million dense jobs. This is about 35% of requests. Lists divide at 128 unresolved sites and use two atomic counters. A 68-byte job written and read once per submission implies 694 MB of logical payload per frame. The queue tail includes sizing, indirect dispatch, reconstruction, ray work and pricing. It takes more than the rest of the measured GPU pipeline in this layout. Inline completion still handles requests with residual directional predicates. The queue’s storage, submission and locality tradeoffs lose to fused X. A future queue should exploit common geometry or resolve many remaining terms in bulk.

Reported X and both J compute pipelines return 32-wide SIMD, a **maximum** of 1,024 threads per group and zero static threadgroup bytes. X actually requests 64 threads. None of those quantities gives active occupancy. The F resource print covers its classification kernel only. Read the logical event and lane evidence together with the interventions, subject to the diagnostic limitations in the [counter discussion](EXECUTION.md#counters-and-limits).

## Width and competing schedules

Use the **same two early states** from the [256 comparison](execution_second.csv) and the [1,024 comparison](execution_wide.csv), both orders. Whole mean ms (FPS). The latter uses the earlier 64-site paged layout. This compares workable configurations at the two budgets. Paging changes eligible material calls and fallback.

|Kitchen|256|1,024|
|---|---:|---:|
|Original strict fragment|589.28 (1.70)|2667.80 (0.375)|
|Strict compute|260.28 (3.84)|1064.73 (0.939)|
|Compute, explicit Q material|296.15 (3.38)|1189.50 (0.841)|
|Compute, conventional dense|740.86 (1.35)|2796.51 (0.358)|
|Compute, conventional adaptive|622.77 (1.61)|2314.93 (0.432)|

At high width, strict gains 2.51× by scheduling and 1.12× against same-schedule explicit material. Against dense and adaptive the ratios are 2.63× and 2.17×. Those controls also scale roughly linearly. The corresponding early-state ratios at 256 are 2.85× and 2.39×. Whole strict time grows **4.09× for 4× width**. The high-width clear, smooth, valid-fit branch can read two full moments, evaluate once and pay four signed corrections, independent of width once the classification and tables exist. Other support must still be discovered page by page. Byte lookup tables, bit population, trailing-zero selection and signed direct/complement evaluation are inherited mathematical lowerings. Retaining them while varying the consumer scheduling isolates a practical execution contribution. It does not establish density-independent visibility or an asymptotic loss.

At [low width](execution_low.csv), Kitchen four states, ordinary fragment S8 wins at **33.82 ms (29.57 FPS)**. Moving it to compute costs 38.85 (25.74), and compiled strict X8 costs 47.87 (20.89). At eight sites the admission cutoff always takes explicit pricing. There is insufficient repeated work here to repay the extra setup per frame. At 64 sites, O changes from 128.74 (7.77) to 96.08 (10.41), strict from 139.08 (7.19) to 93.48 (10.70). Deferred dense costs 202.82 (4.93), adaptive 178.70 (5.60). The reversal at low width argues for retaining the small conventional fragment shader alongside longer detached rules. These are measurements at fixed requested width. They do not imply equal optical fidelity across sample laws.

The [direction-major W control](execution_wave.csv) assigns one whole SIMD group per pixel, co-issues sites in each 32-bit word, uses native lane sums, broadcasts and shuffles, and serializes support learning, publication and valuation in the original order. This issues some queries later discarded within the word. It creates 8.294 million groups, versus 129,600 for X. In the two early Kitchen states W costs **1869.06 ms (0.535 FPS)** versus X 264.93 (3.775), with identical delivered RGB in the earlier parity run. W wastes lanes on resolved and sparse workloads and duplicates per-group state. Even removing that ordered learning constraint, the [ordinary N wave](execution_dense_wave.csv) with parallel summation takes 876.42 (1.14) on four states, worse than ordinary single-thread-per-pixel compute at 729.84 (1.37). That comparison spans two paired blocks. It also changes summation order. A useful future cooperative kernel would batch only truly dense unresolved work after compact preparation, with fewer replicated fields than W and a cheaper queue than F. Neither of these losses establishes a mathematical limit.

## Optical checks and performance frontier

Use the [reproduction commands](EXECUTION_RUN.md). These physical screens use Cycles 4.5.2 and explicitly select normalized spherical lights. Earlier default-disk results are separate. The two full native frames use independent streams of 12 + 12 samples per pixel for Town and Kitchen, 16 + 16 on Sponza. Registered 240 × 240 native crops use CPU streams of 256 + 256 each. Seeds 2031 and 2032 are used for Town and Kitchen, 7081 and 7082 for Sponza. Compare to the displayed result of the mean **linear** reference, and report the display half-difference as a noise indicator. The latter is neither an error bound nor a correction for filtering, launch, material and model differences. Motion is the error of the change between frames. RMS uses eight-bit display units. Per-half and cross-product diagnostics remain in the tables. Nonlinear display and independent noise matter especially in the tails.

The [screening tool](execution_frontier.py) compares both early states, checks matching generated-source identities and excludes other state costs. It screens only the physical columns of the [frozen thresholds](DOMAIN_PROTOCOL.md). Lower scores mean smaller worst normalized errors. Missing World-model, return, independent convergence, both-order and visible local gates still apply. These screens cannot certify equivalence even when both rows pass the same thresholds.

[Kitchen images](execution_images.csv), RMS space / motion, and worst single-channel crop error. Dense and adaptive at matching nominal widths are extremely close on these averages. They can differ at individual boundaries. The CPU crop is quieter but covers only a small region.

|Rule|Full|Worst tile|Registered crop|Peak in crop|
|---|---:|---:|---:|---:|
|Independent split|11.44 / 10.27|47.25 / 41.39|1.01 / 1.35|22|
|X8|21.13 / 20.92|101.93 / 93.12|18.39 / 18.87|144|
|X64|14.20 / 13.46|57.48 / 49.61|4.06 / 4.67|115|
|X256|13.99 / 13.06|55.06 / 47.55|2.44 / 3.23|115|
|X1024|13.96 / 12.99|54.90 / 47.01|2.28 / 2.94|115|
|Grouped conventional 256|14.37 / 13.63|57.78 / 51.84|4.41 / 5.49|114|

[Schedule-only changes](execution_images.pair.csv) are tiny in these two Kitchen states. Moving paged strict to compute changes nine pixels by one code. The previous failed grouped-compiler branch remains a separate comparison. At [its known failure](execution_images.sites.csv) (3019,777), pose 1, X256 and explicit Q give 217/199/174 versus the earlier CPU 217/199/175. This does not close the previous branch failure or test all returns.

At the first inspection window, centred on (1245,354), all four World rows show visible steps through the penumbra. The CPU image is noisy but smoother in this region. This defect is shared by ordinary dense, adaptive, old O and new strict at 256. Moving the shader or improving the fit alone cannot explain it. The engines use finite angular samples and different spatial pixel filtering. Separate those two effects with matched footprints before assigning a precise cause. The five-code numerical tie is much smaller than these common appearance differences. The first optional APNG from the [run instructions](EXECUTION_RUN.md) shows O, X, dense, adaptive and the CPU sphere reference at native scale.

[Town](execution_town_images.csv) gives 6.62 / 8.31 for X, split 2.82 / 2.18, registered crop 5.65 / 7.63 against split 0.67 / 0.95 and crop peak 156. [X matches strict exactly](execution_town_images.pair.csv). Restoring connected outlines also matches in both frames. No new sign validation supports a claim of exact omissions for that variant. Deferred O changes 126 pixels against O, peaking at five codes, with unverified cause. The [grouped conventional](execution_short.csv) four-state mean of 173.01 ms (5.78 FPS) beats all compiled variants in this block on cost. Its full and crop scores are 6.64 / 8.34 and 5.82 / 7.85. It still loses up to 75 codes against strict. At (1207,1444) state 0 its black result differs from 45/75/41 strict. The two reference halves disagree strongly at this point. See the separate CPU follow-up below.

[Sponza](execution_sponza_images.csv) has **zero** changed X pixels against original strict in the early pair. [O changes](execution_sponza_images.pair.csv) are within one code. X full 4.66 / 5.56 exceeds the independent split 1.98 / 2.25. The local error misses the broad spatial tile ceiling. Its worst tile is 69.03 / 82.76 against split 11.99 / 14.60. Its crop is 1.96 / 2.74 against split 0.21 / 0.30. The faster grouped conventional control improves full scores to 4.54 / 5.50 and worst tile to 63.50 / 79.05, passing broad. Its registered crop worsens to 2.06 / 2.88. More samples need not give the closer realized frame.

### Fastest aggregate screening rows

Paired **two-state** mean ms (FPS) only. The strongest common aggregate tier here is broad in Kitchen, working in Town and absent in Sponza. None reaches close. A lower number in this table alone does not qualify a win. In particular, narrow sites fail independently below.

|Environment|Compiled|Conventional|
|---|---|---|
|Kitchen|X64 104.37 (9.58)|v64 190.29 (5.26)|
|Town|o256 457.08 (2.19)|grouped 180.72 (5.53)|
|Sponza|No broad pass|grouped 257.29 (3.89) broad|

At the fixed 40, 160 and 800 ms early budgets, the best normalized working score (lower is better, pass ≤1) is respectively absent / 1.578 / 1.555 compiled and 2.347 / 2.347 / 1.555 conventional in Kitchen. Only 800 has a row for either family in Town (both 0.8125) or Sponza (1.438 vs 1.323). These are the measured configurations only. The tool displays the minimizing labels. Treat numerical ties at these precision levels as unresolved. World-model frontier checks, efficient temporal and importance comparisons, actual hidden transport, longer motion, independent gameplay and a second hardware implementation remain open.

At nominal 256, replacing explicit per-positive response in the **same compute schedule** improves mean over four states by 1.147× in Kitchen, 1.049× in Town and 1.055× in Sponza, winning both orders in all three. These are whole-program changes including any induced compiler and history differences. They are the cleanest available material increments here. They do not remove the cost of discovering support. Connected discovery helps Town recover from a loss. No single configuration establishes the transferable 3–5× and higher-accuracy objective.

### Postselected local checks

* [Kitchen grouped failure](execution_focus.csv). Conventional grouping draws one of four nearby spiral entries uniformly by hash and scales by four. Its 210.28 ms (4.76 FPS) beats X's 247.30 (4.04) on four-state cost. At (2436,390) state 0 it emits **black**. X and adaptive give 242/234/220. CPU sphere gives 252/250/246 with both halves within one code. In the next state all three give 28/26/20 against 28/25/19. The cheaper rule loses a real contribution and reverses the direction of the local intensity change. This veto applies to the tested reduced observation rule. In the same 240 × 240 crop **all three** still miss by up to 252 codes, and X's motion RMS is 19.71 against split 2.35. The optional second APNG keeps native pixels. Marks outside each panel locate the selected site.
* [Width failures](execution_focus.width.csv). At (760,151) state 0, X64 gives 3/3/3 against X256 236/227/210 and CPU 230/218/197 (red halves 228 and 231). At (777,168) state 1, X256 gives 112/94/72 against X1024 3/4/4 and CPU 3/3/4 (red halves both 3). The same large second change appears in ordinary dense results. A reference with different launch or pixel filtering cannot establish which individual ray was correct. These are real image errors and veto claims of matched appearance based only on tile or frame RMS.
* [Town CPU follow-up](execution_town_local.csv). At the uncertain GPU-reference site above, fresh CPU halves resolve the ambiguity. State 0 gives 48/80/45 (red halves 51 and 45). Grouped black misses a real signal. State 1 gives 12/21/10 against grouped black again and strict 16/28/13.
* [Sponza CPU follow-up](execution_sponza_local.csv). At the largest grouped difference (2108,83), state 1, strict gives 216/207/203, grouped gives 93/84/79 and CPU gives 27/24/23 (both red halves 27). **The cheaper control is closer here.** Both are substantially wrong. The apparent gain in full-frame accuracy does not establish local fidelity.

### Output and storage verification

The [diagnostic output checks](execution_ablate.csv) give distinct full-resolution hashes for strict and all three detached diagnostic quantities in state 0. Each intervention changes millions of visible pixels. This checks observable consumption. It cannot exclude local compiler elimination elsewhere.

The sequence exporter decoded four 3840 × 2160 Kitchen outputs. Their concatenated RGB8 digest matches the [full-plane and strip executions](execution_bands.csv), including compact and both band heights. Each four-state test includes 33,177,600 output pixels, of which 491,520 lie within two rows of a 240-row internal boundary. In [Town](execution_town_bands.csv), L changes two pixels by one code relative to X, neither near those joins. In [Sponza](execution_sponza_bands.csv), L changes nine by one, including one near a join. The compact control below isolates these differences.

Holding packing constant isolates strip reuse. [Compact Town](execution_town_compact.csv), [compact Sponza](execution_sponza_compact.csv) and the Kitchen table show **identical** native RGB between full compact g and strip L over all twelve states (99,532,800 pixels). All eleven changes against X are already present in the unstripped compact path, which reconstructs view. This is observed equality on these inputs only. The L and P timing claims concern Kitchen. More complex geometry may make repeated scissored draws uneconomical.

[Reproduce and inspect](EXECUTION_RUN.md). Keep the [external context](EXECUTION.md#external-context), [remaining checks](EXECUTION.md#decision-and-remaining-checks) and all underlying open work attached to these results. The AC repeat began and ended at 100%. Main battery clock blocks span 100% to 84%. Final verification ended at 76%. This is machine context, without energy or thermal attribution.
