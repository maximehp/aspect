# What remains when every method knows the aperture?

[Protocol](FAIR_PROTOCOL.md) · [Previous packed result](MOMENT_OPERATION.md) · [Metal comparison](fair.metal) · [Secondary component](fair_donor.metal) · [Double checks](fair_check.py) · [Aggregates](fair.csv)

Use the compiled aperture as shared input to several estimators. Testing it before ordinary rays explains much of the earlier speedup. Conditional sampling wins many moderate error tiers. Signed contour integration with a varying material and local hardware correction is promising at high precision, but misses and numerical positives still veto general substitution. Keep these exploratory operations in World until discovery, fallback and downstream accuracy pay together.

## Scope

One measured operation consumes a physical launch and its prepared support. World supplied these on native 3840 × 2160 Truck Town and Country Kitchen poses 0 and 6, on one M5 Pro. The third workload is public Sponza poses 0 and 1 with opaque replacement of masks and no normal maps. All three adaptations move lights, geometry, tint and camera. The direct acquisition explicitly disables metallic return, transmission and diffuse bounce. Every timed command includes reading the same records and material, **all** conversion into circles, clipped intervals or sample transforms, the indicated uncertainty work, any hardware query or fallback, and one RGB result store. One 32-lane SIMD group owns each job. All methods may exploit the mask. The ordinary hardware baseline ignores it. No implementation receives the visible spans, clipped boundary, answer or material integral for free.

All operation clocks exclude World launch production, admission testing, allocation, queue construction, inter-operation synchronization, image delivery, rejected calls and scene preparation. Jobs already have a valid chart and an admitted one-to-four-plane Boolean support according to the previous compiler. World tested 22,030/27.18M eligible calls in Town and 54,314/28.81M in Kitchen in that class. A hash-selected 1/16 subset produces queues of 359 and 956, then 1,410 and 2,042 respectively. Sponza admits 816,959/30,328,042 (2.694%) and a 1/256 hash gives 1,565 and 1,631 jobs. Retain 288 bytes per record in this replay including padding. The expanded slot allocation, independent outputs, instrumentation, shader compilation and a 524,288-byte shared angle table are benchmark infrastructure. Queue order can vary. Two opposite kernel orders follow warm-up. Report mean Metal service in milliseconds over four dispatches, including different queue sizes. See low/high in the table. No complete-render FPS follows from those times.

[Live World and external frames](EXTERNAL_CURRENT.md) are context. At nominal 64 on the four-state screen, previous 36 / current 46 / ordinary hardware take 128.54 / 126.61 / 178.36 ms (7.78 / 7.90 / 5.61 FPS) Town and 191.87 / 209.88 / 273.19 ms (5.21 / 4.76 / 3.66 FPS) Kitchen. Cycles MetalRT at eight camera paths takes 703.14 / 960.02 ms (1.42 / 1.04 FPS) with different coverage, sampling, material and host costs. Godot Forward+ Fast takes 8.31 / 10.23 ms (120.35 / 97.78 FPS) with point lights. For adapted Sponza the corresponding 36 / 46 / hardware figures are 220.18 / 255.03 / 263.50 ms (4.54 / 3.92 / 3.79 FPS), Cycles 1,414.66 ms (.71 FPS), Godot 9.18 ms (108.99 FPS). Relative to 46 the ordinary hardware route costs 1.41× / 1.30× / 1.03× across Town / Kitchen / Sponza, with different accuracy. Neither external engine accepts the same compiled predicates, so an external component clock is missing. Prior independent Cycles image failures and the camera/ROI gates remain open. No timed independent implementation in this study produces a complete new frame.

## Shared information and controls

Every job has a cone subtended by a spherical lamp, an actual launch offset b = .0003 N, and up to four signs on **the same segment** to the first point on the lamp. The truth table marks the union of blocked sign patterns. Include light intensity and solid-angle scale once. Geometry belongs to binary segment visibility. No truth bit identifies the nearest material, nor does the absence of visible samples prove darkness.

* Hardware and S take ordinary equal-solid-angle spiral sites. Mask uses the same points and consults signs first, tracing numerically ambiguous sites. N is the previous specialized 36. Band is general conditional inverse sampling on exposed azimuth, also tracing the ambiguous angular measure. Warp changes radial CDF via q(x) = cap (1 − cos πx)/2 with normalized weight π sin(πx)/2, concentrating near both ends. Pair takes two clear samples half a turn apart **in cumulative exposed measure** and retains one hardware-band sample. An interval's selection probability is its length over total open length. Weight by total length over 2π. Uniform q = 1 − cos θ has uniform solid-angle measure together with azimuth. Deterministic quadrature can alias thin radial support.
* Trig is the previous ring first moment with one final material coefficient evaluated along the integrated direction. A is its algebraic variant. It pays for boundary roots at each ring. Prior 36 treats simple masks specially. Band, Warp, Pair and Trig re-evaluate the complete predicate at a clear representative, with actual rays if the point guard refuses it. Their uncertainty intervals use both thresholds ±2e−6(t + .0003) at distance t. Combine overlaps before tracing. This numerical convention is empirical.
* Equality is tested on the **same** prepared domain and its actual current optics, including zero visibility. No contender is allowed a per-job answer table or scene-specific law. A comparison that uses no ambiguity correction is explicitly optimistic.

## An independent contour construction

Let y range over the **unit sphere of physical emitter points**, with centre displacement d, radius r, camera-independent shading direction k = d/|d|, and shading origin at zero. A surface point x = d + r y is on the near cap exactly when −k·y ≥ r/|d|. Every binary predicate n·(x−b) ≥ 0 is another circle cut n·y ≥ n·(b−d)/r for unit n. Even though the projected boundaries are generally curved, computing the exposed intervals by circle intersections in y requires at most eight endpoints per circle here. No approximation of the .0003 launch shift by a central great circle is needed.

Walk each active circle once, in increasing angle about its normal. Between consecutive cuts evaluate the change in admitted Boolean value across the circle. Ignore zero jumps. Count identical/opposite planes simultaneously. Keep disjoint intervals, negative jumps and holes. The near cap reverses orientation under projection w = x/|x|, hence the sign used in code. This avoids partitioning the entire aperture into faces. With e planes there are O(e²) local endpoints and O(e³) worst-case insertion ordering work, bounded here by e ≤ 4. A tangent or duplicate in finite precision can still invalidate the sweep. Four-plane speed does not establish scaling to arbitrary complexity.

**Vector approach.** The normalized angular first moment follows from the oriented vector-area formula ∮ w × dw / (4π cap). Subtract k inside the cross product for numerical stability. The closed primitive uses x × dx / |x|². Along a circle, rotate the basis so the denominator is A + B cos p. The numerator is linear in 1, cos p and sin p. The three primitives follow from the standard reciprocal cosine integral, polynomial division and a logarithm. Closed uses this reduction with four-point Gauss backup at small denominators, near-constant divisors and short arcs. Coarse, Contour and Fine instead use one, four and six panels of four Gauss points per interval. These four timings use **no ordinary uncertainty correction** on accepted contours. They are diagnostic. Diffuse cosine is linear on this front-facing domain. Freezing the other coefficients at the resultant direction loses interior variation. Refuse degenerate, malformed or nearly cancelling moments using Band64. Negative outputs elsewhere remain failures.

**Signed correction.** Edge and Closed32 integrate the vector predictor and estimate the remaining material term with conditional samples and the uncertainty band. Subtract the nominal linear response wherever its predicate admits the same segment. Trace32 also checks every sampled clear representative. All three rely on the prediction of blocked support outside uncertainty. CV instead traces a complete shifted spiral and subtracts the nominal predictor even on blocked rays. This admits both signs anywhere on the lamp. It would preserve expectation with a uniform random shift, exact baseline integral and consistent floating-point classification. Here the shifts are deterministic hashes and the line rule and fallback are numerical. No general unbiasedness follows.

**Variable response.** Fan retains the angular material inside a radial primitive. For each directed differential sweep q(t,p) = k + t(w(p)−k), normalize q to evaluate the complete material and integrate with Jacobian t k·(w × w′)/|q|³. Shared radial spokes cancel with opposite orientation. This signed construction works for disconnected regions, holes and even a blocked centre because the smooth material extends over the whole cone. It would need an actual integrable extension and adequate resolution for arbitrary interior radiance. Fan42_32 means four edge panels, two radial Gauss points and 32 guarded correction rings. One radial point uses t = 2/3 weighted for t. Zero correction rings is optimistic. The remaining versions use the same conditional ambiguity and representative checks as Trig, applying the signed true-minus-nominal response. Degenerate geometry, severely negative or vanishing totals retry Band64. No arbitrary clipping of final negative light.

**Plane-aligned residual.** Zone avoids finding the same azimuth intersections in every repair ring. For exterior t between D−r and √(D²−r²), enclose the entire interval of n·b/t and add 2.5e−6(1+|b|/(D−r)) at either end. The band then contains all nominal ±2e−6(t+.0003) ambiguity for unit normals in exact arithmetic with |b|=.0003. Intersect this zone of z=n·w with the source cap. Draw z uniformly in the enclosing interval and azimuth uniformly in the surviving arc at z. A zero-width intersection contributes zero. Give any overlap to the first plane and multiply signed hardware-minus-predicted material by interval width times azimuth length divided by cap solid angle. Rejecting later overlaps retains the original weight. Outside the union, the prediction must already be right. This condition is checked on a finite independent set, never inferred from a small residual. Float edge construction, grazing support, shifted-rank quadrature, empty and tiny projected regions can still fail.

Zone42_8 uses four edge panels, two radial Gauss points for material and eight signed draws **per plane**. Zone40_8 uses vector area and freezes coefficients instead. The geometric pass recalculates local cuts in each panel lane. It has no angular ownership grid and uses at most five active circles, including the lamp rim. Other lanes can join the zone pass. Degenerate or nonfinite totals use Band64. Zone does not treat zero fan mass as proof of no residual. This combination of clipped physical circles, a gauge-stabilized projected area or signed fan, and targeted residual is the most distinct new implementation tested against known building blocks. It is a candidate idea only.

## Results

### What the earlier speedup buys

The first ablation leaves sampling sites and material intact. Use the supplied mask before tracing the same 4,096 directions. Times are GPU milliseconds per prepared queue. Errors are linear RGB RMS against Deep, the mean of two independently shifted 65,536-direction hardware estimates.

| World workload | Trace | Mask | Speed | RMS of either | Trig64 ms / RMS | Earlier N64 ms / RMS |
|---|---:|---:|---:|---:|---:|---:|
| Town | 1.034 | .0999 | 10.35× | 5.57e−5 | .0620 / 3.58e−5 | .0456 / 9.96e−5 |
| Kitchen | 1.565 | .2342 | 6.68× | 8.23e−4 | .1156 / 7.55e−4 | .0719 / .00258 |
| Sponza | 1.680 | .2154 | 7.80× | 3.39e−5 | .1238 / 5.63e−4 | .0814 / 1.07e−4 |

Thus **compiled visibility accounts for much of the historical 14–17× on these admitted queues**. Trig64 buys another 1.61× and 2.03× over Mask4096 in Town and Kitchen with lower pooled RMS and peak. In Sponza its peak grows to .02485 and it misses real light. The earlier selected Kitchen point used Trig32, so these paired ablations explain the mechanism without claiming an exact decomposition across sessions. The signs are useful even to ordinary sample integration. Their value depends on the paid discovery rate in the [integrated study](COLLECTIVE.md).

### Equal information at increasing accuracy

Fastest direct trials meeting each pooled pair, without any negative job or positive disagreement against both Deep halves. A disagreement means one result is strictly positive and both halves zero, or both halves positive and the result nonpositive. Ambiguous reference signs cannot settle support. Exclude the five optimistic controls named in the summary. Use discrete observations only.

| RMS / max channel | Town ms | Kitchen ms | Sponza ms |
|---|---|---|---|
| .003 / .05 | Warp8 .0264 | Warp16 .0470 | Warp32 .0623 |
| .001 / .015 | Warp8 .0264 | CV64 .0665 | Warp32 .0623 |
| .0003 / .005 | Warp16 .0279 | CV64 .0665 | Warp32 .0623 |
| .0001 / .002 | N64 .0456 | Zone63_32 .1168 | Warp32 .0623 |
| .00003 / .0005 | Band128 .0855 | none | Mask8192 .4399 |

At Kitchen's fourth tier, the signed fan beats vector-area CV256 (.1474) by 1.26× and Edge64 (.1493) by 1.28×. Even 256 warped or 8,192 ordinary samples fail there. One tier looser, Zone42_8 (.0976) looks about 3× faster than Warp256, yet **loses** to CV64. CV64 also dominates Trig64 in absolute RMS, peak and support on both halves. Its response-normalized RMS worsens from 6.0e−5 to 9.0e−4 and relative L1 RMS from .00061 to .0161. Favoring weak contributions changes the decision. In Sponza Band32 (.0538) dominates Trig64 on the absolute screen. No measured direct method dominates Trig64 there and in Town simultaneously.

Half-difference RMS is 4.91e−6 / 7.07e−5 / 2.89e−6 respectively. Kitchen half-difference peak reaches .00143. Treat close timings, order-sensitive differences and small accuracy gaps as uncertain. The original 2 × 16,384 reference instead picks Town Band64 then Pair128 for the last two tiers, Kitchen CV128 for the third and nothing for either tighter tier. Sponza's choices persist. These are observed numerical screens, without physical or perceptual equivalence.

### Collapse nearly coincident cuts in the predictor

The original contour status check declined 875 / 75 / 513 jobs, including 823 / 59 / 445 ambiguous cases. In an exploratory follow-up, Snap identifies normals within 8e−6 chord distance of a signed earlier representative, applies their jumps jointly and widens zone padding to 1.2e−5 times (1 + .0003/(D−r)). This is sufficient in real arithmetic because changing the normal by ε changes n·(tw−b)/t by at most ε(1+|b|/t). Each representative is already canonical when considered. Keep the actual hardware geometry in the correction. Across both long shifts there were 38 / 89 / 66 hardware versus original predicate disagreements, **zero outside even the original zones**. This finite diagnostic cannot rule out narrow missed support, arbitrary model error or endpoint sensitivity. Targeted draws still need enough density to observe a discrepancy.

Snap changed 824 / 60 / 446 masks. Snap42_8 had zero contour fallback flags. The following is an independent numerical check of the supplied, **original** predicate, excluding ray versus mask model error. Double integration in [fair_check.py](fair_check.py) divides radial support at circle extrema and pair intersections and integrates the actual smooth angular response with Gauss order 32. It tests holes, complements and thin openings separately. No certified exact arithmetic is implied. Last columns give GPU ms and RMS versus that conditional integral on all launches.

| Scene | Order 16–32 RMS | Deep RMS | Trig64 RMS | Warp64 RMS | Snap42_8 | Snap63_32 |
|---|---:|---:|---:|---:|---:|---:|
| Town | 3.82e−8 | 5.88e−6 | 3.57e−5 | 2.45e−5 | .0514 / 4.92e−7 | .0640 / 1.45e−7 |
| Kitchen | 2.40e−8 | 6.84e−5 | 7.63e−4 | 3.91e−4 | .1090 / 4.84e−5 | .1302 / 1.45e−6 |
| Sponza | 7.78e−9 | 2.90e−6 | 5.63e−4 | 4.16e−5 | .1263 / 2.25e−6 | .1565 / 7.10e−8 |

At the tight end, the hardware split cannot resolve further conditional gains. Snap42_8 still misses 1 / 0 / 34 positive conditional jobs and adds 0 / 0 / 69. Against agreeing Deep halves it misses none and adds 1 / 0 / 96. Snap63_32 retains these support failures. Keep the strict veto.

* In Town the extra positive is independently visible. In Sponza Trig64 and Zone42_8 lose a verified opening recovered by Snap. Exposed-interval witnesses in the independent triangle tree did not verify the 96 Sponza additions. Sparse tests cannot prove physical darkness.
* A targeted decomposition rerun separated those 96 Snap42_8 positives. All came from nominal integration, none from sampled residual. Double support before and after merging was empty in 69, positive then empty in 26, positive both times in one. Thus **95 are numerical positives even for an empty merged predictor**. Peak predicted across the 96 was 3.49e−8. The precise rounding site within contour clipping and cancellation is unresolved. Wider bands alone cannot repair nominal arithmetic. Canonicalize Boolean equivalences before clipping, certify empty intervals or escalate precision at near-tangencies and cancellations, and integrate newly displaced strips explicitly. A brightness cutoff could erase actual openings.
* Independent Blender CPU triangle traversal uses two 32,768-direction estimates each at six distributed ranks per pose, plus separately selected extrema and directed witnesses. It reconstructs opaque triangles but retains World launches, biases and material model. Across those 12 ranks per scene the half-split RMS was 8.64e−5 / 1.10e−4 / 8.52e−5. Deep differed from pooled CPU by 3.80e−5 / 3.94e−5 / 6.27e−5, Trig64 by 5.32e−5 / 3.84e−5 / 7.75e−4 and Snap42_8 by 3.68e−5 / 3.91e−5 / 5.21e−5. Moving the origin bias from .0003 to .00001 shifts CPU RMS by 2.35e−4 / 9.67e−5 / 6.69e−4. Rank selection sorts origins and lamp within pose before sampling. Each directed check uses at most 16 candidate interval midpoints. Keep endpoint convention and numerical sensitivity explicit. This is sparse optical evidence, without independent full-image convergence or motion acceptance.

## Transfer boundaries

Separate three claims in Kitchen. Times below include the indicated optical work per queue. Errors compare to Deep. No transfer route here replaces a complete bounce.

| Current angular consumer | Trig64 ms / RMS | Warp64 ms / RMS | Zone42_8 ms / RMS | Half split RMS |
|---|---:|---:|---:|---:|
| Diffuse term only | .1093 / .000139 | .0834 / .000390 | .0689 / .0000776 | .0000712 |
| GGX term only | .1128 / .000738 | .0886 / .0000217 | .0970 / .00000239 | .00000233 |
| Source lighting on physical donors | .0837 / .0000933 | .0690 / .0000914 | .0705 / .0000157 | .00000667 |

The first two rows replay the original primary population. A linear cosine integrates directly. A glossy coefficient frozen at the mean direction can fail badly. Retaining the interior response helps even inside this narrow source. The third captures actual M46 donor lighting with four diffuse return samples and 64 emitter sites, no metallic return or glass. Only physical-domain launches above the camera ID block enter the queue, with unassigned launches included in the denominator. 168,002 admissions in 112,951,573 counted requests yielded 2,629 jobs at 1/64. Hardware4096 took 1.100 ms at .000115 RMS. Zone adds three positives against Deep. These are direct evaluations on secondary receivers.

**Actual nonuniform incoming radiance.** For 212 primary launches at 1/256 in the same kitchen, follow a measured component through each lamp's near cap to a real first textured hit. Lamps here are non-occluding records. Keep World angular measure and displaced ray. Reject early landings subject to endpoint tolerance. Return emission plus diffuse donation with four fixed shadow sites per exterior light, no sky or further bounce. Apply diffuse plus GGX or GGX alone at the reader. Each window measures a separate restricted component. Summing overlapping windows would double count. Compare against two 8,192-site outer estimates sharing the same inner rule. Their half-split RMS is 1.09e−5 or 3.14e−7. Inner discretization, endpoint convention and omitted paths remain unresolved.

| Window estimator | Combined ms / RMS | Gloss only ms / RMS |
|---|---:|---:|
| Full64 | .1080 / .000807 | .1068 / .0000221 |
| Conditional inverse16 | .0925 / .000435 | .0933 / .0000135 |
| One direction at integrated moment | .1166 / .00744 | .1176 / .000196 |
| Full1024 | 1.461 / .0000579 | 1.447 / .00000147 |
| Conditional inverse1024 | 2.595 / .0000809 | 2.632 / .00000215 |

Inverse checks real ordered landings in both clear and ambiguity samples. It can improve coarse budgets and relative errors but pays more per site. Even moving from 16 to 64 inverse sites raises combined RMS to .000598 here. Full1024 wins at higher precision on absolute errors, though relative combined RMS is .00500 vs .00145 inverse. A single moment direction with inverse64 fallback on ill-conditioned moments is **mathematically inadequate as a general closure** for this discontinuous field. Peak combined error .0988. Binary open support can help allocate samples. It cannot encode which surface, texture, normal and incident supply land there. A credible next test needs ordered donor regions or a varying low-order radiance field plus signed correction with support everywhere.

## Originality and adoption

The vector-area identity, contour integration of irradiance and material moments are established, e.g. [Arvo's irradiance work](https://www.cs.cornell.edu/courses/cs667/2005sp/readings/ArvoThesis.pdf). [Billen and Dutré](https://graphics.cs.kuleuven.be/publications/BD2016LSFDI/BD2016LSFDI_paper.pdf) already reduce visibility dimension by sampling lines. [Nowrouzezahrai et al.](https://cs.dartmouth.edu/~wjarosz/publications/nowrouzezahrai14visibility.html) use visibility silhouettes for spherical integration. Signed exposed occultation arcs are familiar in [Pál's transit work](https://arxiv.org/abs/1111.1741). Integrating a nonconstant response on signed fans is related to [scaled boundary cubature](https://arxiv.org/abs/2011.00645). These independent implementations specialize mathematical ideas to the supplied finite emitter, Boolean truth function, launch convention and GPU, without importing third-party code. They are local comparators. No result establishes priority, patentability or legal freedom to operate.

Candidate transferable work is the **combination** of a cheap scene-derived, signed exposure description, consumer-aware reduction and selective uncertainty checks. A consumer already holding exact clipped support can adopt several competing evaluators. A consumer with only triangles first needs the difficult discovery step. Require a precision contract, explicit domain frame and area/radiance units, finite source extent, displaced launch convention, ordered versus binary ownership, validity and residual callback, signed linear output, resource ownership and synchronization. The host should supply native buffers. Reject unsupported loaders or material laws to ordinary tracing. No SDK extraction here. Different SIMD widths, sharper highlights, difficult boundaries, nearest ties, alpha, refraction, hidden readers, changed launch bias, and larger e need separate evidence. A capacity or sampled precision failure does not prove fundamental cost. Treat scalable execution as **inconclusive** and the repeated per-lane clipping as **insufficiently optimized**. After repairing tiny intervals, test one shared cut sort per circle, specializing exact diffuse vector response separately from varying glossy fans. Charge any lane exchange, packing and fallback against the best conditional and vector controls. More complex support, adaptive hardware and temporal reuse, another implementation and another GPU remain open.

## Repeat

Use dependencies and public packets from [the prior comparison](MOMENT_OPERATION.md). Point SRC at World engine source. When the integrated collective extension is present the helper reconstructs and verifies earlier fingerprint 65921d670f105309 on a temporary copy. The helpers patch only disposable copies. Use an idle Metal machine and run serially. Store only the resulting compact CSV, preferably in temporary storage during review.

```sh
cd world/strategy
python3 -B fair_check.py
# OUT is a new temporary CSV path. Sponza is fetched automatically.
# Alternatively pass --packet /path/to/public/sponza to its commands.
for room in town second sponza; do
    for family in direct snap; do
        python3 -B fair.py "$room" --family "$family" --src "$SRC" --check --bvh --table "$OUT"
    done
done
python3 -B fair.py sponza --family issue --src "$SRC"
for family in diffuse specular secondary window gloss; do
    python3 -B fair.py second --family "$family" --src "$SRC" --table "$OUT"
done
python3 -B fair_summary.py "$OUT"
# Optional Matplotlib chart using an output PNG path in temporary storage
python3 -B fair_chart.py "$PNG" "$OUT"
```

The summary and chart default to the checked-in table if the final CSV argument is omitted. The chart selects the direct sweep and the separate Snap follow-up. It leaves out other controls shown in the table. Open markers fail the measured support or sign check. The CPU check uses /Applications/Blender.app/Contents/MacOS/Blender by default. Set BLENDER to override. Use the prior and later reference columns separately. No raw inputs, image captures or timing receipts are required.
