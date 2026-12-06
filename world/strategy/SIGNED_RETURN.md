# A signed correction for the light missed through a narrow gap

[Receiver shader](../engine/conditional.metal) · [Reproduce](signed_return.py) · [Prior controls](COLLECTIVE_RETURN.md)

The previous deterministic cosine spiral never saw a thin slit in a closed room. This experiment uses geometry at two current first contacts to predict a complete angular slice. It explicitly samples a gap even when it is much thinner than the usual direction spacing. A separate correction ray can discover light absent from the prediction or remove light assigned to a hidden donor. The method works on one-bounce surface return in World hard rays, including secondary readers. It remains a packet experiment.

## Conditional integral

Choose orthonormal receiver axes t,v,n. Stratify x uniformly in [−1,1] with a random shift. Write

    k = n sqrt(1−x²) + v x
    w = k cos θ + t sin θ,     −π/2 < θ < π/2.

The spherical Jacobian is cos θ / sqrt(1−x²). The receiver cosine is sqrt(1−x²) cos θ. Consequently, given x, integrate the incoming response F against p(θ)=2 cos²θ / π. F is the same emission, current direct response, optional donor sky and escape weight as ordinary return. It vanishes below the geometric horizon. Donor sky uses separately randomized directions. Endpoint displacement, material assumptions and the hardware intersection rule remain part of the target.

Pilot rays at ±π/4 find two current triangles. For each plane through an edge and the launch point, with inward normal b, its angular test is b·k + (b·t) tan θ ≥ 0. Intersect three such inequalities to locate each pilot triangle's inward boundary. A miss uses a fixed provisional cut. Where the supports overlap use a single midpoint split. These boundaries need no exact ordering proof. They only partition the **prediction** into disjoint intervals. The actual ray always asks for the first admitted contact and includes any competing geometry.

On each nonempty interval [l,h], freeze a four-component response C. Sample θ=T(u) with a fresh uniform u and positive derivative over the full interval. Add

    C [(h−l) + cos(h+l) sin(h−l)] / π + T'(u) p(θ) [F(θ)−C].

The first term integrates C exactly. Conditional expectation of the second term restores the missing integral, including negative corrections. This argument assumes independent continuous randomness for residuals given cuts and controls. Production experiments use finite float arithmetic and deterministic hashed streams. There is no guarantee on arbitrarily thin support, individual images, downstream nonlinear operations or display clipping. No signed term is clipped before adding return. A miss or inaccurate pilot can greatly increase variance.

## Execution choices

All routes use current geometry. Rebuild predictions in registers per receiver and slice, including after edits. There is no separate import compiler, cross-frame cache or persistent prediction buffer. Cost grows linearly in requested slices. Two pilot queries plus at most three ordinary residual evaluations per slice still depend on hardware traversal complexity. Each ordinary evaluation pays for actual donor material and shadow or sky reads. The following modes take `--return-control` with `--surface-bounce N` and optional `--return-seed` on flat opaque point-light packets.

1. **Random disk** uses N ordinary cosine spiral sites with a random rotation, radial shift and randomized donor sky.
2. **Target** uses N slices, geometry pilots, uniform-angle residuals and C=0. This isolates boundary stratification.
3. **Full** additionally shades both pilots, extrapolates their responses through the two outer intervals and predicts sky in the inferred gap.
4. **Sky** uses geometry pilots, predicting zero for donor hits, sky for misses and sky in the gap.
5. **Warp** adds a quadratic change of variables toward the larger endpoint cosine with relative derivative ≥.08. Suppress uncertain central sky predictions wider than .08 radians if a pilot hits. This guard changes variance only.
6. **Selective** spends three corrected samples only on a nonempty inferred gap of width ≤.08 radians, using mode 4 there. Otherwise sample the entire conditional law once. If U,V are independent uniforms, y=√U cos(2πV) has semicircle density. Setting sin θ=y yields p exactly in real arithmetic. This cheaper route still pays for the pilots. The threshold is exploratory and has no error meaning.
7. **Oriented** determines an axis once per receiver. Two opposing pilot rays tilted about 19° from the normal seek nearly opposite projected boundary planes from their first triangles. Try the other tangent if this fails. Discard nearly coincident pairs. No hit along the centre is required. Orient t across the inferred opening, then use Selective along this axis. When no pair is found use Random disk with the same N.
8. **Shared** keeps the two inferred planes as a continuous approximation across all N slices, saving the two subsequent per-slice discovery rays. Each inward edge plane b yields θ = atan[−(b·k)/(b·t)]. The support and sky prediction can extend beyond either triangle. The algorithm still samples every nonempty angular stratum on narrow admitted slices. Broad or overlapping slices get the ordinary conditional draw from Selective.
9. **Continue** follows an inferred inner boundary across at most one further triangle before fitting the shared pair. For a projected edge within .05 slope of the centre, it probes just across that edge. A hit supplies a new candidate triangle. This helps when arbitrary triangulation masks the physical edge. The extra test can also displace a real edge. The randomized correction always retains full support in the ideal arithmetic model.

Choices 7–9 condition the entire integral on fixed geometric pilots independent of the subsequent randomized directions. Rotating the basis preserves the cosine measure. The pair threshold and bounded continuation affect cost and variance. They supply no omission or accuracy guarantee. Cost of constructing two shared planes is independent of N, although evaluating them and applying the residual still scale with N.

Control variates and integrated approximations have extensive prior art, including [Crespo et al.](https://arxiv.org/abs/2008.06722) and [visibility sampling analysis](https://doi.org/10.1145/2231816.2231819). The candidate here is the cheap pair of projected first-contact cuts driving a signed conditional integral. It needs only ray queries, triangle positions and scalar arithmetic. Another platform would have to match opacity, tie and bias rules. Novelty, commercial advantage and portability are unverified.

## Narrow opening and signed overlap

The [prior shutter](COLLECTIVE_RETURN.md) is an isolated correctness fixture. At pixel (1920,1080) the gap is .02 units wide at distance 4.9997. Compare linear red incoming light including ambient times escape, before receiver material or display. Independent integration uses the projected rectangular limits, an antiderivative in y and 64-point Gauss integration in x. Reference values below include clipping at the end of the enclosing walls. No equivalent Godot operation or performance claim applies to this fixture.

* Exact target about .00040000. With ordered contacts the prior spiral 16 returned zero. Random disk 16 was positive on 5 of 128 seeds, standard deviation .00243. Target 4 and Selective 4 were positive on all 128, mean .00039999, standard deviation .0000162. Their variance reduction here comes almost entirely from physical boundary stratification. Full 4 suffers occasional large erroneous sky predictions, standard deviation .000794. Restricting broad predictions reverses this regression.
* Move a third black shutter across half the slit. Selective 4 gives .00019867 (SE .00000189 across 256 seeds) versus .000200067. Full 4 can go negative, minimum −.00870. Retain the negative correction. Replace that shutter with a unit emitter behind the original opening. Selective 4 gives .00120666 (SE .00000775) versus .00119982. This also tests light absent from a sky prediction. With both shutters closed, open and closed again, Selective gave 0, .2 and 0 over 16 seeds.
* Rotate the enclosure around the unchanged receiver normal. At 45° Selective detects the opening on all 128 seeds. At 90° only **one** seed detects it, standard deviation .00442. Random disk 16 detects it six times at 90°. Stratification along the wrong axis loses its advantage. Nominal full support alone fails the reliable narrow-feature requirement.

## Complete external comparison

M5 Pro AC, macOS 26.4, native 3840 × 2160 public adapted Truck Town, two reversed orders of 20 states 17–36. Camera, lights, tint and translations all change on every transition. Means include first frame, dynamic updates and completion gaps. Exclude launch, presentation, gameplay and input latency. GPU operation diagnostics write incoming return directly during camera raster, with independent forced waits and states 1–7 after warmup. They include overdraw and output. Compare within columns only. Native nearest permits unspecified ties except the last two ordered rows. Both sides use the same static opaque specialization and donor sky.

The last columns compare native display RGB to independent Cycles, poses 31→32. Two 16-path draws through six bounces, half split RMS 2.52 spatial and 3.24 signed change. Worst motion is the maximum across 120² tiles. Noise limits comparisons.

| Route | Complete ms (FPS) | p95 / p99 ms | Return GPU ms | Spatial / change RMS | Worst motion |
|---|---:|---:|---:|---:|---:|
| Prior spiral 16 | 39.63 (25.24) | 53.91 / 70.83 | 41.05 | 6.12 / 7.42 | 25.44 |
| Prior guarded sharing 16 | 21.43 (46.66) | 34.90 / 38.72 | 19.64 | 6.12 / 7.42 | 25.42 |
| Random disk 4 | 17.97 (55.65) | 32.16 / 32.88 | 16.57 | 7.23 / 9.06 | 31.53 |
| Random disk 16 | 63.57 (15.73) | 81.44 / 83.79 | 60.78 | 6.25 / 7.53 | 26.74 |
| Random disk 64 | 251.91 (3.97) | 277.50 / 283.14 | 244.16 | 6.08 / 7.26 | 26.03 |
| Target 4 | 69.22 (14.45) | 85.25 / 86.81 | 70.69 | 7.42 / 9.38 | 30.67 |
| Full 4 | 94.47 (10.59) | 111.45 / 115.45 | 95.10 | 6.78 / 8.38 | 29.06 |
| Sky 4 | 71.90 (13.91) | 87.41 / 87.87 | 68.07 | 7.01 / 8.73 | 30.42 |
| Warp 4 | 73.58 (13.59) | 88.22 / 92.52 | 74.59 | 7.69 / 9.78 | 34.46 |
| Selective 4 | 33.20 (30.12) | 44.49 / 49.35 | 31.84 | 7.20 / 9.01 | 30.70 |
| Selective 16 | 111.32 (8.98) | 127.26 / 134.44 | 111.36 | 6.31 / 7.63 | 26.71 |
| Ordered random disk 16 | 189.45 (5.28) | 210.40 / 236.62 | 185.16 | 6.25 / 7.53 | 26.74 |
| Ordered selective 4 | 97.14 (10.29) | 109.66 / 110.92 | 93.18 | 7.20 / 9.01 | 30.70 |

Reuse [Godot 4.7.2 Forward+ Indirect](COLLECTIVE_RETURN.md), 9.947 ms (101 FPS), 14.15 / 11.73, worst 32.69. This is 3.34× faster than Selective 4 under different indirect support, shadows, BRDF, host and timing window. Godot Fast took 3.575 ms (280 FPS), 16.08 / 13.84. No external engine equivalent is established.

Selective reduced Full cost by 2.85× with worse physical agreement. It also remains 1.55× slower than prior guard, with higher error. Guard changes sampling frequency and fails on the slot. Do not treat either as matched. Dynamic CPU update .012–.019 ms, separate acceleration preparation .062–.137 ms, Metal 96.2–96.3 MB, process peak about 54–55 MB possibly overlapping Metal. Launch to first completion .107–1.46 s with compiler cache differences. A separate cut-only camera diagnostic takes 13.07 ms for Selective 4 discovery versus 31.84 ms for its return. Different compiled code prevents exact subtraction.

At pose 31 assess two 64² crops beginning (2760,1680) and (1888,1048). Mean narrow split rates over eight seeds are only .014% and .391% in the cut diagnostic. RMS across pixels of 32-seed linear red standard deviation follows.

| Route | Road | Centre |
|---|---:|---:|
| Random disk 4 / 16 / 64 | .135 / .056 / .020 | .060 / .023 / .008 |
| Target 4 | .133 | .065 |
| Full 4 | .096 | .058 |
| Sky 4 | .133 | .064 |
| Warp 4 | .210 | .089 |
| Selective 4 / 16 | .141 / .068 | .056 / .026 |

Full reduces Target variance on the road, but costs more and loses to random disk 16. A noisy same-model control with 64 seeds of 256 random hardware sites gives crop means .36394 / .13144, per-pixel RMS SE .00095 / .00041. Mean differences for Full 4 are −.000020 / −.000021. These aggregate checks cannot detect every bias or certify physical accuracy.

## Orienting the cuts and following seams

Use the same controls and clocks. Build `d892de527dd28401` adds modes 7–9 and rejects a positive seed without an estimator before entering the live server. The second reproduction command ran on this build. This comparison includes the geometric search on every receiver.

**Ordered support checks.** For the original slit, a ray along the receiver normal sees sky. The off-axis pair still finds the rims. Shared and Continue both pass the same overlap and hidden-emitter checks to the reported precision. Sweep 12 rotations from 0° to 165° in 15° increments, using the same 64 seeds at every angle. All three oriented methods detect positive return on every one of 768 observations. Shared means range .00040117–.00040141, each with SD about .0000153. Fixed Selective misses all first 64 draws at 90° and one positive outlier takes the 105° mean to .00188.

Change only the arbitrary shutter triangulation at 0°, 45° and 90°. With a transverse seam Shared detects the gap once per 64 at 0° and 90°. Continue restores all 192 positive detections and agrees with the clean means. With a strip .1 units wide along each inner rim, even Continue gives **10–11 negative estimates per 64** with SD .000423. Shared gives 20–21 negatives. A bounded walk across one triangle fails general subdivision invariance.

Move the slit centre sinusoidally by ±.2 and its half-width from −.006 (overlap) to .018. Score 120 current states per orientation, changing seed each time. Shared and Continue both detect all 81 positive states at 30° and 90° and give zero on all 39 closed states. Independent projected mass averages .00029206. Their means are .00029306 and their signed change RMS is .0000204 at each angle. At 90° Random disk 16 detects two positive states with change RMS .00162. Fixed Selective detects one with .00648. At 30° fixed Selective already reaches .0000149. Different ray counts, the changing seed and the isolated synthetic receiver preclude a frame speed or general visibility claim. There is no Godot equivalent.

**External Town repeat.** Same AC native dynamic protocol and independent pair as above. The isolated discovery raster took 5.42 ms for Shared and 5.72 for Continue. The two pose 31 crops found candidate planes at .049% / 7.40% of receivers for Shared and .049% / 7.69% for Continue. This diagnostic counts proposed pairs. It cannot certify real gaps or show how many later slices admit a narrow split. Most receivers fall back to the ordinary randomized disk. The hardware still pays the divergent shader and the search. The two-crop linear standard deviations for Continue 4 were .135 / .060 and for Continue 16 were .056 / .024. Random disk matches or slightly improves these. Memory stayed near 96.2 MB Metal and 55 MB process peak. Dynamic CPU edits took .012–.016 ms, diagnostic geometry updates .063–.115 ms. Startup through first completion ranged .103–.953 s.

| Route | Complete ms (FPS) | p95 / p99 ms | Return GPU ms | Cycles spatial / change RMS |
|---|---:|---:|---:|---:|
| Prior spiral 16 | 40.86 (24.47) | 55.07 / 60.86 | 37.99 | 6.121 / 7.419 |
| Random disk 4 | 18.53 (53.97) | 32.30 / 33.45 | 16.86 | 7.232 / 9.064 |
| Selective 4 | 33.53 (29.83) | 47.32 / 47.47 | 31.85 | 7.200 / 9.014 |
| Oriented 4 | 23.12 (43.26) | 36.27 / 38.55 | 23.36 | 7.244 / 9.081 |
| Shared 4 | 24.36 (41.04) | 36.37 / 39.13 | 23.81 | 7.236 / 9.070 |
| Continue 4 | 26.04 (38.40) | 43.23 / 46.51 | 23.63 | 7.237 / 9.070 |
| Random disk 16 | 60.81 (16.45) | 76.49 / 76.53 | 62.09 | 6.253 / 7.533 |
| Shared 16 | 77.85 (12.85) | 93.49 / 93.94 | 77.31 | 6.257 / 7.538 |
| Continue 16 | 78.10 (12.80) | 90.49 / 93.63 | 77.45 | 6.256 / 7.538 |

Against fixed Selective 4, Continue 4 gains 1.35× on the isolated return raster and 1.29× on complete frames. Changed fallback, coverage and samples contribute. Against Random disk 4 it loses 1.40× on both clocks without improved measured physical agreement. Sharing planes across all slices saves pilot queries where a pair is found, but Shared 4 loses to Oriented 4 overall. All three oriented four-slice modes retain worst motion tile RMS 31.53. Prior guarded 16 above remains a stronger approximate comparator. Reused Godot Indirect completes 2.62× faster than Continue 4 with much larger independent errors and incompatible optics. The slit improvement does not transfer to a Town speed or visual win.

## Reproduction and decision

With the [World prerequisites](../benchmark/README.md), Python 3.12, NumPy 2.5.5, Pillow 13 and Blender 4.5.2, run from the checkout root

```sh
python3 -B world/strategy/signed_return.py slot rotate variance discovery time images
python3 -B world/strategy/signed_return.py orientation guide_cost guide_time guide_images --plate /tmp/return.jpg
```

Omit the optional plate to discard all captures. Linear diagnostics recompile a disposable scissored shader, vary the hash key per repetition through a spare packet field, and return a float through BGRA bytes. The timing build was 911b89504be7ab87 on packet bfeb50a6347dc156. Initial variance and physical frames used ea568048b2f1555b before adding Selective. Selective results and ordered slit controls ran on the timing build. Replayed prior spiral physical RMS agrees to reported precision. Individual stages ran separately. Shared engine edits require final cross-build verification.

Keep conventional defaults. Fixed-axis support and one-step seam invariance fail. Economics beyond these implementations remain inconclusive. Next compile candidate apertures across adjacent coplanar faces once per moving domain. Select them before per-receiver pilot queries and charge search, transfer, invalidation and fallback against the ordinary randomized disk and guarded sharing. Require new orientations, changing and partially hidden donor boundaries, invalidation, textures, alpha and instanced scenes, downstream reflections, optically matched temporal and adaptive competitors, independent converged motion, long perceptual playback and a measured advantage on more external packets before promotion.
