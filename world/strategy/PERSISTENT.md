# Persistent finite-source visibility

**Keep this experimental.** Tighter joint rejection is the strongest component. Reusing a broad visibility law saves discovery relative to rebuilding the *same kind* of law. It barely competes with simply compiling the current smaller domain once. A later [trace](#why-the-shrinking-light-changed-the-answer) showed that an inherited **failure** triggered a better current solve. Even when pruning has little effect on speed it can rescue real positive light. A change in the envelope can also change the estimator and cause visible history dependence.

For current comparisons go to [direct-only results](#direct-only-clocks-and-selection) and [transfer into 36](#transfer-just-the-geometric-exclusion). In Town / Kitchen the simpler joint test costs 32.26 / 51.51 ms (31.00 / 19.41 FPS) versus 32.13 / 51.07 ms (31.12 / 19.58 FPS) with persistent 46. See [physical, hardware and alternate response comparisons](MOMENT.md). Godot point lights cannot price these optics. Historical controls below explain the differences and limitations.

## Contract and implementation

Use [World hard rays](../engine/persistent.metal), ordered landings, camera owner, opaque finite visibility, 16 sites, aperture enabled, and `--emitter-method 44`, `45` or `46`. These are opt-in. For direct-only comparisons add `--bypass --no-reflect --no-glass`. The first switch alone disables diffuse bounce but retains metallic returns. The last explicitly disables transmission under hard rays and conflicts with `--glass` and interface tracing. It is a diagnostic change of optics on transmissive inputs. The hidden audit instead enables four return samples and donor sky. Nothing caches radiance, depth or a filtered prior pixel. The [preceding contour route](CONTOUR_LAW.md) supplies the structural compiler, projected responses, conditional arcs, overlap handling and fallback.

* **44, fresh.** Import connected edge jumps per translating group and an immutable tree. Refit translated root bounds per frame. At a tree node test whether *one depth fraction* can satisfy all coordinate intervals. At fraction t the bundle is centered at O+tD with coordinate extents (1−t)B+tr, for receiver box O±B and source sphere (O+D,r). Then test a transverse separating plane using the true ball support. For any candidate normal n the bundle extends along n at most max(|n|·B,n·D+r‖n‖) from O. Reject a disjoint node before enumerating faces. A poorly chosen plane can miss an exclusion. No central-ray substitute is used. This combines the two ends locally. A separately reusable source hierarchy remains open.
* **45, persistent.** Pick the group with the most tree nodes. In its local coordinates store an expression over a larger box and ball. Increase B by componentwise max(.8B,.015r), radius to 1.45r. Check prior slot, then a projected neighbor and four offsets, accepting only when **both** occupied receiver bounds and the full current light lie within their old envelopes after margin. Reprojection uses the previous local camera. A poor hint costs a miss. Neighbor reuse crosses time. There is no same-dispatch flood fill. An inherited expression contains immutable edge or face keys and Boolean terms. Evaluate at actual positions. Always search the current tree for other groups, including previously absent entrants. A failed enlarged expression retries the current smaller domain, preserving fresh discovery. A resolved opaque closure already settles the union. Other unresolved cases get hardware fallback with any retained one-sided exclusion. Failure never implies clear.
* **46, cheaper first pass.** Use ordinary convex faces on the expanded domain. Reserve full contour construction for tight repairs and other moving groups. This avoids paying for expensive outline attempts in a broad region often crossing multiple topology events.
* **Local events in all three.** A signed edge at source point Q is proportional to f=(Q−O)·((A−O)×E), with oriented edge E starting at A. Use a fixed positive normalization at the current box center. Over receiver displacement u and endpoint displacement v, the change is u·((Q−A)×E)+v·n−v·(u×E), with n=(A−O)×E. Bound these terms by box support, sphere support and r‖B‖‖E‖ respectively, plus margin. Apply the same bound to sums and differences by combining coefficients first. Stable negative removes an absent blocker, stable positive closes the source, positive sum of two blockers proves closure, and a stable difference makes the weaker blocker redundant. These are sufficient local conditions. They detect changes in relative dominance without enumerating every curve crossing. Test only independent disjuncts from admitted records, preserving coupled Boolean clauses, synthetic chart axes and unresolved launch faces verbatim. Preserve relative order among surviving records.
* **Support versus topology.** Containment proves the stored *candidate domain* is still applicable under the assumptions below. It says nothing about fixed visible connectivity, exact cyclic order or nearest depths. Re-evaluate signs, eliminate provably buried terms and solve the remaining moving angular order in the reader. A one-bit occlusion union cannot replace ordered material hits. Refraction, opacity changes and nearest contact keep their own conventional paths. The [response comparison](MOMENT.md) measures separate opportunities after discovery.

World serializes frames. Two zero-initialized banks hold 240 bytes per slot, light and generation, 31.104 MB extra for two lights and one 32,400-slot bank of receivers, twice that with physical charts. A zero validity word forbids reads. Skipped slots or deactivated lights can leave older **valid** expressions. Even on reactivation they must pass both current inclusions. No age or screen ID establishes validity. At fixed native dimensions the previous-screen stride is 240. Another resolution requires changing the existing depth grid and lookup hint together. Out-of-grid IDs are rejected. The first frame has no hits. A cut needs no flush. Local vertices, connectivity, opaque membership, group identity, per-group common translation and atlas lifetime are contractual. Recreate the engine and recompile on unsupported edits including deformation, rotation outside this model, topology changes and group reassignment. Concurrent writers need distinct storage and synchronization. Tint, light power and camera can change independently.

These tests use normal-scale finite float packets. Padded containment, endpoint ordering, near-zero edges, ray bias and the empirical two-microradian filter lack a global numerical bound. Large local coordinates, extreme translation cancellation, grazing contacts and membership within a few ulps need adversarial tests. The ordered hardware path itself has [tie limitations](../compiler/ORDERED.md). No claim of unbiasedness, exact visibility or portable precision follows.

## Original profile with metallic returns enabled

**Scope correction.** The historical “direct” command used `--bypass` alone. Both banks were active because hard rays enable reflection and glass, and finite lights select a diffuse shader even under bypass. Neither packet transmits. Town has zero metallic draws. Kitchen has 77 eligible draws (484,150 triangles before per-pixel masks). A metal hit can trace a secondary ray, shade its landing and read a physical aperture. Motion and material comparisons must distinguish that contribution. The following clocks retain the original settings to isolate the compiler change. New direct-only comparisons follow separately.

Frozen engine `8de637499cf6970e4dc9192c761261212bab160616288610dfd159ab48748448`. See reproduction below. Apple M5 Pro on AC, charging. Native 3840 × 2160, two opposite-order sweeps on the [same packets](DOMAIN_SCENE.md), camera, geometry, tint and lights moving independently. Town 0–7 then 25–32, Kitchen 0–7. Complete serial offscreen elapsed includes updates, output and gaps from first draw. Startup through first completion is a separate clock. No live presentation or input latency claim. S is conventional opaque hardware spiral. 36 is the preceding guarded contour sampler. Site budgets match, optical estimates can differ. Values are measured milliseconds except FPS and decimal MB.

| Scene / method | Mean / FPS | p50 / p95 / p99 | Pass means | GPU / update | First / structural build | Metal / RSS |
|---|---:|---:|---:|---:|---:|---:|
| Town S | 37.12 / 26.94 | 36.89 / 45.10 / 53.45 | 37.20 / 37.04 | 36.64 / .014 | 118 / — | 130 / 54 |
| Town 36 | 33.28 / 30.05 | 32.98 / 40.54 / 47.13 | 33.25 / 33.31 | 32.81 / .014 | 370 / 53 | 150 / 74 |
| Town 44 | 33.82 / 29.57 | 33.31 / 40.42 / 48.85 | 34.21 / 33.43 | 33.34 / .014 | 424 / 53 | 164 / 77 |
| Town 45 | 34.03 / 29.38 | 33.79 / 40.23 / 47.01 | 33.76 / 34.31 | 33.57 / .014 | 417 / 56 | 226 / 139 |
| Town 46 | 33.30 / 30.03 | 32.64 / 39.80 / 46.03 | 33.42 / 33.19 | 32.83 / .014 | 416 / 56 | 226 / 139 |
| Kitchen S | 65.10 / 15.36 | 66.06 / 73.99 / 76.50 | 62.36 / 67.84 | 64.38 / .040 | 249 / — | 357 / 163 |
| Kitchen 36 | 61.77 / 16.19 | 61.60 / 68.19 / 68.26 | 57.71 / 65.84 | 61.06 / .042 | 3265 / 2818 | 563 / 753 |
| Kitchen 44 | 60.21 / 16.61 | 58.68 / 67.53 / 71.17 | 59.85 / 60.57 | 59.49 / .041 | 3252 / 2797 | 589 / 802 |
| Kitchen 45 | 63.38 / 15.78 | 63.04 / 71.97 / 73.65 | 63.58 / 63.17 | 62.61 / .045 | 3256 / 2801 | 651 / 864 |
| Kitchen 46 | 59.23 / 16.88 | 57.57 / 66.01 / 67.16 | 58.97 / 59.49 | 58.51 / .041 | 3281 / 2828 | 651 / 867 |

Cumulative S→46 gives 1.115× / 1.099×. Incremental 36→46 gives .999× / 1.043×. The Kitchen change reverses in one order. Treat the ranking as uncertain. Amortizing only the additional structural build over 64 frames gives 34.17 ms (29.26 FPS) / 103.43 (9.67), over 3,600 gives 33.32 (30.01) / 60.02 (16.66). That build requires about 15 / 482 frames to pay back against S at these means. Scene replacement and other startup work can move this crossing. No evidence for a 3–5× gain at superior or equivalent quality.

Retain the [earlier frontier](CONTOUR_FRONTIER.md), including faster adaptive points with different accuracy, e.g. Town C16 at 25.10 ms (39.84 FPS), and Kitchen 31 at 56.54 ms (17.69 FPS) on a different build and power history. The [reference study](MOMENT.md) compares the three frozen methods against dense hardware and independent Cycles, including motion, uncertainty and local failures. The earlier Godot Forward+ Fast **point** comparison is 3.369 ms (297 FPS) Town and 8.519 ms (117.38 FPS) Kitchen. Town also differs in track and power. Godot Kitchen early full spatial / motion RMS is 50.00 / 33.11 against the spherical direct reference. These optics and clocks cannot price equivalent finite lighting.

## Where work went

Separate diagnostics use both lamps over the first eight poses. Timings include both banks. Counts in this section describe the screen bank only. GPU stage means exclude the first pose. Extra boundaries and short, single passes limit precision. Discovery includes receiver bounds, local validation, copies, new entrants, event tests and all tight retries. A second lookup-only command tests the *same previous* pool on the actual boxes, writing only the selected ID. It measures a warm probe in isolation. Never add that probe to discovery.

| Measurement | Town | Kitchen |
|---|---:|---:|
| Tight-only 44 discovery, ms | 3.44 | 11.50 |
| 45 force fresh expanded / with reuse | 5.28 / 4.01 | 19.47 / 14.51 |
| 46 force fresh expanded / with reuse | 3.79 / 3.60 | 12.71 / 11.77 |
| 46 isolated lookup / later shade and output | .107 / 31.25 | .117 / 49.96 |
| 46 loose box / joint exclusion, second pass | 7.96 / 3.61 | 20.54 / 11.98 |
| 46 joint exclusion without event pruning | 3.56 | 11.77 |
| Finite response replay S / 36 / 46, ms | 9.45 / 7.63 / 7.91 | 11.56 / 8.63 / 8.23 |
| 46 occupied tile–light pairs | 446,964 | 509,760 |
| Contained at same slot / another slot | 112,244 / 66,659 | 183,125 / 92,342 |
| Inherited usable primary-group expression | 130,859 | 126,943 |
| Of those, final nonconstant candidate list | 60,862 | 119,801 |
| All final lists / closure / unresolved | 192,424 / 1,214 / 253,326 | 264,084 / 16,521 / 229,155 |
| Event test admitted / absent term removed | 4,110 / 1,306 | 47,752 / 16,486 |
| Pair tested / dominance found | 375 / 149 | 18,283 / 9,389 |
| Closed by single sign / pair sum | 1 / 32 | 996 / 1,435 |

The first event implementation admitted zero pairs in either room because unresolved launch faces disqualified entire lists. Processing independent terms alongside those faces fixed reach. Counts above are affected lists, can overlap and do not certify a final per-origin answer. A large inherited fraction consists of failures. In Kitchen, the cheaper broad pass saves construction but discards some contour reductions. The loose control uses the earlier independently expanded boxes and also loses 6,452 / 2,356 lists to unresolved fallback. The tighter exclusion therefore cuts discovery by 2.21× / 1.71× **against this ablation only**, while improving its support. The same current search under 44 usually avoids the extra pool cost. Selection by expected benefit remains open.

**Replay caveat.** Replay includes actual material, conditional integration and hardware fallback at native locations on the first 16² sites per 32² block, about 1.79 / 2.04 million primary records. It consumes the current grid directly and excludes construction and presentation. The historical recorder saves the **first** finite operation for lamp zero. On a reflecting pixel in Kitchen this may be a secondary landing. Replay binds its origin to a primary slot and checks containment, so neither those counts nor the following sparse Kitchen audit describe exclusively primary samples or actual reflected chart reads. This caveat also applies to earlier uses of that recorder in metallic scenes. The separate hidden audit probes the real consumers. It cannot be added to full-grid preparation as a whole-frame estimate. Actual first-pair hardware shadow requests per frame in millions for 44 / 45 / 46 were 141.04 / 141.23 / 141.23 Town and 106.88 / 107.13 / 107.51 Kitchen. See the [response study](MOMENT.md) for comparators. Most of the existing ray reduction predates persistence.

## Corrections, misses and history

* **Edits.** Rebuild every inherited 46 program at its original envelope and compare status and all live keys before combining current entrants. No discrepancies in either bank. The primary bank alone checked 373,977 / 436,841 inherited records including failures. The 11 states exercise repeats, camera, tint, power, source motion, group translation, jump, light removal and restoration, radius shrink, cut and return. No successful inheritance at first use or cut. Forced *re-centering* produces different routes. Initial, repeated initial, cut and return images agreed. Intermediate changes peaked at 32 / 129 display codes. Kitchen single reduced-radius source RMS changed by 1.018. At (3059,1160) warmed 46 and 36 gave RGB 129/75/40, fresh 46 and S16 black, S256 131/77/41. Across pixels differing by over 32, RMS vs S256 was 4.22 warm / 62.47 fresh. Independent direct CPU Cycles at 512 paths gives 125/73/39, with halves 129/76/41 and 120/70/37 (`python -B moment.py shrink`). This useful recovery still exposes dependence on camera and edit history. The [branch trace](#why-the-shrinking-light-changed-the-answer) below isolates the cause. The reference omits metallic returns and is local.
* **Events.** Suppressing event pruning changes up to 22 / 77 codes. Kitchen pose 0 (2428,1536) moves from 21/17/15 to 98/78/60 against S256 80/63/49. Both S16 and 36 give the former. Independent direct CPU Cycles at 512 paths gives 91/72/56 with halves 97/77/60 and 85/67/52 (`python -B moment.py event`). Across changes above 32 codes RMS falls 42.51→5.36 against S256. These two checks were chosen after observing differences. Dense hardware is a noisy same-model diagnostic.
* **Positive gaps.** Buried moving shutters give [98,12,0,131,0] at 0°, 45° and 90°, within one code of the independent integral, including with moments disabled. On the [sparse replay audit](CONTOUR_LAW.md), 46 recovers 75/81 and 79/80 general-mask narrow opportunities missed by the nominal hardware spiral, against 74/80 and 77/80 previously. The populations changed. Against 256 extra directions, unscaled linear response L1 gets better / worse / ties on 1072/152/67 and 8368/1080/68 general calls. Five Kitchen general calls are positive despite zero extra open directions. Resolve with denser integration. All 1,291 / 9,516 general ring mass checks satisfy the eight-bin tolerance. No blocked mapped general draw in 16,976 / 147,266. Raw predicates disagree twice per room on extra directions. The point guard would defer all four. Moments and arc widths have no equivalent guarantee.
* **Hidden and indirect.** With four sites, four diffuse return directions and reflections, physically addressed secondary finite visibility predicts 204 of 28.21M eligible occluded-view segments Town, 34.94M of 213.44M Kitchen. Offscreen predictions cover .155M / 56.62M and 803.67M / 1326.65M. No retained binary discrepancy in any category against matched nominal hardware checks. Uncertainty defers 70 / 2,033 sites, catching three Kitchen disagreements. Actual remapping and integration differ from nominal probes. Hidden ordered landings remain conventional. Town coverage is poor. Physical onward accuracy, complete mixed performance and robust general addressing remain open.

## Reproduce

Use the public inputs and dependencies in [the prior study](CONTOUR_LAW.md). From this directory run the following with the same Python environment on Metal. Outputs are temporary. Only the console aggregates are needed. To supply frozen source to another driver, call `persistent.restore(pathlib.Path(copy_of_engine))` on a disposable copy. It verifies the effective fingerprint. Historical clocks use that version throughout.

```sh
python -B persistent.py timing --frozen --modes -1 36 44 45 46
python -B persistent.py stages --frozen
python -B persistent.py queries --frozen
python -B persistent.py operation --frozen --modes -1 36 46
for t in edits ablate fixture audit; do
  python -B persistent.py "$t" --frozen --modes 46
done
python -B persistent.py hidden --frozen --modes 46 --sites 4
for t in stress eventStress; do
  python -B persistent.py "$t" --frozen --rooms second
done
for t in observe guard; do
  python -B persistent.py audit --frozen --rooms second --modes 46 --simple "$t"
done
```

The first 21 stage counters are occupied pairs, same and other slot containment, broad successes, inherited broad successes, empty / closed / list / unresolved status, inherited nonempty broad lists, six event flags in source order, equal-anchor mismatch, inherited successes ending as list / empty / closed, and broad successes changing status. Prior contour audit flags specific to construction (slots 48–56 and 65–73) are invalid for these methods. Use the separate stage counters instead.

**Decision.** Keep the independent joint-exclusion test and event predicates available for other ray consumers. Convex hull support, interval arithmetic, receiver reprojection and temporal coherence are established ingredients. The particular combination of persistent moving Boolean support, event pruning and conditional illumination is a candidate contribution. Originality, stand-alone pricing against tuned competitors and portability are inconclusive. The expanded representation is insufficiently optimized. It pays to copy failures and still searches other groups and retries broad misses. Test compressed successful local expressions indexed by physical group, with independently corrected entrants and stable estimator selection. Require improvements over tight-only discovery and hardware under edits, verified peak motion, greater hidden coverage, external holdouts and full precision sweeps before promotion. No SDK extraction yet.

## Corrected execution controls

New candidate source fingerprint `65921d670f1053098581b82d2612ad7d356cc501d1fc7934620c267b8bbad5f9`. Keep all earlier clocks and images on the frozen build. Three details matter when reproducing this result.

1. **Mapped uncertainty.** A sparse Kitchen replay found four blocked positive simple draws among 180,500, all at pose 5. Their own edge tests also classified them blocked. Example cell 481, light index 1, site index 6, two predicates, nearest absolute edge sine 6.72×10⁻⁸. Maximum mass 1.1921×10⁻⁷. Recheck every positive simple mapping against its own support. For contradictions or proximity within the existing numerical margin, test the actual mapped segment in hardware before accepting its weight. The instrumented correction added four hardware queries here and removed all four invalid draws. Isolating this change in 46 on the frozen host gave identical stores over the first eight poses in both scenes. Opposite-order Town changed from 36.46 ms (27.42 FPS) to 36.38 (27.49), Kitchen from 61.13 (16.36) to 63.08 (15.85). The latter costs 3.2% in this short check. Test sharing a single recheck path with general arcs before recommending it outside these experiments. This leaves errors in the width itself, zero-mass mappings and analytic moments unresolved.
2. **No unused hidden bank.** Within methods 44–46, inspect immutable packet factors when assembling World. An enabled reflection with any nonzero metallic factor or enabled transmission with any nonzero transmission factor conservatively retains all charts. So do enabled diffuse return, gathering, extended interfaces or an interactive session where diffuse return can be toggled. The first implementation missed this opportunity even on explicitly direct workloads. Finite lights force a nominal four-site diffuse program, which exits before tracing under bypass. Test the actual enable flag too. A zero multiplier remains zero even with textures. Material changes outside this immutable contract require rebuilding the decision. This ordinary specialization must be credited separately from mathematical sharing. Other eligible methods can use the same test.
3. **Direct-only comparator.** Pass both explicit disables in addition to diffuse bypass. Compare against retaining the bank on the same direct workload. Suppressing actual metal return to obtain a direct reference changes the optics in Kitchen. Never count that suppression as a speedup. Direct diagnostics also avoid collecting a reflected landing at a primary pixel.

The containment check compiles the shader expression on host SIMD and approaches a box face and oblique spherical boundary at float spacing over scales 2⁻¹⁰ through 2¹⁶. Of 118,300 trials, 114,702 lie inside in double and 93,923 pass. No false admissions or accepted empty slots. This isolates local containment arithmetic and leaves Metal rounding and upstream coordinate reconstruction unproved.

```sh
python -B persistent.py containment
python -B persistent.py paired --frozen
python -B persistent.py fixture --modes 46
for t in timed check queries audit; do
  python -B primary_laws.py "$t" --rooms second town
done
python -B primary_laws.py operation --rooms second
for t in clocks verify audit; do
  python -B transfer_bundle.py "$t"
done
```

### Transfer just the geometric exclusion

Change one node test in the earlier 36 and keep its search order, caps, endpoint handling, material code, hardware fallback and allocations intact. Test the new direct-only profile against itself. “Depth” uses the common depth interval with scale padding. “Joint” adds the transverse support plane. Same AC hardware, two opposite orders and full dynamic tracks as above. Grid times separately time poses 1–7. Unresolved counts cover primary lists over poses 0–7. A retained list can still fail per receiver.

| Scene / node test | Complete ms / FPS | p50 / p95 / p99 | GPU ms | Grid ms | Unresolved |
|---|---:|---:|---:|---:|---:|
| Town original | 34.83 / 28.71 | 33.77 / 42.23 / 55.73 | 34.39 | 3.355 | 259,161 |
| Town depth | 32.47 / 30.80 | 32.24 / 40.21 / 48.09 | 32.04 | 1.742 | 253,344 |
| Town joint | 32.26 / 31.00 | 31.67 / 40.83 / 47.71 | 31.67 | 1.784 | 253,336 |
| Kitchen original | 53.04 / 18.85 | 50.44 / 65.54 / 67.13 | 52.30 | 9.514 | 233,644 |
| Kitchen depth | 51.85 / 19.28 | 50.49 / 62.76 / 64.26 | 51.09 | 9.132 | 232,204 |
| Kitchen joint | 51.51 / 19.41 | 49.79 / 63.56 / 64.17 | 50.78 | 8.847 | 231,247 |

Both variants improve on the original complete frame in each pass. Joint gives 1.080× / 1.030×, with at most 0.7% extra over depth alone. Metal allocation stays at 150 / 563 MB. Mean structural build spans 51–52 / 2,816–2,827 ms. No extra table or per-frame host preparation. The component has a credible standalone use in beam traversal. Prefer testing the nearly free depth rewrite first. A 1.88× / 1.08× grid ratio here is substantially less than the loose-control ratio inside persistent compilation. The transverse test should justify itself per workload. Different discovery reach can change which estimator runs. Neither timing result alone shows equivalent accuracy.

### Direct-only clocks and selection

Use the current candidate with diffuse bounce, metal return and transmission explicitly disabled for every row. Same complete clock and source/site budgets as the first table. The forced control builds both banks with exactly the same disabled effects.

| Scene / method | Mean / FPS | p50 / p95 / p99 | Pass means | GPU / update | First / structural build | Metal / RSS |
|---|---:|---:|---:|---:|---:|---:|
| Kitchen 44 | 51.70 / 19.34 | 50.21 / 62.94 / 63.80 | 52.34 / 51.06 | 50.98 / 0.041 | 4108 / 2795 | 562 / 752 |
| Kitchen 45 | 52.14 / 19.18 | 50.49 / 63.97 / 67.16 | 52.30 / 51.98 | 51.39 / 0.040 | 3253 / 2802 | 593 / 783 |
| Kitchen 46 | 51.07 / 19.58 | 49.32 / 65.91 / 66.12 | 51.28 / 50.85 | 50.34 / 0.041 | 3267 / 2817 | 593 / 783 |
| Kitchen 46 forced | 53.66 / 18.64 | 52.21 / 64.85 / 66.19 | 53.81 / 53.50 | 52.97 / 0.042 | 3042 / 2801 | 651 / 864 |
| Town 44 | 32.16 / 31.10 | 31.41 / 39.47 / 49.38 | 32.26 / 32.05 | 31.74 / 0.013 | 170 / 52 | 149 / 72 |
| Town 45 | 32.47 / 30.80 | 31.85 / 40.40 / 47.95 | 32.59 / 32.35 | 32.03 / 0.014 | 166 / 53 | 182 / 104 |
| Town 46 | 32.13 / 31.12 | 31.36 / 39.57 / 48.62 | 32.18 / 32.08 | 31.70 / 0.013 | 167 / 53 | 182 / 104 |
| Town 46 forced | 34.50 / 28.99 | 33.88 / 41.54 / 49.53 | 34.19 / 34.80 | 34.07 / 0.014 | 174 / 56 | 226 / 138 |

With 46 the unused bank costs 1.65 ms Town (3.530→1.882 discovery) and 4.50 ms Kitchen (11.312→6.812). It generates 517,296 / 516,112 extra occupied pairs over eight poses. Removing it saves 44 / 58 MB Metal allocation and improves serial completion 1.074× / 1.051×. The same primary lists survived and all 24 direct stores matched byte for byte. Ordinary flags still selected both banks in Kitchen, as did a positive transmission edit with reflections disabled in each scene. The CLI rejected both conflicting glass settings. The revised guard kept all shutter checks within one code. Keep the earlier frozen controls separate. Comparing current ordinary and explicitly direct images changes no Town pixel, but changes 878,886 pixel-frame pairs in Kitchen with a peak of 253 codes. Interactive and arbitrary transparent gameplay remain unverified.

Direct-only 46 versus fresh 44 yields 1.001× / 1.012×. Compare the simpler joint test in 36 above, within 1% on either scene. With the current deterministic estimator, the strongest local history win turns out to be a better present-frame retry. A smaller persistent representation needs to beat that simpler control with more stable accuracy. See [the same-build reference study](MOMENT.md) for the direct-only hardware, model and physical controls.

The corrected Kitchen direct subset replay costs 11.606 ms S16, 8.266 ms 36 and 8.041 ms 46 after discovery. These are means on states 1–7, about 2.043M occupied native records. This recovers only 1.028× over 36 on the subset, 1.443× cumulatively over S. Reuse construction and validation are charged in the full clocks. The corrected direct audit records only primary shading. On the same sampled locations, 36 → 46 reproduces the narrow recovery counts above. All checked general ring widths pass. All 10,469 / 180,496 positive simple and 16,976 / 147,266 positive general mapped draws agree with hardware. No mismatch among 11,331 / 10,902,249 checked retained binary decisions. The raw point classifier still disagrees twice in each room on extra directions, including a simple mask. Its guard would defer those sites, but a point guard cannot validate an integral. Guaranteed support and exact topology therefore remain open. Total actual shadow rays per frame averaged over the first pair in millions for 44 / 45 / 46 were 141.04 / 141.23 / 141.23 Town and 104.05 / 104.30 / 104.68 Kitchen. The cheaper broad pass does slightly more downstream traversal.

### What the transferred test changes

A tighter enclosure can avoid an overflow or change the surviving predicates. That changes integration, estimator selection and where hardware rays are taken. Both transferred variants preserve the full physical sphere in the rejection test. This does **not** imply identical final images.

* Across the complete tracks, depth changes 18,170 / 37,506 pixel-frame pairs relative to the same direct 36. Joint changes 352,473 / 58,996. Peaks are 17 / 99 codes for either method. Pooled change RMS is .012 / .082 for depth and .039 / .091 for joint.
* Against the same-model S256 hardware result at pose zero, Town RMS is 1.03456→1.03455 and Kitchen 9.29561→9.29539. Among changed Kitchen pixels, depth improves 7.07→5.97 and joint improves 6.84→5.78. These subsets differ.
* The largest pose-zero Kitchen change, selected after viewing numerical deltas, is (1910,1117). Both rewrites change RGB 10/8/6→86/48/27. S256 gives 80/45/25. Independent CPU Cycles at 512 paths gives 86/48/27 after display, halves 91/52/30 and 81/45/25 (`python -B moment.py transfer`). This single agreement does not settle the remaining changes, motion error or matched-quality ranking.

The transferred tests average 141.17M / 105.65M shadow requests at depth and 141.17M / 105.53M at joint across poses 0 and 1. On the sparse primary audit both recover 74/80 Town and 78/81 Kitchen narrow general misses. No retained binary disagreement or blocked positive remap observed. Two raw disagreements per room remain for either test before point guards. Retain precise event, model, motion and uncertainty checks before porting the tighter rejection more widely. No external engine currently isolates this identical traversal primitive at matched output. Keep Godot application context separate.

### Why the shrinking light changed the answer

Trace Kitchen (3059,1160) with `python -B shrink_trace.py` and again with `--historical`. Both direct-only current and historical mixed 46 give the same diagnosis. The light moves and then shrinks. The ordinary 16 spiral positions all hit blockers, independently checked in the instrumented draw.

* **Warm.** The old enlarged radius .13725 m still encloses the light. Its stored result is a ten-record **overflow**. Rebuilding at that original anchor reproduces the complete trace. A failed broad expression triggers the full contour walk on today's tight domain. Two coupled two-edge contours and a face fit in five records. The reader combines them into four predicates with blocked truth word 0xff2f. Conditional integration finds positive angular fractions on rings 9–15, from .06739 through .22266. Result 129/75/40.
* **Fresh.** Recenter the enlarged domain around today's smaller source, radius .04255 m after expansion. Nine ordinary faces fit the ten-record limit, so the scheduler skips the contour retry. At this origin the fourth face exceeds the four-predicate reader limit. The already assembled one-sided blocker word 0xf888 rejects 15 sites. The remaining hardware ray is also blocked. Result black.
* **Intervention.** Force the current tight contour retry after fresh discovery (`--repair`). This restores all five records and the 129/75/40 result without history. The useful operation is repairing a nominally successful expression that is too expensive for the reader. No old positive aperture was carried here. Neither alignment events nor stale radiance explain this example.

**A general retry diagnostic.** A list with more than four entries need not overflow the four-predicate reader. It is a cheap warning. In a disposable build, retry the tight contour walk when a successful broad list has five to ten records. Keep all other handling. Run `shrink_trace.py --large` for the two witness histories and `--track` for eight native direct-only dynamic poses per room. The retry fires on an additional 14,040 / 446,964 Town pairs and 24,449 / 509,760 Kitchen pairs. The unresolved list count drops only 47 / 69. A first attempt to collect grid counters on the ordinary hardware reference had no atlas to read. The corrected instrumentation checks eligibility before reading.

Exploratory single forward passes include a separate CPU counter scan between completions. Never compare these clocks to the production timings above. Town grid discovery moves 2.05→1.93 ms, complete 36.75 ms (27.21 FPS)→35.62 (28.08). Kitchen grid moves 6.84→6.65 ms, complete 53.85 (18.57)→50.83 (19.67). Changes are inconclusive without uninstrumented, reversed orders. The retry remains a diagnostic.

Both witness histories now produce 129/75/40, consistent with independent direct CPU Cycles at 512 paths (125/73/39, halves 129/76/41 and 120/70/37). Across eight poses, retry changes 10,879 Town and 39,310 Kitchen pixel-frames (peak 33/42 codes, whole RMS .024/.064). Comparing warm with forced fresh centers under each policy, disagreements fall from 9,365 to 2,928 in Town and 18,405 to four in Kitchen. Peak differences fall from 33 to one in both. At pose zero, on changed pixels alone, RMS against the same-model 256-site hardware image drops from 1.389 to .786 Town and 3.509 to .713 Kitchen. Errors still increase on 154 and 648 pixels respectively, against 835 and 7,339 improvements. S256 can miss narrow support too. Godot's point source cannot evaluate this change. Independent motion error and general history invariance remain open. Test a predictor of actual reader predicate pressure, including short lists with high-arity faces, with independent moving patches and paired production clocks before considering adoption.
