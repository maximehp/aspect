# Visibility after the tenth record

**Decision.** Keep method 36. Using new positive answers saves measurable time in Town once delivered. Construction and delivery still cost too much in complete frames.

A failed receiver tile can still describe positive and negative visibility with one walk. The [earlier implementation](REACH_SECTOR.md) repeated construction for each source patch, reserved another 398.13 MB and binned every surviving direction. Here the emitted cell still fits in 192 bytes, unless stated. The intermediate uncertainty is the union of possible obstruction. Its cost in **lost decisions** scales with the size of that union. Its **construction cost** still depends on geometry visited. Storage stays bounded even when every face overlaps.

## What is compiled

* Keep 36 and its signed contours through the tenth record. A further face switches to progressive accumulation on the same hierarchy cursor. A 32-bit mask covers the same spherical triangles as the earlier sectors. Keep separate masks for possible unresolved support and definite obstruction. Union possible footprints, remove certified dark bits, stop when nothing remains potentially clear. Later darkening of an unknown bit is a foregone opportunity at that stop. No overlap is summed twice.
* A convex face needs consistent segment crossing and signed side tests. Bound both orientations across the receiver box. For each edge E from A the scalar triple product with the segment varies linearly with launch displacement at fixed endpoint. Bound this term over the box and include the mixed endpoint term proportional to radius × box radius × edge length. Keep both possibilities near cuts. Definite occlusion requires clearance including the .0002 start and .0004 end trims. Numeric padding is empirical. Existing complete shortcuts, endpoint reconstruction and tiny triangles also need independent verification.
* `scalar` tests 32 enclosing balls. `stream` evaluates each linear condition h + v·u on the 18 distinct patch vertices. For u = z / |z| with z a convex combination of the three unit vertices, .70 ≤ |z| ≤ 1. The distances of the middle and corner supporting planes from the center are about .816 and .863. Thus all three values min(h,.70h) + v·vertex strictly positive certify positivity throughout. The compiler emits constant incident-bit masks, without loops over patch-specific objects. `tile` discards remaining clearance on unresolved prefix substitution. `build` charges the stream walk but reads only the old prefix.
* `hold` delays two broad restrictions at their first occurrence. `tight` instead compares the possible footprint of each new face with those delayed. On exhaustion mark the smallest still-live footprint unresolved and recycle every buried identity. Two identities fit the existing padding. `pack` and `wide` try eight and sixteen at another 8.29 or 16.59 MB. The greedy ranking ignores actual incident radiance. At substitution, retry deferred faces and the original ten at the actual launch. Retain their joint predicate where possible. Bound unresolved pieces again at this point. An unresolved outline costs all remaining positive support.
* `fine` applies separate uncertainty to the start-plane sign, where reconstruction error of the far sphere root cannot perturb the launch. `slab` groups nearby launch faces in two additional parallel slabs (+4.15 MB), storing true vertex extrema and the union of their footprints. Same-side endpoints exclude an entire family at substitution. This weaker test can erase useful finer restrictions when the launch stays inside the slab.
* `deep` extends the post-spill visit budget from 640 to 1,920. `cursor` instead projects unopened subtrees at the budget. Preorder skip links cover the rest of the local instance and the remaining top tree. After 96 such roots abandon all remaining clearance. `prune` uses the same test throughout overflow. A plane with the whole launch box behind and the candidate box ahead permits a hit only for endpoint patches that can reach the latter side. Pick the strongest axis gap and test that axis and four transverse tangents. Skip subtrees disjoint from all live support.
* `clip` carries those rejections into a surviving leaf, so its lost footprint cannot include directions that fail a box test. `lean` schedules the same final signs and mask lookup with predicated selects. `shell` also tests a moving supporting plane of the emitter itself. `cap` keeps only that test for projected boxes. For outward unit endpoint normal q, require **both** actual segment ends to satisfy q·(P−center) ≥ radius−margin. The whole segment then satisfies it by convexity. A box with relative center c and halfwidth a is absent wherever q·c + |q|·a falls short. Within each octant this is linear in q and shares the vertex masks. A launch on the wrong side after the normal offset falls back unless independently blocked. The [reader guard](shared_walk.py) uses .0003 plus the root allowance at the true launch. The tile expands further for box extent and numeric padding.
* The output reader tests the retained predicate, guards its signs and checks actual endpoint radius before using sector clearance. Definite blockers suppress traversal. Unresolved cases use ordinary opaque hardware. Every original 64-site sample retains its measure. A visible site still needs the material response. This supplies binary support only. It gives no nearest ordered material, dielectric or indirect solution.

## Why does the simple union saturate?

[Cause replay](shared_cause.py) hashes about one actual overflow launch in 1,024 whose `stream` cell lost all potential clearance. Continue from the first excess leaf through the original visit limit without stopping at saturation. Of 14,840 Town and 12,649 Kitchen launches, 5,129 / 9,411 still hit the visit limit and 50 / 100 reached a whole blocker. The following **conditional** results cover only 9,661 / 3,138 finished suffixes. Weight by launches and potentially near-facing endpoint sectors. A sector can straddle the limb. Counts measure support bounds rather than independent causes of physical darkness.

| Suffix census | Town | Kitchen |
|---|---:|---:|
| Live sectors considered | 214,659 | 69,856 |
| Unresolved over box | 214,301 | 67,510 |
| Unresolved substituting true launch | 201,814 | 41,872 |
| Of those touched by a launch-contact plane, including both ends | 193,158 | 1,578 |
| Unresolved after also tightening the launch sign | 168,422 | 39,756 |
| Of these touched by a launch plane / emitter plane | 20,100 / 152,345 | 953 / 25,098 |
| Multiple plane families / at least nine candidate contributors | 158,312 / 129,436 | 35,831 / 17,146 |
| Launches with multiple actual first triangles / multiple instances | 8,199 / 306 | 2,302 / 587 |

Contact means the padded plane interval reaches that end, even when the face itself misses. Plane multiplicity uses an approximate hash of consistently oriented unit plane and offset rounded at 1e−4. Actual multiplicity uses 64 shifted hardware closest hits across the complete scene, including the prefix. It cannot attribute ownership to a particular suffix record. Some 7,438 / 2,084 launches show both answers. Many overlapping restrictions survive even at the exact receiver. Merely removing a single launch sheet cannot settle this population. The two cause runs have identical cohort counts. Their counters do not test identity per launch.

## Native comparisons

At two lamps the current tile bounds take 1.04 MB and the standard cell array 12.44 MB. The masks and two retained identities use existing reserved bytes. Large alternatives increase cell stride even where unused.

The [protocol](SHARED_PROTOCOL.md) fixes general gates. Launch, contact, frontier and emitter support diagnostics were added after the first union saturated. Public Truck Town and Kitchen use two finite spheres, opaque binary visibility, moving translations, lights, camera and materials. World hard rays, ordered landings, camera owner, bypassed return, reflections and glass disabled, 64 sites at 3840 × 2160. H uses ordinary hardware visibility. All other paths keep aperture method 36 outside spill. This test changes binary decisions through the real reader before a material call. It cannot measure transmission, indirect transfer or energy accuracy of a new integral.

The [complete clocks](shared_times.csv) are Apple M5 Pro diagnostics. Each order launches a new process and completes states 0,1,5,6 offscreen, counting gaps from first frame begin through last completion. FPS spans those same frames. p95 describes only eight draws. Program startup through first completion includes one-time structural construction and may benefit from warm driver caches. Assembly is about 52 / 2,820 ms, or another .81 / 44 ms per frame over 64 uses. None of this work is reused across incompatible structure changes. Host frame update averages under .1 ms. Current GPU allocation and resident CPU memory can overlap. No simultaneous presentation, input latency, steady-state or arbitrary deformation result. Power endpoints all reported battery. Compare within sweeps first.

[Stage replays](shared_stages.csv) split commands around the camera owner pass, construction of current receiver bounds and all light cells, and the remaining GPU consumer including output. The construction row charges every fresh state. The last phase includes residual traversal and material work. This extra synchronization perturbs scheduling. Subtracting two reader times cannot isolate arithmetic cost. No private register spill, bandwidth or physical occupancy counter was collected.

[Decision census](shared_decisions.csv) spans full native states 0 and 6. Town / Kitchen enter 27,180,053 / 28,805,256 direct requests. Of those 15,236,815 / 12,954,182 hit the original ten-record overflow. `open` and `blocked` count new decisions only on nominal sites still needing hardware after prefix and horizons. `missedOpen` counts proved-by-replay positive sites left to hardware. They survive. `lostPrefix` counts prior dark decisions reopened by ambiguity when testing additional predicates. Hence net actual ray differences can differ slightly. Material counts increment in the live BRDF. `visits` counts original and continued main iterations in spill cells, including cap attempts, excluding additional frontier roots. `folds` counts excess faces reaching the union. `saturated` counts early exits on no live bits inside face processing. The count fields for unknown, dark and held describe the tile before launch specialization.

Every predicted spill answer is checked against an opaque hardware query with the same shifted launch and actual trimmed segment, including replay of whole-reader dark exits. Extra checks hash about one launch in 128, then take 64 shifted directions independently of horizon or signal. Contact tests on the later variants use about one eligible launch in 1,024, target the source limb and retained predicate roots, perturb roots either side at 1e−6 and 5e−4 radians and check adjacent sub-.003 rad gap midpoints. These probes sample potential closing events. They do not cover arbitrary moving gaps or every physical edge. Different branches can change arithmetic. The counter build separately checks both display frames against the uninstrumented build. Display agreement cannot certify hidden contributions, linear values, first-hit order, or continuous and temporal correctness.

### Comparison on the same sweep

Sweep C repeats both baselines in opposite orders around the later designs. Values are mean complete milliseconds (FPS). Construction and reader are separate diagnostic GPU ms in Town / Kitchen order. H uses ordinary opaque hardware and the conventional fixed rule. No optical compiler cost is assigned to it. Different existing shortcuts and estimator choices in 36 make H an end-to-end control with unequal optics.

| Route | Town | Kitchen | Construction | Reader |
|---|---:|---:|---:|---:|
| H | 172.49 (5.80) | 270.57 (3.70) | — | — |
| Previous 36 | 130.76 (7.65) | 193.92 (5.16) | 4.19 / 9.43 | 122.69 / 186.07 |
| Prefix alone | 136.30 (7.34) | 190.94 (5.24) | 3.26 / 9.01 | 131.61 / 173.98 |
| Earlier sector construction and reader | 334.21 (2.99) | 508.29 (1.97) | 51.27 / 108.52 | 298.69 / 379.04 |
| prune | 141.67 (7.06) | 206.46 (4.84) | 6.67 / 14.19 | 133.25 / 202.95 |
| clip | 150.12 (6.66) | 213.44 (4.69) | 9.93 / 14.27 | 130.60 / 181.09 |
| shell | 156.57 (6.39) | 221.68 (4.51) | 9.69 / 19.55 | 140.67 / 177.81 |

Shell is the strongest fixed-storage coverage candidate. Against the prior sectors it constructs 5.29× / 5.55× faster and completes 2.13× / 2.29× faster with weaker reach. Allocated Metal drops from 547.68 / 960.97 MB to 149.52 / 562.84 MB. Shell p50 / p95 are 156.52 / 162.98 ms in Town and 223.95 / 235.02 ms in Kitchen. Its previous-36 baseline still wins. Shell takes 1.20× / 1.14× as long. The apparent 1.10× / 1.22× advantage over H includes the older compiler gains and falls short even before matching fidelity.

Sweep A isolates scalar versus shared vertex tests. The shared stream constructs in 7.83 / 13.22 ms versus scalar 14.94 / 18.06, yet completes in 146.00 / 202.65 ms (6.85 / 4.93 FPS) versus 149.55 / 200.33 ms (6.69 / 4.99 FPS) with somewhat stronger decisions. Sweep B isolates capacity and launch changes. Even sixteen deferred records lose complete time to 36 in both scenes. In C the lean reader reproduces clip counts. It takes 146.34 / 224.05 ms (6.83 / 4.46 FPS), with opposite directions of change across scenes. Treat small differences cautiously given order variation.

### Pricing a positive decision

Sweep D pays for the identical shell builder on four paths. `bare` compiles out delivery of everything after the prefix. Three more share the same host executable and shader source, toggled by an atlas metadata word read at runtime. `made` masks off new support and deferred identities at substitution while retaining prefix predicates. `proved` uses the resulting proofs. `retry` keeps the proof arithmetic and negative decisions, but routes each newly clear answer back to ordinary hardware. The unmodified shell reader and original prefix control bracket the cost of the intervention itself. Probe counters report available decisions before this switch and actual hardware queries after it. Marginal differences include branch, cache and scheduling effects in the working application.

| Sweep D | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| Prefix control | 142.77 (7.00) | 179.56 (5.57) |
| bare | 146.27 (6.84) | 182.15 (5.49) |
| made | 146.50 (6.83) | 196.31 (5.09) |
| retry | 158.87 (6.29) | 196.46 (5.09) |
| proved | 150.58 (6.64) | 193.48 (5.17) |
| Unmodified shell reader | 160.14 (6.24) | 195.67 (5.11) |

Town gains **8.29 ms** from using positive answers versus retrying them (6.88 / 9.70 ms by order). Yet proof delivery with retries costs another 12.37 ms over made, already crediting dark exclusions. Even with construction paid on both sides, using the answers loses 4.08 ms there. Kitchen gains 2.99 ms on average from positive decisions but the sign changes (+10.92 / −4.95). Kitchen proved versus made also changes sign. The outright construction-only penalty against prefix changes sign in both scenes. Use the instrumented grid times to assess that stage separately. Variability between sweeps and between unmodified and controlled code paths precludes assigning every difference to the mathematics.

On the two audited states retry adds exactly 109,878,948 / 19,621,123 hardware traversals to proved. All tested display bytes, decision counts before the switch and returning material counts agree. The complete times span four states, so dividing time differences by these two-state counts would misprice a ray.

## What survives and what remains unresolved

The earlier 36 uses 1,126.54M / 858.18M shadow queries through complete output at these two states. Retaining the failed prefix alone leaves 1,112.67M / 756.89M. Changes below are **additional** decisions beyond that prefix. Mixed support can still recover openings. A gain in decisions can increase construction by keeping more cells live.

| Execution | Town M open / dark | Kitchen M open / dark |
|---|---:|---:|
| Earlier 32 independent walks | 112.13 / 14.34 | 45.74 / 101.55 |
| stream | 3.46 / .16 | .82 / 6.35 |
| hold | 21.52 / 1.04 | 12.86 / 10.37 |
| tight | 62.92 / .69 | 13.78 / 8.53 |
| wide | 96.38 / 5.73 | 32.02 / 17.46 |
| fine | 64.54 / .69 | 13.79 / 8.53 |
| slab | 9.89 / 1.04 | 21.15 / 10.41 |
| cursor | 64.54 / .69 | 14.00 / 8.53 |
| deep | 64.65 / .69 | 15.86 / 10.14 |
| prune | 89.27 / .93 | 18.34 / 18.08 |
| clip | 109.02 / 1.24 | 19.61 / 19.33 |
| cap | 79.73 / 1.43 | 14.01 / 28.67 |
| shell | **109.88 / 2.06** | **19.62 / 36.32** |

* Projection at the cursor alone adds 2,304 / 210,484 openings to fine. During discovery it cuts folded faces from 3.77M / 1.89M to 1.44M / .52M with prune. Carrying partial exclusions through leaves helps further. The tangent restriction mainly helps Kitchen darkness, even while increasing visits. It leaves 23,782 of 57,550 Kitchen spill cells at their budget. A tighter uncertainty bound can trade early saturation for traversal exhaustion.
* Shell resolves 167,877,402 further directions, 61.3% of the earlier sector **count**. The intersection of the two sets is unknown. Of new positive decisions 68.06M / 13.32M have no remaining reader edge. Only 12.91M / 12.31M come from readers with zero unresolved bits before the final numeric and near-side guards. Among spill readers surviving whole-dark early returns, 227,482 / 573,239 have that stronger mask. Some still have residual edge predicates or dark sectors. The new decisions cover 28.2% / 6.8% of hardware openings and .39% / 8.41% of hardware blockers among prior unresolved nominal sites. Shell still traces 1,000,729,716 / 700,948,711 queries including 279.39M / 268.83M ordinary positive fallbacks within this spill subset. Deducting the new decisions from prefix totals and adding back 14 / 45 reopened ties predicts totals lower by 10 / 1. Those differences are already present on the same-source prefix control made. Its ray counts reconcile exactly with proved after accounting for reopened decisions. The original small inter-build differences remain unresolved. Successful material entries stay at 527.76M / 1,022.51M.
* No sampled contradiction on predicted spill answers across these variants. Shell also makes 879,274 / 435,023 new predictions on shifted sites. Of 953,074 / 726,976 targeted contact tests it decides only 56,688 / 29,212. Halving or doubling the production trims changes 238 / 0 reference queries, all already sent to hardware. Of 731 / 158 actually open narrow midpoints only five / zero were directly certified. All others still use hardware. This is poor coverage at the hardest openings even though binary support survives on the tested probes. Ordinary 64-site shading can still miss them entirely.
* `issueRemoved` / `issueMixed` are instrumented SIMD ballots at the nominal loop, after whole-reader early returns. They count iterations with prior spill queries that lose all / retain some spill work. They exclude other lanes and cannot establish actual hardware issue counts. In shell, 108.41M / 52.84M queries disappear together on such fully cleared spill iterations. Only another 3.45M / 3.01M disappear net on mixed iterations. Savings are already fairly coherent inside this loop. Seven / twenty previously empty spill iterations gain work. The 23–25 counters are present only in the clip family. Zero elsewhere means unmeasured.

## Physical and external context

All measured single-walk variants retain the previous 36 display bytes at both native poses. The [earlier independent sector implementation](REACH_SECTOR.md) changes 88 / 74 pixels, also seen in its grouped hardware control. Single-walk display therefore inherits the [same-site physical evidence](REACH.md). Spatial / inter-pose difference RMS against 256-site World hardware remains .491 / .679 display codes in Town, 3.262 / 4.504 in Kitchen. Shared optics and finite sampling limit that control. Against two independent CPU Cycles 4.5.2 draws of 256 paths at pose zero, Town (1761,1357) stays black versus pooled RGB 16,19,6 (red 16 in both draws). Kitchen (2173,902) stays black versus 67,55,41 (red range 49–80). These are postselected examples with different camera footprint, material and clipping. Neither establishes equivalence. No fresh visual artifact is needed to display identical pixels.

On this machine [external AC context](EXTERNAL_RAY.md) gives Godot 4.7.2 Forward+ Fast at 8.31 / 10.23 ms (120.35 / 97.78 FPS). Its point-light appearance fails the finite-source tiers. Cycles MetalRT 8 takes 703.14 / 960.02 ms (1.42 / 1.04 FPS) with different sampling, materials, film and synchronization. Power, state selection and completion contracts differ. There is no defensible matched external speed ratio. Earlier [pooled Q64](MOMENT.md) reached 66.52 / 150.47 ms (15.03 / 6.65 FPS) with weaker support under different conditions. Keep it on the frontier where eligible. No cumulative gain can be added from those comparisons.

See the later [256-site sensitivity check](VISIBILITY_CHECKS.md#economic-comparison). Keep its changed requested work and separate battery session outside the registered 64-site comparisons.

## Decision and next test

**Keep 36.** The single walk fixes the large storage and repeated traversal of the earlier sectors. It sacrifices useful support and still loses complete time to the practical baseline. Execution remains insufficiently optimized. The prefix already consumes per-launch work. Additional predicates, angular tests, reconstruction guards and dynamic preparation buy no reduction in the dominant site and material loops. Independent economics remain inconclusive. These tests establish no fundamental cost lower bound.

A potential transferable component is the combination of a bounded set of delayed restrictions, union of uncertain support and reader-checked tangent exclusion. Bit masks, bounding cones, separating planes, conservative visibility and bounded eviction are established mechanisms. Originality and commercial advantage of the combination remain unverified. See the [separate consumer tests](VISIBILITY_TRANSFER.md) for actual handoff scope. Keep this research outside the SDK.

Next test supplying the settled positive patches directly to a material integral. Compile an inexpensive smooth response over that support, then sample a signed residual wherever the model or visibility may differ. Preserve the entire complement, including thin gaps. Reusing only complete masks leaves most new positive decisions untouched. Charge discovering the support and transporting it to the consumer. Compare against the fastest 36 and same-information hardware importance and temporal controls. Require fewer material evaluations, lower complete cost and better independent support.

Still open are sustained AC replication, actual occupancy and memory traffic, isolated external equal-optics baselines, independent precision and local motion gates, moving closure in multiple orientations, remaining small inter-build drift, hidden receiver and secondary consumption, genuine first contact, invalidation on arbitrary edits, scaling with scene and exposed complexity, and another hardware backend. No accuracy frontier, originality, standalone adoption or joint target is accepted here.

## Reproduction

Use [the original setup](REACH.md) and [frozen protocol](SHARED_PROTOCOL.md). Scripts stage the pre-policy World source at digest 55245898…48852 in disposable scratch. `town` and `second` select Town and Kitchen. Execute the shell block with POSIX sh separately on each. Timings require exclusive GPU access. Check both power endpoints. Pipe completed stdout, one sweep at a time, to `python3 shared_summary.py clock`, `stage` or `walk` for reduced tables. Use the time reducer with `--series A`, B, C and D respectively. For later batches use `--append` to omit the header. A zero contact count means that diagnostic was absent. Issue counters are also absent before the clip family. The two final sweeps use identical support code for shared modes. Cause output 16–23 covers the box, 24–31 the true launch. In each group the first row counts unknown and dark bits, the next four count contact classes (total and exclusive), the following two give multiplicity bins 1, 2–4, 5–8 and 9+, and the last counts multiple versus single plane families. Row 50 gives capped, sampled and blocked launches. Row 51 gives sectors, completed launches and faces. Rows 52–54 summarize closest hits.

```sh
set -e
s=town
a="H o prefix sector build tile stream scalar hold"
b="o prefix tight pack wide fine slab cursor deep prune"
python3 shared_run.py "$s" time --modes $a
python3 shared_run.py "$s" time --modes $b
python3 shared_run.py "$s" stages --modes $a tight pack wide fine slab cursor deep prune
python3 shared_run.py "$s" check --modes o prefix stream hold tile scalar tight pack wide
python3 shared_run.py "$s" check --modes o fine slab cursor deep prune
python3 shared_run.py "$s" check --modes o clip shell cap lean
python3 shared_run.py "$s" time --modes H o prefix sector prune clip shell cap lean
python3 shared_run.py "$s" stages --modes clip shell cap lean
python3 shared_run.py "$s" check --modes o bare made proved retry
python3 shared_run.py "$s" time --modes prefix bare made retry proved shell
python3 shared_cause.py "$s"
python3 shared_cause.py "$s" --fine
```
