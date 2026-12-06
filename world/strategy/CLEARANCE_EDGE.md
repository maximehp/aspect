# Coupling the two ends of a visibility segment

[Previous results](CLEARANCE.md) · [Follow-up protocol](CLEARANCE_PROTOCOL.md)

**The strongest finding is about where to look for light.** A known visible point on a source can reveal light to nearby real receivers even where all their own samples were dark. The additional hardware probes are inexpensive. Compiling clearance specifically to avoid those probes costs more than the operation.

A rigid separating plane can reject a perfectly clear query just because its far endpoint crosses the plane long after passing the excluded object. Allow the separating direction itself to turn with the tested segment. This can reuse a familiar edge of a silhouette over a family of rays. Prove all excluded sets against the same segment. A failure always leaves the hardware route available.

The [World shader](clearance_edge.metal) uses the same finite segment trims as the tested primary hardware rays. Write A for the position .0002 beyond the shifted launch and B for the position .0004 before the emitter endpoint. Reject too-short segments. Either a static plane or an oriented edge direction E can exclude a convex node. For every vertex V require the following scalar to be positive with a safety margin.

```
F(A,B) = (E × (B − A)) · (A − V)
```

The separating normal is perpendicular to the segment. All points on it have the same scalar. All points inside a convex set are covered by the vertex tests. Choose among box axes and polygon edges by estimated slack for a family whose starts move less than its ends. Also try spatial separation near finite features when ordinary tests fail. The selector is heuristic. Recheck every actual supporting corner when compiling the chosen expression.

### Fixed storage without a plane per rejection

At construction take displacements u and v of A and B to be zero. Write m for F at that seed minus a positive pad times segment length. Require m positive. For the new segment the exact change divided by m is

```
X · u + Y · v + Z · (v × u)
X = (E × (B − V)) / m
Y = ((A − V) × E) / m
Z = E / m
```

Take componentwise coefficient minima and maxima over *every* excluded vertex. Include zero. Evaluate the lower bound by choosing the smaller endpoint product in each coordinate. Start at one, subtract the maximum normalized pad times any growth in length and require positive slack. Two limiting spatial planes remain explicit. Other spatial plane tests fold into the same bounds using only the relevant endpoint coefficient. The result has fixed evaluation cost, regardless of the number of exclusions. Combining unrelated extrema can lose real support.

A translation t subtracts t from both displacements. The cross term changes by (u − v) × t. For an independently bounded displacement of each excluded point, shrink by the motion bound times the maximum norm of X+Y plus the maximum norm of Z times the distance between u and v, with the same motion factor applied to both terms. Erode explicit planes separately by that bound. Reject new support or unbounded edits. [Algebra tests](clearance_edge_test.py) check the expansion and erosion in float64. Numeric padding on GPU is empirical. The paid implementation rebuilds each state. Motion erosion of this expression has no paid GPU result here.

Ten aligned float4 records fit the original failed tile. Inputs are the translated opaque hierarchy, segment endpoints, numerical policy and a visit budget. No material data enters the relation. The compact coefficients and the two planes are sufficient for the reader. A valid packet is a sufficient binary clear test in real arithmetic within the stated assumptions. It has no first-hit order or radiometric answer.

### Existing foundations

Line-space tests are established. See [Teller and Hanrahan on visibility for illumination](https://graphics.stanford.edu/papers/visglob/) and [Durand, Drettakis and Puech on free-segment space](https://people.csail.mit.edu/fredo/cplx3d.pdf). The edge scalar is a Plücker side test. Interval enclosure is standard too. The candidate contribution to assess is compiling the exclusions of one limited walk into a fixed-size, motion-aware local test consumed by neighboring launches. Novelty remains unverified.

[Metal's public acceleration-structure interface](https://developer.apple.com/documentation/metal/ray-tracing-with-acceleration-structures) exposes programmable candidate handling. The [language specification](https://developer.apple.com/metal/Metal-Shading-Language-Specification.pdf#page=336) describes candidate and committed state. A returned contact can seed the [progressive blocker and aperture consumer](PROGRESSIVE.md). A built-in miss provides no enclosing clearance margin or internal list of pruned subtrees. An adopter can implement a coarse custom hierarchy with hardware residuals today, including app-defined box candidates. Collecting all private rejection margins during ordinary hardware traversal would need another interface. Its cost and effectiveness cannot be inferred from this software replay.

## What the endpoint buys

[Narrow audit](clearance_oracle.csv) on states 0 and 6. Use tighter coordinate padding in Town and ordinary padding in Kitchen to match their respective prior oracle tests. The paid variants later use each policy in both scenes. These are binary segment checks, including one closed control per sampled launch. Hardware is a matched operation comparator with [known exceptions](CLEARANCE.md#one-disagreement-that-survives-a-clean-replay).

| Narrow launch diagnostic | Town | Kitchen |
|---|---:|---:|
| Real first nominal seed completes at 4,096 visits | 0 / 4,012 | 48 / 8,096 |
| True shifted openings recognized with that seed and every coupled test | 0 / 9,291 | 21 / 20,163 |
| Ideal seed completes at 4,096 visits | 1,029 | 8,025 |
| Other openings there | 1,368 | 11,987 |
| Accepted with trimmed earlier fixed tests | 72 | 1,672 |
| Accepted with coupled choices but frozen normals | 64 | 1,641 |
| Accepted with those normals turning | 138 | 2,514 |
| Accepted by compact coupled bounds | 12 | 599 |
| Accepted by compact trimmed fixed control | 10 | 701 |
| Recognized after moving launch by .0005 at fixed endpoint, compact coupled | 965 | 6,484 |
| Same displacement, compact trimmed fixed | 965 | 6,118 |

The extra reach of the full representation comes largely from turning the normals. Compactness removes nearly all of that gain. Even supplying every tested launch with an opening does not solve Town's seed failures. At 512 visits Kitchen accepts only 293 additional openings with compact coupling. The synthetic displacements are much easier than changing direction. All tested nominal first-seed, ideal-seed, dark-control and displaced decisions agreed with hardware on the assigned diagnostic targets. No inference to all paths. These controls led to a separate test on real receivers.

## Direct use in ordinary illumination

Apply the compact test to nominal sites in the earlier failed-tile batch schedule. Both numerical policies share a paired 36 control in the same sweep. Neither alters the sampling rule. On conflict with existing partial darkness, fall back to hardware. Timing and census use the states and clocks described below.

| [Complete tile comparison](clearance_edge_times.csv) | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| Previous 36 | 130.13 (7.68) | 188.25 (5.31) |
| Ordinary pad | 161.44 (6.19) | 235.38 (4.25) |
| Tighter pad | 157.01 (6.37) | 228.47 (4.38) |

[Nominal decisions](clearance_edge_decisions.csv) show zero / 17.601M positives at ordinary padding and .967M / 17.773M at the tighter setting. No tested disagreements or partial-mask conflicts. Displaced counts require launch distance above .00021 from the trimmed seed start. The chosen oracle-audit variants recover zero narrow shifted openings from this speculative tile anchor in either scene. Kitchen display bytes agree. Town repeats the five peak-one changes also present without delivery. Metal allocation remains near 149.5 / 562.6 MB. [Separate GPU splits](clearance_edge_stages.csv) show both construction and final camera cost growing. The tighter version increases the grid from 5.44 / 9.01 to 7.84 / 29.22 ms and final camera interval from 124.92 / 179.19 to 144.71 / 225.60. Complete time grows by about 21% in both environments.

## A common endpoint on occupied receivers

The [host](clearance_neighbor.py) and [consumer](clearance_neighbor.metal) evaluate **extra probes** beside the complete ordinary 36 image. Keep every original estimator site. At the actual owner pixels with each tile coordinate in {2,6,10,14}, retain eligible exterior unresolved launches, 64-site hardware counts and the first positive endpoint if present. Among those with a valid physical source point, choose the launch with fewest positive sites, breaking ties by slot. This favors difficult proposals. There is no fitted scene label. Treat a selected endpoint as its rounded world position. Check source radial consistency, source facing from both shifted and physical starts, segment length and local horizons for each receiver. Paid paths skip the producer. The full audit separately rechecks its rounded endpoint since round-off can change the reconstructed ray.

Each eligible recipient gets the same emitter point. Return visibility and a diffuse geometric factor per unit source area. This is visibility times the positive receiving and emitting cosines divided by squared distance, before source radiance and material. Targeted endpoint selection has no established independent density here. Adding this factor directly to the image would risk bias. No new point enters color, and all uncertain **extra** probes fall back to ordinary opaque hardware.

The new passes reserve 94,348,800 bytes across two lights, including equal buffers on the control. They retain no history. Compare identical selected work with ordinary traversal, a trimmed fixed-plane walk and coupled tests. Both custom paths use the same coefficient storage, launch trims, tighter coordinate padding in both environments and 512 visits per attempted seed. They rewalk a known positive to obtain its margin. The software cost is additional. The hardware-only kernel statically omits the clearance test. Timed paths have no audit readback. Separate audits check all recipients against hardware and compare rolling 64-bit hashes of captured inputs plus selections and response packets across forced traversal and actual fallback. A matching hash covers those bits on these samples only.

### Paid results

All complete comparisons here use native 3840 × 2160 offscreen World on the M5 Pro, AC, changing public states 0,1,5,6 in two opposing route orders. Keep direct-only opaque exterior and previous 36 settings from [the initial experiment](CLEARANCE.md). Times span the first frame begin through last completion of each order. Use the linked tables for both orders, p50/p95, startup through first completion, one-time structural assembly, update, GPU, Metal allocation and RSS. Reuse the source and world-space hierarchy only until incompatible edits. Add assembly divided by compatible lifetime if comparing import-inclusive costs. Eight frames per configuration cannot establish sustained rate, latency or equivalence in motion.

| [Neighbor packets](clearance_neighbor_times.csv) | Town ms (FPS) | Kitchen ms (FPS) |
|---|---:|---:|
| Previous 36 only | 124.47 (8.03) | 189.08 (5.29) |
| Capture actual sites and choose seeds | 131.18 (7.62) | 206.01 (4.85) |
| Also evaluate neighbors independently | 143.18 (6.98) | 204.96 (4.88) |
| Same work, compact fixed + fallback | 136.94 (7.30) | 210.29 (4.76) |
| Same work, compact coupled + fallback | 134.27 (7.45) | 210.35 (4.75) |

The complete Town screen appears 1.07× faster with coupled support than independent extra traversal. Kitchen runs 1.03× slower. The apparent Town gain cannot be attributed to the operation. [Separate GPU splits](clearance_neighbor_stages.csv) add synchronization but directly measure selection, construction and residual consumption. Together they cost 2.123 / 4.526 ms coupled, 1.321 / 2.620 fixed and .608 / .625 independent. Coupling costs 3.49× / 7.24× the independent operation after capture. Construction alone takes 1.470 / 3.918 ms, far beyond the entire .243 / .235 ms independent reader. Even the coupled reader still costs .229 / .230 ms. Divergent fallback and testing cost remain plausible limitations. Camera service varies by more than these differences. No demonstrated paid advantage.

[Actual neighbors across states 0 and 6](clearance_neighbor_bins.csv) are distinct occupied launches. All selected seeds passed the rounded endpoint replay. On these states all captured inputs, binary answers and diffuse response hashes matched the independent operator, and every audited clearance agreed with hardware. Both displayed frames matched unmodified 36 in each scene. The selected probes never enter the image. No physical improvement follows from these display matches.

| Additional binary probes | Town | Kitchen |
|---|---:|---:|
| Neighbor queries | 706,676 | 671,095 |
| Open by hardware | 682,674 | 607,638 |
| Fixed clearance decisions | 8,749 | 201,972 |
| Coupled clearance decisions | 11,830 | 205,170 |
| Remaining coupled hardware calls | 694,846 | 465,925 |
| Open on targets with 1–4 successes among 64 actual hardware sites | 20,065 | 48,804 |
| Fixed / coupled decisions on those openings | 37 / 113 | 11,773 / 12,220 |
| Open on targets with 0 successes among 64 actual hardware sites | 82 / 21,324 | 142 / 42,896 |
| Certified on those newly found openings | 0 | 0 |

The origin-displacement diagnostic was optimistic. No tested Town neighbor is within .01 scene units. In Kitchen 226,348 are closer than .01, accounting for 107,830 coupled decisions. Only 81 of 37,064 beyond .1 are certified. Scale, orientation, geometry and visibility differ between environments. Fixed predicates already recover 98.4% as many decisions as coupled in Kitchen. Across probes, coupled decisions account for 26.9% / 40.5% of the summed positive geometric factors. These are selected point values with strong inverse-square weighting. They cannot estimate a fraction of actual illumination.

The extra independent queries **do** reveal light missed by all 64 old sites, even where sharing discovers no safe omissions. Blindly copying a neighbor's positive answer instead would leak through 24,002 / 63,457 tested directions. Seek a valid continuous proposal around learned endpoints, retaining an independent component over the whole emitter. Measure the density and signed correction under selection. Distinguish its sampling benefit from any future reduction in traversal.

### Context and decision

Reuse [external comparisons](EXTERNAL_RAY.md) at the same native resolution on this Mac. Godot 4.7.2 Forward+ Fast takes 8.31 / 10.23 ms (120.35 / 97.78 FPS) with point sources and cube shadows. Cycles 4.5.2 MetalRT at eight paths takes 703.14 / 960.02 ms (1.42 / 1.04 FPS) with different transport sampling, coverage and completion semantics. Neither supplies or prices the same packet. See [faster earlier options and independent CPU physical discrepancies](CLEARANCE.md#comparison-and-decision). Agreement on sampled queries and display bytes still leaves those discrepancies unresolved.

Keep 36 and hardware residuals. The tested clearance discovery is **insufficiently optimized**. Rebuilding full margins for one additional endpoint per neighboring receiver spends more than even eliminating the entire measured independent reader could recover. Reconsider with a much larger consuming operation or a proof produced during work already required. This does not bound the cost of all possible implementations. Blind positive copying is **mathematically inadequate** even on these samples. Equivalent external economics, ownership beyond binary opaque visibility, robustness through arbitrary edits, numerical certification, novelty and standalone commercial value remain **inconclusive**. No SDK extraction.

## How to reproduce

Use the same [fresh packet setup and engine digest](CLEARANCE.md#reproduction). From `world/strategy` on a supported Mac run

```sh
set -e
python3 clearance_edge_test.py
for s in town second; do
  python3 clearance_edge.py "$s" oracle
  python3 clearance_edge.py "$s" check
  python3 clearance_edge.py "$s" time
  python3 clearance_edge.py "$s" stages
  python3 clearance_neighbor.py "$s" all
done
```

Use `clearance_edge_summary.py --oracle` on successful oracle stdout. The three experiments are the actual first nominal direction on the same launch, a supplied first clear shifted direction and that ideal seed with only the previous fixed-plane tests on trimmed segments. Use the same hashed launch subset and 1–4 of 64 sparse screen as before. The batched anchor changes preparation slightly. Recheck denominators. Compare completed walks at 4,096 visits and the subset within 512. Other openings exclude the supplied direction. Each launch also tests its first closed site and displaces the origin by .0005 along the first source tangent at fixed endpoint of the first opening. This is a segment perturbation, with fresh hardware checks. It does not claim independent scene edits. Full tests every chosen inequality, rigid freezes each chosen separating normal, and compact uses the fixed record. Each oracle replay regenerates the selected constraints to test its assigned target. These are coverage controls only.

Use `clearance_edge_summary.py` on successful check stdout, `shared_summary.py clock` on time output and `shared_summary.py stage` on split runs. Check compares uninstrumented native displays against 36 and independently verifies nominal positive decisions in an instrumented replay. The commercial comparator, prior 36, faster options with different support, independent physical failures and unmatched Godot and Cycles controls from [the preceding comparison](CLEARANCE.md#comparison-and-decision) apply here too.

Reduce successful neighbor runs with `shared_summary.py clock`, `clearance_neighbor_summary.py` and `clearance_neighbor_summary.py --bins`. The last table uses separate full hardware replay of every extra decision. Distance bands are in scene units. Sparse means 1–4 observed open hardware sites. The suffix 64 further restricts to 64 actually traversed nominal sites. Source and target subsets overlap.
