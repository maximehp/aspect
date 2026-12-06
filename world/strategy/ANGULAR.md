# Which rays really need a first owner?

The [weighted transfer identity](../compiler/WEIGHTED.md) trades interior cell accumulation for signed differences at boundaries plus an interior derivative. Its first implementation spent much more work finding incident radiance than reducing these terms. This experiment changes the GPU work that produces the operands and tests each schedule on both equations.

## Two execution changes

1. **Specialize visibility by consumer.** Keep ordered first contact for every incident direction. Each illuminated landing also needs binary visibility to individual point lamps. The older program asks for the ordered owner again. Instead request one native arbitrary hit on exactly the same biased finite ray. Accept a miss, or a blocker passing the original cutout rule. After rejection, restart on the entire interval, testing every candidate until one covers. This protects coincident masked layers. It assumes hardware candidates agree across traversal modes. Audit every such decision against ordered existence in a separate run. Binary occlusion cannot supply ordered radiance or fractional transmission.
2. **Transpose discovery.** The original 32 lanes visit neighboring directions at one origin and immediately reduce the light. Try tracing one direction across 32 adjacent linear probe indices instead. Write a packed 56-byte record of light, response, emission, owner, lit mask and hit state. After a device buffer barrier assign one group per probe for the unchanged slope test, cell or boundary moments and six signed sums. Both schedules retain exact sampled support decisions at the equation level. Hardware arithmetic can still differ. The transposed pass trades direction coherence and shorter live ranges against a second dispatch, synchronization, strided reads and scratch.

For g probes per axis and n directions per face edge the static coefficient table holds 6n² entries of 48 bytes. Weights change with basis and equation only. The transposed buffer needs 56 × 6n² × roundUp(g³,32) bytes. At g=12 and n=4 that is 9,289,728 bytes plus a full write and read per frame. All paths recompute 165,888 primary probe contacts, plus lamp tests only for eligible hits. They write the same six RGB fields with spare alpha, consumed by actual camera and secondary materials. Independent geometry, lighting, tint and camera changes remain enabled. Interpolating that field through unresolved occlusion, coarse angular sampling and missing later transport remain major physical errors.

## Reproduce

Use the public [World prerequisites](../benchmark/README.md) on Metal. From the repository root run `python3 -B world/strategy/angular.py`. Use `--rooms first second town_view` or `--steps time verify` to restrict a repeat. The tool builds one immutable engine copy, checks the public packets and prints aggregates, then removes the build and captures. See [host options](../engine/world.mm), [structural table](../engine/weighted.h) and [shader](../engine/world.metal). All weighted routes use ordered O1. Any adds `--weighted-any`. Wave adds `--weighted-waves` on top. No new default or SDK operation.

Measure four alternating processes per setting × 64 dynamic native 3840 × 2160 completions. Use the full serial interval from first update through final completion, including first draw and gaps. Launch through first completion uses another clock. Exclude setup, display, input latency and capture from frame means. Return time measures the whole dynamic transfer dispatch including discovery and field writes, separately using forced waits, two runs excluding first poses. It is neither isolated arithmetic nor an additive frame breakdown. Report device allocation and RSS separately because they overlap. Do not assign a change in full transfer time to signed cancellation without comparing direct cell at identical scheduling.

## This cycle, paired by setting

M5 Pro on macOS 26.4, 4 December 2026. Frozen source prefix `5033c4b088c297db`. Power changed between rooms. Use AC for Grey and battery for Kitchen and Town. Endpoints were checked within each timed series. Do not pool them. The original cell and jump equations share the same producer code after factoring out sample generation. The within-build controls isolate the new schedule. They cannot measure changes to the compiler binary itself.

Each entry gives complete mean ms (FPS) and split return GPU ms. Rates round independently.

| Setting | Grey | Kitchen | Town |
|---|---:|---:|---:|
| O1 | 1.878 (533), .118 | 3.228 (310), .100 | 1.301 (769), .141 |
| Ordered O1 | 2.124 (471), .124 | 5.705 (175), .123 | 1.250 (800), .193 |
| Previous cell | 2.712 (369), .780 | 6.245 (160), .776 | 1.581 (633), .570 |
| Cell Any | 2.631 (380), .633 | 6.075 (165), .652 | 1.406 (711), .351 |
| Cell Wave | 2.474 (404), .495 | 6.099 (164), .585 | 1.384 (723), .294 |
| Previous jump | 2.726 (367), .788 | 6.255 (160), .775 | 1.586 (630), .660 |
| Jump Any | 2.571 (389), .633 | 6.174 (162), .657 | 1.414 (707), .393 |
| Jump Wave | 2.449 (408), .529 | 6.171 (162), .585 | 1.385 (722), .323 |
| Godot Fast | 4.496 (222) | 5.655 (177) | 3.588 (279) |

**Structural preparation.** No reduction established. The old jump table plus upload and audit allocation took 52 / 30 / 34 µs in one separate launch each. Wave including scratch allocation took 69 / 51 / 44 µs. The table still occupies 4,608 logical bytes. Sampled Metal rose from 141 / 334 / 107 MB to 150 / 344 / 117. RSS was about 74 / 162 / 53 MB. Rebuilding the field for each pose still dominates structural setup. Mean launch through first frame changed from 229 / 205 / 78 ms to 197 / 202 / 80. Treat these as cache sensitive.

**Complete return.** Jump Wave relative to paired previous jump gives 1.49× / 1.32× / 2.04× by the split clock. Town splits fluctuate (.623–.698 previous, .294–.352 new). The cell equation also benefits and reaches comparable or lower return time. Signed cancellation offers no demonstrated additional advantage. Any alone already reduces work without the extra buffer. Wave improves the split mean further in all three. No hardware counter isolates the cause.

**Complete frames.** Jump Wave gives 1.11× / 1.014× / 1.145×. Kitchen repeat means overlap (6.204–6.303 vs 6.112–6.309). Grey and Town separate (2.675–2.845 vs 2.412–2.516 and 1.564–1.614 vs 1.372–1.412). Jump p95 / p99 in ms changed from 2.98 / 23.54 to 2.65 / 23.57, 6.60 / 24.17 to 6.74 / 23.90 and 2.05 / 11.39 to 1.89 / 12.08. Unsplit mean GPU went from 2.395 / 5.807 / 1.264 ms to 2.103 / 5.723 / 1.054. Beware late frames and the changed jump estimator versus ordinary O1.

## Accuracy and external context

A separate diagnostic compared every lamp mask against ordered existence. There were zero discrepancies among 10,766,970 / 11,723,140 / 5,418,160 decisions per optimized route. Across poses 0,1,31,32,62,63 the two optimized cell schedules matched original cell RGB. All jump schedules differed from cell by at most one code spatially and in signed changes within each pair. The first four RGB fingerprints matched within each equation across schedules. Final half-field peak differences against cell were 0 for optimized cells and .0000611 / .0000153 / 0 or less for jumps. Atomic audits use a different compilation. Verify more cutout ties and masks, uninstrumented intermediate fields, views and hardware before a general equivalence claim.

Even in Town, where 7.81 million nonzero cells reduced to 4.82 million nonzero jumps across 64 poses, both schedules still generate the same discovery work before cancellation. No interior slopes survived there. Grey and Kitchen retain 120,411 and 600,025 slopes.

Reuse [AC Grey](../compiler/WEIGHTED_RESULTS.md) and [battery Kitchen and Town](RESIDUAL.md#external-controls) Godot 4.7.2 Forward+ Fast on the same native inputs. Jump Wave is 1.84× faster in Grey and 2.59× in Town. Godot is 1.09× faster in Kitchen. Optics and host clocks differ. Ordered selection itself is expensive and still subject to numerical failures. These ratios cannot demonstrate parity.

**History only.** The older AC jump gave 2.736 (366) and 6.852 (146) in Grey and Kitchen. Against two noisy 16-sample Cycles halves, its smooth spatial / change errors were 21.19 / 13.57 and 30.62 / 14.39, versus Godot 24.50 / 15.43 and 35.61 / 16.73. Ordinary O1 had much better spatial scores (15.18 and 16.98). Earlier faster routes with different settings include 1.830 (546), 3.210 (312), and [Town small](FRONTIER.md) 1.230 (813). There was no matching previous Town jump benchmark. No refreshed physical comparison or cross-build identity, no Town weighted reference, no blinded motion equivalence and no cumulative accuracy gain are established.

## Decision

Keep the switches optional. The old implementation was **insufficiently optimized** for this sampled operation. The measured improvement comes from conventional traversal specialization and work organization available to both equations. The independent commercial case for angular cancellation stays **inconclusive**. Ordinary O1 remains preferable here. No evidence rules out better schedules.

For a consumer that already needs these directions, test short blocks of adjacent probes and directions sharing on-chip memory. Measure actual occupancy, spills and traffic against equally tiled direct cell, preserving slope neighbors across block edges. To establish value unique to cancellation, supply coherent first-contact spans before per-direction discovery, verify holes and interior terms independently, and charge span construction. Keep unresolved visibility to real receivers, precision through onward use, scaling, portable code generation and physical convergence open.
