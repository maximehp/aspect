# Independent raster and ray layouts for continuous solids

**Keep the new layout optional.** The hardware can select one mathematical boundary at a time. The first native timing pair does not establish a full-frame win. Adaptive triangles remain the speed control. Foundry is an authored constructive environment and does not count toward independent coverage.

## Which work moved

Set `turnLeaves:true` on a packet containing [native turns](../compiler/gallery/ANALYTIC.md). Keep one padded box per solid for camera and light rasterization. Separate the ray representation. At load, [compile](../engine/turned.h) one tight axial interval and radial extent per exposed annulus, cone strip or spheroid into a [hardware acceleration primitive](../engine/visibility.h). Expand to a conservative world box using the local basis, then pad for floating-point error. Translation edits move the common instance. Shape edits require rebuilding the profile and bottom level.

The [query](../engine/turned_query.metal) indexes its surface directly by candidate primitive number and tests the [same signed roots](../engine/turned.metal) as raster. Both roots, annular holes, clipped domes and rejected ellipse carriers remain relevant. Commit actual positive depths and continue to competing candidates. A leaf requires at most one quadratic solve, independent of profile length. Several leaves can overlap a ray, each repeating transforms and query handling. Neither traversal order at rounded ties nor exact floating-point containment is certified.

Foundry now presents 1,790 boxes to hardware in place of 89. Packed input grows from 2,136 to 42,960 bytes before acceleration storage. Raster cost, authored geometry and receiver materials stay fixed. Compare separately with grouping up to eight adjacent bands under one box, which also shortens raster loops and changes overdraw. The adaptive route tessellates the surrounding ellipses too, enabling opaque traversal.

## This cycle

Apple M5 Pro, battery at each process endpoint, native 3840 × 2160 offscreen. Two serial 64-frame traversals in opposite order. Same moving camera, translations, three lights, tint and O1. Timed engine digest prefix `4e6dce2d40cd37b7`. Whole intervals include first draw, updates and gaps. They exclude creation, initialization, display and input. GPU split clocks force waits and exclude pose zero. Device and RSS peaks overlap.

| Route | Whole ms (FPS) | p95 / p99 ms | Mean GPU ms | Split maps / return / camera ms | Peak device / RSS MB |
|---|---:|---:|---:|---:|---:|
| Previous exact | 30.784 (32.5) | 32.77 / 52.59 | 29.15 | 1.52 / .22 / 27.31 | 141 / 91 |
| Exact plus ray leaves | 30.268 (33.0) | 33.96 / 52.85 | 28.58 | 1.51 / .24 / 27.40 | 141 / 92 |
| Earlier grouped | 24.949 (40.1) | 26.91 / 46.44 | 23.31 | .83 / .21 / 22.08 | 141 / 92 |
| Adaptive mesh | 9.559 (104.6) | 9.62 / 30.87 | 8.71 | 1.07 / .15 / 7.69 | 208 / 114 |

* **Preparation.** Exact packet construction took 21.5 ms, grouped 22.1 and adaptive 118.3, one observation each. Leaves add a flag to the same packet. Initial visibility setup including acceleration took 40.0 / 30.3 ms exact versus 40.5 / 29.8 with leaves. No evident preparation saving. Whole initialization varied from 109 to 1,513 ms across this pair with uncontrolled shader caches. Mean update time stayed near .27 ms.
* **Operation.** No isolated ray service speedup measured. The camera stage includes all primary, reflected and material work. It changed little even though the root loop vanished from each secondary candidate. Measure actual candidate multiplicity and separate proxy fragment count, secondary traversal and shading before assigning cost.
* **Frames.** Leaves were slower in the first pass (31.066 ms, 32.2 FPS versus 30.892, 32.4), faster in the second (29.470, 33.9 versus 30.676, 32.6). The 1.017× pooled ratio is inconclusive. Grouping already beat both. Adaptive is 3.17× faster than leaves with optical differences.
* **Combination.** A separate paired run on the same engine held 282 raster groups fixed. Adding fine ray leaves increased complete time from 25.699 ms (38.9 FPS) to 34.375 (29.1), losing both orders. P95/p99 went from 28.51/47.52 to 45.46/52.23 ms. Camera split rose from 22.78 to 32.75 ms. Both layouts use the same 1,790 ray leaves when enabled. They differ in geometry grouping, carrier footprint, shader paths and submission. The individual clock changes do not predict their interaction.

## Accuracy and external comparison

Each leaf route matched its parent native RGB stores at 0→1, 31→32 and 62→63, including signed changes. Grouped and exact differed at one pixel by up to 51 display codes. Adaptive versus exact reached worst 120² tile RMS of 10.15 spatial and 14.04 in signed change. No motion equivalence follows. The [independent double fixture](../compiler/gallery/check_turns.py) passed both shifted annular and spheroid depth checks. Direct ownership agreed. Two reflected silhouette pixels differed, each close enough to switch under a tested ±0.000002 direction perturbation. Preserve those failures and test arbitrarily oriented thin caps, grazing contacts, coincident roots and secondary transport.

Reuse the [previous measurements](../compiler/gallery/ANALYTIC.md) at matching resolution, hardware, power and scene. Earlier exact was 30.658 ms (32.6 FPS) and fastest adaptive 9.618 (104.0). Godot 4.7.2 Forward+ Fast on the adaptive packet took 10.961 ms (91.2 FPS), 2.76× faster than current leaves. World adaptive is 1.15× faster than Godot. Different host completion, shadows, return and pool reflection prevent attribution. Previous two-pose display RMS against noisy mesh Cycles was 32.92/32.03 space/change for exact, 32.93/32.03 adaptive and 42.63/23.36 Godot. These are historical context. Cross-build identity, convergence against the continuous source and blind motion remain unverified.

**Inconclusive** independent value. Keep native CAD-like source as a separate editing and storage opportunity. Standard procedural acceleration leaves alone offer no demonstrated original advantage. Next instrument common reflected batches including native traversal, all candidates and exact roots. Compare moderate groups built from measured overlap against an equally tuned grouped control. Check padding, ownership, build amortization, actual buyer assets and another hardware backend. Keep full visibility and shape when timing. No SDK promotion.

## Reproduction

Follow the [Foundry prerequisites](../compiler/gallery/ANALYTIC.md#reproduce). From the repository root run both disposable comparisons. Append `--godot` to the first to refresh external rates. NumPy issued matrix warnings during adaptive generation. The repeated generation checked that all stored vertex components were finite.

```sh
python3 -B world/strategy/solids.py
python3 -B world/strategy/solids.py --combined
```
