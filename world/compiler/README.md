# Adaptive mathematical scene compilation

[External sweep and controls](RESULTS.md) · [Authored continuous domains](AUTHORING.md) · [Open checks](../OPEN.md)

This page covers geometry compilation. For compiled optical computations see [the optical method](OPTICAL.md) and [comparisons](OPTICAL_RESULTS.md). [Meridian](gallery/README.md) tests explicitly authored continuous geometry.

This World experiment builds a cheaper geometric function for one consumer, the opaque point-light depth pass. It discards arbitrary material seams for that consumer, identifies local surfaces with a common projection and replaces interior knots with fewer affine pieces. The renderer submits the resulting surface through ordinary hardware rasterization. The original geometry remains available for camera coverage, material response, reflection, traced donors and all unsupported cases. Lighting can still change wherever a consumer reads a modified shadow map.

The compiler remains outside the SDK. A smaller triangle count alone does not establish a transferable advantage. Compare against both ordinary mesh simplification and the cheaper optical grouping control, including errors that persist after transport.

## Controls

Reproduce this mapped experiment with `--legacy-packet --auto --reflect --normals --glass`, an expanded scene packet and a fresh output directory. Append the options below to that explicit control. The [ordinary arguments](../default.args) now select hard rays and reject this historical combination.

| Option | Meaning |
|---|---|
| `--math-effort 0` | Off, the default. |
| `--math-effort 1` | Search inside each eligible draw. One simultaneous round, trying one boundary fan per candidate. |
| `--math-effort 2` | Also group equivalent opaque draws under the same moving object, search all admissible polygon splits and perform up to four rounds. |
| `--math-error e` | Nonnegative maximum two-sided surface distance in packet world units, default zero. Same test at either effort. |
| `--math-effort 2 --math-merge-only` | Conventional control. Group opaque materials and weld positions, skip mathematical knot removal. |

Effort can change grouping and which feasible replacements win. It never relaxes the error budget. Zero preserves the continuous set of opaque points under exact arithmetic, allowing a different triangulation. Finite raster coverage, interpolated depth and clipping can still differ. Positive values bound geometry only. A narrow gap can close, a grazing shadow can move far, a layer can cross another or downstream light can change abruptly. A fidelity guarantee needs separate visibility and transport checks. No option selects a validated perceptual tolerance.

## How the reduction works

[Chart compiler](../engine/chart.h) · [World admission and storage](../engine/math_scene.h) · [Draw consumer](../engine/world.mm)

1. Group only depth-equivalent opaque surfaces with identical translation dependencies. Weld equal positions within each group irrespective of normal, material or UV. Do not snap nearby points. Keep holes, unclosed stars, inconsistent orientation, cutouts and unsupported geometry on their original support. Authored ellipse carriers are masked and excluded.
2. At an interior knot find a directed closed one-ring of 3–16 distinct neighbours. Choose a projection from the largest face normal component. The old triangles and replacement triangles must all have strictly signed projected areas of the same orientation. A boundary triangulation removes the knot and two triangles. Each pass edits disjoint triangle sets and rebuilds adjacency before further changes.
3. The directed projected boundary is unchanged. Each triangulation therefore has the same winding count off its edges. With a common strict sign, positive multiplicity gives exactly the covered interior. Taking closures recovers the same closed projected support. This argument does not require uniform tessellation or convexity.
4. Use the selected incident plane as a shared affine height law. Compute the vertical differences of every ring vertex and the central knot from this plane. On either triangulation every height residual is a convex combination of these values. At any covered projected position the vertical difference is thus at most their span. The bound works in both directions, also bounding Euclidean Hausdorff distance. If the span is zero the two surfaces coincide. Otherwise charge the span plus the largest inherited error from any replaced triangle to **each** new triangle. Reject if the cumulative bound exceeds the budget. This propagates a two-sided correspondence through later replacements, including across projection changes. High residuals remain as finer original or previously admitted pieces.
5. To test zero robustly, map the input binary32 coordinates to separate exact dyadic lattices. Reject unrepresentable stars. Coordinates fit in 39 magnitude bits per axis. Signed projected areas, plane numerators and their span fit in 128-bit integers. Divide the integer span by absolute projected area, scale back to world units and round the conversion, division and accumulation bounds outwards. Assumes ordinary IEEE arithmetic and a compiler with signed `__int128`. No exactness claim covers later GPU arithmetic.

For T triangles and V welded vertices, expected welding and adjacency work scale with T + V per round. Sorting a local ring by successor search costs O(d²). The extended split search costs O(d³) for degree d limited to 16. Scratch scales with T + V. The retained representation reuses original vertices plus three 32-bit indices per admitted output triangle, group metadata and conservative chunk boxes. No arrangement of simultaneous light boundaries is built.

## Admission, motion and cost

The current automatic rule models a draw as 256 triangle equivalents and requires at least 5% predicted savings in triangles plus draw setup per group. These are provisional weights. This rule cannot recover discovery time already spent. Changed chunk visibility, repeated cube faces and GPU scheduling can reverse the estimate. Compare observed map submissions and complete times against the control. For build premium B and measured per-frame saving S, a static compilation pays back only after B/S eligible frames if S is positive. Test this before choosing a policy for frequent edits.

Translations, camera motion, light changes, tint and roughness reuse existing packet state. Every member of a merged group reads its representative's already-updated object offset. The light maps are freshly drawn. No compiled state update or CPU copy is necessary per edit of those kinds. Recompile or use originals after a topology, local position, opacity class, placement or object grouping change. The packet player has no such in-place edits. Live service rejects the option. Placed packets, ray maps, other projection modes and material-bearing light passes retain the original path. Skin, scale and nonrigid motion need new validity tests.

Enabled runs write a small `math.json` beside disposable frames. Build time includes discovery, discarded groups and buffer creation. Retained bytes include the plan, vector capacities and allocated GPU index storage, excluding allocator overhead, common originals and temporary scratch. Peak process RSS additionally captures whole-program working memory. `update_ms=0` denotes absence of a separate update by construction. Existing translation and visibility costs remain in full clocks. `fallback_triangles` counts untouched geometric faces including welded residuals. `fallback_draws` counts original draws kept outside accepted groups. These and output counts describe one copy before per-light submission. Actual cumulative map triangles and calls include culling, fallback and repeated projection. The ray-map route counts its face launches instead. Compare like routes. Residual triangles share draws and depth rejection with replacements, so there is no isolated fallback clock. Complete costs include them.

## Repeated shapes and symmetry

[Independent census](repeats.py) tests a further opportunity outside production. It checks whole opaque draws against earlier representatives under translations and 48 signed axis permutations, including reflections. Anchor at corresponding first vertices, then verify every ordered triangle corner in exact binary32 integer units. A common corner displacement bound carries through barycentric interpolation. This tests shape reuse only. Different index order, other rotations, more flexible translation fits and subparts can conceal additional matches.

| Expanded input | Error | Reusable draws | Translation alone sufficient | Reusable triangles | Gross duplicate index bytes |
|---|---:|---:|---:|---:|---:|
| Grey & White | 0 | 0 | 0 | 0 | 0 |
| Kitchen | 0 | 1 | 0 | 142 | 1,704 |
| Grey & White | 0.005 | 11 | 8 | 11,838 | 142,056 |
| Kitchen | 0.005 | 73 | 45 | 205,732 | 2,468,784 |

An affine placement alone would consume 48 bytes per reused draw. In a separately indexed shadow representation this beats duplicated indices above four triangles before metadata or batching costs. The baseline already shares its original indices across consumers. It cannot release those bytes. Instancing also leaves work per projected copy. Do not add this path until shared compilation, acceleration or storage savings exceed the extra placements and precision cost. If composing approximate transformations, charge both errors to the same budget.

## Reproduce isolated checks

Run from the repository root. The C++ assertions exercise a tilted plane, tiny residuals, a folded fan, seams, nonmanifold and open rings, rejected lattice ranges and independently sampled heights through repeated changes on an open patch with a hole and ridge. The assertions passed on Apple Silicon both optimized and under AddressSanitizer plus UndefinedBehaviorSanitizer. These synthetic checks establish local correctness only.

```sh
(
  set -eu
  d=$(mktemp -d)
  trap 'rm -f "$d/test"; rmdir "$d"' EXIT
  c++ -std=c++17 -O2 -Wall -Wextra -Werror world/compiler/check_chart.cpp -o "$d/test"
  "$d/test"
)
for e in 0 .005; do
  python3 -B world/compiler/repeats.py --error "$e" benchmarks/aspect-world/assets/first benchmarks/aspect-world/assets/second
done
```
