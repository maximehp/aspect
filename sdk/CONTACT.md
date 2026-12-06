# Opaque contact support

Experimental, header-only operations. Read the [adoption study](../world/strategy/CYCLES_CONTACT.md) for measured costs, failures and provenance. Use the smallest applicable operation. All three headers are independent of World, Cycles, Apple APIs, scene formats and sampling rules. The shifted operation needs the face type from the first header. No renderer, allocator, shader generator or runtime comes with these operations.

A hit identifies a candidate opaque polygon. Its angular extent at a new launch can cover more than the sampled segment. Reuse that support only where the current segment still crosses the accepted polygon. A miss provides no coverage for another segment.

## One contact or several directions

After defining `float3`, vector arithmetic, `dot`, `cross`, `length` and scalar `fabs`, include [contact.h](include/aspect/contact.h). Include [shifted.h](include/aspect/shifted.h) too when origins vary. In OpenCL C give header functions internal linkage, as in [the test](tests/contact.cpp). All vectors and scalars use native 32-bit floats. Use finite inputs, common coordinates, nondegenerate triangles and scales that avoid underflow, cancellation and overflow. These are source-level values. Do not serialize raw structs or assume identical vector alignment across devices.

```cpp
AspectFace face = aspect_face(a, b, c);
AspectCone cone = aspect_bind(face, origin, margin);
if (aspect_blocks(cone, direction, t0, t1)) return blocked;
return ordinary_segment(origin, direction, t0, t1);
```

The caller verifies that this whole face is an admissible two-sided blocker on **this** query. Check instance, time, masks, linking, current transform, self/light exclusions, material and visibility rules. Reject transparent, perforated, displaced, curved, invalid or unsupported support unless a smaller opaque planar subset has been established. A welded patch must lie entirely inside admissible geometry, including any holes. A reported hit ID alone supplies none of those guarantees.

* Compile face anchor, two edge vectors and unnormalized normal once per geometry state. Cache a cone only while the launch, face and margin stay valid. For many launches with one face use `aspect_shifted(face,origin,direction,t0,t1,margin)` directly.
* Use positive margin in scene lengths. Segment points are `origin + t * direction`, with nonzero direction and `0 <= t0 < t1`. Direction need not be normalized. Distances along the ray convert to t by dividing by its length.
* Ordinary barycentrics can be tested as homogeneous signs without division. Binding holds two edge forms constant for varying direction. For changing origins the scalar triple-product identity shares the face basis and computes one cross of origin offset and direction per test. Rounding differs between expressions.
* A positive result means blocked within the admitted numerical assumptions. A zero means unresolved. This does not determine the closest owner, order, hit distance, color or transmission.

## Subtract several blockers before sampling

[aperture.h](include/aspect/aperture.h) is standalone. At one launch, let all candidate endpoint **displacements** lie inside a ball of center `D` and radius `r`. A convex face is the conjunction of its inward angular edge tests plus depth. Remove constant tests over the ball, union surviving blocker predicates and retain up to four independent signs and their 16-bit union truth table. Disconnected surviving pieces need no explicit partition. One-edge restrictions can dominate each other or jointly close the domain. A capacity refusal preserves all previously admitted support.

```cpp
AspectMask law = {};
for (unsigned j = 0; j < count; ++j) {
    unsigned state = aspect_subtract(&law, vertices[j], sizes[j],
                                    origin, D, r, nearTrim, farTrim, margin);
    if (state == 3) return all_blocked;
    // 0 declines this addition. 1 incorporates or excludes this face.
    // In both cases keep processing other faces.
}
// For each actual displacement d in the original ball
if (aspect_mask_test(&law, d, angularTie) > 0) return blocked;
return ordinary_segment(origin, d, nearTrim, farTrim);
```

* Supply a consistently wound, planar, convex polygon of at least three vertices, with its first three noncollinear. The default input is a private contiguous float3 array. Define `ASPECT_VERTICES` as the complete pointer type and `ASPECT_POINT(p,i)` as a float3 fetch before inclusion to read native packed buffers instead. Both macros are consumed and undefined by the header. The native example reads Metal device float4 records in place.
* Both trims are nonnegative **lengths** from the segment ends. Use segments longer than their sum. Radius is nonnegative. A positive pad in scene lengths inflates comparisons. The nonnegative angular tie is dimensionless and scales by segment length. Zero at test means outside admitted blockage and negative means near an edge. Both require fallback. Only independent, exhaustive coverage and depth evidence can make a remaining query clear.
* For a normalized inward edge `u`, the full ball spans `dot(u,D) ± r`. For two edges the same argument applied to their sum and difference can establish closure or dominance. Where blockers overlap the union counts obstruction once. Each retained sign is one bit in the truth index. With all four slots consumed the table fits one unsigned integer. `size` counts occupied edges. Scratch values in unoccupied slots are unspecified.
* Optional `ASPECT_FIXED_SLOTS` selects literal slot access. `ASPECT_UNROLL_FOUR` adds a Clang loop hint. Neither changes polygon capacity. Evaluate code size, private storage and run time on the actual target before choosing.
* Rebuild a law on changed launch, domain expansion, smaller guaranteed depth separation, geometry or admission changes. A rigid change of coordinates is allowed only if all quantities and tests are transformed consistently. A newly entering blocker can invalidate inferred clearance even if old blockers remain valid. For positive skip decisions this interface only supplies opaque obstruction. Lighting changes alone can retain such answers when geometry, admitted opacity and endpoint scope are unchanged.

## Costs and limits

The caller owns all resources, versions, synchronization and fallback. Finish writes before reads and keep geometry immutable during evaluation. Mutate each mask from one invocation or serialize updates externally. There are no allocations, copies, barriers, traversal calls, global caches, hidden host dependencies or automatic support discovery inside the headers. Charge the host's ID harvesting, geometry fetch, validation, sharing, failed constructions, fallback and delivery separately. Native float3 commonly has four-float alignment. Face and mask then occupy 64 and 80 bytes respectively before optimization.

These guards are empirical. The exact geometric implication assumes reliable signs and support containment. Floating arithmetic, hardware segment tests, silhouette ties, nearly coplanar rays, large offsets and inaccurate welds can disagree. If agreement or conservative exclusion is mandatory, use validated bounds, stronger predicates or the original query. No lower bound on positive illumination, proposal distribution, variance reduction or perceptual guarantee follows. Leave full sampling support wherever a result is unresolved.

## Run the checks

From `sdk`, keep generated files in disposable storage. Use Clang with assertions enabled. The test covers 24,588 analytic slit, changed-origin, repeated-edge, overlap, trimmed-end and overflow cases. It is an isolated correctness check.

```sh
(
  d=$(mktemp -d)
  trap 'rm -r "$d"' EXIT
  clang++ -std=c++17 -O2 -Iinclude tests/contact.cpp -o "$d/check"
  "$d/check"
  # Optional on a Mac with OpenCL
  clang++ -std=c++17 -O2 -Iinclude tests/contact.cpp -DOPENCL_TEST -framework OpenCL -o "$d/gpu"
  "$d/gpu"
)
```

For offline cross-compilation use Python 3.12 with llvmlite 0.46.0, Clang 21 and [contact_codegen.py](tests/contact_codegen.py). Run with neither flag, each separately and both `--fixed --unroll`. The script lowers OpenCL C through SPIR64 IR, substitutes target work-item intrinsics for a **single workgroup** and emits PTX and AMD assembly plus an AMD relocatable object in memory. It adjusts AMD private pointer storage and checks entry points, memory instructions, square root and external declarations. This is compiler evidence only. Link, dispatch, inspect signs against independent truth, and benchmark on each actual target before claiming device portability. No LLVM dependency is required to use the headers.

### Portability evidence

Apple M5 Pro. Clang 21.0.0 (clang-2100.1.1.101) compiled the C++ checks and the same OpenCL C workload passed on Apple's OpenCL 1.2 GPU. A separate deterministic CPU check compares predictions against double plane and ordered polygon sides for 65,536 endpoints in 4,096 generated groups. Both ordinary and fixed-slot plus unroll builds verified 21,272 bound and 21,272 shifted blocked contacts, and 9,876 blocked mask queries, with no disagreement. This samples well-scaled geometry and tests no speed claim.

The same source formed an executable Metal workload in the two hosts above. For two additional target families, llvmlite 0.46.0 (LLVM 20.1.8) emitted NVIDIA sm_80 PTX and AMD gfx1100 assembly plus relocatable ELF. AMD metadata for the quad **test kernel** follows. This workload also evaluates the single-face controls. Fixed slot names and fixed iteration scheduling let the compiler keep these particular predicates out of private scratch, at the cost of more instructions and live registers.

| Lowering | Private segment B | Next free VGPR / SGPR | ELF B | PTX characters |
|---|---:|---:|---:|---:|
| Indexed | 560 | 47 / 34 | 18,976 | 52,081 |
| Fixed slots | 400 | 96 / 34 | 22,304 | 60,873 |
| Unroll hint | 176 | 39 / 34 | 28,576 | 86,437 |
| Both | 0 | 60 / 34 | 32,416 | 106,452 |

These patterns can reverse on variable-length geometry or a different compiler. The codegen fixture hoists no host validity, fetch or queue costs. No AMD or NVIDIA device was available. The Apple APIs share one GPU architecture. Backend adoption still needs a live vendor trace to deliver IDs, reliable synchronization and visibility masks, assembly validation with vendor tools, numerical replay and equivalent paid measurements.
