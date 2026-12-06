# Aspect SDK

See the [World execution adapter contract](../world/strategy/EXECUTION_RUN.md#adapter-contract) before reusing a receiver buffer. Match its owner, texture derivatives, units, synchronization and storage lifetime. [Spatial sharing](../world/strategy/SPATIAL_OPT.md) and [external kernel comparisons](../world/strategy/HOST_EXEC.md) remain experiments outside the SDK. No new ABI or portability claim follows.

Early source modules for embedding in an existing renderer. Choose only the files needed. The caller owns scene data, buffers, command scheduling, synchronization and presentation. No game API, frame loop, allocator interface or binary runtime is required. Review [provenance and transfer limits](PROVENANCE.md) before distribution.

[Integrated angular response](RADIANCE.md) supplies provisional spherical-cap moments, signed correction operations and a one-boundary integral. Choose only applicable functions. Callers supply geometry, host sampling probabilities, residual support and ambiguity handling. Compare the [Cycles experiment](../world/strategy/CYCLES_POSITIVE.md) against equally placed conventional code. The broader World compilers remain experiments.

[Opaque contact support](CONTACT.md) is a provisional source interface. Use individual headers under their stated assumptions. See the [native and Cycles comparisons](../world/strategy/CYCLES_CONTACT.md) before choosing. These functions test restricted opaque support. Callers retain ownership, precision checks, ordinary traversal, sampling and synchronization.

For the earlier full visibility pipeline see the [native host contract](../world/strategy/NATIVE_HOST.md#transfer-contract) and [World limitations](../world/strategy/PROGRESSIVE.md#decision-and-remaining-tests). This test uses a private source layout and generated Metal. No stable SDK interface or independent external implementation is available for this operation.

| Operation | Copy | Requirements |
|---|---|---|
| Animated mesh bounds | [skin.h](include/aspect/skin.h) | C++17 standard library |
| Linear blend deformation | [skin.metal](metal/skin.metal) | Metal compute |
| Angular response (experimental) | [Cap, correction and cut functions](RADIANCE.md) | Caller vector math, valid support and estimator contract |
| Opaque contact support (experimental) | [Face, shifted segment and aperture functions](CONTACT.md) | Caller vector math and current admissible geometry |
| Masked visibility | [Traversal contract](MASKED.md) | Metal ray queries and caller material policy |

Use bounds with an existing deformer or dispatch deformation alone. The CPU contract uses ordinary arrays. The GPU implementations accept native resources. Other shader languages need backend implementations and independent validation. The interfaces are provisional. These modules demonstrate separation and reuse. No originality or performance advantage is established by extraction.

## Animated geometry

For a mesh, build one `aspect::skin::Support` in local rest coordinates. Add each vertex once. Rebuild when positions, weights or bone indices change. Use the same affine palette for deformation and bounds. Apply object placement afterward. For example, with `vertices`, `weights` and `palette` supplied by the caller as arrays of `Vertex`, `Influence` and `Matrix` in standard containers, a bool-returning setup and update can use

```cpp
#include <aspect/skin.h>

// At mesh preparation
aspect::skin::Support support;
if (vertices.size() != weights.size()) return false;
for (std::size_t i = 0; i < vertices.size(); ++i) {
    const auto& p = vertices[i].position;
    if (!support.add({p[0], p[1], p[2]}, weights[i])) return false;
}

// At each changed pose
aspect::skin::Box local;
if (!support.bounds(palette.size(), [&](std::uint16_t j) { return palette[j]; }, local))
    return false;
```

The support owns only a standard map of boxes and a fixed box. Allocation failure propagates normally. Bounds read each used matrix once and leave output unchanged on failure. Never reuse an old bound after failure. Empty input, invalid rest coordinates or weights, missing joints, nonaffine matrices and nonfinite computed endpoints fail. Validate input with ordinary IEEE arithmetic. Fast math may disable finite checks.

**Why it works.** Each positively weighted joint receives the rest box of the vertices it influences. For each output axis, the sign of each affine coefficient selects which input endpoint minimizes or maximizes its contribution. Summing those extrema and the translation bounds the transformed box. The union box encloses each transformed contribution. Normalized nonnegative weights form convex combinations, which stay inside that box in exact arithmetic. Unweighted vertices remain fixed. With V vertices and J used joints, preparation takes O(V log(J+1) + V) with eight slots. Storage and each pose update take O(J+1). GPU deformation still visits every dispatched vertex. Loose bounds can reduce culling efficiency. This method assumes linear blending. Morphs, cloth, displacement and dual quaternion deformation require separate treatment.

**Precision.** The SDK accumulates selected endpoints in double and rounds the final conversion to float outward. This removes a demonstrated identity failure where float center minus half extent moved 0.01 to 0.010009765625 for a box reaching 400. Rounding the last conversion alone cannot certify enclosure. Cancellation, subnormal flushing, extreme transforms and later placement can separate computed vertices from these bounds. Restrict data to a validated numerical range, including intermediate products and sums. For strict rejection, enlarge by a validated error margin for the complete transform or keep uncertain draws. World still uses float center and half extent for the subsequent object placement and frustum tests. The same loss can recur there. No certified end-to-end culling margin exists.

### Native buffer contract

Compile the standalone Metal file and select `aspect_deform`. Bind four contiguous arrays, with native byte order and buffer offsets aligned for the device. All floats are IEEE binary32. For N vertices dispatch **exactly N threads** in one dimension, skipping empty draws. The kernel assumes valid inputs and does no bounds checks.

| Slot | Access | Element layout in bytes |
|---|---|---|
| 0 | Read N rest vertices | 32, position xyz at 0, normal xyz at 12, UV at 24 |
| 1 | Read N influences | 48, eight uint16 joint indices at 0, eight float weights at 16 |
| 2 | Read palette | 64, affine 4×4 column-major, translation at 48, final row (0,0,0,1) |
| 3 | Write N current vertices | Same as slot 0, separate storage |

Use finite inputs and nonnegative weights. Zero unused slots. Every positive slot must address an existing matrix. Keep weighted sums representable. Positions divide by total positive weight. UVs pass through. Normals use weighted linear transforms followed by normalization when squared length exceeds 1e−20. Otherwise the rest normal survives. Nonuniform scale or shear may require different normal handling.

Retain inputs unchanged through GPU completion. Order deformation writes before geometry reads and acceleration refits, then order refits before tracing. Retain outputs through their last consumer. Reuse unchanged poses only while every dependency stays valid.

## Checks and integration

Run the [standalone C++ check](tests/skin.cpp) from this directory. It compares independently blended vertices against bounds, checks sparse indices, rejected data, mirrored shear, zero weights and repeated joints.

```sh
(
  set -eu
  d=$(mktemp -d)
  trap 'rm -f "$d/check"; rmdir "$d"' EXIT
  c++ -std=c++17 -Wall -Wextra -pedantic -Iinclude tests/skin.cpp -o "$d/check"
  "$d/check"
)
```

The [World consumer](../world/engine/skin.h) shares these files via relative links inside `world/engine`. World builds need link support in the checkout or equivalent file copies. The standalone SDK has no links back. Disposable World builds and plugin packaging copy shader contents. Rebuild binaries and package shaders together after edits.

On a ray-tracing Metal Mac the [standalone GPU check](tests/combined.mm) also consumes the packed buffers directly. Run from the SDK directory.

```sh
(
  set -eu
  d=$(mktemp -d)
  trap 'rm -f "$d/check"; rmdir "$d"' EXIT
  xcrun clang++ -std=c++17 -O2 -fobjc-arc -Iinclude tests/combined.mm -framework Foundation -framework Metal -o "$d/check"
  "$d/check"
)
```

For an integrated Metal check use `world/engine/check_skin.py` with a fresh World executable and sibling shader files. It exercises moving geometry, its shadow, an unchanged pose and reversal. The [external game route](../world/adapters/games/README.md) exercises live skeletal animation. Keep correctness checks separate from comparative performance claims.

### Verification scope, 4 December 2026

On an Apple M5 Pro, a separate SDK copy passed the C++ check with Apple Clang 21 at `-O3` and with address and undefined behavior sanitizers. The standalone GPU check exercised deformation and a UV differential. World passed the pose and shadow check. The self-contained Godot plugin passed shader content checks, editor toggling, four Marble level loads and removal. Existing glow omissions and shutdown resource warnings remain.

In I Am Good, compatibility and the optional shadow experiment each reproduced the published 296-state gameplay fingerprint and their respective retained native RGB frame 245. This is a migration check at one image per mode. The [Godot comparison and physical study](../world/adapters/games/README.md#results) predate extraction. No new speed, fidelity, other-platform or full-sequence equivalence claim follows.
