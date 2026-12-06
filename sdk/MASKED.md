# Masked triangle visibility on Metal

Include [masked.metal](metal/masked.metal) or prepend its text at runtime. This file has no other project dependencies. It provides two inline operations that can be used independently in an existing shader. No host wrapper, resource conversion, extra dispatch or CPU readback is required.

## Closest accepted depth

Call `aspect::masked_distance(scene, origin, w, tMin, tMax, mask, visibility)`. Supply an instanced Metal triangle acceleration structure with opaque geometry and instances, using ordinary hardware triangle hits without custom intersection functions. Use a device and shader stage supporting ray tracing and intersection queries. The optional instance visibility mask defaults to 255. It filters instances before the material test.

* Use finite coordinates, a unit direction and positive normal floating-point distances in scene units. A reversed or empty interval and a miss return zero. A hit returns the nearest accepted ray parameter. Metal controls endpoint rounding. Invalid resources and nonfinite inputs are outside the contract.
* Pass a small value with a deterministic `bool accept(uint instance, uint geometry, uint primitive, float2 bary, float t) const` method. Use Metal's native instance, geometry and primitive indices. The two coordinates weight triangle vertices one and two. Vertex zero gets the remainder. Apply your own alpha texture, threshold, sidedness or procedural test. The method can run repeatedly and in any candidate order. Binary acceptance cannot represent partial transmission.
* The caller owns every resource. Finish updates before traversal, declare residency for indirect resources and keep them valid and stable through completion. Use consistent geometry, transforms and material indices across that interval. The function allocates no persistent storage and issues no synchronization.

Hardware first finds the closest geometric hit. A miss or accepted hit ends the search. On rejection a second traversal forces all candidates visible to the predicate and commits only accepted hits. Starting one representable step below the rejected depth, clamped to the original minimum, lets other triangles at that depth compete without walking layers or imposing a layer cap. This assumes consistent intersections across both traversals. Precision loss, changed rounding and strict endpoints can still lose near ties. No material identity or stable tie winner is returned. If these assumptions fail, query from the original minimum and validate ties on that backend.

## Optional texture footprint

`aspect::uv_footprint(e, f, du, dv, t, w, dx, dy)` returns two UV gradients suitable for `gradient2d`. Supply edges from vertex zero to vertices one and two in ray space, the corresponding UV differences, the hit parameter and ray direction, and direction changes per horizontal and vertical sample. Hold the ray origin fixed. Directions and edges must use the same coordinate basis.

Differentiating the ray on the triangle plane and projecting along the ray cancels the derivative of hit distance. Only the transverse components of direction change matter. This is a local filter footprint. It does not integrate coverage across triangle boundaries. Varying ray origins need a different derivative. At absolute determinant at or below 1e−20 the helper returns zero gradients for ordinary finite inputs. The threshold depends on geometry scale. Check grazing surfaces, tiny triangles, large gradients and filtering under motion before adoption.

## Check and compare

From this SDK directory on a Metal ray-tracing Mac with Apple's Swift tools, run

```sh
xcrun swift tests/check_masked.swift metal/masked.metal
```

The [independent compute example](tests/check_masked.swift) compiles a pipeline using per-instance flags and a procedural barycentric cutout. It does not dispatch. The [World consumer](../world/engine/raymaps.metal) uses its own indexed textures and thresholds. Only query-enabled masked point maps take the two-traversal path. Other World paths can still use bounded restarts.

On 4 December 2026 the isolated pipeline compiled on Apple M5 Pro. A disposable World build also passed [check_query.py](../world/engine/check_query.py), which exercises moving depth behind 80 rejected layers, cutoff equality, coincident geometry, misses and a separate camera ordering check. Rebuild World and run that script to repeat. Texture-gradient accuracy, near ties across vendors and comparative performance remain unverified.

Programmable candidate testing, ray differentials and two-pass traversal have prior art. The [technical assessment](../world/ADVANTAGES.md) proposes a matched comparison. A high rejection rate can repeat most traversal and material work. Compare against one well-tagged query, charging acceleration updates, fallback and divergence. No novelty, general speedup or cross-platform claim follows from extraction.
