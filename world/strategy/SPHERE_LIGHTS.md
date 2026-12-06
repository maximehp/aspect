# Which finite lamp did Cycles evaluate?

**Reopen sphere equivalence for historical Blender references made through default finite point lights.** In the installed Blender 4.5.2 LTS arm64 build `ab25eae04993`, a new POINT has soft falloff, normalization and MIS enabled. Light nodes are off. The soft falloff switch changes sampled geometry. The old adapters supplied the intended radius and watts but left this switch at default.

[Blender DNA defaults](https://github.com/blender/blender/blob/v4.5.2/source/blender/makesdna/DNA_light_defaults.h) set this bit. [Cycles synchronization](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/blender/light.cpp) negates it into sphere mode. [Host normalization](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/scene/light.cpp) uses the same area 4πr² for both finite shapes and divides by π to convert flux to radiance. With unit node emission, exposure zero, no temperature and channel flux 4πI, both therefore use I/(πr²). **Keep the watts. Change the shape.** The [kernel](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/light/point.h) implements both paths.

For a receiver at d > r from the center, the sphere spans half-angle asin(r/d). The disk rotates to face that receiver and spans atan(r/d). The sphere samples solid angle and stops at the near surface. The disk samples area on the center plane, with the corresponding solid-angle density. A blocker between these endpoints can obstruct the disk and leave the near sphere visible. The discrepancy is physical even at infinite samples. For an unobstructed Lambertian receiver facing the center, the disk delivers a fraction d²/(d²+r²) of the sphere contribution. At d=10r the difference is under one percent, so a distant brightness check need not detect it. Inside the sphere, also review the renderer's source support, intersection and estimator rules separately.

Use [sphere_lights.explicit(script)](sphere_lights.py) **after** preparing the reference adapter and before launching it. This pins `use_soft_falloff=False`, `normalize=True`, and verifies the remaining conversion assumptions. The optional disk switch reproduces the old shape. Record the setting, host revision and packet. An identical input packet digest does not bind this host property.

## Scope

* Historical [external finite](EXTERNAL_RAY.md), [Cycles contact](CYCLES_CONTACT.md), [native host](NATIVE_HOST.md), and studies calling `external_ray.adapter`, `finite.cycles`, `domain_confirm`, `domain_onward` or `surviving_exit` with positive radii and no override compare against default Cycles disks on this host. The same applies to CPU crop checks using the Blender adapter. Review descendant figures, selected sites, rankings, physical gates and comparisons that quote them. Preserve these as comparisons to that actual model. Do not label their error or timing an equivalent sphere result. Recheck the host version and settings on any other build.
* Comparisons internal to unchanged Cycles and its overlays at the same settings still test the same host operation. Disk coverage, correctness and costs need a new run before transfer to sphere workloads. A rerun with the new shape cannot validate the earlier interpretation retroactively.
* World geometry, paid clocks and comparisons between its own ray variants do not change. Neither do analytic sphere checks, independent CPU/BVH near-entry integration (including code using Blender mathutils without a Cycles lamp), hardware replay, zero-radius point sources or Godot point context. Mixed scores involving an old Cycles reference still need correction. This says nothing about unrelated discrepancies, bias, endpoint ordering, materials or convergence.

## Executable check

Use `cycles_positive.py branch first --table …` and repeat for `second` in the [pinned environment](CYCLES_POSITIVE.md). The diagnostic changes the private copy of `point_light_sample`. It tags the branch at the actual sample site instead of deriving the tag from a Blender property. It returns before overwriting that diagnostic UV field. A receiving kernel checks the sampled endpoint against the sphere radius or the radius and plane of the oriented disk. The geometric tolerance is 0.0001 radius. It also checks 4π²r² times the emitted evaluation factor against unity to 0.00001. The previous packet checks already compare lamp RGB watts against 4πI. Only the branch diagnostic suppresses ordinary film contributions and emits raw counts here. Forward contributions would contaminate these counts even with zero indirect bounces. Normal images and rates retain the original film paths.

Native 3840 × 2160, poses 0 and 1, one path per pixel. Each nonzero count came exclusively from the stated branch. The default and explicit disk count images match in both rooms. No endpoint or normalization check failed.

| Public scene | Default disk draws | Explicit disk draws | Explicit sphere draws |
|---|---:|---:|---:|
| [Grey](cycles_moment_first.csv) | 15,480,863 | 15,480,863 | 15,483,568 |
| [Kitchen](cycles_moment_second.csv) | 16,253,666 | 16,253,666 | 16,253,675 |

These counts test shape and units in actual Cycles work. They do not time a renderer, qualify perceptual fidelity or constrain hardware-vs-geometry disagreements. Changing the shape also changes sampling and noise. Compare the higher-count controls in the [new host report](CYCLES_POSITIVE.md) for image consequences.

## Price the correction against physical outputs

In the same two moving poses, independently seeded 64+64 path CPU estimates of each shape give the following native 240² crop differences after normal display mapping. Match seeds *between* shapes. A half split measures sampling uncertainty within each shape.

| Room | Shape difference spatial / motion | Disk split | Sphere split | Peak channel difference |
|---|---:|---:|---:|---:|
| Grey | 0.295 / 0.402 | 0.338 / 0.472 | 0.337 / 0.471 | 6 |
| Kitchen | 3.929 / 5.503 | 2.870 / 3.984 | 2.747 / 3.468 | 44 |

Do not treat the differences as converged geometry-only errors. Position sampling and finite noise also change. The geometric mismatch follows from the actual source support even when a crop barely moves. See [paired stock, previous and current host costs](CYCLES_POSITIVE.md) for the explicit-sphere comparison and native replay.
