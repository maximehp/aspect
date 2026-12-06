# Classroom tests the finite-source proposal

**Do not build the single-triangle proposal on this evidence.** A large fraction of this real interior has partial geometric blockage, yet one shared hit removes very little useful variance. Its only explicitly shadowing rectangular lamp also supplies little total light. This rules out using this example to justify a large implementation. Larger merged opaque patches, different emitters and other scenes remain separate hypotheses.

## Input and reproduction

Run `python3 -B world/strategy/classroom.py` on macOS with Blender 4.5.2 LTS and Metal. Override `BLENDER` with the executable path if needed. The script verifies the [Blender-hosted archive](https://download.blender.org/demo/test/classroom.zip) against the pinned SHA-256, runs with embedded auto-execution disabled and removes its scratch. Read TIME (seconds), CHANGE, SHARE and SUPPORT on standard output. Allow several GB of free scratch for temporary Blender tiles and passes. No input assets ship here. Christophe Seux authored Classroom. [Blender's demo listing](https://www.blender.org/download/demo-files/) identifies the updated Classroom as CC0. Confirm rights to this specific older archive and its dependencies before redistribution.

This is an additional public development workload. Leave it out of blind tests. Use the authored main scene at frame 1 with renderCam, its depth of field and the authored lighting at native 3840 × 2160. The evaluated viewport has 854 mesh instances, 606,138 camera triangles, a sun, seven point lights and two rectangular lights, plus emissive surfaces. The exterior area fill already has shadows disabled. Only the 2.434 × 0.108 board light tests the proposed rectangular shadow operation here. Neither emissive meshes nor finite-radius point lights enter that count.

## Could one shared opaque blocker matter?

Sample 2,048 distinct 8 × 8 pixel tiles uniformly (seed 721), testing four corner receivers per tile. Of 8,192 pinhole rays, 3,751 yield a mesh position facing some front-emitting support, with geometric normals oriented toward the camera. Nominate one shadow triangle from tile pixel (4,4) toward lamp center. At each corner independently require the receiver and whole lamp on opposite sides of the triangle plane and at most one clipping edge across the lamp. Compare the rejected area with brute first intersections on a uniform midpoint grid. No rejected sample contradicted that geometric surrogate. This finite float check supplies no general safety guarantee.

| Grid | Clear / partial / blocked | Mean blocked area on partial | Mean pilot removal | Hindsight single first triangle | Pooled variance ratio, pilot / hindsight |
|---|---|---:|---:|---:|---:|
| 8² | 964 / 1,945 / 842 | 42.0% | 0.74% | 20.4% | 1.010 / 2.088 |
| 16² | 735 / 2,200 / 816 | 38.4% | 0.76% | 17.3% | 1.010 / 1.879 |

At 16² only 22 of 2,200 partial receivers reach even a nominal 3× variance improvement. The pilot rejects all samples for 140 of 816 sampled fully blocked receivers. Fully blocked support has zero binary variance already, though a true certificate could skip work there. Grid sensitivity matters. Small openings escape the coarse grid.

For blocked fraction f and removable fraction c, the uniform unit-response Bernoulli variance per original draw is f(1−f). Sampling uniformly on the remainder and weighting by its area gives (f−c)(1−f). Sum each over the same partial receivers, then divide. The hindsight column grants free knowledge of the modal first triangle and removes all its first hits without a shape restriction. A deeper or merged blocker can cover more. Neither column predicts GPU speed. They ignore candidate cost, radiometric weighting, existing importance sampling, temporal reuse and unequal sample allocation.

This second check isolates geometry. It uses viewport mesh instances, opaque camera contact, a small normal bias and 506,184 shadow triangles after object visibility and conservative material exclusions in the script. It omits non-mesh geometry and excludes entire materials containing selected transmitting, holdout or group nodes. Other alpha, instance visibility, shader and render-time changes can still disagree with Cycles. The Cycles energy and cost measurements below retain the original materials.

## External cost and optical sensitivity

Apple M5 Pro, macOS 26.4, Blender Cycles 4.5.2 LTS Metal, persistent scene, adaptive sampling and denoising off, four paths per pixel per render. Authored bounce limits are total 8, diffuse 2, glossy 3, transmission 6, both caustic switches on. Mute the single animated scene seed curve to obtain independent seeds 73, 379, 509 and 683. After one full warmup, run each single change once per seed, reversing order in the middle two blocks. Report mean and range of synchronous render calls, including preparation, readback and internal tile handling. FPS is the reciprocal mean over those calls. Startup, diagnostic EXR export between calls, analysis and presentation are excluded. This offline clock includes four 2048-limit tiles with disk staging. Blender reports around 4,039 MiB peak render memory. Several calls report pending kernel optimization. Small timing differences and apparent slowdowns cannot isolate shader cost.

Each intervention changes allowed light paths. Rows overlap. The final columns compare summed linear Rec.709 luminance and absolute pixel differences after averaging the four seeds, both divided by summed full luminance. They measure sensitivity including noise. A zero bounce limit can suppress physically important transport even if that control saves little time.

| Cycles change | Mean ms (range) | FPS | Rate / full | Luminance / full | Absolute change |
|---|---:|---:|---:|---:|---:|
| Original optical settings | 2513.5 (2361–2621) | 0.398 | 1.000 | 100% | — |
| Board shadows off | 2567.4 (2426–2650) | 0.389 | 0.979 | 100.50% | 0.50% |
| Total bounce limit 0 | 1968.3 (1892–2098) | 0.508 | 1.277 | 76.53% | 23.47% |
| Diffuse limit 0 | 2219.5 (2178–2274) | 0.451 | 1.132 | 77.77% | 22.23% |
| Glossy limit 0 | 2797.2 (2682–2876) | 0.358 | 0.899 | 98.51% | 1.49% |
| Transmission limit 0 | 2810.8 (2662–2904) | 0.356 | 0.894 | 99.65% | 0.35% |
| Both caustic switches off | 2808.3 (2644–3187) | 0.356 | 0.895 | 99.11% | 0.99% |

Independent light-group reads at seeds 73 and 379 with original shadows give 3.450% and 3.442% of total luminance from the board light, including onward transport. Locally it exceeds 10% of luminance at about 6.61% of pixels and 50% at 3.40%. These noisy samples can hide important local errors. Turning off shadows need not eliminate every associated instruction.

**Decision.** Removing diffuse bounces changes nearly as much total luminance as removing all bounces. Both run faster in every pair. This favors profiling the cost of *accurate* diffuse transport next. Even the extreme total cut gives only 1.28× here at visibly consequential risk. A 3× strategy must also address other work or demonstrate that matching higher accuracy changes where time goes. Do not convert these differences into additive stage costs, absolute ceilings or equal-quality speedups.

**Missing comparison.** No current, previous or fastest Aspect path, matched Godot baseline, relative renderer speed or physical accuracy ranking exists for this input. Cycles here is an external diagnostic. Before any competitive claim reproduce materials, emitters, camera and edits in both real-time paths, warm individual GPU variants, measure complete costs across quality levels and compare local and moving errors to independent converged paths with uncertainty. This screen establishes no portability, invention, joint win or standalone commercial case.
