# I Am Good · gameplay lighting check

This comparison predates [SDK extraction](../../../sdk/README.md). The [later integration checks](../../OPEN.md#sdk-checks) cover one retained still per tested mode. Physical equivalence of the revised build remains unverified.

On the M5 Pro, the [same-game no-swap checkpoints](README.md#results) averaged 5.512 ms (181.44 FPS) in Godot, 14.830 ms (67.43 FPS) in compatibility, 15.422 ms (64.84 FPS) in enhanced and 16.306 ms (61.33 FPS) with experimental occlusion. Godot was 2.69×, 2.80× and 2.96× faster respectively, with differing optics. There is no earlier validated Aspect build on this game. Capture and offline Cycles run separately from timing. No tested Aspect mode matches Godot Forward+ appearance or establishes physical parity.

## What was compared

We compared four native 3840 × 2160 gameplay frames per renderer on the same Mac. Frames 145–146 precede pickup and 275–276 include the equipped flashlight. Both pairs animate. The original Godot stores matched the audit stores byte for byte. Camera, poses, joint transforms and inputs were paired as in the [route](README.md). The unshifted corresponding frames minimized clipped gray gradient error against Cycles among ±1 pixel translations and both pair orderings for each renderer. This rejects an obvious swap but cannot certify subpixel registration or translation correctness.

The table gives spatial / signed adjacent-change RGB RMS in display codes out of 255. Lower is closer. Exclude the top 120 rows of every frame for the game counter. Independent Cycles transport uses two 16-sample seeds, box filtering and no denoising. Average linear radiance before display. Half the display split difference estimates noise scale, with no correction for bias or nonlinear tone mapping. Each seed repeats across poses so change noise may correlate. The full images remain noisy.

| Renderer | Before | Flashlight |
|---|---:|---:|
| Godot 4.7.2 Forward+ vs Cycles | 20.87 / 18.69 | 31.76 / 18.59 |
| Aspect compatibility vs Cycles | 19.18 / 16.69 | 26.15 / 15.10 |
| Aspect enhanced vs Cycles | 19.07 / 16.54 | 27.93 / 15.57 |
| Experimental occlusion vs Cycles | 18.26 / 16.96 | 16.40 / 12.00 |
| Cycles half split | 12.99 / 14.42 | 10.78 / 9.69 |
| Compatibility vs Godot | 9.77 / 10.10 | 13.49 / 16.37 |
| Enhanced vs Godot | 9.36 / 10.23 | 13.05 / 16.84 |
| Experimental occlusion vs Godot | 13.51 / 10.85 | 26.78 / 15.59 |

The experimental occlusion build starts from compatibility, keeps artistic attenuation, adds no diffuse return and activates direct blocking for room lights and spots. Five agreeing outward axial hits out of six identify a backlit enclosure. One outward crossing of that instance is allowed as the first blocker. This model retains point-source shadows. The probes ignore alpha, depend on normals and cannot certify closure. Misclassification or switching during motion remains possible.

This historical study recommended compatibility. The [new launcher](../../strategy/RAY_GAMES.md) retains that explicit option. Enhanced moves spatially toward Godot but increases the difference in how the image changes. Its small pre-pickup physical spatial gain reverses against individual seeds. The flashlight regression survives both seeds. Enhancement worsens 279 of 544 flashlight tiles by over one code RMS against Cycles and improves 35 (120 × 120 tiles over the pair). Dark backgrounds dominate frame averages.

Occlusion improves physical spatial agreement in both pairs, and temporal agreement in the second. Both seeds agree. Against compatibility it improves 236 flashlight tiles by over one code and worsens 23. It also makes the player almost black, reducing gameplay readability. The flashlight pair nearly doubles spatial departure from the authored look. Before pickup the change error against Cycles increases. Keep this path experimental.

## Where the difference comes from

Three native 480 × 270 crops used two independent 384-sample estimates per pixel. Coordinates start at the top left. Both seeds agree on the ordering within each row. These are targeted checks, including a deliberately adverse tile selected on the noisy frames. They do not establish convergence.

| Frame and crop origin | Godot RMS | Compatibility | Enhanced | Occlusion | Half split |
|---|---:|---:|---:|---:|---:|
| 145 bulb (200,360) | 50.34 | 52.61 | 51.22 | 59.18 | 3.78 |
| 275 player (1660,1170) | 20.50 | 15.78 | 16.80 | 4.19 | 0.82 |
| 275 wall (2700,900) | 64.45 | 55.84 | 59.34 | 11.39 | 2.19 |
| Within wall, 120 × 120 at (2880,960) | 93.85 | 82.02 | 86.74 | 8.68 | 2.15 |

The occlusion build adds a hard black shadow above the bulb holder. Cycles illuminates much of this region from the finite bulb and secondary transport. Next isolate finite-source visibility from bounce at constant exterior flux. The player crop gets closer physically but its RMS against Godot goes from 8.48 to 19.50. On the wall tile this grows from 26.19 to 88.36.

The wall tile isolates a useful distinction. Godot, compatibility and enhanced average 105.50, 94.77 and 99.26 codes. Experimental occlusion gives 25.35. The emitting-shell reference averages 19.46, or 16.57 with bounces disabled. Additional Cycles controls use one 128-sample seed each and give directional evidence only.

* With point lamps, authored range and decay, disabled blocking and six bounces the mean rises to 97.21. Turning on only spotlight shadows gives 97.16. Giving only spots physical falloff gives 96.99. Giving only room points physical falloff gives 87.93.
* With authored attenuation, enabling geometric blocking for all lights while allowing shadow rays through the bulb surfaces brings the mean down to 25.41. Blocking even the bulb surfaces drops it to 5.65.
* Missing room occlusion explains most of the excess on this patch. Its absence follows the game settings. The unoccluded return adds another 4.49 codes in Aspect. These measurements cannot attribute that increment specifically to through-wall bounce. Wall texture direction and sharpness also differ visibly. Check triplanar transforms and filtering separately.

Preserve the original shadow choices for appearance matching. For realism, hold exterior source flux and falloff fixed, vary direct occlusion independently of donor-to-receiver visibility and compare direct and indirect layers through moving occluders. Avoid indiscriminately blocking embedded lights at their own opaque fixtures.

## Meaning of the reference

The game deliberately uses finite range, inverse-distance falloff, backlit bulb surfaces and disabled shadows in these poses. There is no unique physical counterpart. Cycles 4.5.2 Metal reconstructs the translated live scene and evaluates visibility, material transport and eight-weight skinning independently. Shared import omissions or mapping errors can bias both. This tests a declared physical interpretation without fitting exposure to any renderer.

* The upstream bulb scene (`scenes/interaktivni_objekti/svijetlo/zarulja.tscn`) puts the point inside a backlit opaque mesh. In a literal opaque replay the fixtures trap light. Two 8-sample seeds give mean display values near 2 in both pairs. Flashlight spatial errors then become 40.26 / 34.41 / 36.52 for Godot / compatibility / enhanced. This control explains why blindly tracing unchanged geometry is misleading.
* In the main reference only, transfer each enclosed point to its own emitting housing. At least five of six short axial probes agree for each of 14 sources. Use outward Lambertian radiance 4I/A over measured world area A (about 0.164 m²), preserving total flux 4πI before fixture blockage. I is the adapter intensity, π times linear authored colour and energy, interpreted at one metre. Omit the artistic indirect multiplier. Keep moving spots with the same axis and half angle but approximate angular falloff by Cycles' smooth cone. Enable shadows, inverse-square decay without range cutoff and up to six bounces. Only the reference moves energy onto actual surfaces. The optional occlusion experiment separately tests for an enclosed source.
* Use Principled materials, translated colour, metallic, roughness and normal maps, dominant-face local projection in place of triplanar blending, thin alpha and camera-only unlit colour. Tangent handling, material lobes, sidedness, transparency, baked AO and texture filtering can differ. Black environment. Approximate authored camera fog from Cycles depth, then apply the same fitted ACES curve, brightness and sRGB. This is a display comparison with stylized fog, without physical scattering.

## Reproduce

Use the [game prerequisites](README.md), Blender 4.5 installed in Applications with Metal, and Pillow in python3. The check uses Blender's bundled NumPy. Optionally set HOUSE_PLATE to an absolute PNG destination for the three native crop rows. Temporary renders live inside the disposable replay and are removed on exit. On 4 December 2026 this command passed end to end in fresh scratch on the same Mac with cached dependencies. All five passes matched the published 296-state route fingerprint. All 14 audit PNGs matched plain Godot byte for byte. Both reference interpretations, the crops and all sensitivity controls completed. The printed full-frame pair scores reproduced within 0.001 code at three decimals and the crop scores matched at that precision. Some Cycles estimates changed slightly. This verifies the workflow without claiming bitwise replay or convergence. Scratch removal was checked. No timing was repeated.

```sh
d=world/adapters/games
python3 -B "$d/bench.py" --block --verify "$d/physical_check.sh"
```

Still open are full-frame convergence, independent import and photometric calibration, longer disocclusion and shadow tests, and normal-exposure blind motion review. Two pairs cannot establish temporal stability or generality.
