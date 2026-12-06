# Moving spherical lights in World hard rays

> **[Reference correction](SPHERE_LIGHTS.md).** Read historical positive-radius Cycles defaults here and in linked comparisons as receiver-facing disks. Sphere equivalence, affected scores and rankings are open. Keep independent geometry checks and same-route clocks in their original scope.

A packet light in `frames.json` can now carry a nonnegative `radius` in scene units. Supply it beside `position` and RGB `power` in the frame's `lights` array. It can change independently on every update. Existing zero or missing radii keep point visibility. A mixed sequence uses the same compiled receiver policy even during a point-only pose. Positive radii require flat packet geometry and direct hardware segments. Mapped visibility, source-centred point beam tables, placed geometry, procedural solids and live radius inputs are unsupported and rejected.

[Emitter integral](../engine/finite.metal) · [World consumers](../engine/world.metal) · [Runner](finite.py)

## Optical contract

Each light follows the [Cycles sphere convention](https://github.com/blender/blender/blob/v4.5.2/intern/cycles/kernel/light/point.h). It supplies light without adding camera-visible or occluding geometry. Outside receivers see only the near emitting surface. Interior receivers see the exit in each direction at the same radiance. This idealized rule matters when an authored point grows through a wall. It describes neither a hollow outward-only lamp nor a transparent shell contributing twice. As with the existing point source, power I denotes radiant intensity per steradian. Constant surface radiance I/(πr²) preserves external flux 4πI. At external distance d the sphere subtends a cone with cosine c = √(1−r²/d²). Sampling uniformly in cone solid angle gives incident weight 2I/(d²(1+c)), which tends to I/d². Inside, sample the positive cosine hemisphere instead and cancel its density, leaving I/r² times the BRDF. Compile unit spiral directions and normalized radial coordinates once per sample count. Only the changing cone or hemisphere, endpoint, occlusion and material factors remain dynamic. Each shadow segment ends at the near exterior root or the interior exit and tests actual first blockage, including cutout fallback. Normal and endpoint offsets remain. Glass still blocks these direct segments.

The same function runs at primary, reflected and transmitted material hits and at sampled indirect donors. A finite light automatically selects four [actual receiver directions](RAY_PHYSICAL.md) for the one-bounce return so point-centre donors cannot stand in for the sphere. `--surface-bounce N --donor-sky` makes the receiver and donor sky settings explicit. `--bypass` disables return for isolation. The default eight emitter directions are an unbounded quadrature. Increase `--emitter-samples N` up to 256 to inspect penumbra steps and missed highlights. No map, history or post blur enters the estimator.

## A collective blockage test

Both routes exclude the whole source below the shading or geometric horizon. The conventional route otherwise uses one native binary traversal per admitted quadrature direction. `--emitter-shared` takes the first such traversal as a possible opaque blocker. Through the actual biased origin and each triangle edge form an oriented plane. The sphere lies wholly inside each positive half space when the centre's signed distance exceeds its radius. Require the blocker plane to separate origin and whole sphere, with clearance for both endpoint exclusions. Every source segment then hits opaque material. This establishes zero across the continuum regardless of nearer occluders. It does not establish their identity. One blocked sample by itself proves nothing beyond its own segment.

Reject thin, uncertain or cutout witnesses. Ordinary rays handle partial visibility and failed proofs. Floating-point margins are empirical. An instrumented rerun checks every omitted sample independently. No new resident scene table or persistent eligibility test is needed. The costs are extra candidate fetches, cone tests, branches and fallback. Moving geometry and lamps always re-evaluate the relationship. Each surviving direction still evaluates actual visibility and, if clear, GGX material response. This is a conservative geometric test of a familiar kind. Originality and independent adoption remain unverified.

## Reproduce

Use [World prerequisites](../benchmark/README.md), official Godot 4.7.2, Blender 4.5.2 and the public Truck Town packet. Run from the checkout root.

```sh
python3 -B world/strategy/finite.py normalization audit images timing
```

Pass `--plate /absolute/path.jpg` to regenerate selected details. All builds and render scratch are disposable. The runner retains geometry, camera, tint, moving offsets and two independently changing point intensities and locations. It adds radii 0.78 + 0.19 sin(0.19 frame + light index). Direct-only measurements zero ambient and disable return on every route. Godot Fast is the point-source external control, with different material, filtering and synchronization. The reference uses matching spherical Cycles points, constant total power, zero bounces and split seeds. The connected receiver check restores authored ambient.

## Adversarial checks

The first model emitted outward only. The native 240² crop with greatest initial point-to-sphere change at pose zero (1200,720) showed a dark hole where the enlarged lamp enclosed geometry. Against independently traced 512-path Cycles borders at 0 and 1, that implementation with 16 directions missed by 67.86 / 36.76 display RGB RMS in space / signed change. Increasing to 64 left 67.87 / 36.74. The physical models disagreed. Matching the explicit interior rule brought those errors to 10.07 / 8.07 and 10.05 / 7.95. World point scored 31.25 / 15.97, Godot Fast point 34.61 / 18.20. Recheck imported intent before assuming either interior convention. A real luminaire may require housing geometry and measured directional output.

A moving shutter between a finite source and a red sheet restored and then removed the red response through a mirror and a transmitting sheet. Both schedules matched these centre checks. In Town the zero-radius direct image also matched inside and outside a mixed-radius sequence at pose zero. Requesting mapped visibility with a positive radius failed explicitly. With original ambient restored, four receiver directions, donor sky, and four emitter samples, poses 0–7 took 36.90 ms (27.1 FPS) conventionally and 41.03 ms (24.4 FPS) with sharing. Pose zero RGB agreed. This single connected trial includes actual return work. No matching Godot or physical comparison was made for that combined estimator.

Independent 96-node polar quadrature checks normalization at normal view for unit roughness, white diffuse and dielectric Fresnel. For interior (radius, I) of (1,1), (2,1), (2,4) it predicts 162, 88, 162 display codes. For nonpenetrating spheres at distance four with radii one and two and I=10 it predicts 135 in each case. The 64-direction GPU centre pixels matched all five. These checks do not cover grazing incidence or all conventions at an exact source intersection.

## This cycle's direct-light measurements

Apple M5 Pro, macOS 26.4, battery at traversal endpoints. World build `25d01d9ae25cc274`. Native 3840 × 2160, two reversed runs of 64 dynamic states per setting. Full means pool serial update through completion including first draw and gaps. Excludes build, earlier startup, capture, presentation and input latency. The tail column gives the two run p95 values. GPU is unsplit whole command service. Peak sampled Metal allocation and process RSS can overlap. All World rows use ordered traversal. Owner adds the conventional camera depth and identity pass.

| Direct route | ms (FPS) | p95 ms | GPU ms | Metal / RSS MB |
|---|---:|---:|---:|---:|
| Godot Fast point | 3.369 (297) | 3.35 / 4.38 | unavailable | unavailable here |
| Previous World point | 4.912 (204) | 4.95 / 5.02 | 4.62 | 96 / 55 |
| Sphere 4 | 10.945 (91.4) | 11.29 / 11.24 | 10.66 | 96 / 55 |
| Sphere 16 | 39.631 (25.2) | 41.69 / 41.71 | 39.32 | 96 / 55 |
| Shared 16 | 41.469 (24.1) | 43.25 / 43.06 | 41.17 | 96 / 55 |
| Sphere 16 owner | 37.445 (26.7) | 39.26 / 39.35 | 37.13 | 130 / 55 |
| Shared 16 owner | 38.934 (25.7) | 40.95 / 41.70 | 38.62 | 130 / 55 |

There was no previous finite-light route. The older, faster [mapped results](INTEGRATED.md) use different lighting. Godot point runs 1.46× faster than World point and 11.11× faster than the best measured 16-direction sphere. Neither point implementation solves the same optical problem. For matched work the shared test takes 4.6% extra without camera ownership and 4.0% extra with it. This comparison attributes no gain to prior beam preparation.

**Preparation.** Structural compilation embeds one float3 per direction and leaves no per-frame source table to rebuild. Cache-sensitive internal startup through first completion was 121–126 ms for Sphere 16, 128–130 for Shared 16 without owner. A separate forced-wait pass on poses 1–7 spent .060–.077 ms GPU per frame preparing geometry across these settings. There is no map or return pass in the timed direct comparison.

**Operation.** Under those split clocks, camera work including direct shading without owner took 4.38 / 10.90 / 40.36 / 42.85 ms for point, four, sixteen and shared sixteen. With owner, remaining shading after coverage took 39.36 / 40.09 ms at sixteen. These include rasterization and materials. No isolated speed advantage on the emitter operation is established. Do not add split durations to whole times.

Auditing poses 0, 1, 31 and 32 without owner found 9,279,725 whole-source proofs among fragment evaluations. They could skip 138,852,071 of 1,610,791,006 eligible segments (8.62%). Every audited skipped segment was blocked. Instrumentation can affect overdraw. At all four poses the 16-direction stores agreed across proof and owner settings. This verifies sampled outputs only.

## Independent images

Display RGB RMS in space / signed change. Full images use two 12-path Cycles draws. The 240² moving penumbra crop at (960,1200) uses two 256-path draws. It was selected for the greatest 4-versus-64-direction RMS at pose zero among interior nonoverlapping tiles, before scoring against Cycles. This stresses discretization and is unsuitable as a typical error estimate.

| Direct route | 0 → 1 | 31 → 32 | Penumbra 0 → 1 |
|---|---:|---:|---:|
| Godot point | 14.42 / 9.52 | 13.22 / 15.23 | 43.26 / 34.22 |
| Previous World point | 10.74 / 10.87 | 8.62 / 12.11 | 48.26 / 42.22 |
| Sphere 4 | 7.90 / 8.99 | 7.17 / 10.12 | 12.85 / 12.80 |
| Sphere 16 | 6.90 / 8.54 | 6.46 / 9.14 | 6.78 / 8.49 |
| Sphere 64 | 6.73 / 8.34 | 6.42 / 9.08 | 5.89 / 7.74 |
| Half split disagreement | 2.82 / 2.20 | 3.01 / 4.32 | .67 / .94 |

Four directions visibly quantize the moving penumbra. Even at 64, texture filtering, the BRDF and shadow boundaries differ. The worst native 120² smooth-change tile still misses by 45.18 codes at 64 versus 45.33 at 16, 82.45 for World point and 66.84 for Godot. More directions alone will not establish physical agreement. Full reference convergence and blinded motion remain open.

## Decision

Keep conventional cone rays as the finite-source baseline. The collective test is **insufficiently optimized**. Whole occultation by a single triangle covers too little here. Its general economics are **inconclusive**. Next measure support from shared opaque patches across internal seams and partially blocked coherent bundles before paying for extra discovery. Preserve holes, alpha and all first-contact checks. Require matched quadrature and verified onset/exit through movement. Test source size and light count independently, off-axis grazing geometry, connected reflected and indirect images against converged physical references, adaptive direction selection, robust error controls, a matched external area-light renderer and another GPU. Live radius support, general light shapes and independent SDK value remain missing or unverified.
