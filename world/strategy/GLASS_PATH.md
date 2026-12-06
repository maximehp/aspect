# Follow transmission beyond the first pane

The [Vase control](RAYS.md) traces an entrance and a possible exit. If its next hit is another wall of clear glass, it evaluates local radiance there. In the test asset that wall has zero diffuse response. Its remaining transmission, including the bright background, disappears. An opaque approximation in Godot has a different failure. This experiment tests whether following the transmitted path through the far wall accounts for the observed dark glass.

Use `--hard-rays --glass-interfaces 8` for the optional [World branch](../engine/world.metal). The integer cap is 1–16. This study used ordered flat triangle packets. The [paired transfer comparison](COLLECTIVE_GLASS.md) adds an explicit native closest diagnostic with weaker ownership, continuous exit maps and terminal cones. The default ceiling and exhaustive `--ordered-landings` use the same estimator. There is no new scene preparation or acceleration structure. A conditional landing payload exposes geometric orientation, tint and dielectric weight. Existing World depth, cutout tests, ordered secondary contact, direct lamp visibility and biases remain. No scene identities or convexity shortcuts select a path.

## Transport contract

Start in air. At the first camera transmission follow the primary mirror as before, using a single secondary shading evaluation. Carry the transmitted branch across disjoint, oriented, air-separated smooth dielectric walls. At each event orient by geometric side, refract using the shading normal and use the face normal if the proposed direction is on the wrong side. At the primary sample orient the projected plane using the interpolated authored normal. Later contacts use triangle winding.

Let e be incident IOR divided by outgoing IOR along this camera path and F the mean of squared perpendicular and parallel Fresnel amplitudes. Propagate radiance weight by the current transmitting dielectric fraction times base colour times (1−F)e². This applies tint once per crossing as a surface convention. The radiance conversion cancels on returning to air. A total internal reflection instead continues in the same medium without transmission tint. Add local emission, direct and diffuse response at later landings using the incoming path weight. Only a miss in air admits the environment.

This is partial transport. Later reflected forks are dropped except at total internal reflection. Event exhaustion drops unfinished branches. Unsupported nesting and inconsistent index or face sequences can terminate or misidentify a path. Closed oriented walls and an outside camera are assumptions. The primary mirror and secondary light and donor queries retain their original approximate behavior. Glass still blocks direct shadows. There is no rough transmission, dispersion, thickness-dependent extinction, polarization, general energy guarantee, transmitted caustic or compensation for a bias stepping past a thin surface. This convention cannot verify physical attenuation for arbitrary tinted volumes. The test asset has white unit transmission and authored zero roughness. The packet omits the optional volume thickness texture.

## Reproduction

Use the [World prerequisites](../benchmark/README.md), same public Vase input, authorship and rights described in [the primary comparison](RAYS.md). From the checkout root run

```sh
python3 -B world/strategy/glass_path.py --plate /tmp/world-glass-path.jpg
```

Omit the plate for automatic disposal of all images. Add `--godot` only to refresh external timings when the prior control no longer applies. The fixture checks an air-separated plate pair at normal incidence and an internally reflecting prism path. Their central rays reach a known emitter after four events or three respectively. The expected display uses two or four transmissions at 96% power and exact cancellation of medium conversion. The internal face has 60° incidence, above the critical angle for an index of 1.5. Finite patches exercise these selected paths only.

Both ordered policies reproduced the expected central RGB, 117/168/168 and 147/172/172. A two-event cap returned black in both controls. These finite paths isolate tint, transmission, refraction and total internal reflection under normal entrance and exit. They do not test all inclinations or exact silhouette ownership.

## This cycle on Glass Vase with Flowers

Native 3840 × 2160, M5 Pro, macOS 26.4. AC at timing endpoints. Same [adapted public packet](RAYS.md) `62d3c082a3618f18`, engine `6be592be1611946a`. Three alternating processes per route, each 64 changing poses. Whole includes first update, draw and serial waits. Exclude preparation before first update, capture and presentation. Tails below are maxima of three individual run quantiles, rounded upward by rank. GPU camera is a separate nine-pose forced-wait diagnostic after a separate 0.09 ms owner coverage pass. The preparation column measures the corresponding acceleration update. No map was rendered.

| Route | Whole ms (FPS) | Run range ms | p95 / p99 ms | GPU prep / camera ms |
|---|---:|---:|---:|---:|
| Prior hard default | 4.136 (242) | 4.057–4.223 | 4.75 / 28.37 | .059 / 3.32 |
| Two events | 5.259 (190) | 5.126–5.392 | 6.25 / 35.35 | .058 / 4.37 |
| Four | 6.591 (152) | 6.539–6.632 | 7.79 / 31.96 | .062 / 5.58 |
| Eight | 7.737 (129) | 7.680–7.777 | 9.42 / 40.54 | .176 / 7.57 |
| Eight, exhaustive ordering | 8.483 (118) | 8.241–8.874 | 10.12 / 41.72 | .064 / 7.34 |
| Godot Forward+ Fast | 2.770 (361) | 2.634–2.857 | 4.16 / 16.67 | unavailable |

First completion for eight events ranged from 113 to 1,084 ms including loading and compiler effects. Sampled World Metal allocations and peak RSS were about 131 / 56 MB across settings, potentially overlapping. Godot 4.7.2 player `c4bdda1379a904f7` used approximately 294 / 307 MB, with different host, drain and lighting. It ran 2.79× faster than eight events but showed an opaque vessel. Godot clocks were refreshed separately because the [earlier comparison](RAYS.md) used battery (Godot 2.513 ms / 398 FPS, default ceiling 3.985 / 251, mapped O1 with different optics 1.890 / 529). Do not combine these differently powered runs.

**At matched work**, the ordinary ceiling shortened whole time by 8.8% against exhaustive ordering at eight events, with identical hashes on all 64 BGRA stores. The split camera alone reversed the ranking and has no repeat distribution. No isolated transmission kernel gain was demonstrated. Both use conventional GPU rays, with the same direct visibility contract and the same approximate indirect field. No structural preparation gain. Relative to the default estimator eight events cost 87% more. Accurate branching beyond the transmitted path would cost more again.

## Where the extra work matters

Blender 4.5.2 Cycles, two independent eight-path draws averaged in linear light. Lower paired spatial / signed change display RGB RMS is better. Local values are the worst native 120 × 120 change tile. Split is half the disagreement between reference draws in display space.

| Route | 0 → 1 | Local | 31 → 32 | Local |
|---|---:|---:|---:|---:|
| Godot Fast | 32.33 / 8.89 | 44.61 | missing | missing |
| Mapped O1 | 22.74 / 11.20 | 57.48 | 24.19 / 19.94 | 127.50 |
| Prior hard default | 22.74 / 11.20 | 57.48 | 24.20 / 19.93 | 127.49 |
| New weights, two events | 23.02 / 9.38 | 55.98 | 23.95 / 16.62 | 80.70 |
| Four | 10.03 / 5.73 | 40.66 | 9.50 / 8.78 | 59.18 |
| Eight | 6.16 / 4.86 | 32.19 | 6.05 / 6.03 | 32.82 |
| Split | 2.01 / 1.83 | 9.44 | 1.89 / 2.43 | 13.27 |

The central 480 × 360 detail at 0 → 1 improves from 73.50 / 37.50 in prior hard to 17.84 / 10.42 with four or eight events (Godot 128.80 / 29.93, split 7.46 / 6.40). Holding weights fixed, changing the two-event cap to four explains most of the restored transmission. Eight helps elsewhere. The wall remains too dark near the silhouette and direct glints, the base and reflected detail still differ. Neither convergence nor perceptual equivalence follows.

The runs used the listed stages separately. After the first capture launch lacked GODOT, the external and physical stages ran again with the pinned binary, including a finite-vertex check after NumPy transform warnings. Engine and packet digests agreed. Export GODOT as described by the prerequisites. A fresh uninterrupted packaged replay is outstanding.

**Keep optional.** A universal claim that two interfaces suffice is mathematically inadequate. General component economics are inconclusive. This is a conventional fidelity control with no demonstrated original advantage. Compare adaptive continuation bounded by remaining contribution against equally accurate ordinary paths. Test reflected splits, thin walls, nested media, grazing contacts, donor and lamp transport, live assets, more independent scenes and hardware, energy closure, high-sample references and blind motion before promotion.
