# World hard rays across the public workloads

**[Calibration update](SPHERE_LIGHTS.md).** Point-light rows stay in their original scope. For links to historical finite-source measurements treat default Cycles positive radii as disks. Reopen sphere-dependent accuracy and cost claims. See [current comparisons](README.md#integrating-positive-contributions).

Use the [current external table](../../benchmarks/aspect-world/third-party/RESULTS.md#current-comparisons) for the common comparison. The [five frozen environments](../benchmark/roster.csv) have zero simultaneous wins. Sponza and Vase also lose on external time. Keep Classroom separate pending full rendering. Games measure host delivery. Packet service and host delivery cannot be pooled. The register reuses comparable clocks across builds and marks the optical differences. No row establishes a matched physical or perceptual frontier.

## What changed

1. **Integrated renderer.** The [coverage pass and clipped ordered scan](RAYS.md) and [static opacity](RAY_GEOMETRY.md) improve some workloads. Give all three to conventional controls too. The current fastest comparable hardware-ray control can be the production path itself. Nearest hardware commitment changes answers and remains a separate diagnostic. O1 maps use different visibility. Keep [isolated and game clocks](RAY_GAMES.md) separate. Investigate expensive shading after primary ownership, especially repeated masked shadow and material calls in Sponza, plus House delivery and dark fixtures.
2. **Existing mathematics.** Retain the original geometry for production visibility. Regrouping already changes binary results. Simplified charts cannot claim exact segment agreement, and equally specialized original traversal removes the apparent timing benefit. Independently reconstruct near-edge decisions. Test an alternate shadow hierarchy only on genuine high-reduction geometry after charging the second tree. Shared interval tables also lose through discovery and query overhead. Pursue a compact certificate only where it removes downstream work such as material access before individual queries enter the shader.
3. **Novel optics.** [Visible receiver return](RAY_PHYSICAL.md), [sphere lighting](FINITE.md) and [additional transmission](GLASS_PATH.md) expose separate fidelity gaps. Preserve these as accuracy controls. Share occlusion across opaque patches while preserving openings and competing contacts. Test whether path contribution bounds can safely omit expensive return or reflection branches through actual exposure and motion. Preserve disjoint-interface assumptions, untraced energy, missed highlight and indirect leakage checks.

No original mechanism yet demonstrates a transferable advantage against the best equivalent control. The gains justify improving World and the comparator together. Adoption, legal novelty, portability, arbitrary motion, live delivery and independent convergence remain [open](../OPEN.md#strategic-tests).

## Grey & White

Apple M5 Pro, macOS 26.4, AC at endpoints. Engine fingerprint prefix `984f2bb2feb3fc26`. This adds an input check to the preceding build. Packet `723a5f7dbb813ec6`, 64 native 3840 × 2160 camera, group, tint and light updates starting at zero. Two opposite orders. Serial completion includes first draw and gaps. Setup, capture and presentation excluded. p95/p99 average the per-run higher interval quantiles. Peak Metal/RSS can overlap.

| Path | Complete ms (FPS) | Run means | p95/p99 ms | GPU ms | Peak MB Metal/RSS |
|---|---:|---:|---:|---:|---:|
| Prior exhaustive | 7.443 (134.4) | 7.318–7.567 | 7.90/30.71 | 7.112 | 130/75 |
| Exhaustive with coverage | 7.561 (132.3) | 7.520–7.602 | 7.69/29.99 | 7.222 | 164/75 |
| Production with coverage and ceiling | 7.367 (135.7) | 7.338–7.396 | 7.42/29.53 | 7.019 | 164/76 |
| Hardware nearest, changed stores | 7.252 (137.9) | 7.236–7.268 | 7.27/29.27 | 6.904 | 164/76 |
| Mapped O1 | 1.908 (524.1) | 1.879–1.937 | 2.12/22.19 | 1.525 | 143/75 |

One cutout prevents static opacity. All 64 stores agreed across the first three rows. The cumulative 1.01× and 1.03× ceiling increment are modest. Run variation and opposing camera effects make blanket promotion claims unsafe. Hardware nearest differed on 63 stores. Production launch through first completion varied from 121 to 218 ms. Separate synchronized stage means in the split script were .061 ms preparation, .108 return, .228 coverage and 6.636 shading. No input latency inference. Reuse [Godot 4.7.2 Fast](../benchmark/BASELINES.md) at 4.496 ms (222.4 FPS), 1.64× faster with mapped shadows, material and reflection differences, different drain and unresolved pose 33 replay. The earlier faster 1.830 ms (546 FPS) mapped variant also changes the problem.

Poses 0–1, independent Blender Cycles, two eight-path draws per pixel combined in linear light. Display RGB spatial / signed change RMS and worst native 120-square change RMS follow. Production and ordered gave 16.01 / 13.02 and 48.61. Hardware nearest rounded the same despite changed stores. Mapped O1 gave 16.18 / 13.38 and 48.61. Godot gave 24.81 / 16.17 and 64.37. The half-split proxy was 7.84 / 7.47. Shared filtering, tangent and path-depth uncertainty remain. These two poses cannot establish convergence or perceptual equivalence, especially between World variants.

Set up the [tools and external paths](../benchmark/README.md), including GODOT. Run on an idle Mac. Scratch is disposable.

```sh
python3 -B world/benchmark/hard.py --rooms first --actions time audit split physical --routes prior native hardware mapped production --rounds 2
```

## Combined verification

The Grey build adds a projection declaration check after the individual studies. World warns on opaque triplanar packet inputs and uses mesh UVs. Hard packet cutouts requesting triplanar coverage stop. Live projection remains separate and its ray parity is unresolved. This changes the source fingerprint. Other clocks retain their original build identities.

* Bare executable, default and explicit hard packet profiles selected static opacity and ceiling in Kitchen. Named packet runs check reported optical settings and zero map submissions. Conflicting profiles, mapped substitutions for hard visibility and incompatible extensions stopped. Analytic shadows, cutout contact, moving slit, receiver shutters, sphere normalization and onward response, multiple interfaces and total internal reflection passed scoped fixtures. The close-plane counterexample remains.
* Rebuilt both [game integrations](RAY_GAMES.md). The replay tool's source digest is `aff97e56d558274d` under its own convention. First Gems indices 2–322 and I Am Good 0–295 matched isolated native state and store hashes at all 617 checkpoints, with zero maps. These are pre-composition comparisons. Existing timing and physical limits still apply.
* The Kitchen launcher completed three moving window iterations with no outstanding callbacks. Both interiors exercised camera, light, group, roughness, return, reset and play at native resolution. Stores changed on edits and reset exactly. Each window drained nine callbacks, with **no valid first presentation timestamp** and eight distinct positive timestamps. Keep presentation and latency unresolved.
* Full combined sweeps, blind motion, challenging game content, independent equivalent ray implementations and transfer to a second GPU remain open.

For the window check point `ASPECT_ENGINE` at a disposable build's World executable. The rest construct their own test executables.

```sh
python3 -B world/benchmark/hard.py --actions check
python3 -B world/benchmark/shadow_geometry.py --actions fixture
python3 -B world/strategy/glass_path.py --actions check
python3 -B world/strategy/surface_bounce.py fixture
python3 -B world/strategy/finite.py audit normalization
python3 -B world/adapters/matched.py marble --modes ray --rounds 0
python3 -B world/adapters/matched.py house --modes ray --rounds 0
world/Launch.command benchmarks/aspect-world/assets/second/scene.json --default --play --count 3
python3 -B world/check_window.py
```
