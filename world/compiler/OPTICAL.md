# Compiling an optical response

[Native comparisons and physical references](OPTICAL_RESULTS.md) · [Geometry compiler](README.md) · [Open checks](../OPEN.md)

This is an opt-in World experiment. It compiles the dependency structure of a material equation into specialized native pipelines and carries a reusable bound with changing indirect light. It does not recover physical transport missing from the original approximation. The separate solid-angle study below asks when a stronger analytic reduction could replace optical integration itself.

## What is shared

The optional [shared contribution budget](../strategy/BOUNDS.md) changes O2 when `--optical-atlas` is present. It tests combined omissions in indirect and direct shading against one final RGB allowance per evaluation. The original span semantics below apply without that switch.

[Host plan](../engine/optical.h), [pipeline selection](../engine/world.mm), [equations](../engine/world.metal). Use ordinary external packets with `--legacy-packet --auto --reflect --normals --glass`.

* **Off** is the unmodified default. Existing camera specialization only decides whether to include secondary rays.
* **O1** (`--optical-effort 1`) is a conventional control. At load, inspect material dependencies. Opaque, unmasked, nonmetal, nontransmitting draws with no normal, packed response or emission map share one of two Metal function-constant programs. A textured draw keeps its colour lookup and gradients. A uniform draw also loses that lookup. Both eliminate constant texture reads, null normal paths and RGB dielectric duplication. This is finite template selection. No generated source per surface or general algebra system is needed.
* **O2** (`--optical-effort 2`) retains O1. After the ordinary visibility test a zero multiplier removes the entire GGX response. Exactly zero normal components erase corresponding directional field reads. With positive `--optical-error T`, a shared field envelope also permits omitting nonzero terms, subject to the final display test below. T is a maximum requested span in continuous display codes, 0 through 255. It applies to this omission relative to O2 at zero. Geometry compilation is independent and off in the optical isolation runs.

Each pose binds tint times base and the clamped fourth power of roughness once per eligible draw, including interactive finish edits. The fragment evaluator shares the view-side test and view Smith root across all lamps. With fixed dielectric F0 = .04, Schlick F and the specular scale are scalar. The colour-dependent expression is the vector light intensity times a linear combination of diffuse colour and white. We keep the original geometric plane secants, cosine rejection, light-space projection, slope bias, depth filtering and highlight evaluation everywhere potentially illuminated. Shadow ownership, thin holes and glints receive no new approximation here. Compiler arithmetic changes can still perturb rounded results.

The dynamic draw copy reaches only the primary fragment function. Vertex processing and hit records retain their original operands. Camera, positions, lights, tint, roughness, return enable and offsets may change independently. The six fields and any bound are rebuilt each lit pose. Packet topology or changes to texture identity, masking, normal, metal or transmission dependencies require a fresh load. Live material mutation is outside this prototype.

Ineligible materials, including reflective, transmissive and curved masked draws, use the original shader. The experimental CLI rejects incompatible whole pipelines (live, alternate transfer, direct-ray and special plane modes). Run them without this switch. Camera rays ending at reflective materials and subsequent reflected or refracted landings continue to evaluate complete fields. Secondary samples have no local final-display budget because the caller can amplify, mix or reuse them. A safe extension would propagate a bound through the complete path throughput and accumulation, including material edits and all other omitted terms.

`optical.json` counts admitted and fallback draws before culling. Build time covers extra law discovery and pipeline creation. Shader library construction, driver caching and compilation already included in whole startup cannot be inferred from it. Retained bytes cover explicit plan storage excluding driver pipeline allocations. Update is cumulative rebinding across poses. Run `--optical-counts` separately. These fragment atomics count actual shader entries including possible overdraw under instrumentation. They can alter early depth scheduling. Reads count logical trilinear fetches on admitted primary samples only. Each field call would read three in O1. Blocked counts count the O2 zero visibility exits after side and cosine tests. Logical omissions need not reduce GPU instructions, bytes or complete time because of predication, divergence, caches and compiler optimization. Do not time the instrumented path for comparison.

## Downstream precision

For a position p and unit normal n, let wᵢ = nᵢ² and Fᵢ(p) be the trilinear RGB field selected by the sign of nᵢ. Existing diffuse return reads Σ wᵢ Fᵢ. Ordinary transfer stores constant one in each alpha. O2 with T > 0 reuses that channel for the same scalar M at each of the six outputs of a grid node. M is the maximum absolute component across all six node RGB vectors. This adds no texture storage. The original escape alpha is reconstructed as the sum of the three weights. It remains one when return is disabled.

Common nonnegative interpolation weights imply |Fᵢ(p)| ≤ M(p) componentwise. This works for signed fields and for directions with different maxima in different cells. Sampling the dominant j gives its exact stored RGB and the shared bound at once. The omitted radiance lies within ±|diffuse| M(p) Σᵢ≠ⱼ wᵢ around the partial result. Include current emission, direct response and ambient escape in that center. Apply the actual monotone display curve to both interval ends in each channel. Only accept the center if every span fits T. Otherwise evaluate all missing nonzero terms and combine in axis order.

In real arithmetic this encloses the **omission** for ordinary terminal colour. Display quantization can round a sub-code discrepancy to one code. Two independently perturbed frames may differ in their change by twice the per-frame bound. The code uses half storage, finite interpolation, compiler reassociation and fast display math. It inflates M by 0.2% and 0.000061 and reserves 0.02 display codes. These are empirical margins, without an end-to-end rounding proof. Use finite, representable radiance. The guard does not certify overflow, different filtering, observer perception, absolute physical fidelity or arbitrary downstream post-processing. Preserve the exact-read fallback and test actual peaks, motion and replay.

[Independent checks](check_optical.py) compare 8,192 signed cases with direct eight-corner interpolation, including near-axis normals, saturation and dark thresholds. The isolated Metal test changes the camera, light, moving ring and tint then reverses. It checks mixed compiled and fallback paths, active omission, a one-code arithmetic allowance against ordinary evaluation and a four-code cap against full O2. These checks passed on M5 Pro. Use the [external clocks](OPTICAL_RESULTS.md) for historical cost and [ordered checks](ORDERED.md) for the updated replay evidence.

[Normal support census](normal_support.py) explains the evaluation granularity. Interval bounds on interpolated unperturbed normals and receiver boxes excluded zero whole admitted draws by opposing view and lamp sides in 6,912 Grey and 27,904 Kitchen pose-light-draw combinations. Whole-draw zero components would erase just 812 of 392,211 Grey and 212 of 2,878,077 Kitchen triangle-axis pairs. Individual triangle supports instead remove 28,629 and 219,396. These are geometry counts without projected weighting. The shader tests the actual interpolated component and visibility on demand. Finer precompiled partitions would have to repay their routing and storage cost.

## A reusable integral on actual imported geometry

[Independent CPU screen](solid_angle.py). A point source with radiant intensity I deposits I dΩ on its first opaque landing. For a two-sided triangle with constant diffuse response ρ, unobstructed donation in World's convention integrates to I ρ |Ω| / π. The change of variables absorbs cosine and inverse square. Spatially varying emission, opacity or material response requires further integration.

For normalized directions a,b,c from the lamp to its corners use the [van Oosterom–Strackee solid angle](https://pubmed.ncbi.nlm.nih.gov/6832789/), extended with oriented sign,

```
Ω(a,b,c) = 2 atan2(a · (b × c), 1 + a · b + b · c + c · a).
```

Require all directions in one open hemisphere about a common axis h. The experiment chooses a coordinate axis separating the light from the translated draw bounds. Otherwise exclude the draw from the estimate. Inside that hemisphere replace each oriented triangle by its three signed edge fans Ω(h,a,b), Ω(h,b,c), Ω(h,c,a). This identity has no winding ambiguity there. Multiply all three by the sign of the original triangle determinant to recover its absolute contribution. Shared edge fans with opposite coefficients cancel exactly. Nonzero multiplicities stay explicit. This works even across folds for the sum **counting overlap**, which is useful as a screening quantity only.

At import weld positions and compile incidence, plane equations and signed boundaries of blocks of 64 similar planes. At a moved light q, the sign of n · (p₀ − q) determines radial orientation. Work in translated local coordinates. A box of plane coefficients gives an interval for all signs in a block. Uniform signs admit its compiled boundary. Mixed signs require individual votes. Accumulate integer edge multiplicities and evaluate surviving angles. Rebind I, material and tint after angle accumulation. Rebuild incidence on geometry changes outside that support. The implementation uses double arithmetic with a near-zero block guard, without a certified robust predicate. Compressed angle counts exclude coefficient votes, array scans and unresolved draws.

The two lights at poses 0, 1, 31 and 32 give eight evaluations per imported interior. Four-dimensional Morton ordering clusters the plane coefficients without modifying geometry. Earlier lexicographic ordering left 97–101 thousand Grey and 559–603 thousand Kitchen faces unresolved per lamp. With clustering the following operation counts result.

| Imported room | All faces | Constant, active diffuse | Also in admitted hemisphere | Mixed block faces | Angular terms |
|---|---:|---:|---:|---:|---:|
| Grey & White | 143,163 | 118,732 | 118,516 | 62,738–66,826 | 10,836–11,137 |
| Kitchen | 1,443,509 | 833,989 | 833,433 | 165,279–195,371 | 36,293–36,650 |

Cancellation agreed with the face sum per admitted draw within 4.5e−15 sr. Independent tensor Gaussian quadrature integrates cosine divided by squared distance over barycentric area. On up to three largest nontrivial faces per draw for the first pose and lamp (138 Grey and 513 Kitchen), maximum disagreement dropped from .00307 sr at order 16 to 1.49e−11 sr at order 64. This is a numerical check, not a visibility test.

One illustrative M5 Pro NumPy run took 196 / 1,569 ms for the two plans, retaining 20.66 / 143.71 MB of arrays, excluding temporary storage. The boundary calculation averaged 5.16 / 20.07 ms per lamp versus 6.13 / 40.54 for direct triangle angle sums over the same admitted domains. These are single CPU diagnostics, including block admission for the candidate, excluding common inputs, final response binding and validation. Direct uses the same welded input without charging its preparation. The implied gross break-even is roughly 202 / 77 lamp evaluations. There is no corresponding Godot integral or equivalent image from this operation. No frame speed claim follows. See [actual World, previous and external rendering costs](OPTICAL_RESULTS.md).

**Why it stays offline.** Admitted Kitchen faces sum to 13.82–17.49 sr. At least 1.25–4.93 sr per evaluation exceeds the whole sphere when counted with multiplicity. Grey totals below 4π do not prove visibility either. Even an exact first-hit integral would lose position and direction needed by the next receiving material. World's current estimator uses 96 first-hit directions per lamp and retains individual landings. The integral could replace repeated dense integrations only after restricting to proven common visibility and a compatible downstream weight, or carrying spatial moments with adequate residual bounds. Camera and reflection need individually located support. Test a hierarchy that shares visibility and receiver weights before considering GPU adoption. Charge discovery, boundary splitting, mixed blocks and fallback together.

## Repeat

Use [ordered visibility](ORDERED.md) on every arm of omission tests. Keep ordinary O1 for speed comparisons and identify traversal separately. The legacy sequence sweep is diagnostic.

With NumPy, Pillow and a fresh World executable plus its sibling shaders, run from the checkout root.

```sh
python3 -B world/benchmark/ordered.py check
python3 -B world/compiler/check_optical.py --world world/engine/world
python3 -B world/compiler/normal_support.py benchmarks/aspect-world/assets/{first,second}
python3 -B world/compiler/solid_angle.py benchmarks/aspect-world/assets/{first,second}
```
