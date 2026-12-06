# Integrated angular contributions

Experimental single-header operations in [radiance.h](include/aspect/radiance.h). See the [Cycles host study](../world/strategy/CYCLES_POSITIVE.md) for the tested specialization and limitations. These functions consume a supplied domain and coefficients. The caller owns discovery, units, validity, finite precision, memory, scheduling, visibility and delivery.

Let ω be unit direction and z the unit cap axis. Supply finite t = sin²(α) in [0,1], for half-angle α up to π/2 radians. A spherical emitter of radius r at distance d > r has t = r²/d². All moments use dω/π. Multiply radiance integrals by π when the host response does not include the reciprocal. No layout crosses a binary boundary. Include the source after supplying native float3 arithmetic, dot and sqrt.

The moments need only four floats. Write h = 1−cos(α) using the stable quotient in the header. Integrating azimuth first gives area 2h, first moment tz and second moment T I + (Z−T)zzᵀ, where T=h²(1−h/3), Z=2h−2T. The last tensor integrates a product of two linear directional factors, for example a receiver cosine times a linear incident radiance. Three-component coefficients can encode RGB or independent basis amplitudes. Rebind them without rebuilding angular support. Apply positive or negative coefficients to disjoint contributions. Subtract overlapping support only once.

For a complete unobstructed cap above the receiving horizon and a Lambertian surface, radiance times albedo times t dot(n,z) is exact. A horizon cut, varying emission, visibility, roughness or host MIS can break this specialization. Signed moments are still useful as a predictor. Never silently clip just the center and treat that as the actual integral across a discontinuity.

Keep a host estimator Y including all failure paths and zeros. Given a finite prediction B and 0 < p ≤ 1, draw I with conditional probability p given B, Y and prior state. Supply gain I/p. Write (1−gain)B even if the subsequent path fails. On survival also add gain times Y. The conditional mean is Y and extra conditional variance is (1/p−1)(Y−B)² per channel. This gate **cannot reduce fixed-count variance** by itself. It can buy time and concentrate exact work. Nonlinear output, clipping, adaptive stopping, correlated random bits or finite precision need independent checks. Use ordinary evaluation on invalid inputs.

## Precision checks and portability

Run from `sdk`. Clang with vector extensions, C++17 and enabled assertions are required for the host test. Add the Apple OpenCL flags only on a compatible machine.

```sh
(
  d=$(mktemp -d)
  trap 'rm -r "$d"' EXIT
  clang++ -std=c++17 -O2 -Iinclude tests/radiance.cpp -o "$d/check"
  "$d/check"
  clang++ -std=c++17 -O2 -Iinclude -DOPENCL_TEST tests/radiance.cpp -framework OpenCL -o "$d/gpu"
  "$d/gpu"
)
python3 -B tests/contact_codegen.py --radiance
```

The [test](tests/radiance.cpp) compares against independent double midpoint angular integration through a hemisphere, including signed dot products, a zero cap, narrow support and both correction signs. All 112 cases passed on C++ and OpenCL 1.2 on the same Apple M5 Pro. The earlier contact checks also passed after factoring out the shared test launcher. The Cycles Metal path consumes the linear cosine specialization. The quadratic tensor has no paid adoption claim.

Following [the same offline recipe](CONTACT.md#portability-evidence), Clang and llvmlite 0.46.0 emitted NVIDIA sm_80 PTX and AMD gfx1100 assembly plus a 4,000-byte relocatable object for the small angular fixture. AMD reported zero private bytes, next free VGPR 11 and SGPR 34. These describe the fixture in isolation. There is no actual AMD or NVIDIA execution or projection of host ray cost. Test real vendor kernels, queue and resource behavior, branch handling and numerical tolerance on a second device.

## One physical boundary

[lens.h](include/aspect/lens.h) integrates a complete cap cut by one hemisphere. This is the exact ideal projected silhouette when one straight blocker edge crosses the cap, all other sides contain the whole cap and the supporting plane separates the launch from every emitter point. A learned or approximate edge defines a predictor only. The caller supplies the unit axis z, squared sine t and unit inward **surviving** hemisphere normal n, all in a single frame. Multiply the returned vector by an affine directional response through a dot product. Include the area term for a constant response using `aspect_cap(t).area * aspect_lens_fraction(t,dot(z,n))` when t is positive. Zero-area probability is undefined.

For a transverse cut set g=n·z, a=√(t−g²), c=√(1−t), β=atan2(a,−gc), γ=atan2(a,c). Integrating ω over solid angle is half the oriented boundary integral of ω×dω. The cap arc subtends 2β around z. Its normalized contribution is

```
[t β z − c a (n−g z)/(1−g²)] / π .
```

The returning great-circle arc contributes γ n / π. Collecting coefficients gives a symmetric form using a single circular-segment primitive,

```
F(x) = x − sin(x) cos(x)
M = [t F(β) z + F(γ) n] / π .
```

A series near zero preserves grazing slivers. Opposite cuts add to tz. This permits direct survivor evaluation or subtracting a blocked moment from the total, with no partition or tessellation. Never add overlapping blocker losses independently.

The same two arcs give solid angle by Gauss–Bonnet. Each corner has exterior turn acos(g/√t). Integrated geodesic curvature is 2cβ. The retained fraction is therefore [atan2(a,−g)−cβ] / [π(1−c)]. The code differences the angles by a single atan2 and uses a rationalized cap height. This quantity controls an importance proposal in the Cycles study. A wrong proposal normalization can bias final radiance. Use the true sampler density, ordinary fallback or a validated precision path when necessary.

Call `aspect_lens(t,z,n)` for moments. The default expects atan2, sqrt, fabs and dot. Defining `ASPECT_LENS_POLYNOMIAL` replaces atan2 with a folded odd series. In real arithmetic its angle truncation is bounded by tan(π/8)^17/17 on the reduced interval. This does not bound downstream floating error, classification, relative error near darkness or the learned optical model. The shortened small-angle segment series is also an approximation. Test near-degenerate inputs on the target. The pure functions allocate no buffers or persistent state. All transforms, bounds, support validation, coefficients, fallback and synchronization belong to the caller.

Check `tests/lens.cpp` as above, with and without `-DASPECT_LENS_POLYNOMIAL`. It compares both moment components, complementary closure and retained fractions against an independent polar quadrature including tangencies, coincident hemispheres, zero measure and narrow slivers. Use `--lens` for the library-free polynomial code-generation test. The normalized fraction has no acceptance claim at zero area.

On Apple M5 Pro, Clang CPU and OpenCL 1.2 GPU each passed the same 648 cases for both angle variants. Across all four tests the largest component error divided by t was 1.84×10⁻⁷, maximum complementary closure error on that scale 1.92×10⁻⁷ and maximum absolute retained-fraction error 1.24×10⁻⁷. These are sampled errors. The lens code-generation check (LLVM 20.1.8, polynomial) emitted SM80 PTX and a 9,376-byte gfx1100 object, with AMD metadata reporting 18 vector and 34 scalar registers and no private segment. This describes the exact test kernel including complementary and fraction outputs. Neither target was run. The available second API executes on the **same** Apple GPU. Device accuracy, throughput, occupancy, compiler variation and an independent hardware advantage remain unverified. See the [actual host comparisons](../world/strategy/CYCLES_POSITIVE.md) for priced Metal consumption.

For a second GPU, build each of `tests/contact.cpp`, `tests/radiance.cpp` and `tests/lens.cpp` with Clang vector support, `-std=c++17 -O2 -Iinclude -DOPENCL_TEST`, and the system OpenCL 1.2 headers and loader. On a standard Khronos install use `-lOpenCL` after the source instead of Apple's framework switch. Also repeat lens with `-DASPECT_LENS_POLYNOMIAL`. Run from `sdk`. The shared test launcher explicitly enumerates platforms and GPUs. Set `ASPECT_OPENCL_DEVICE` to a case-sensitive device name substring to select the first matching GPU. Check the printed device, API and driver. No CPU fallback qualifies. Report numerical failures before timing a host workload. The standard non-Apple include and loader path needs a real machine check.

The explicit-device launcher passed all three fixtures and both lens variants on the M5 Pro. A nonexistent device substring failed as required. Enumeration alone does not verify another implementation.
