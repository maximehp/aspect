# Finite material activation on two diffuse walls

A finite patch can be activated in one operation on a screened spherical wall and on an axially invariant cylindrical wall. A previously solved region passes two real boundary values. Its transfer is a function of both boundary values and of four independently specifiable source coefficients. Joining regions multiplies affine maps in physical order. One scalar determinant fixes the global boundary condition. The material may vary independently across the two halves of the sphere, so the local transfer matrices generally do not commute. This is an extension of Aspect’s screened-sphere and R11 constructions to reusable finite edits with polynomial generators. Semiseparable integral equations have a wider established theory. [Earlier spherical reduction](../../TRANSPORT.md#a-spherical-cavity-divided-by-black-screens) · [R11 cylinder](../../TRANSPORT.md#r11-localizing-ordinary-diffuse-transport-on-a-curved-wall) · [Gesztesy and Makarov](https://arxiv.org/abs/math/0312267)

## Physical reductions

On the unit sphere, an ordinary diffuse chord has density \(1/(4\pi)\) per unit area. Put a black radial half-disk on one meridian, extending from the polar axis to the wall. An open chord is clear if its angular endpoints differ by less than a half-turn in the unwrapped interval. Use \(x=\theta/\pi\) on the first half and \(x=(\theta-\pi)/\pi\) on the second. The area element is \(d\theta\,dz\). Incident light \(H_i(x)\) is independent of height. Its outgoing value is \(E_i(x,z)+\rho_i(x,z)H_i(x)\). Write \(f_i,r_i\) for the height averages. The two physical integrals and their boundary equations give

\[
 H'_1=(f_2+r_2H_2)/2,\qquad H'_2=-(f_1+r_1H_1)/2,\qquad
 (H_1(1),H_2(1))=(H_2(0),H_2(0)-H_1(0)).
\]

For example the first incident field is one half the sum of the entire first-half outgoing integral and the second-half outgoing integral from zero to \(x\). The second sees all of the second half and the first half above \(x\). Restoring the two endpoint equations after differentiation recovers these integrals exactly. Visible arcs with a moving endpoint include a Volterra integration operator with infinitely many independent outputs. The noncommuting material coupling therefore acts on a physical, infinite-rank optical law. The wall has regular one-sided traces at the blade. The numerical fixtures below use regular positions. [Sparrow and Jonsson, equation 1](https://ntrs.nasa.gov/api/citations/19620000619/downloads/19620000619.pdf)

On the clear circular cylinder with transverse coordinate \(x=\theta/(2\pi)\), use axially invariant matte material and source. A finite cylinder with reflecting end disks gives the same transverse law away from axial trapped rays, with zero initial radiance specified for the purely axial rays. Axial integration gives the angular chord kernel \(|\sin((\theta-\phi)/2)|/4\). Its periodic derivative jump at zero gives \((\partial_\theta^2+1/4)H=L/4\), with \(L=f+rH\). For \(V=H'/\pi\), the state satisfies

\[
 H'=\pi V,\qquad V'=\pi[(r-1)H+f],\qquad (H,V)(1)=(H,V)(0).
\]

The Fourier multipliers of the one-leg angular law are \(1/(1-4n^2)\) for all integer \(n\). Spatially varying material couples these modes. Both reductions use the original diffuse laws and passive material uniqueness. Geometry supplies different boundary equations. The research fixture instantiates the two derived geometries explicitly. Automatic recognition in arbitrary scene descriptions is unverified. [Moon, *On Interreflections*](https://opg.optica.org/josa/abstract.cfm?uri=josa-30-5-195)

## Reusable operation

On one material interval, augment the two unknowns with four constant source coefficients giving an independent affine drive on each half. The cylinder uses the first two. In the local coordinate \(u=(x-a)/(b-a)\), write the polynomial generator as \(B(u)=\sum_{k=0}^d B_ku^k\), including the interval Jacobian. The exact transfer coefficients are

\[
 T_0=I,\qquad (n+1)T_{n+1}=\sum_{k=0}^{\min(d,n)} B_kT_{n-k}.
\]

This recurrence uses ordinary matrix products and never integrates optical transfer. The solution is entire. On the complex radius-two disk, integrating the differential inequality on each radial line gives \(\|T\|\le M=\exp(2\sum_k 2^k\|B_k\|)\) in a submultiplicative norm with identity norm one. On the physical interval the tail after degree \(N\) is bounded by \(M2^{-N}\) by Cauchy's bound. The verified implementation uses the sum of absolute entries as an upper bound on the induced infinity norm of each generator coefficient. The coefficients and the degree bound belong to the exact transfer instruction. No chosen degree belongs to the saved record.

Binding a source sets the last four coordinates. A node then maps its two boundary data to \(M s+v\). A parent composes these maps in physical order. For the boundary condition \(s(1)=Q s(0)\), two explicit quotients with denominator \(\det(Q-M_{\rm root})\) provide \(s(0)\). Uniqueness proves the denominator is nonzero. The Arb evaluator checks that its enclosure excludes zero. Refining arithmetic may reevaluate stored scalar expressions. It does not change the component equations or reconstruct reflection paths. A new distributed drive crossing \(k\) existing leaves has to be bound in those \(k\) leaves. A newly chosen material seam may split a leaf. A patch returning light to old regions changes the two boundary constants, so all old fields read the new constants from their original response.

In a balanced tree of \(m\) leaves, the ideal exact expression has \(O(m)\) records at bounded polynomial degree. Changing one existing leaf updates one transfer and \(O(\log m)\) products. An edit covering \(k\) leaves costs \(O(k+\log m)\) node updates in a balanced tree. The fixture's tree starts balanced. It adds the new split without a rotation. For repeated adversarial insertions the fixture cost is proportional to actual tree height. With matrix size \(s\) and \(N\) grades, one leaf costs \(O((d+1)Ns^3)\) scalar operations and \(O(Ns^2)\) cached coefficients. A regular point costs a descent and evaluation of one local series; old factors can be reused at matching precision. A determinant near zero demands additional precision. No uniform bit complexity is claimed. A shared immutable rule and an independently refinable numerical cache are different parts of this construction.

## Freeze, split and observe

Eight leaves are frozen before the source and coating are selected. A change on \([5/8,3/4]\) replaces its affine emission coefficients and reuses all eight material transfers. The wall is then activated on \([1/4,3/8]\). The sphere adds reflectance \(.72\) below the latitude \(z=-1+2(1+x^2)/3\), with zero at the boundary by the fixture's coating convention. Its exact height-average increment is \(.24(1+x^2)\). The opposite half has independent reflectance \(.26+.14x\). The cylinder gains \(.48+.10x^2\) across its full height. One full activation preserves seven old leaf laws. A separate pair of constructions introduces an artificial seam at \(5/16\), activates one half and then the other in each order. Transfer uniqueness gives \(T(b,a)=T(b,c)T(c,a)\). The numerical work checks the consequence at six receiver positions, including the reillumination of the old wall. The two orderings activate materials in different sequences, while each map product always follows physical spatial order.

| Measurement | Screened sphere | Clear cylinder |
| --- | ---: | ---: |
| Serialized original / joined component, bytes | 1,311 / 1,336 | 1,303 / 1,315 |
| Settled outgoing field at \(x=.053\) | .62296570846234787379 | .70638350242176687465 |
| At that point, both reflective minus left alone minus right alone plus both black | .000014026981384395023916 | .00026923285994069609764 |
| Largest split discrepancy, six binary64 values | 0 | \(2.23\,10^{-16}\) or less |
| Largest residual in independently integrated chord equation | \(2.23\,10^{-16}\) or less | \(3.34\,10^{-16}\) or less |
| Binary64 leaf cache payload, bytes | 44,544 | 46,272 |

Arb replay reads decimal rationals, polynomial band geometry and the physical-order product tree directly from the byte-identical serialization of all six cases at 60 and 90 bits. Fresh arithmetic enclosures overlap across precisions and across split orders. At 90 bits the radius of each mixed difference is below \(5.7\,10^{-29}\). The positive signal is light requiring both halves, since changing the coating preserves visibility and every path weight is nonnegative. Point readout and the sign of this difference are certified. The regional and original-kernel checks use independent numerical integration. No file contains a spatial coefficient cutoff. The immutable Python evaluator and boundary-rule version are also dependencies of these small data records.

At \(x=.279\), the joined spherical wall gives .8986384200629065 below the patch edge and .6006900000000000 above it. The full-height first-half integral across \([.21,.52]\), normalized by the height range and in the \(dx\) measure, is \(2[H_2(.21)-H_2(.52)]=.22115889509899667\). On the cylinder, a horizontal orthographic camera starts on the vertical plane through the axis and looks toward the arc centered at \(x=.30\). Its normalized image coordinate is \(y=\sin(2\pi(x-.30))\). Take \(.24<x<.36\), with vertical image height .4 wholly inside the mirror ends. Integrate the prepared field times \(2\pi\cos(2\pi(x-.30))\) on every intersected arc by multiplying its coefficients by the elementary cosine series and integrating each monomial at the actual endpoints. The projected value .28774454063448995 agrees with independent integration in image coordinates within \(10^{-13}\). The cosine is entire, so the same Cauchy bound with the product bound gives convergence; the implementation checks this projection in binary64. These are scoped region operations. General pinhole projection and material changes that violate the geometry reductions remain unverified.

In one run the binary64 acceleration cache took 3.15 and 2.80 ms to build, one patch and its boundary constants took .39 and .38 ms, and the six single-position queries averaged 66 and 61 µs for sphere and cylinder. These times omit parsing, Arb verification and the camera check. The table gives array payload rather than peak process memory. The benchmark is a control with eight material intervals and cannot establish native-room performance. Reproduce the records, hashes, precision checks and timing with the following command. [Fixture](feedback-activation.py)

```sh
uv run --with numpy --with scipy --with python-flint python research/lighting/feedback-activation.py
```

## Consequence for the 4 cm artwork

For the ordinary finite wall and paper there is no established reduction to these two boundary values. The coplanar postselected rectangle has a dressed return between every pair of positive-area subpatches. In particular, for separated left and right halves the earlier native proof gives an injective infinite-rank cross-response even after the old cavity has settled. Passing two scalar values across that particular split cannot reconstruct the independently driven right-to-left response. The old whole/split numerical control already detected a positive mixed contribution under the actual lamp. A qualifying finite update there still needs an evaluable spatial function of both sides of the cut and its action on a later drive. The present construction demonstrates the finite update and its cost where a physical finite-dimensional boundary state exists; its existence in some other form for the artwork remains open. [Native whole/split proof and measurements](../../TRANSPORT.md#finite-patch-update-with-an-artificial-seam)
