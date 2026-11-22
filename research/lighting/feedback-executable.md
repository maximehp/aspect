# Can precision refinement reuse an old cavity factor?

Yes at every finite stage of a nested construction. There is an explicit limiting program for regular points and rectangular observables on the tested passive clear parallel plates. Increasing precision still introduces new internal optical interactions. On the native 4 cm attachment, four independently selected port modes already expose the difference between a reusable finite factor and the response of the continuum.

## The program

Normalize the outgoing field on each face by the square root of its reflectance, writing the physical equation as \(Lu=b,\ L=I-T\). The clear parallel transfer has density \(K_h(d)=h^2/[\pi(h^2+|d|^2)^2]\), multiplied by the square roots of the two reflectances. Opposite-side footprints on the same plane are disjoint up to edges. Consequently \(T=T^*\), \(\|T\|_2\le g<1\) by zero extension and the unit mass of the planar kernel. We can take \(g=\sqrt{\max\rho_0\max\rho_1}\). This also bounds the supremum operator norm. Let \(P_n\) be the orthogonal projection onto rectangular cell constants at dyadic resolution \(2^n\) on each axis of each face. Use an orthonormal Haar basis to store the nested spaces. These functions describe arithmetic stages of the limiting program.

For the compressed \(L_n=P_n L|_{P_n}\), form a triangular factor. Every new matrix entry is an evaluated physical area integral. In the fourfold endpoint difference use
\[
F(x,y)=\frac{y\sqrt{h^2+x^2}\arctan(y/\sqrt{h^2+x^2})+
 x\sqrt{h^2+y^2}\arctan(x/\sqrt{h^2+y^2})-
 (h^2/2)\log(h^2+x^2+y^2)}{2\pi}.
\]
Direct differentiation gives \(F_{xxyy}=K_h\). Each Haar axis contributes at most three endpoints. This same formula works for the off-center patch on the paper plane and for a disconnected set of rear faces. Only the native test fixture uses scene IDs to read out its two selected faces. The arithmetic depends on footprint, side, distance and gain. Closed-form heat-transfer work also gives parallel-rectangle view factors. [Parallel rectangle view factors](https://doi.org/10.1080/01457639808939915)

With an existing lower triangular factor \(C\), new cross column \(B\) and diagonal block \(E\), solve \(CV=B\). The new lower factor has top row blocks \((C,0)\) and bottom row blocks \((V^*,\operatorname{chol}(E-V^*V))\). Positivity of \(L\) guarantees all pivots in exact arithmetic. The previous triangular entries are retained verbatim. This applies both to another resolution on old faces and to independently supplied external modes. A new drive only changes the right-hand side. For an external link \(A\) the finite port response is \(D_n=A^*P_n L_n^{-1}P_n A\). Evaluate it by triangular substitutions and a matrix product. The joined port closes by Cholesky factorization of \(I-D_n\). Old hidden coefficients follow from the same factor by back substitution. This algorithm specifies every finite operation on the relevant rectangles.

**Certified meaning of the limit.** For a unit external coefficient \(v\) set \(b=Av\), \(u=L^{-1}b\), and \(u_n\) the lifted Galerkin solution. The inverse here characterizes the proof. Construction uses the preceding finite operations. For the corresponding fully resolved port operator \(D\),
\[
  0\le\langle v,(D-D_n)v\rangle=\|u-u_n\|_L^2
  =\min_{z\in P_n}\|u-z\|_L^2
  \le(1+g)\|(I-P_n)u\|_2^2 .
\]
In particular the dressed matrices increase in positive-semidefinite order on any fixed external space. For piecewise \(H^1\) old drives whose jumps follow cell boundaries, a bound using only input and geometry is
\[
 \|(I-P_n)u\|_2\le\frac{d_n}{\pi}
  \left(\|\nabla b\|_2+\frac{\sqrt 2\,g}{h(1-g)}\|b\|_2\right),
\]
where \(d_n\) is the largest cell edge, and derivatives are taken on the smooth source pieces. The rectangle Poincaré inequality follows by cosine expansion on each cell. The derivative bound uses \(\|\partial_i K_h\|_1=1/h\), obtained by direct radial integration, and \(\|u\|_2\le\|b\|_2/(1-g)\). It applies to a port source \(b=Av\) using the same derivative estimate for its single leg. Exact endpoint data and strict positive pivots allow arbitrary precision with interval arithmetic by increasing working precision until every finite expression is enclosed to the requested width. The native matrix runs below used binary64.

For regular point or area readout one may evaluate the piecewise \(u_n\) directly. On the tested constant and half-wall drives,
\[
 \|u-u_n\|_\infty\le 2d_n\,g\|b\|_\infty/[h(1-g)]
                   +g\|u-u_n\|_2/(h\sqrt{3\pi}).
\]
Indeed split \(u-u_n=(I-P_n)u+P_nT(u-u_n)\). The first term is bounded by the cellwise oscillation of \(Tu\), the second by \(\|K_h\|_2=1/(h\sqrt{3\pi})\). The preceding energy bound divided by \(1-g\) bounds the squared \(L^2\) error. For a smooth varying drive also add the cell oscillation of the drive. Integrating the pointwise bound multiplies it by the total observer weight. Both estimates also hold on the complete joined geometry when the new face is refined. Thus a finite program can obtain any prescribed arithmetic accuracy in these controls. It can retain every previously computed exact factor entry. One finite instance lacks the information to furnish subsequent digits, and higher-precision interval arithmetic can also require reevaluating entries previously computed at fewer bits.

## What the native experiment measures

Freeze the old factor before specifying \(J=[-.81,-.65]\times[2.07,2.23]\) m with gain .70. The old 4 cm geometry and red gains come from the authored one-slat scene. Use unit outgoing wall drive and a second input illuminating only the left half of the wall. A four-mode external patch exercises both spatial directions. All figures in the table are evaluations of the declared finite grades. The return gain is the quadratic form for the unit-area-normalized constant on the patch, including its .70 gain. The final two columns give emitted physical radiance averaged over that patch for each drive.

| Scene | Old modes | Constant-mode return gain | Settled mean, unit wall | Settled mean, left half |
| --- | ---: | ---: | ---: | ---: |
| Native | 8 | .00243639 | .76228338 | .74249683 |
| Native | 32 | .01128563 | .97873379 | .90780449 |
| Native | 128 | .05397477 | 1.62028985 | 1.45428325 |
| Native | 512 | .12763389 | 1.31841510 | 1.27602062 |
| Two disconnected old rear apertures, .27 m gap | 12 | .00530209 | .54078528 | .33770230 |
| Same second scene | 768 | .01427848 | .54004624 | .33523626 |

Direct joint assembly, with a fresh dense solve including the patch, agreed with the bordered result for both drives on every old and new coefficient within \(1.5\,10^{-14}\) in the native case and \(5.4\,10^{-15}\) in the second. Substitution into the jointly assembled equations gave maximum residuals of \(1.491\,10^{-14}\) and \(5.325\,10^{-15}\), respectively. This is an independent factorization check on the same physical weak form. It imposes no continuum error estimate at these grades.

**Native comparison independent of all discretizations.** Let \(J'\) be the projection of the square onto the wall and \(V\) the exact aligned square-to-square view factor. The wall-only return, restricted just to \(J'\), gives by Cauchy–Schwarz
\[
 \langle v,Dv\rangle\ge \frac{.70\cdot.82}{|J|}\int_{J'}(A_J1)^2
 \ \ge\ .70\cdot.82\,V^2 > .2292958080,\qquad v=1_J/\sqrt{|J|}.
\]
The script evaluates the last bound with outward-rounded balls using the corner formula at width/gap four. This reveals a deficit of about .102 or more compared with the computed 512-mode value. It primarily tests the projected wall's capacity to accept a postselected localized source. A method that supplies the new connector's bare wall reflection analytically would bypass this particular deficit.

Returns that visit the old paper also require independent precision. Eliminate the wall exactly and grant a hypothetical algorithm the entire first wall return and exact new-to-paper input. The remaining nonzero quadratic term is proportional to the energy of the paper response driven by \(A_P^*A_J v\) with old paper operator \(I-\rho_W\rho_PA_P^*A_P\). For the positive constant \(v\), its solution extends to a real analytic function on the paper plane, decays at infinity, and is strictly positive on the paper. These properties follow by applying its final positive-gap kernel to finite, integrable wall data. It cannot be constant on any open cell. The energy identity makes the deficit strictly positive at every finite piecewise-constant paper grade, even after granting exact new links. Independently, the fixture bounds the full positive four-crossing contribution visiting a specified 20 mm paper square by more than \(6.4\,10^{-11}\) in the normalized port gain. This bound is on a path family, not on the finite-grade deficit for the dressed paper term.

## Cost and remaining test

For \(N\) old modes the dense factor needs \(8N^2\) bytes as stored here. Appending \(k\) modes uses \(O(Nk+k^2)\) bare matrix entries and \(O(N^2 k+Nk^2+k^3)\) scalar arithmetic. Doubling both spatial axes makes the new count three times the old one. Each isolated right-hand side costs \(O(N^2)\) beyond its source moments. The largest native and second-scene factor arrays used 2 MiB and 4.5 MiB respectively, excluding copies, cross blocks and verification. The reproducer reports cumulative old build time, separate new connection and two-drive timings, and process peak RSS including both independent checks. One single-threaded run at the largest grades took .257 s and .491 s to build the old factors, .00468 s and .00493 s to connect four new modes, and .00260 s and .00491 s to apply both drives. Peak process RSS across both scenes and the fresh direct solves was 158,056,448 bytes. These small-grade timings give no estimate of a physical frame rate.

For fixed geometries and these piecewise smooth inputs the displayed sufficient field tolerance is \(O(d_n)\). This gives a pessimistic dense work bound \(O(\epsilon^{-6})\) and storage \(O(\epsilon^{-4})\) for a point/area absolute tolerance \(\epsilon\), before precision costs. For the reciprocal port quadratic alone the energy bound is quadratic in \(d_n\). The construction establishes continuity of the limiting response and reuse of finite factors. Its limiting program still computes additional bare old interactions and factors old degrees of freedom on a precision change. The obtained grades visibly underresolve the physical attachment. A construction that publishes the old internal response once and accepts an independently chosen ordinary patch with only new connection work is still missing. The original shadowed lamp, clipped pinhole region, independent moving geometry, studio contacts and physical frame checks have not been exercised by this construction.

[Executable and continuum certificates](feedback-executable.py)
