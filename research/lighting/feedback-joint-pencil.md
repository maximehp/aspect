# A two-coordinate matrix pencil before and after optical feedback

The ordinary 4 cm leg admits a two-channel matrix formula in the physical surface coordinates. The complete response to independently chosen input on the paper leaves the entire class of finite rational matrix systems described below. Both conclusions apply at the actual gap and material gains. The first result handles one crossing under the requested uniform wall drive. The authored point lamp has a separate visibility-clipped drive. The second tests the stronger source-independent handoff required after that drive.

## A pencil that evaluates the physical leg

For tangential position \(x=(x_1,x_2)\) use

\[
 U(x)=\begin{pmatrix}x_2&x_1\\x_1&-x_2\end{pmatrix},
 \qquad L(x,y)=hI+iU(x)-iU(y).
\]

Since \(U(v)^2=|v|^2 I\), the determinant of \(L\) is \(Q=h^2+|x-y|^2\), and its inverse is \([hI-iU(x-y)]/Q\). The physical transfer density in area measure is

\[
 K_h(x-y)=\frac{1}{4\pi}[\operatorname{tr}L(x,y)^{-1}]^2.
\]

The square can equivalently be read from the inverse of the finite tensor product \(L\otimes L\). Thus the scalar density already belongs to the linear matrix-system class below. A common change of origin cancels out of \(L\). Numerically integrating the pencil over the actual uniformly driven wall at the paper center gave first-crossing mass .9997351018410922 before the paper gain. Independent evaluation of the rectangle primitive gave .9997351018410919.

One motivation for seeking a displacement identity is that for a bounded invertible \(S\), \([M,S^{-1}]=-S^{-1}[M,S]S^{-1}\). A finite-rank defect can then survive feedback. The pointwise matrix inverse above has a different composition law. Write \(A=hI+iU(x)\), \(B=iU(y)\). Direct multiplication gives

\[
 A L^{-1}-L^{-1}B=I+[U(y),U(x)]/Q.
\]

At the two interior offsets \(x=(h,0)\), \(y=(0,h)\) from the paper center, the upper-right defect entry beyond the identity is \(2/3\). The variable part of that entry has a numerator proportional to the oriented area of \(x,y\). The denominator \(Q\) retains its mixed pole. This supplies a direct physical test of using this particular pencil as a Sylvester displacement. The classic one-dimensional integrable-kernel results use additional hypotheses on their numerator functions. [Tracy and Widom](https://arxiv.org/abs/hep-th/9306042)

## Membership test on the settled arbitrary-input kernel

Consider any fixed finite system \(D(x,y)v=f(x,y)\) with generically invertible square matrix \(D\). Allow arbitrary rational entries in all four physical endpoint coordinates, noncommuting matrices, any finite dimension, and a finite sum of separated source and receiver functions in each entry of \(f\). A linear readout may have rational joint coefficients times separated endpoint factors. Scene parameters and coefficients in these functions may already have been prepared. Coefficients inside the matrix are required to be rational in the endpoints. This includes finite rational matrix pencils and their finite block linearizations.

By the adjugate formula, every scalar readout is a finite sum \(r_j(x,y)g_j(x)h_j(y)\) with \(r_j\) rational. Multiplication by one nonzero polynomial \(p(x,y)\) clears all rational denominators. Every polynomial in \(x,y\) is a finite separated sum, so \(p\) times the readout must have finite separated rank. This is a necessary condition for every finite dimension, even if the individually prepared endpoint functions are transcendental.

For the finite pair let \(H\) be the regular reflected part of the paper-to-paper response. At a deep source with line coordinate \(s\), the column has a leading term proportional to \((h^2-b^2/4)^{-5/2}\) at the complex receiver \(s+ib\) as \(b\uparrow2h\). Other nearby columns on this line are regular at this column's branch point. Restrict a candidate nonzero \(p\) to a generic line through a deep open ball so it is nonzero as a polynomial in the two line coordinates. Except for exceptional source positions its column multiplier has finite integer vanishing order there. A noninteger power survives. In a finite combination of distinct columns the resulting branch points force all coefficients to vanish. The real kernel is continuous, so finite-rank minors would vanish on these lines even for equality originally given in area measure. Hence no such \(p\) exists. The contradiction excludes the specified finite joint matrix systems for the full input port. [Finite-pair branch and independent enclosure](../../TRANSPORT.md#coupled-finite-edges-and-the-settled-green-function)

The obstruction applies to a continuum of inputs at one fixed physical gain. It says nothing about a single preselected drive. A factorization on a nonlocal spectral space, a nonrational joint coefficient, and a constructive operator-valued special function each have different hypotheses. A cost for a qualifying finite-cavity publication is still unknown.

## Which part should a nonrational factorization carry?

One can separate the complete homogeneous two-plane response from an aperture correction. There is a stronger local regularity guarantee for the entire correction than the width \(2h\) suggested by the first round trip. It quantifies what remains after subtracting exact known joint functions.

Write \(\lambda=\sqrt{\rho_P\rho_W}<1\), \(q=\lambda^2\), using symmetric face variables. Let \(D\) be the disjoint union of the two finite footprints. Zero-extend the finite solution for a unit interior paper point source. In the full-plane equation the extension has, in addition to the source, exterior forcing \(\gamma=-1_{D^c}T_\infty u\). The total variation of \(\gamma\) is at most \(\lambda/(1-\lambda)\) by the mass contraction on the pair. The finite-aperture correction in an interior neighborhood is the full-plane propagator applied to \(\gamma\). Its identity term vanishes there.

The normalized one-leg law is a positive Gaussian mixture with mixing density \(e^{-t}dt\) and planar Gaussian density \(t e^{-t|x|^2/h^2}/(\pi h^2)\). Each convolution power \(K_h^{*k}\) is also a positive Gaussian mixture. At a complex receiver \(x+ib e\) with \(|e|=1\), if the real distance to every exterior point exceeds \(|b|\), the modulus of each complex Gaussian is bounded by its value at zero. Thus every power is bounded by \(K_h^{*k}(0)\le1/(\pi h^2)\). On compact subsets of this open tube, domination and summation of the geometric \(\lambda^k\) series give a holomorphic aperture correction of modulus at most

\[
                    \frac{\lambda^2}{(1-\lambda)^2\pi h^2}.
\]

This holds with both **finite** apertures. The magnitude bound avoids computing \(\gamma\). The value of the correction still depends on it.

In particular take the first \(n-1\) whole-plane excursions off the true reflected kernel. The next threshold for its residual column is at \(b=2nh\) whenever this is less than the source's clearance from both exteriors. In units \(s=b/h\), \(\delta=2n-s\), its normalized limit is

\[
 \lim_{\delta\downarrow0}\delta^{\,n+3/2}
 \left[H(y+ibe,y)-\sum_{j=1}^{n-1}q^j K_h^{*(2j)}(ibe)\right]
 =\frac{q^n(\pi/2)^n\,\Gamma(n+3/2)}
        {2\pi h^2\sqrt{4\pi n}}.
\]

The subtraction takes place on the real surface and the resulting residual is then analytically continued. For the \(n\)-th term the radial Fourier integral is

\[
 \frac{q^n}{2\pi h^2}\int_0^\infty u I_0(su)[uK_1(u)]^{2n}\,du .
\]

The large-\(u\) integrand without its prefactor is asymptotic to \((\pi/2)^n u^{n+1/2}e^{-\delta u}/\sqrt{2\pi s}\), uniformly for \(s\) near \(2n\). Scaling \(u=v/\delta\) gives the limit by dominated convergence, splitting at \(u=1\). All higher homogeneous terms together stay bounded there. Indeed \(m(u)=uK_1(u)\le1\), and \(m(u)\le e^{-\alpha u}/(1-\alpha^2)\) for \(0<\alpha<1\), by completing the square in \(\int_0^\infty e^{-t-u^2/(4t)}dt\). Use \(m^{2n+2}/(1-q)\) for the tail's frequency dependence and any \(\alpha>n/(n+1)\). The exterior bound above covers the rest of the finite response. This establishes the successive tests solely on the residuals defined here. [Bessel asymptotics used in the limit](https://dlmf.nist.gov/10.40)

Each residual's branch also distinguishes its source from adjacent ones on the same line. To see this directly, combine the \(k\) positive Gaussian mixing parameters as \(t_j=T a_j\) on the unit simplex \(\sum a_j=1\). The convolved Gaussian has parameter \(T c\) with \(c=(\sum a_j^{-1})^{-1}\le 1/k^2\). Integrating \(T\) gives \(K_h^{*k}(z)=k!/(\pi h^2)\int c(1+c\,z\cdot z/h^2)^{-k-1}\,da\), with ordinary simplex measure in \(k-1\) coordinates. The complex squared distance from a different collinear source has nonzero imaginary part at the marked branch. All simplex denominators there stay away from zero by compactness. The higher homogeneous returns and exterior correction are also regular locally by the strict clearance and the tail estimates above. The same polynomial-clearing test therefore rules out the additive ansatz consisting of exactly those first \(n-1\) homogeneous excursions plus a finite rational matrix remainder, for each certified \(n\).

The center has .86 m clearance and \(2h=.08\) m, so ten such residuals can be tested successively. For \(\delta=.00005\) the quadrature ratios to their leading expressions are 1.00003688 at \(n=2\) and 1.00003699 at \(n=10\). The analytic allowances for **all** other finite-cavity terms in those ratios are \(2.13\,10^{-12}\) and \(1.48\,10^{-34}\), rounded up. They do not include floating-point error in the numerical integral. Reexpressing the first test in the earlier report's normalization reproduced its ratio within \(1.4\,10^{-12}\). These are diagnostics in complex coordinates of a real-surface law.

The constructive target left by this test is the complete aperture correction after subtracting the *summed* full-plane multiplier \(qm^2/(1-qm^2)\), including its action on an independent supply, a subsequent reflector and hidden and whole-region readouts. Subtracting the first few known joint functions individually leaves the next tested branch. The aperture bound gives an interior domain of analyticity. Constructing the exterior forcing or the corresponding dressed off-diagonal response from a frozen cavity remains missing.

Run the checks with Python, NumPy and SciPy. The archived JSON supplies geometry and the earlier branch ratio. The fitting of a field or a new equilibrium solve is unnecessary for this diagnostic. The check took .63 s and reached 76,955,648 bytes RSS in one local process, including Python, SciPy and the native unit-drive verification. The one-leg expression has constant size and work per pair. The scalar diagnostics use one adaptive integral per tested order with a fixed number of arguments. These timings measure the diagnostic only. [Reproducer](feedback-joint-pencil.py) · [Native geometry and archived reference](../../benchmarks/coupled-boundaries.json)
