# Pressure after the first point of contact

Two smooth liquid surfaces can begin exchanging momentum with zero impulse at the instant they touch. Over the following interval, incompressibility determines a growing pressure distribution. For two identical spherical tips of radius $R$, each approaching at speed $v$, the leading contact radius is $\sqrt{3Rvt}$. Intersecting the freely translated shapes would give $\sqrt{2Rvt}$ to the same order. Fluid displaced outside the patch accounts for the difference. At the other end of contact, the same spatial pressure operator predicts where a loaded interface can begin to open.

These results are exact for the linearized problems below. The connection to the full liquid is an early-time, small-slope approximation. It assumes locally deep incompressible liquid, negligible gas inertia, smooth incoming normal motion and an inertial impact at nonzero speed. It does not resolve the thin jet or a molecular bridge at the edge. Wagner impact theory is the precedent for the displacement calculation. Scolan and Korobkin derive elliptic contact for a paraboloid entering water. Philippi, Lagrée and Antkowiak obtain the circular drop-impact coefficient and pressure. Here the two moving surfaces enter through their **relative** gap and their separate responses to a common pressure. [Three-dimensional inverse Wagner problem](https://doi.org/10.1017/S002211200100475X) · [Short-time drop impact](https://arxiv.org/abs/1504.05847)

## One operator on the physical geometry

Use Cartesian coordinates $x$ on the common tangent plane. Let $G(x)$ be the undisturbed gap at first touch and $h(t)$ the relative normal advance that would occur without contact. Write $p$ for the excess contact pressure and define its two time integrals

$$
P(x,t)=\int_0^t p(x,s)\,ds,\qquad S(x,t)=\int_0^t(t-s)p(x,s)\,ds .
$$

The linearized momentum equation in each liquid is $\rho_i\partial_t\delta u_i=-\nabla p_i$. Incompressibility makes $p_i$ harmonic in the corresponding half-space. With the same pressure trace on both sides, its harmonic extension decays as $e^{-|k||z|}$ for each planar Fourier wave vector $k$. Consequently the gap after displacement is

$$
g=G-h+\beta\Lambda S,\qquad \beta=\rho_1^{-1}+\rho_2^{-1},\qquad
\widehat{\Lambda f}(k)=|k|\hat f(k).
$$

The separate contributions to the gap are $\Lambda S/\rho_1$ and $\Lambda S/\rho_2$. The normal tractions are equal and opposite. An immobile half-space contributes zero mobility. The Fourier symbol specifies the continuous map from boundary pressure to normal displacement without storing modes or a grid. On a finite curved body the appropriate harmonic extension uses that body's actual boundary conditions.

Suppose contact is compressive and expands monotonically from first touch. A point bearing pressure at any earlier time then still has zero gap. Hence $S\ge0$, $g\ge0$ and $Sg=0$. Equivalently $S$ minimizes

$$
\frac{\beta}{2}\langle S,\Lambda S\rangle+\int (G-h)S\,dx
\qquad\text{over }S\ge0 .
$$

The positive quadratic form is the Dirichlet energy of a harmonic extension. Strict convexity on decaying finite-energy traces gives uniqueness whenever a minimizer exists. For the solutions below we verify the gap conditions and check $p=S_{tt}\ge0$ separately. The latter check matters because a positive time integral can conceal tensile pressure. Uniform gravity or the bounded force density of the earlier finite-range kernel can enter the free acceleration. At nonzero impact speed their direct displacement is of order $t^2$. This calculation does not treat an initially stationary, cohesion-driven bridge as an inertial impact.

### What the opposite side of the liquid changes

For a flat layer of actual thickness $D$, take one boundary Fourier component of wavenumber $k\ge0$. Its pressure extension satisfies $p_{zz}=k^2p$. If the far face is held at ambient pressure, the inward normal response at the near face, expressed as $-p_z(0)/p(0)$, is $k\coth(kD)$. If the far face is a fixed impermeable wall, the response is $k\tanh(kD)$. Each enters the same gap equation divided by the corresponding density. For $kD\gg1$ both tend to the half-space value $k$. At $k=0$ the two limits are $1/D$ and zero. Thus uniform pressure on a free-backed slab accelerates its mass per area $\rho D$, recovering the finite-slab inertia of the earlier contact calculation. A rigid backing instead takes the uniform load. Two liquids with the same local shape and incident velocity can respond differently because of geometry beyond the contact patch. [Earlier slab calculation](continuum.md#from-clearance-to-impact-to-a-joined-body)

This finite-depth example also has exact composition. Advancing $(p,p_z)$ through depth $d$ multiplies it by

$$
T_d=\begin{pmatrix}\cosh(kd)&\sinh(kd)/k\\ k\sinh(kd)&\cosh(kd)\end{pmatrix},
\qquad T_{d_2}T_{d_1}=T_{d_1+d_2}.
$$

At $k=0$ the upper right entry is $d$. A cut within the same material disappears by adding its depths. One evaluation on the original layer gives the identical response. A genuine backing condition survives the composition. This establishes subdivision-independent evaluation for this geometry and boundary component. Cost for general curved geometries remains unmeasured.

## The answer for unequal principal curvatures

Let $G=x^THx$ for a positive definite symmetric $2\times2$ matrix $H$. The coefficients in $H$ are those of the **gap** Taylor polynomial, including its usual factor of one half. There is a positive matrix $A$ and scalar $K$ for which

$$
S=K(h-x^TAx)_+^{3/2}.
$$

The resulting pressure patch is precisely $x^TAx<h$. To determine $A$, integrate over unit directions $n=(\cos\theta,\sin\theta)$ and put

$$
I=\int_0^{2\pi}\sqrt{n^TAn}\,d\theta,\quad
B=\int_0^{2\pi}\frac{nn^T}{\sqrt{n^TAn}}\,d\theta,\quad
H=A+ABA/I,\quad K=\frac8{3\beta I}.
$$

Here is a derivation that checks the exterior as well as the loaded patch. The identity $\Lambda=\frac14\int |D_n|\,d\theta$ follows from the Fourier symbols. On a line, $|D_y|(d-y^2)_+^{3/2}=\frac32(d-2y^2)$ inside its support. This follows by applying the Hilbert transform to the derivative, using the Cauchy integral of a semicircle. For $d>0$ and $|y|>\sqrt d$, add $3|y|\sqrt{y^2-d}$ to the interior polynomial. For a line missing the support the result is zero. Completing the square along each line through $x$ gives

$$
\Lambda S=\frac{3K}{8}\big[I(h-x^TAx)-x^TABAx\big]\quad\text{inside}.
$$

Outside, each directional result is at least its polynomial extrapolation, strictly greater away from the rim. Thus $g=0$ inside and $g>0$ outside. No footprint was supplied to the minimization.

There is only one aspect ratio to determine. In principal axes order $A_1\ge A_2>0$, set $q=A_1/A_2$ and $w=A_1 B_{11}/I$. Then $H_1/H_2=q(1+w)/(2-w)$. This ratio increases from one to infinity. Indeed $w$ is the mean of $z=A_1 n_1^2/(n^TAn)$ with weight $\sqrt{n^TAn}$, and $dw/d\log q$ is the mean of $z(1-z)$ plus half its variance. Once $q$ is known, $A_1=H_1/(1+w)$ and $A_2=H_2/(2-w)$. The coefficients are ordinary complete elliptic integrals. For example $I=4\sqrt{A_1}\,\mathrm E(1-1/q)$ in the parameter convention. These constants depend only on the actual curvatures. The checker independently integrates directions and inverts the scalar relation.

At constant approach speed $V$ let $Q=x^TAx$. Inside the patch,

$$
P=\tfrac32 K V\sqrt{h-Q},\qquad
p=\frac{3K V^2}{4\sqrt{h-Q}},\qquad
\mathcal I=\int P\,dx=\frac{\pi K V h^{3/2}}{\sqrt{\det A}} .
$$

The singular edge pressure is integrable. The two liquids exchange impulses of magnitude $\mathcal I$. The quadratic kinetic energy of the induced velocity in both half-spaces is $\beta\langle P,\Lambda P\rangle/2=V\mathcal I/2$, since $\beta\Lambda P=V$ on its support. This checks the induced motion. Closing the full energy budget of a finite collision also requires the incident flow and the edge region. The history composes as $S(t+\tau)=S(t)+\tau P(t)+\int_t^{t+\tau}(t+\tau-s)p(s)\,ds$. Restarting the displacement integrals from zero at a frame boundary changes the motion.

## Geometry can reverse the force trend

For a smooth increasing radial gap $G(r)$ with $G(0)=0$, the same operator gives an implicit radius $a$ directly from the profile,

$$
h(a)=\int_0^{\pi/2}G(a\sin\theta)\sin\theta\,d\theta,\qquad
P=\frac{2\dot h}{\pi\beta}(a^2-r^2)_+^{1/2},\qquad
\mathcal I=\frac{4\dot h}{3\beta}a^3 .
$$

Here the square root is zero outside the disk. To see where the radius condition comes from, let $f_a=(a^2-r^2)_+^{1/2}$. The directional semicircle identity gives $\Lambda f_a=\pi/2$ within the disk. Its derivative in $a^2$ gives $\Lambda(1/\sqrt{a^2-r^2})=0$ strictly inside, with the function taken as zero outside. Build $S$ by integrating $2f_a/(\pi\beta)$ against $dh$. Pair $\beta\Lambda S$ with that inverse-square-root weight. Each earlier disk has smaller support, so self-adjointness makes this pairing zero, taking the endpoint by a limit. The weighted mean of $h-G$ must therefore vanish, giving the formula above. Conversely the gap at an interior point stays constant after the rim passes it. Its weighted integral vanishes for every radius, so injectivity of the radial Abel transform gives zero gap throughout the contact. Outside, $\Lambda f_a$ is negative and increases toward zero with distance, as follows from its plane integral kernel. The exterior gap therefore increases from zero. This argument assumes smooth expanding disks at positive times.

For two equal spheres $G=r^2/R$ to leading order, $\beta=2/\rho$ and $\dot h=2v$. This yields $a^2=3Rvt$ and $\mathcal I=4\rho v a^3/3$ per sphere. More generally if $G=br^n$, then $h=b a^n\int_0^{\pi/2}\sin^{n+1}\theta\,d\theta$. At constant incident speed the impulse scales as $t^{3/n}$ and force as $t^{3/n-1}$.

| First nonzero term of the gap | Relation fixing the radius | Force just after touch in the outer solution |
| --- | --- | --- |
| $br^2$ | $h=2ba^2/3$ | Grows as $t^{1/2}$ |
| $br^4$ | $h=8ba^4/15$ | Decays from an integrable $t^{-1/4}$ singularity |
| $br^6$ | $h=16ba^6/35$ | Decays from an integrable $t^{-1/2}$ singularity |

All three have zero point impulse. The quartic and sextic tips even have identical slope and curvature at touch. A material that saves only the local tangent and curvature cannot distinguish their first load histories. Finite sound speed, a gas film, or another short-time physics could regularize these singular forces. Their numerical peaks are unsuitable acceptance targets. The integrated momentum over an interval is well defined in this model.

## When an advancing patch begins to release

For variable $h$, differentiating the elliptic solution gives

$$
p=\frac{3K}{4\sqrt{h-Q}}\left[\dot h^2+2\ddot h(h-Q)\right].
$$

With prescribed advance $h=t-t^2/2$, the central pressure first reaches zero at $t=1-1/\sqrt2$. Continue the attached solution *formally* to $t=1/2$. The bodies are still approaching. The integrated load is zero, yet the central two thirds of the area require tension and the rim remains in compression. This is a counterexample to using net force, increasing footprint, or $S\ge0$ as a criterion for sustained compressive contact. It is an externally driven unloading example. An already fused liquid that can sustain tension requires a constitutive decision about cavity formation.

Clipping the negative pressure to zero also fails. Let $\delta p=(-p)_+$ be the added pressure in the tensile core. At a still-loaded point outside that core,

$$
\Lambda\delta p(x)=-\frac{1}{2\pi}\int\frac{\delta p(y)}{|x-y|^3}\,dy<0 .
$$

The attached solution has zero gap acceleration there. Clipping makes that acceleration negative, creating overlap at another point. A local fix cannot preserve the coupled pressure balance.

An acceleration calculation supplies a stronger alternative at an instant with zero gap and relative normal speed. Let $p_0$ be the trial pressure that would keep the patch attached. For a fixed outer patch with its inherited edge singularity, seek a finite-energy pressure correction $w$ extended by zero off the patch. Minimize $\langle w,\Lambda w\rangle/2$ subject to $w\ge-p_0$. Its variational conditions give $p=p_0+w\ge0$, $\ddot g=\beta\Lambda w\ge0$ on the patch, and $p\,\ddot g=0$. The correction is unique when the feasible set is nonempty and closed in the energy space. These conditions apply to points in resting normal contact. Moving rims, closing impacts and already separated points require their velocity and gap histories.

**An exact opening from that same operator.** Take a tangent plane initially in resting contact throughout, with trial pressure $p_0=b r^2-\delta$ near the center, $b,\delta>0$. Use that parabola through the radius $\sqrt{\delta/b}$ and any smooth nonnegative extension beyond it. Equivalently prescribe the free gap acceleration that this attached pressure would cancel. Set

$$
a^2=\frac{\delta}{2b},\qquad
w=\frac{8b}{\pi}\Lambda^{-1}f_a,\qquad
\ddot g=\frac{8\beta b}{\pi}(a^2-r^2)_+^{1/2} .
$$

The inverse operator has kernel $1/(2\pi|x-y|)$. Inside the disk, $-\Delta\Lambda^{-1} f_a=\Lambda f_a=\pi/2$. Radial regularity and the integral at the origin give $\Lambda^{-1} f_a=\pi a^2/4-\pi r^2/8$. Consequently $p=0$ throughout the opening disk. Immediately outside it the total pressure is positive. For the quadratic trial, its radial Laplacian there is $4b-(8b/\pi)\Lambda f_a>0$, and its value and first derivative vanish at the rim. Farther out a nonnegative extension of $p_0$ preserves positivity since $w>0$. Gap acceleration vanishes throughout this compressed exterior. This verifies pressure and acceleration complementarity everywhere in this manufactured half-space problem. The correction decays as $1/r$ and describes local release in an infinite loaded plane. It is not a finite-body total-force prediction.

The opening area is **half** the area where the trial pressure was tensile. The surrounding pressure redistributes enough to keep the other half in contact.

### A complete interval of release

Begin in closed contact with zero relative normal velocity. Drive the same manufactured load with $\delta(t)=d t$ on $0\le t\le T$, $d>0$. Use a fixed smooth spatial cutoff on the trial parabola beyond $\sqrt{dT/b}$ so its exterior extension stays nonnegative. The prescribed, distributed free acceleration is $-\beta\Lambda p_0(t)$ throughout this example. Define $\alpha=d/(2b)$. The successive opening disks $a(t)^2=\alpha t$ are nested. A point $r$ releases at $t_e=r^2/\alpha$ and has zero pressure thereafter. Until release it has zero gap and normal speed. Twice integrating its calculated acceleration gives the actual gap in the linearized model,

$$
g(r,t)=\frac{32\beta b\sqrt{\alpha}}{15\pi}(t-t_e)_+^{5/2},\qquad
\int g\,dx=\frac{64\beta b\alpha^{3/2}}{105}\,t^{7/2}.
$$

Thus $p\ge0$, $g\ge0$ and $pg=0$ at every time on the interval, including previously opened points. The gap is shared between the two displacements in proportion to their inverse densities when the manufactured forcing is apportioned the same way. Harmonic pressure corrections in the two bulk liquids give divergence-free velocities with opposite normal tractions. The growing void measures a boundary displacement, with flux allowed at infinity. A finite, externally unforced collision requires its own volume and energy budget. This solution shows finite-time release under a specified load, without assigning a lifetime or state transition to a neck.

## Evidence and remaining work

The independent checker evaluates $\Lambda$ from its two-dimensional singular integral on an eccentric ellipse. The largest absolute residual at the two interior probes was $6.2\times10^{-9}$ and the exterior probe had positive gap $0.28816$. Integration of the local pressure agreed with the time derivative of the impulse to $3.4\times10^{-12}$. Independent exterior displacements gave rim closure for the quadratic, quartic and sextic gaps. A separate plane integral of the inverse kernel recovered zero pressure at the center, inside and at the rim of the manufactured opening within $7\times10^{-9}$, with positive pressure at both exterior probes. The first 48-panel time integral missed the center gap by $5.2\times10^{-8}$. At 256 panels the error was $6.4\times10^{-11}$, the 512-panel comparison agreed within $6.1\times10^{-11}$ and the void-volume error was $2.0\times10^{-11}$. The depth check compares three cuts to a single layer for both backing conditions, including the uniform mode. All panels belong to the independent verification. [Run the integral checks](../scripts/check-water-continuum.py)

What remains is to connect approach and unloading in the **same finite collision** with the forcing and edge motion supplied by the liquid itself. Normal pressure in this outer approximation cannot distinguish joined liquid from frictionless contact with identical normal motion. Establishing a unique outgoing topology under the finite-range material law, the fate of rim energy and retained shear, and the cost for unfamiliar shapes remains open. The general structure of the fractional operator on ellipsoids has independent mathematical treatments. [Abatangelo, Jarohs and Saldaña](https://arxiv.org/abs/2005.09514)

## Playable browser experiments

Open [Liquid contact](contact.html) on the local water-study server. **Two free sheets** has live controls for normal loading, inward impulse and internal shear. **First contact** draws the radial displacement and pressure for the quadratic, quartic and sextic tips above. **Opening a gap** draws the time-dependent opening under prescribed unloading. Both curved-surface experiments support scrubbing. The circular cross-section is a viewing window through the broad liquid layers. The drawing mesh sets display quality alone.

The free-sheet experiment uses the earlier isotropic cohesive energy with a different, explicitly chosen radial kernel. Distribute the interaction on a sphere of physical radius ℓ. Displacement projected onto any fixed axis is uniform on [−ℓ, ℓ]. This gives the planar attraction T(h) = T₀ max(1 − h/ℓ, 0) when the physical sheet thickness D exceeds ℓ. The original uniformly filled kernel gives the cubic traction in the earlier note. The shell choice makes the spring-driven time evolution elementary. For spring setting H and effective stiffness k per area the equation is

$$
(\rho D/2)\ddot h=k(H-h)-T(h)+p,\qquad h\ge0,\quad p\ge0,\quad hp=0 .
$$

The code propagates the harmonic solution to the next genuine crossing of h = ℓ or h = 0, using its phase. At impact the least-change impulse removes the closing normal velocity. At zero gap the pressure balances the inward load until the outward load exceeds the cohesive traction. Changes to the loading controls do external work. Impact losses, spring energy, cohesive energy and normal kinetic energy are accounted per unit area. The interface is vented in advance. Its location is prescribed by the preparation of the sheets.

Stirring adds the exact tangential field ±U sin(2πq/D) on the two sides, where q is distance from the inner material face. It has zero mean momentum and the shear energy of both layers per unit area is ρD U²/2. Normal pressure leaves U unchanged. The dye is a continuous material function evaluated at its advected position. Contact and reopening preserve this motion. No surface or volume samples are carried forward by the physics.

A checker drove 400 successive settings, sometimes adding impulse or shear, and compared one interval with 31 subdivisions at each setting. An earlier phase calculation mistook a floating-point grazing return for an impact. Classifying turning points within 48 machine epsilons in the normalized cosine resolved this case. True impacts indistinguishable from a turning point at that precision remain a numerical limit. The checker also integrates the curved-tip pressure, compares it with exchanged impulse, and integrates the opening profile for its void volume. General finite-body merger, cavity creation in unprepared water, arbitrary solids and the complete pool scene remain open. [Demo equations](contact-law.js) · [Reproduce the browser-model checks](../scripts/check-liquid-demo.mjs)
