# Water as an occupied set carrying motion

There are two distinct results. A liquid with opposing streams can close a cylindrical hole that an otherwise identical swirling liquid cannot close. A finite-range cohesion law can pull two flat bodies of liquid into contact with a calculable speed using only their exterior geometry. The first calculation exposes the internal information a representation must retain. The second exposes a choice that conservation alone leaves open at contact.

The [playable bowl and flume](hydrostatic.md) use hydrostatic pressure to advance continuous fields. Their checks include wetting dry ceramic, vessel recoil, conserved circulation within the affine family and transfer between basins.

## What represents the water

On smooth intervals use the occupied domain $\Omega(t)$ and its momentum measure $m=\rho\,1_\Omega u\,dx$. Density $\rho$ is constant inside. The measure gives the momentum of any geometrically specified part without making that part an independently advanced object. An analytic expression for $u$ is one way to encode it. Volume preservation is the transport equation $\partial_t1_\Omega+\nabla\cdot(1_\Omega u)=0$ with $\nabla\cdot u=0$ inside. Pressure enforces this constraint. The kinetic energy is $\rho\int_\Omega |u|^2/2$. It retains motion in a body whose total momentum vanishes.

For a smooth material map $X$, use $\det DX=1$, $u=\dot X\circ X^{-1}$ and compose the maps in time. Relabeling the reference points changes neither physical field. A smooth, invertible map preserves connectedness and holes. This alone rules out a universal construction that advances one initial shape forever by composing smooth invertible transformations. The occupied-set description can have a limit at the first singular time. Whether that limit contains enough information to advance again is a separate question.

The inviscid equation in the liquid is $\rho D_tu=-\nabla p+\rho g+f_{\rm cohesion}$. The surface-energy version below puts cohesion in the boundary traction. The finite-range version puts it in the bulk force. These are alternative material energies. Their behavior at contact distinguishes them. For a fully wet moving solid, matching normal velocities enforces impermeability. The solid receives the opposite of the fluid contact traction at the same point, so their force and torque cancel in the combined momentum balance. A local viscous material can add the symmetric stress $2\mu D(u)$, with $D(u)=(\nabla u+\nabla u^T)/2$. Its dissipation is $2\mu\int_\Omega |D(u)|^2$. The following ring and collision calculations take $\mu=0$.

### A lossless description of interior motion on a smooth interval

For a bounded, connected smooth domain, one can specify the boundary normal velocity, the interior vorticity $\omega=\nabla\times u$, and circulations along a set of loops generating the domain's first homology. Together these determine any compatible smooth incompressible velocity uniquely. For a proof, subtract two velocities with the same data. Their difference is curl free with zero periods, hence is $\nabla\phi$ for a single-valued potential. Its divergence and normal trace give $\Delta\phi=0$ and $\partial_n\phi=0$. Integration by parts gives $\int_\Omega|\nabla\phi|^2=0$. For nonzero vorticity, changing loop representatives requires adding the vorticity flux between them by Stokes' theorem. These loops describe physical freedom around actual holes. They introduce no subdivision of the water.

On an inviscid smooth interval with conservative body forces, vorticity is transported and stretched by the exact map, $\omega(X(a,t),t)=D_aX\,\omega(a,0)$ for unit Jacobian. Circulation is conserved along material loops under the same assumptions. Thus initially irrotational motion needs no stored interior vorticity field during such an interval. A flow carrying shear does. This makes the cost depend in principle on which physical motion exists. Recovering velocity from these data still requires a boundary-value problem. Cheap evaluation on arbitrary moving geometry and transport through a change in topology remain open.

## An exact motion with two freely chosen internal profiles

Consider a liquid annulus in three dimensions, periodic along an axis of length $H$. Its inner and outer free cylinders have radii $a,b$. Take zero gravity, equal fixed ambient pressures and surface energy $\sigma$ times exposed area. This models a vented cavity. A sealed gas with rising pressure would be a different problem.

Put $s=a^2/2$, $Q=(b^2-a^2)/2$ and $q=r^2/2-s$. The single material coordinate $q$ ranges continuously from $0$ to $Q$. For arbitrary smooth functions $L,W$, the following fields satisfy incompressibility and the tangential and axial Euler equations exactly.

$$
u_r=\dot s/r,\qquad u_\theta=L(q)/r,\qquad u_z=W(q).
$$

Indeed $D_t q=0$, $D_t(r u_\theta)=0$ and $D_t u_z=0$. The physical volume element is $dq\,d\theta\,dz$. Volume is $2\pi H Q$, axial momentum is $2\pi\rho H\int_0^QW\,dq$ and axial angular momentum is $2\pi\rho H\int_0^Q L\,dq$. The axial vorticity is $L'(q)$ and the azimuthal vorticity is $-rW'(q)$. Even specifying vorticity leaves the inner circulation $2\pi L(0)$ to determine.

Write $x=r^2/2$. The material map takes $(x,\theta,z)$ to $(x+d,\theta+f(x),z+h(x))$, with $d=s(t_1)-s(t_0)$, $f=L(q)\int_{t_0}^{t_1}dt/[2(s(t)+q)]$ and $h=W(q)(t_1-t_0)$, where $q=x-s(t_0)$. The volume Jacobian is one. Two successive maps have shift $d_1+d_2$ and angle increment $f_1(x)+f_2(x+d_1)$, with the same composition for $h$. Splitting the time interval or making an artificial radial cut leaves these identities intact. This is an exact family of solutions of the material equations under the stated symmetry. Extending that symmetry to an irregular channel is an open representation problem.

The functions persist throughout the motion. Only $s$ needs a dynamical equation in this family. Write the energy as

$$
\begin{aligned}
E &= \tfrac12 M(s)\dot s^2 + V_L(s)+ K_z + U(s),\\
M(s)&=\pi\rho H\log[(s+Q)/s],\\
V_L(s)&=\tfrac{\pi\rho H}{2}\int_0^Q L(q)^2/(s+q)\,dq,\\
K_z&=\pi\rho H\int_0^Q W(q)^2\,dq,\qquad U(s)=2\pi\sigma H(a+b).
\end{aligned}
$$

For affine $L$ these spatial integrals are polynomials and logarithms. A force calculation independent of energy reduction gives $p_r=-\rho\ddot s/r+\rho(\dot s^2+L^2)/r^3$. The signed curvatures require $p(b)-p(a)=\sigma(1/a+1/b)$. Integrating between the actual boundaries gives

$$
M\ddot s+\tfrac12 M'\dot s^2+ V_L'+U'=0 .
$$

Thus the energy equation also holds at a turning point. Integrating across any intermediate radius telescopes the same pressure difference. A fictitious free cylinder inserted there would exert a spurious capillary force.

### Identical totals, opposite futures

Start at $s=s_0>0$ with $\dot s=0$. Choose $P(q)=1-2q/Q$ and any $C\ne0$.

| Initial motion | Internal fields | Consequence of the radial equation |
| --- | --- | --- |
| Opposing swirl | $L=CP,\ W=0$ | The circulation at the inner wall is $2\pi C$. As $s\downarrow0$, $V_L$ diverges logarithmically. Finite energy keeps the hole open in this solution. |
| Opposing axial streams | $L=0,\ W=kP$ | Axial energy stays constant while the radii move. The hole reaches zero radius in the same finite time as for initially stationary water. |

Choose $k^2=(3C^2/2Q)\int_0^Q P(q)^2/(s_0+q)\,dq$. Both states have the same full initial geometry, zero normal speeds everywhere on the boundary, the same mass, zero net linear and angular momenta and the same energy. A deterministic update from those data would have to give both the same answer. In particular, saving one scalar for the energy lost by simplifying the velocity would still lose the distinction. The example rules out this particular compression. It does not prove a lower bound on every possible encoding.

For the axial case the closure time is $\int_0^{s_0}\sqrt{M(s)/[2(U(s_0)-U(s))]}\,ds$. The integrand grows as $\sqrt{\log(1/s)}$ at zero and as $1/\sqrt{s_0-s}$ at the initial turning point. Both are integrable. With $\rho=\sigma=H=1$, $a_0=1$, $b_0=2$ and $C=2$, the two internal energies are both 3.2514499795 and the axial case closes at 0.7455487054 time units. No radius threshold triggers the event.

At closure $\dot s$ tends to zero. The radial momentum density tends to zero in integral norm, since its norm integrates to $2\pi\rho H|\dot s|(b-a)$. Yet the radial kinetic energy tends to $U(s_0)-U(0)=7.9667597361$. Outside any fixed cylinder about the axis, the radial energy tends to zero. The energy concentrates on the axis. Restarting from the limiting shape and ordinary velocity alone would discard that information. No continuation through this singularity is established here.

## Cohesion as an integral on the true exterior

The sharp area energy responds to curvature and counts the physical free boundary. On an artificial internal cut the oriented boundary contributions to $D1_\Omega$ cancel **before** taking area. If two real flat free faces of area $A$ approach across a gap, both faces still exist for every positive gap. At full face contact the sharp area energy drops by $2\sigma A$, ignoring edges. Before contact their curvature is zero. The energy drop gives neither an approach force on those planes nor a rule for where the released energy goes. Point contact has zero area and does not have this planar energy jump.

Consider the other candidate in the supplied proposal. In free space choose an isotropic, integrable, nonnegative kernel $J$ with physical reach $\ell$. Define

$$
E_J=\int_\Omega\int_{\Omega^c} J(x-y)\,dy\,dx
    =c|\Omega|-\int_\Omega\int_\Omega J(x-y)\,dy\,dx,\qquad c=\int J.
$$

This penalizes missing cohesive neighbors. The material force density from varying the second expression at fixed volume is $2\,1_\Omega\nabla(J*1_\Omega)$. The pair forces are equal, opposite and central. With an integrable kernel the energy difference between two shapes is at most $c|\Omega_1\triangle\Omega_2|$. This follows by writing the energy as half the integral of $J(x-y)|1_\Omega(x)-1_\Omega(y)|$ and applying the triangle inequality. In particular a vanishing gas film cannot hide a finite jump in this energy.

**There is an exterior-only identity for this entire class.** Choose the decaying radial potential $B$ satisfying $-\Delta B=c\delta_0-J$. Then, for a bounded piecewise smooth domain,

$$
E_J=\int_{\partial\Omega}\int_{\partial\Omega}
B(x-y)\, n(x)\cdot n(y)\,dA_y\,dA_x .
$$

To obtain it, substitute $c\delta_0-J=-\Delta B$ into the volume expression and integrate by parts in each argument, using $\nabla1_\Omega=-n\,dA$. The singularity $1/r$ in $B$ is integrable on a smooth face. The derivation also applies per unit area to parallel infinite slabs by lateral translation symmetry. An inserted cut contributes opposite normals at the same geometry and cancels against every other face, including itself. Removing all such seams from an expression leaves work on the actual exterior. The identity eliminates volume-pair enumeration. Generic curved exterior double integrals can still be expensive. Canonicalizing a description supplied as many pieces also incurs input cost. Equal cost for arbitrary authored forms has yet to be demonstrated.

For $J(r)=j$ inside physical reach $\ell$ and zero outside,

$$
B(r)=j\left(\frac{\ell^3}{3r}-\frac{\ell^2}{2}+\frac{r^2}{6}\right)
\quad(0<r<\ell),\qquad B=0\quad(r\geq\ell).
$$

Its value and derivative vanish at $\ell$. Its Laplacian inside is $j$ away from the origin. The flux at zero supplies the requisite $c=4\pi j\ell^3/3$. This particular choice permits an exact contact experiment with no numerical length at all.

### From clearance to impact to a joined body

Use two identical planar slabs of thickness $D\geq\ell$, free to move normally, with gap $h$. The analysis is per unit transverse area, with passive gas at equal pressure and zero gravity. The exterior faces contribute a constant energy. The gap contribution and the magnitude of the attraction follow by integrating in the displacement normal to the planes. The laterally integrated kernel at offset $z$ is $k(z)=\pi j(\ell^2-z^2)$ for $|z|\le\ell$. Thus

$$
G(h)=2\int_0^\ell k(z)\min(h,z)\,dz,\qquad T(h)=G'(h)=2\int_h^\ell k(z)\,dz\quad(0\le h\le\ell).
$$

With $d=\min(h/\ell,1)$ this gives $G=2\pi j\ell^4(2d/3-d^2/2+d^4/12)$ and $T=2\pi j\ell^3(1-d)^2(2+d)/3$ for every nonnegative gap. The limiting wide-gap energy per face is $\sigma_{\rm flat}=\pi j\ell^4/4$. At contact the gap energy vanishes continuously with a finite one-sided slope. $\ell$ sets a material interaction distance even if the geometry has an elementary formula. Changing $\ell$ changes the material.

Incompressibility and planar symmetry make normal velocity uniform within each slab. Integrating the normal momentum equation supplies opposite forces of magnitude $T(h)$, with relative inertia $M_h=\rho D/2$. Thus $M_h\ddot h=-T(h)$ before impact. From rest at $0<h_0<\ell$, $\dot h^2=2[G(h_0)-G(h)]/M_h$. The time integral is finite by the same simple-turning-point argument. With $\ell=j=\rho=1$, $D=2$ and $h_0=0.7$, closure releases 1.5184888091 energy per area and each slab arrives at speed 0.8713463172. Evaluating only the four signed exterior planes gives the same work as integrating the original interaction over displacement shells.

**An explicit failure of uniqueness.** Let $v>0$ be the speed of each slab at impact and put the contact plane at $x=0$. Allow a pressure impulse at the impact time. For every $0\le e\le1$ the following impulse integrated through time is compressive and vanishes at the two outside faces.

$$
\Pi_e(x)=\rho(1+e)v\,(D-|x|)_+ .
$$

Its negative spatial derivative supplies precisely the momentum jump from $(+v,-v)$ to $(-ev,+ev)$ on the left and right. The two impulses cancel, occupied volume is continuous, and the mechanical energy loss per area is $(1-e^2)\rho Dv^2$. For $e>0$ evolve the reopening gap locally with the same smooth force. For $e=0$ the joined slab can remain at rest normally, with its cohesive force balanced by pressure. These are explicit distributional mass and momentum balances with a nonnegative pressure impulse and a global energy inequality. Those conditions alone admit sticking and rebound. This is a counterexample for that specified weak law, including its finite-range attraction.

One possible additional *material* principle is the least change of momentum compatible with non-overlap, in the kinetic-energy metric. In planar normal motion it projects the incoming relative velocity onto $\dot h^+\ge0$ and selects $\dot h^+=0$. The two domains then evolve as one occupied slab. Any uniform tangential velocity of either incoming slab survives the projection, including opposing flows in the joined interior. A putative rule that averages the complete velocity at merger would destroy this exact shear solution. This selection is verified only in planar symmetry. The ring's energy concentration, oblique contact, contact lines and singular necks still require a selection defined on the intrinsic geometry.

### What changes at first point contact

Consider two equal balls of radius $R$, with center separation $d$ and the same kernel. The volume shared by a ball and its translate through distance $r$ is $C_R(r)=\pi(4R+r)(2R-r)^2/12$ for $0\le r\le2R$, and zero beyond. Integrating the translated overlap over all displacement directions gives the cross term of the original **volume** energy as $-2I(d)$, where for $0<\ell\le R$ and $2R\le d\le2R+\ell$,

$$
I(d)=\frac{\pi j}{d}\int_{d-\ell}^{2R}r C_R(r)[\ell^2-(d-r)^2]\,dr .
$$

At external tangency the normal attraction has magnitude

$$
-2 I'(2R)=\frac{\pi^2 j}{6}\left(3R\ell^4-\frac65\ell^5+\frac{\ell^7}{70R^2}\right).
$$

For $R=j=1$ and $\ell=1/2$ this gives 0.2469236964, independently recovered by integrating the potential of the left ball on the signed surface of the right. This is the force at the specified configuration. A finite attraction can already act when the geometrical contact area is zero.

The **contact impulse** has a different result. At first tangency assign velocities $\pm v$ along the center line toward the other ball. In the kinetic-energy norm this incoming velocity lies in the closure of velocities permitting a short interval of nonoverlap. To see why, center coordinates at the touch point. In each ball the constant vector velocity $u$ has vector potential $A=u\times x/2$. Choose a smooth radial function $\eta_\epsilon$ that is zero inside radius $\epsilon$, is one outside $2\epsilon$, and has derivative bounded by a constant divided by $\epsilon$. The velocity $\nabla\times(\eta_\epsilon A)$ is divergence free, vanishes near contact and equals the original velocity outside $2\epsilon$. Its magnitude is bounded uniformly in $\epsilon$ because $|A|\le |u||x|/2$. For each fixed $\epsilon$ its smooth flow leaves the touch neighborhood stationary, and the moving parts of the surfaces have positive initial clearance. The squared kinetic distance to the incoming field is at most a constant times $\rho v^2\epsilon^3$. The cutoff here proves a property of a norm. It is never a material length.

Consequently projecting onto this closed first-order feasible set gives **zero instantaneous correction**. Yet continuing the two translations for time $t$ produces the exact overlap volume $2\pi R v^2t^2-2\pi v^3t^3/3$ for $0<vt<R$. Overlap first appears at second order. Assigning a positive collision mass to the contact point would change the law. A valid continuation may develop an evolving pressure patch or a neck over time. This calculation neither demands a nonzero point impulse nor decides that evolution. It rules out using an isolated first-order projection followed by a finite free drift as the whole contact law.

## Two checks on contact with an ordinary solid

Pressure in a hydrostatic liquid satisfies $\nabla p=\rho g$. The divergence theorem gives force $-\rho V g$ on a fully immersed solid of displaced volume $V$ for **any** smooth shape. For an accelerating sphere of radius $R$ initially at rest in infinite ideal liquid, the velocity impulse potential is $\phi=-R^3\,\Delta U\cdot x/(2|x|^3)$, taking the origin at the sphere center. It satisfies the same normal velocity constraint. Integrating the pressure impulse $-\rho\phi$ on the surface gives reaction $-(\rho V/2)\Delta U$ on the sphere. At release $(m_b+\rho V/2)\dot U=(m_b-\rho V)g$. The added inertia and buoyancy are consequences of that constraint and pressure, with no buoyant-object state.

A smooth conservative bulk force and pressure cannot create interior vorticity from an initially irrotational, homogeneous inviscid liquid with smooth slip boundaries. This limits a pressure-and-cohesion-only route to a rotational paddle wake. One way to generate such motion through material stress is a positive viscosity with no slip on a wet solid. For an infinite plane moving tangentially at speed $U$ from time zero to $T$ against a half-space, the exact shear profile after the plane stops is

$$
u(y,t)=U\left[\operatorname{erfc}\frac{y}{2\sqrt{\nu t}}
-\operatorname{erfc}\frac{y}{2\sqrt{\nu(t-T)}}\right],\qquad t>T,\quad \nu=\mu/\rho .
$$

This solves the local stress equation $u_t=\nu u_{yy}$ with the imposed wall velocity. The remaining fluid momentum per area is $2\rho U\sqrt{\nu/\pi}(\sqrt t-\sqrt{t-T})$. Its time derivative equals the wall traction on the liquid, $-\mu u_y(0,t)$. The wall receives the opposite force. This is a persistent, decaying shear response derived from material stress. The singular inviscid ring and this viscous plane establish different limiting cases. One parameter choice reproducing the requested behavior on moving, finite bodies remains unverified.

## Evidence and next discriminating calculation

Run the independent checker with **python3 scripts/check-water-continuum.py**. It integrates the ring pressure and kinetic energy in physical radius, compares composed transports with time integration, evaluates the closure time in two changes of variable, compares the slab interaction in displacement space and on its signed exterior, and checks the tangent-sphere force and overlap. Numerical panels exist only in this checker. The continuum expressions above define the state and law. [Reproduce the checks](../scripts/check-water-continuum.py)

The subsequent positive-time calculation gives a pressure field and displaced boundary after first touch in the small-slope limit. The same boundary operator admits a finite interval of opening under prescribed loading. A joined liquid's outgoing topology, the finite collision's energy transfer, and the independent ring defect still need a continuation. A universal law also needs an exterior integral and an internal motion representation that stay affordable when symmetry is broken. An arbitrary function can have intrinsically complex data even on one connected body. [Pressure after first contact, unloading and counterexamples](first-contact.md)

The strong-solution interval matters in the published theory as well. Fischer and Hensel prove agreement of a weak interface description with a smooth solution while that smooth solution exists, for their two-fluid viscous problem. Eggers, Lister and Stone study the initially singular bridge dynamics of coalescing drops. Neither result selects a continuation for the fictional finite-range law here. [Fischer and Hensel](https://arxiv.org/abs/1901.05433) · [Eggers, Lister and Stone](https://arxiv.org/abs/physics/9903017)
