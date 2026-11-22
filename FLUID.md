# A state transition for fluid motion

Aspect should store a continuous motion in a form that is cheap both to advance and to interrogate. A still region, a traveling signal and a folding shear can each have a short description. The same region may need a longer description after it encounters a solid. Choosing when those descriptions are sufficient is the engine problem. The proposal below uses no particles.

## A continuous liquid field that divides

An initially motionless, three-dimensional liquid bridge develops two separate dense lobes under the existing capillary law. One continuous density function and one velocity potential describe both lobes and the intervening vapor. The time update works directly on Fourier coefficients. Differentiation multiplies a coefficient by its wavevector, translation changes its phase, and multiplication sums pairs of wavevectors. The same update runs before, during and after the neck opens. A separate observation asks where the density exceeds the liquid–vapor midpoint. [Play the liquid bridge](http://127.0.0.1:8736/water-study/division.html) · [Evolution and transformations](src/fluid/capillary-transform.js)

The material is inviscid Euler–Korteweg with a synthetic quartic energy and gradient coefficient 0.1. On a periodic box of side 2π, the degree-nine implementation retains integer wavevectors with sum of absolute indices at most nine. It projects the kinetic flux and capillary force onto that space. For the bulk energy it squares the projected field P[(ρ−2)²]−1, which keeps the nonlinear force and energy derivative consistent at finite degree. Four-stage Runge–Kutta advances model time. Spatial sampling is used for display, topology observations and the independent reference. [Material energy](src/water/capillary-energy.js) · [Independent 3D finite differences](scripts/reference-bridge-impulse.py)

| Observable, synthetic model units | Aspect, degree nine | Independent 96³ solve |
| --- | ---: | ---: |
| Time the neck crosses the midpoint density | 0.05609 | 0.05626 |
| Axial liquid-to-liquid gap at time 0.120 | 0.33142 | 0.33311 |
| Right lobe’s transverse velocity change at 0.160 | 0.242843 | 0.242972 |
| Left lobe’s transverse velocity change at 0.160 | 0.00000097 | 0.00000025 |

All three tested density thresholds, 1.998, 2.000 and 2.002, gave one connected dense phase at rest and two after separation. At 0.120 the continuous density over the entire middle plane is bounded above by 1.9890 and over the periodic seam by 1.7841. These bounds use the Fourier coefficients to bound interpolation error between observations. Dense points on opposite sides therefore cannot be connected through the vapor in the represented field. Exact enumeration of all possible sub-resolution islands remains open. Total mass stayed at 422.42951349. A smooth potential impulse concentrated on the right lobe at 0.120 produced the responses above, measured against a no-impulse run. Its forcing profile extends into the intervening vapor. In a separate run, reversing the velocity field at 0.120 returned the two lobes to a connected bridge at 0.240. The summed density-coefficient error bounds the pointwise return error by 5.2 × 10⁻¹⁰. [Measurements and controls](benchmarks/capillary-division.json) · [Reference refinements](benchmarks/capillary-division-reference.json)

**Representation cost.** The starting density uses four conjugate harmonic pairs and a mean. At the measured split the degree-nine state occupied all 579 pairs. A snapshot kept 278 pairs under pointwise density and speed error budgets of 0.001, preserving mass and correcting total momentum through uniform drift. Restoring it and applying the same law for another 0.040 changed the measured gap by 0.00013 and the right-side speed by 0.000023. These future errors were measured for this intervention. A uniform resting field advances directly for arbitrary elapsed time. The intricate bridge activated a 13.9 MB product table and cost about 23 ms per 0.004-model-time update on this machine, excluding rendering. The dense working state is restored for evolution. A compact saved description and a cheap ongoing calculation are separate milestones. [Reproduction and conservation tests](scripts/check-capillary-division.mjs)

This experiment uses synthetic liquid and vapor. Applying this transition to the paddle pool requires a local handoff that preserves mass, momentum, waves and body reactions. General coalescence, vorticity, moving solid boundaries and a bound on which coefficients can safely be discarded through later interventions remain open. [Tracked obligations](OPEN_WORK.md#water-behavior-and-the-future-pool-scene--b13--h07)

Run `node scripts/check-capillary-division.mjs` for the regression. To regenerate both datasets, run `uv run --script scripts/reference-bridge-impulse.py /tmp/bridge-reference.json 32 64 96` followed by `node scripts/check-capillary-division.mjs /tmp/bridge-reference.json /tmp/bridge-result.json`.

## Releasing the paddle into the returning wave

The same submerged blade finishes its 10 cm mixed stroke at 0.72 s. Its actuator holds it until 6.60 s, just ahead of the measured reflected trough, then releases horizontal translation along the pool, vertical translation and roll through 10.80 s. At release the solver carries the existing waves and fluid impulse forward. The off-center 90 g cork is free to translate in all three directions from the start. [Play the free release](http://127.0.0.1:8736/water-study/flow-map.html?release)

| Observable after release | Aspect | Independent 3D solve |
| --- | ---: | ---: |
| Greatest distance of paddle center from release point | 3.735 mm | 3.721 mm |
| Largest sideways displacement of cork from its starting line | −1.989 mm | −1.798 mm |
| Peak roll angle | 0.721 mrad | 0.661 mrad |
| Peak absolute water torque, 30 ms average | 0.1494 N·m | 0.1452 N·m |

Comparing synchronized trajectories every 3 ms, the largest center-to-center differences were 0.0192 mm for the paddle and 0.259 mm for the cork. Roll angles differed by at most 0.0602 mrad. Comparing the 12 m pool to a second pool with the far wall at 24 m isolates a peak 0.435 mm of sideways cork motion in Aspect and 0.410 mm in the volume solve. The same control changed the released paddle center trajectory by up to 2.204 mm and 2.183 mm respectively. Quiet-water releases gave zero motion and torque. A lateral impulse to the cork in still water also launched a wave. [Trajectory and torque plots](benchmarks/pool-release-comparison.png) · [Tabulated results](benchmarks/pool-release-comparison.json) · [Synchronized traces](benchmarks/pool-release-traces.csv.gz)

**Wall gap.** The material velocity on the blade uses the same panel potentials that enter the pressure calculation. Facewise gradients supply the slip velocity. The reconstruction averages it at mesh vertices and enforces tangency to each incident face at edges. We integrated 318 labels in world coordinates with four-stage Runge–Kutta through the drive, hold and release. The labels slid up to 140 mm along the finite blade. The gap calculation measures shortest distance to the concave extruded polygon independently of the field interpolation. The largest absolute gap over the full protocol was 0.06085 mm at 60 Hz and 0.01509 mm at 120 Hz. Against the independent moving blade pose the corresponding maxima were 0.06085 and 0.05006 mm. These are observed gaps for the tested labels and trace reconstruction. [Wall audit](scripts/check-pool-release-wall.py)

**Torque.** The free torque waveform differed by 3.27% relative RMS. The powered stroke exposes greater reference uncertainty at the sharp edges. Aspect gave a peak of 9.05 N·m. Surface pressure integrated on the refined tetrahedral mesh gave 8.27 N·m and an 11.9% waveform difference. Differentiating the independent volume kinetic energy under a virtual blade rotation gave 9.20 N·m and a 2.47% difference using the same time bins. Both comparisons are retained. Absolute drive torque still needs convergence of the edge pressure or a physical measurement. [Volume pressure and virtual work](scripts/reference-pool-wave.py)

**Geometry and cost.** The runtime advances 503 wave modes and the body coordinates with a 10 ms physics step. It interpolates precomputed operators along the driven stroke and uses the rest-pose radiation operator for the few millimetres of released motion. Geometry assembly and factorization occur offline. The cork samples water pressure over its moving footprint and exchanges lateral impulse through the relative kinetic energy of the cork and its added water mass. A half-space boundary solve gave 0.0260 kg of added mass per horizontal axis, versus 0.0253 kg on a finer cork mesh. The independent solve fits quadratic tetrahedra around the actual blade and cork, solves for three translations of the cork, and integrates pressure and free rigid motion. Its finest run used 125,203 tetrahedra, 5,274 blade faces and 12 ms steps. An additional reference used seven free-phase blade poses from a preceding independent trajectory. Its paddle center agreed with the finest reference within 0.003 mm. Increasing the Aspect blade from 1,990 to 2,956 panels changed its paddle and cork trajectories by under 0.005 mm. The browser uses the 1,990-panel geometry. [Runtime](src/fluid/pool-release.js) · [Independent free-body solve](scripts/reference-pool-release.py)

The comparison covers a small-wave release with a fully submerged paddle and a translating, upright cork. The across-pool displacement changes direction. Steady net drift over many wave cycles, arbitrary paddle poses, cork tilt, vortex shedding, surface entry and full-room cost remain open. [Work record](OPEN_WORK.md#water-behavior-and-the-future-pool-scene--b13--h07)

Run `node scripts/check-pool-release.mjs` for the shipped runtime regression. To repeat the independent trajectory and wall checks from the repository root, run the commands below with Node and uv installed. The wall file contains geometry-dependent boundary potentials. The state file contains the actual runtime wave and body history for the offline material-label audit.

```sh
mkdir -p /tmp/aspect-release
uv run --script scripts/reference-pool-release.py /tmp/aspect-release/refined.csv --resolution .52 --blade-scale .68 --dt .012
uv run --script scripts/compile-pool-release.py /tmp/aspect-release/operator.gz --wall /tmp/aspect-release/wall.npz
node scripts/measure-pool-release.mjs /tmp/aspect-release/aspect.csv /tmp/aspect-release/state.bin benchmarks/pool-wave-operator.bin.gz /tmp/aspect-release/operator.gz .005
uv run --script scripts/check-pool-release-wall.py /tmp/aspect-release/wall.npz /tmp/aspect-release/state.bin /tmp/aspect-release/refined.csv /tmp/aspect-release/wall60.json --hz 60
uv run --script scripts/check-pool-release-wall.py /tmp/aspect-release/wall.npz /tmp/aspect-release/state.bin /tmp/aspect-release/refined.csv /tmp/aspect-release/wall120.json --hz 120
node scripts/measure-pool-release.mjs /tmp/aspect-release/aspect.csv
node scripts/measure-pool-release.mjs /tmp/aspect-release/quiet.csv - benchmarks/pool-wave-operator.bin.gz /tmp/aspect-release/operator.gz .01 quiet
uv run --script scripts/reference-pool-release.py /tmp/aspect-release/quiet-ref.csv --quiet --resolution 1.2 --dt .03
uv run --script scripts/compare-pool-release.py /tmp/aspect-release /tmp/aspect-release/report
```

## The far-wall return and the off-center cork

The fully submerged paddle is centered at length 5.20 m and width 2.15 m in the 12 m × 5 m × 2 m pool. It drives 10 cm forward, rises 3.25 cm and rotates 0.0475 rad, then retraces the stroke. It reaches rest at 0.72 s and stays there through 10.8 s. A 60 mm square, 90 g cork with a 25 mm draft floats at length 8.40 m and width 3.55 m. Its height evolves from the fluid load. [Play the experiment](http://127.0.0.1:8736/water-study/flow-map.html?echo)

The independent volume solver meshes the actual paddle and submerged cork as holes in the water. It solves for a velocity potential on quadratic tetrahedra, evolves independent nodal surface elevations, integrates Bernoulli pressure on the paddle, and solves jointly for cork heave including fluid inertia. The 12 m reference uses 72,498 tetrahedra and 18,420 surface unknowns. Aspect instead integrates the wetted paddle boundary at five poses, then advances 503 analytic gravity-wave modes. Pressure under the cork is averaged over its footprint at its actual draft. The cork responds to that pressure and pushes back on the same modes. The browser loads an 850,114-byte compressed geometry operator and performs zero geometry solves during playback. [Volume solver](scripts/reference-pool-wave.py) · [Boundary solver](scripts/pool-panel-wave.py) · [Live update](src/fluid/pool-echo.js)

To isolate the far wall, repeat both simulations with that wall at 24 m and subtract the signals at the original observation points. This removes the direct wave and the responses common to both pools. Extending the reference again to 36 m changed cork height by 0.027 mm RMS and at most 0.089 mm over the 3.5–9.5 s comparison window on the 0.65 mesh. The 24 m control therefore resolves the reflected crest, with measurable uncertainty in its precise height. Both undriven controls gave zero force and heave. The live display gives total heave, which includes the direct wave and other reflections. [Comparison curves](benchmarks/pool-wave-comparison.png) · [Numerical results](benchmarks/pool-wave-comparison.json)

| Observable | Independent 3D solve | Aspect |
| --- | ---: | ---: |
| Peak horizontal / vertical water force during stroke | 481 / 279 N | 496 / 285 N |
| Peak roll moment during stroke | 8.29 N·m | 9.05 N·m |
| Peak horizontal force on held paddle, 3.5–9.5 s | 2.39 N | 2.42 N |
| Portion attributable to the far wall, peak horizontal force in that window | 2.04 N | 2.07 N |
| Positive crest at far wall, along paddle centerline | 1.365 mm at 3.96 s | 1.381 mm at 3.99 s |
| Reflected trough 0.65 m beyond paddle center | −0.496 mm at 7.08 s | −0.499 mm at 6.99 s |
| Reflected crest in cork height | +1.373 mm at 8.91 s | +1.379 mm at 8.91 s |
| Largest absolute cork travel from rest over 10.8 s | 3.104 mm | 3.134 mm |

Forces are dynamic water loads, averaged on the same 30 ms intervals. Surface and cork signals use the same clock without time alignment. The relative RMS differences over the drive were 2.53% in horizontal force, 1.69% in vertical force and 12.6% in roll moment. Using a finer blade mesh and a 7.5 ms time step in a separate short run gave 483 N and 8.41 N·m, leaving a 10.6% moment waveform difference. The reflected cork waveform differed by 1.62% RMS. In two successive complete volume meshes its return crest changed from 1.345 to 1.373 mm. The 24 m fine-mesh run ended with a relative held-energy change of 0.00032% and a volume residual below 5 × 10⁻¹⁷ m³.

The earlier 35-mode local velocity construction gave a 2,983 N horizontal peak and a 3.742 mm reflected cork crest. Refining the blade pressure model reduced that force error. Differentiating the added kinetic energy with respect to blade pose reduced the roll waveform difference from 47.5% to 12.6%. Evaluating cork pressure at its submerged base reduced the total cork excursion from 3.386 to 3.134 mm. On an M1 Pro, the live solver's 10 ms physics update took about 0.55 ms median and 0.63–0.77 ms p95 across two runs in Node, excluding drawing and offline setup. [Independent samples at 30 ms intervals](benchmarks/pool-wave-traces.csv.gz) · [Runtime regression](scripts/check-pool-echo.mjs)

Both solvers assume inviscid, initially irrotational water, small free-surface waves and slip at the solids. The cork can move vertically. Vortex shedding, free cork drift and physical tank measurements remain open. The earlier 1 mm material-wall check and free-release impulse apply to the earlier velocity construction. Repeating both with the revised pressure model remains open. [Tracked work](OPEN_WORK.md#water-behavior-and-the-future-pool-scene--b13--h07)

Run the shipped regression with `node scripts/check-pool-echo.mjs`. To regenerate the two independent simulations and the main comparison, run the following from the repository root with Node and uv installed. The optional `--operator FILE` on the 12 m panel run regenerates the browser asset. Archived CSV load columns use N or N·m and displacement columns use metres.

```sh
mkdir -p /tmp/aspect-wave
for length in 12 24; do
  uv run --script scripts/reference-pool-wave.py "/tmp/aspect-wave/p2-${length}-.52.csv" --length "$length" --resolution .52 --dt .015
  uv run --script scripts/pool-panel-wave.py "/tmp/aspect-wave/draft${length}.csv" --length "$length" --panel .065 --cutoff 10 --knots 5
  node scripts/measure-pool-wave.mjs "/tmp/aspect-wave/a${length}.csv" "$length"
done
uv run --script scripts/reference-pool-wave.py /tmp/aspect-wave/quiet.csv --quiet --resolution 1.1
node scripts/check-pool-echo.mjs /tmp/aspect-wave/browser.csv
uv run --script scripts/compare-pool-wave.py /tmp/aspect-wave /tmp/aspect-wave/report
```

## A 10 cm paddle stroke in the 12 m pool

The pool is 12 m long, 5 m wide and 2 m deep. The paddle has the earlier concave cross section, a finite span of 0.64 m and a center offset from the pool midline. Its center moves 100 mm along the length and 32.5 mm upward while it rotates 0.0475 rad. The drive returns it to rest, holds it for 0.60 s and releases it for 0.35 s. Surge, heave and roll are free on release. The fluid moves in all three dimensions, including around the two paddle ends. [Playable pool](http://127.0.0.1:8736/water-study/flow-map.html?pool) · [Reproduce the test](scripts/check-pool-paddle.mjs)

The rectangular pool supplies analytic gravity-wave functions in both horizontal directions. In a compact region around the actual paddle pose, the solver blends the wave and rigid-body **vector potentials** before taking their curl. The blend function vanishes on each paddle face. Its gradient there is normal to the face, so the additional curl term permits tangential slip while the normal liquid velocity follows the moving solid. Outside that region the rectangular pool field applies directly. At runtime the evolving wave amplitudes and rigid motion determine a continuous velocity field. Interior material trajectories can be read by integrating that field. [Velocity construction](src/fluid/paddle-field.js)

The reduced kinetic energy includes the three-dimensional fluid and rigid-body motion. The empty-pool contribution is analytic. Eight local volume integrations at setup tabulate the change in that energy around the paddle across the calibrated position and rotation ranges. Each subsequent step interpolates the small inertia matrix and its pose derivatives, applies gravity and solves for the coupled accelerations. The same equations return the reaction on a driven paddle and advance a released paddle. There are no tank-boundary factorizations, geometry rebuilds, evolving velocity grids or simulation particles. The 5,496 local quadrature sites per calibration pose serve only to integrate energy. [Coupled update](src/fluid/paddle-pool.js)

| Acceptance check | Measured result |
| --- | --- |
| Finite stroke, 1 mm wall-gap target | At 60 Hz the largest absolute gap was 0.000068 mm across 318 material labels on the long faces, tips, edges and both end caps, checked throughout drive, hold and release. At 120 Hz it was 0.0000071 mm. Unconstrained trajectories slid up to 62 mm along the paddle. The test measures shortest distance to the independently transformed finite solid and never projects a point back to its surface. |
| Push after stopping | Water held 4.23 J when the paddle returned to rest. During the 0.60 s hold it delivered +13.52 N·s horizontally. During free release it delivered −2.735 N·s and the paddle reached −8.29 mm/s. Releasing the same paddle in quiet water produced zero impulse. |
| Cost | About 0.29 s of startup and roughly 1 ms per 60 Hz physics update on the M1 Pro for 35 surface modes. The setup count stayed at eight during the entire run. Timings exclude rendering and the independent trajectory checks. |
| Sensitivity | Reducing the local quadrature spacing from 85 to 60 mm changed the release impulse to −2.722 N·s. Increasing the surface basis from 35 to 68 modes changed it to −3.022 N·s. The direction and retained response survived both changes. |

The very small gap measures the enforced wall condition and the accuracy of integrating that condition through finite motion. It does not bound the error of the entire velocity or pressure field. The load comes from a reduced kinetic-energy model with a prescribed spatial basis and a linear free surface. The release magnitude still needs independent hydrodynamic validation. The pose table covers this stroke, the solid remains fully submerged, and one paddle interacts with the water. Surface entry, unrestricted six-axis motion, a second floating object and whole-room cost remain open.

## A moving solid changes a continuous material map

The experiment starts with a simple polygon supplied by the caller, fully submerged in a rectangular 2D tank with a free surface. A pressure solve on the reference boundary constructs functions of position throughout the fluid. The body can translate in two directions and rotate. All quantities below use one metre of out-of-plane thickness. The fluid is homogeneous, inviscid and initially irrotational, with slip walls and zero circulation around the solid. Motion and wave height are linearized about the input geometry. The solid in the test is neutrally buoyant with coincident centers of mass and buoyancy. [Map and body update](src/fluid/body-flow-map.js) · [Geometry operator](src/fluid/tank-potentials.js)

For each independent boundary motion, solve for a harmonic potential ψᵢ whose outward normal derivative is that boundary's normal velocity and vanishes on stationary surfaces. The surface motions are zero-mean cosine functions. The remaining three motions come directly from the polygon’s rigid velocities. Continuous logarithmic integrals over straight boundary panels represent the potentials. The unknown source strength on each panel is constant. The velocity at any interior material label X follows by differentiating those integrals. Boundary resolution and surface order are both numerical approximations. The method stores no velocity grid, moving fluid samples or prescribed wake. Established linear wave–body methods also derive radiation and reaction from boundary potentials. [Time-domain wave radiation by oscillating bodies](https://www.witpress.com/Secure/elibrary/papers/MT95/MT95014FU.pdf)

With q collecting surface amplitudes and rigid displacements, the retained material map, its velocity and the fluid inertia take the form

    Φ(X) = X + Σᵢ qᵢ ∇ψᵢ(X) + O(amplitude²)
    ∂ₜΦ(X) = Σᵢ q̇ᵢ ∇ψᵢ(X) + O(amplitude²)
    Mᵢⱼ = ρ ∫fluid ∇ψᵢ · ∇ψⱼ dA = ρ ∮boundary ψⱼ ∂ₙψᵢ ds

The geometry solve determines M once. Gravity supplies the surface stiffness K. For prescribed rigid acceleration b̈, the waves obey Mₛₛ q̈ₛ + K qₛ = −Mₛᵦ b̈. The fluid impulse on the body is −Mᵦ· Δq̇. On release, adding the body’s dry mass and inertia to the rigid block and solving the coupled system gives its new velocity. Diagonalizing each reduced surface system gives sine and cosine updates over any requested interval with constant prescribed acceleration or free motion. This advances the entire retained map through a hold or release in one operation. The saved state needs both q and q̇. Two identical maps with opposite incoming wave velocities gave opposite release impulses.

### Two interactions from one operation

A concave seven-sided solid started at rest in a 6 m by 3 m tank. Four 0.18 s acceleration intervals translated and rotated it, then returned it to its starting pose with zero velocity. At peak displacement its horizontal translation was 12.96 mm and its rotation was 0.00616 rad. After a further 0.60 s clamped at rest, the fluid retained 0.1193 J. At a probe outside the body, the upward velocity was 4.33 mm/s and the material label had shifted 1.18 mm horizontally. Releasing the solid for 0.35 s gave a horizontal impulse of −0.608 N·s, a vertical impulse of −0.450 N·s and an angular impulse of −0.0692 N·m·s. Releasing it from the same pose and bodily velocity in the undisturbed tank gave zero. The memory in this experiment resides in the propagating and reflecting free-surface waves. [Reproduce with `node scripts/check-body-flow-map.mjs`](scripts/check-body-flow-map.mjs)

| Check | Measurement |
| --- | --- |
| Independent pressure readout | Integrating −ρ Δφ at 48 separate quadrature points on each original polygon edge reproduced the finest release’s linear impulse to 0.291% and angular impulse to 0.389%. This checks the reaction formula against pressure from the same computed field. |
| Other geometry and conservation | Mirroring the concave shape reversed the expected impulse components. A centered diamond undergoing vertical acceleration had zero horizontal and angular impulse to numerical precision. Total fluid-plus-body energy during free release changed by less than 5 × 10⁻¹⁴ relative across the tested resolutions. |
| Independent analytic field | In the empty tank with 0.08 m maximum panels, the first four frequencies matched gravity-wave dispersion within 0.166%. At an interior probe the velocity differed by 0.138% and the material position differed by 7.86 μm from the analytic standing wave. |
| Spatial and surface refinement | At eight surface modes, refining 417 to 833 boundary panels changed the generalized release impulse by 1.19% (torque expressed at a 1 m lever). At 833 panels, raising the surface order from eight to twelve changed it by 1.70%. |
| Finite body motion | At peak stroke, 21 independent edge labels missed their corresponding transformed rigid lines by up to 1.22 mm at 833 panels and 0.581 mm at 1,663 panels. Scaling the motion eightfold left a 12.3 mm miss even at 1,663 panels. This fails a 1 mm wall tolerance for the larger stroke. |

On an Apple M1 Pro with Node 24.2, eight surface modes and 833 boundary panels took about 0.32 s to prepare. One free interval took about 5 μs, a prepared material query about 0.28 μs and a new query including its boundary integrals about 96 μs. The 1,663-panel setup took about 1.9 s. The timing script exercises fresh intervals and consumes the outputs. Setup currently uses a dense boundary factorization with cubic cost in panel count. A new query takes work proportional to panel count times mode count. Interval updates depend on mode count and are independent of panel count. Those costs matter if a changed pose forces frequent reconstruction.

**Architecture consequence.** The experiment establishes a reciprocal operation and observable memory for small motions of a supplied planar outline. Its map is a first variation. At finite amplitude the geometry operator and pressure depend on the displaced domain, compositions acquire products of spatial derivatives, and the current representation loses those terms. A decisive extension would carry the material map and velocity through a change of reference geometry and reproduce the larger stroke and subsequent free release to the same tolerances. Arbitrary 3D solids, initial vorticity, independent circulation around holes, breakup and thermal or viscous changes require additional dynamics. Work on vortical flow maps illustrates the need to reconstruct velocity from vorticity and handle the solid boundary in that reconstruction. [Wang et al., An Eulerian Vortex Method on Flow Maps](https://hku-cg.github.io/publication/eulerian-2024/)

## What the state must predict

| Requirement | What a later interaction can reveal |
| --- | --- |
| Transport and storage | Advection of mass, momentum, energy, species and persistent material markings. Mass and momentum can cross an observer's region even when its shape looks unchanged. |
| Pressure and inertia | Compression, expansion, pressure waves, shocks, hydrostatic support and buoyancy. In the incompressible limit, a constraint couples distant boundaries. |
| Internal motion | Shear, circulation around holes, vortices, stretching, wakes, mixing and turbulent fluctuations. Opposing motions can have zero total momentum and exert different forces on a body inserted later. |
| Material response and memory | Viscosity, frictional loss, heat conduction, diffusion and, for some fluids, elasticity or yield. Heat, composition or internal stress can change the next motion at identical density and velocity. |
| Free surfaces and phases | Deformation, gravity and capillary waves, films, jets, breakup, merger, bubbles, cavitation and phase change. Some of these require an ambient medium, wall wetting or a small-scale continuation law. |
| External exchange | Gravity and other body forces, injected or removed fluid, slip or adhesion at walls, and momentum, torque, heat and work exchanged with moving bodies. |

Let `S(t)` encode spatially distributed physical amounts and any internal variables the material remembers. Let `θ` specify the material's pressure, stress, transport and interface laws. Let `I[a,b]` describe external inputs over an interval. The transition `S(b) = Φθ(S(a), I[a,b])` must compose over consecutive intervals. A coupled rigid body's pose and momentum belong to the joint state. A prescribed wall trajectory belongs to the input. If an unresolved turbulence model is stochastic, its predictive state includes the relevant distribution or reproducible noise history.

For any fixed physical region R the amount of each conserved quantity at the end of an interval equals its initial amount plus integrated sources minus integrated outward flux. The flux includes advection, stress, heat or diffusion as appropriate. Internal faces cancel when regions are joined. The fluid and a free body receive equal and opposite contact impulses at the same locations, with work evaluated at the actual moving boundary. Dissipation converts mechanical energy into heat in an energy-tracking model. Observer and authoring coordinate changes must preserve these balances. These identities specify what a representation must return for any region R. They require no stored partition. Boundary exchange as a system-composition principle has an established mathematical basis. [Van der Schaft and Maschke](https://www.sciencedirect.com/science/article/pii/S0393044001000833)

The constitutive and continuation laws matter. Some multidimensional compressible Euler data admit multiple energy-admissible weak solutions. A deterministic engine must specify which modeled physics selects the next state when a smooth solution ends. A single deterministic transition can cover many phenomena once those choices are included in θ. [Chiodaroli, De Lellis and Kreml](https://arxiv.org/abs/1304.0123)

## How to eliminate work

Suppose a function `R(a)` decodes parameter state `a` into physical fields. For smooth motion let `Fθ` give their time derivative. Look for an update `ȧ=g` satisfying

    DₐR(a) g = Fθ(R(a), I)

throughout the domain, together with the actual boundary conditions. This asks whether the material's full evolution fits inside the existing description. When the identity holds over an interval, evolve the parameters. Sometimes the entire finite-time update is elementary. The test can also be made with integrated fluxes through moving interfaces when classical derivatives fail. An approximate closure needs a bound on the effect of its error across time, future contacts and requested measurements.

Use composable functions for coordinates, field profiles and integrated fluxes. Simplify interactions algebraically before generating new functions. Carry extra state for a discrepancy that can affect the future. For a pressure constraint or a reflected wave, its influence may extend through the connected domain. The proposed compiler would recognize proven identities in a restricted expression language. Discovering a small representation for arbitrary interacting geometry is open. Merely retaining an ever-longer expression for the entire history can make advancement look cheap while every query grows expensive.

## A forced 3D flow with an exact finite-time update

Consider a homogeneous inviscid incompressible fluid in free space or a compatible periodic domain. Its initial velocity is `(U(y,z), V(z), 0)`, where U and V are arbitrary smooth profiles. Apply a spatially varying acceleration in the y direction, `H(z) a(t)`. Set the initial clock to zero. The exact velocity is

    u(x,y,z,t) = ( U(y − t V(z) − K H(z), z), V(z) + J H(z), 0 )
    J′ = a(t)          K′ = J          J(0) = K(0) = 0

Indeed each layer keeps its z coordinate, its sideways speed is V + JH and its sideways displacement is tV + KH. The x velocity travels with that displacement. The field has zero divergence, its material acceleration equals the prescribed forcing, and a constant pressure satisfies the momentum equation. This extends the classical explicit Euler shear construction with a separable forcing. [Bardos and Titi on the underlying shear solution](https://arxiv.org/abs/0906.2029)

Over a duration h with constant input a the entire update is

    t_new = t + h
    J_new = J + a h
    K_new = K + h J + a h²/2

For variable input, replace the two forcing contributions by the integral of a and its end-time-weighted integral. Reading an arbitrary sampled input still costs work. With those two integrals available the update uses constant arithmetic at fixed precision, regardless of volume, elapsed ticks or shear detail. Reading velocity at a point evaluates three stored profiles. If U becomes expensive to evaluate, that cost counts. If U has a primitive in y, its mass flux per unit z across a finite x-normal strip takes two primitive evaluations at the displaced endpoints.

Drive with +a for h, then −a for h. The final forcing impulse J is zero, yet K equals a h². The displaced x-flow can subsequently push a body differently from the undriven flow. A representation retaining only the net impulse loses that distinction. For several forcing profiles in z, a pair of moments per linearly independent profile suffices by the same construction. A moving obstruction will generally break the shear identity and demand a coupled pressure response.

## What cheapest can mean

Fix the permitted external interventions, measurements, time horizon and tolerances. Histories are physically indistinguishable for that task if every permitted continuation gives identical measured responses. Exact equivalence under all future continuations survives the next update. This defines the smallest predictive state in an abstract sense. It supplies neither a cheap encoding nor a fast algorithm by itself. With finite errors, use bounds on the difference between future responses, including the remaining horizon when a bound expires.

There is an information floor even for smooth steady fluids. Take x-directed shear with N disjoint smooth profiles in y. Give each profile zero mean and choose its sign independently. Every resulting state has the same mass, total momentum, kinetic energy and exterior geometry. A velocity query in each profile distinguishes its sign. At accuracy finer than the sign amplitude, a finite-bit representation supporting those queries must distinguish 2ᴺ states and needs at least N bits in the worst case. This bounds storage. All these steady states can still have constant advancement cost. Conversely, an analytic function can encode enormous visible detail in a few coefficients. The distinction is the number of *independent physical choices* future outputs can expose.

Splitting illustrates this distinction. A phase can occupy a thin neck whose loss divides one dense region into two. Each side takes the mass, momentum and internal motion already in its part of the field. A physical interface model determines transport and stress across the neck. Smooth invertible advection alone preserves a marked body's connectivity. Component labels can be derived for a query and retired without erasing motion. Near a pinch, small density or position error may flip the connectedness, so a topology query needs its own accuracy test.

The performance claim requires comparable outputs. Count input and setup, retained bytes, finite-time advancement, interactions, error control and all requested observations. Compare matched-error trajectories for stationary bulk, structured shear, independent disturbances, a newly introduced moving obstacle and breakup followed by recontact. Vary geometric subdivision, empty or quiet volume, number of future contacts and observation footprint independently. A certified cheap transition for one family and a worst-case lower bound for another are useful evidence. Whole-engine superiority remains an open research claim.

### Measured cost of advancing and observing the forced shear

The exact update above needs three mutable scalars including the clock, or 24 bytes of logical double-precision state. The authored U, V and H functions also need storage. With bounded-cost profiles and one known spatial forcing pattern, a step with Q point observations takes O(1 + Q) work. A direct extension to r independent active forcing patterns takes O(r) to advance and up to O(r) to combine their contributions per point. A sampled forcing history has its own input cost.

The comparison uses 4,096 possible observation heights and 120 successive changes of forcing. An eager layer implementation exploits the same symmetry and exact time integration. It retains sideways speed, displacement and forcing weight at each height. All three paths keep U analytic and write the same two varying velocity components at the same probe locations. The cached moment implementation precomputes V and H at all allowed heights. Probe generation, shared coordinates and allocation of the common output buffer are outside the timer. The timer includes profile-table setup on each fresh replay, all updates and output writes. The zero-query replay also returns one final displacement as a check.

| Velocity queries per tick | Three scalars, profiles evaluated on demand | Three scalars plus 64 KiB of cached profiles | Eager layers, 96 KiB of layer arrays |
| ---: | ---: | ---: | ---: |
| 0 | 0.0022 ms | 0.218 ms | 0.872 ms |
| 64 | 0.852 ms | 0.618 ms | 1.242 ms |
| 4,096 | 54.05 ms | 25.30 ms | 25.99 ms |

Times are medians per complete replay on an Apple M1 Pro with Node 24.2, using three warmups and nine measured runs per path in rotating order. The largest absolute difference in reported velocities was below 1.0e−14. The uncached representation wins when queries are absent. With dense queries its repeated profile evaluations took roughly twice as long as the eager layers. The cached paths then ran within 3% of each other on this run. A baseline using the same two forcing moments can achieve the same asymptotic update cost. Recognition, changing obstacles, breakup, rendering and whole-frame timing remain unmeasured here. [Reproduce the benchmark](scripts/measure-fluid-shear.mjs)

### Runnable shear module

The engine module accepts the three authored profiles for one spatial forcing pattern. Its clock belongs to the simulation caller. A step takes constant work, and a velocity query accepts any y and z in the authored domain. In a periodic domain the caller supplies periodic profiles. The field is uniform along x. [Source](src/fluid/forced-shear.js)

```js
import { createForcedShear } from './src/fluid/forced-shear.js';

const profiles = { U: (y, z) => Math.sin(y + z), V: Math.cos, H: Math.sin };
const flow = createForcedShear(profiles);
flow.advance(1 / 60, 0.75);              // duration and constant force amplitude
const velocity = flow.velocityAt(0.3, 1); // [vx, vy, vz] at y = 0.3, z = 1
```

`advanceIntegrated(dt, impulse, travel)` accepts a variable forcing signal through its two interval integrals as defined above. `prepareLayer(z)` caches V and H for repeated queries at that z and returns a reader that follows later updates. Both query forms accept a reusable output vector and offset. To resume, pass `flow.snapshot()` as the second argument to `createForcedShear` with the same profiles. The three evolving doubles occupy 24 logical bytes, in addition to profiles, JavaScript object overhead and any optional layer readers.

#### Matched grid comparison

The new stress test runs two seconds of the same forced flow through the public module and a periodic semi-Lagrangian grid. The grid exploits the same symmetry, traces the exact departure in each layer and linearly interpolates the transported velocity. Constant pressure already solves this problem. Both paths write all three velocity components at identical sites every tick. The sparse probes change each tick, and the dense probes cover all 128² requested sites in row order. The sites stay fixed across grid resolutions. [Stress test](scripts/stress-fluid-shear.mjs) · [Stam’s semi-Lagrangian method](https://www.dgp.toronto.edu/public_user/stam/reality/Research/pdf/ns.pdf)

| Grid | Queries per tick | Direct shear | Shear with layer readers | Grid | Grid max velocity error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64² | 64 | 1.27 ms | 0.79 ms | 1.15 ms | 0.241 |
| 128² | 64 | 1.35 ms | 0.88 ms | 4.40 ms | 0.0993 |
| 256² | 64 | 1.38 ms | 0.96 ms | 16.37 ms | 0.0250 |
| 128² | 16,384 | 292.31 ms | 210.91 ms | 25.37 ms | 0.1040 |
| 256² | 16,384 | 292.84 ms | 210.36 ms | 37.55 ms | 0.0278 |

Times are milliseconds for all 120 ticks, on one Apple M1 Pro CPU thread with Node 24.2. Each entry is the median of seven runs after two warmups. Solver order rotates. Timings include solver creation, initial grid/profile setup and output writes. Probe generation and independent accuracy checks run outside the timer. The grid uses two double-precision velocity planes plus two row arrays, or 1,052,672 bytes at 256², excluding common coordinates and outputs. The exact method’s peak absolute component error across all queries was 5.78 × 10⁻¹⁵ against direct summation of the force history.

At a maximum allowed error of 0.03 in these velocity units, both paths qualify at 256². With 64 queries per tick the cached shear completed the replay 17.1× faster. With 16,384 queries per tick the grid completed it 5.6× faster. The grid can read each requested node from memory, while the exact solver evaluates the authored trigonometric profile at each departure point. These figures depend on the profile, query placement and error tolerance.

#### Stress and published reference cases

- One million alternating force inputs of duration 0.0001 s left zero residual impulse. The clock drifted by 2.20 × 10⁻⁹ s over 100 s and the second forcing moment differed from its closed form by 2.58 × 10⁻¹⁴. The suite also exercises restart, step partitioning, a continuously varying acceleration and rejected inputs.
- The published Clawpack wave packet embeds directly as the transverse velocity of a translating shear. We used its 100 cell centers, unit periodic interval, unit transport speed and Gaussian-modulated sinusoid. Over ten transits, the shear module’s worst pointwise error across all 1,250 steps was 1.67 × 10⁻¹¹. A local implementation of the example’s unlimited second-order Lax–Wendroff scheme at Courant number 0.8 had peak absolute error 0.945 after ten transits. These are locally measured errors using the published setup. [Clawpack initial data](https://www.clawpack.org/gallery/_static/apps/fvmbook/chap6/wavepacket/qinit.f.html) · [Clawpack settings](https://www.clawpack.org/gallery/_static/apps/fvmbook/chap6/wavepacket/setrun.py.html)
- For a 3D dam break at 256 × 128 × 64, Ferstl et al. report 34.79 s per step for their advanced FLIP implementation and 6.14 s for narrow-band FLIP in the same implementation. Bender and Koschier report 2.1 s per step for a different dam break with 2.3 million fluid particles, two dragons and a moving wall, measured on two 12-core Xeon E5-2697 processors. Running either scene in Aspect requires a free surface and a response to solid boundaries outside the shear model. A speed ratio to either published solver remains unmeasured. [Ferstl et al., Table 1](https://www.cs.cit.tum.de/fileadmin/w00cfj/cg/Research/Publications/2016/NBFlip/nbflip.pdf) · [Bender and Koschier, Table 3](https://animation.rwth-aachen.de/media/papers/2015-SCA-DFSPH.pdf)
