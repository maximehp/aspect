# Aspect · 3D vector engine

Run `npm start` and open [the room](http://127.0.0.1:8736/). The viewer requires Canvas 2D, module workers and WebAssembly. Drag to look and use WASD to walk. Change the slat, floor, furniture arrangement or emitter in the room controls.

The playable room publishes an image only when scene preparation derives a complete surface field. The ordinary illuminated studio currently reports an unresolved equilibrium. With the source off the entire studio settles to zero. A separate nonzero finite-emitter test changes the camera and displays 4K through the same renderer. Both operations perform zero additional physical integrations and equilibrium solves. [Browser measurements](benchmarks/settled-display.json)

The illuminated studio images are offline research comparisons. They show the candidate alongside the independent path reference, including a reflected-only view at the same exposure. The paper back belongs to the solve even though it is hidden from the camera. [Studio lamp](benchmarks/studio-response.png) · [Spatial ceiling](benchmarks/ceiling-response.png) · [Moved slat](benchmarks/rotated-response.png) · [Whole-boundary error](benchmarks/studio-residual.json) · [Independent cavity and aperture checks](benchmarks/studio-wall-return.json) · [Interior jump witnesses](benchmarks/studio-jumps.json)

## Reproducing the room studies

```sh
node scripts/check-physical-display.mjs
node scripts/check-native-projection.mjs
node scripts/check-physical-acceptance.mjs
uv run --with numpy --with scipy --with mpmath python scripts/compile-studio-cavity.py /tmp/studio-cavity.json.gz
node scripts/check-physical-room.mjs 256 1024 '{"slats":1}' /tmp/aspect-room --reference benchmarks/studio-response.json --cavity /tmp/studio-cavity.json.gz > /tmp/aspect-room.json
python3 scripts/compare-physical-room.py /tmp/aspect-room /tmp/aspect-room.json /tmp/aspect-room.png
python3 scripts/check-studio-jumps.py
uv run --with numpy --with scipy python scripts/check-studio-wall.py
uv run --with numpy --with scipy --with mpmath python scripts/check-lamp-projections.py
node scripts/check-studio-residual.mjs --paper-points
node scripts/check-studio-residual.mjs
```

The browser check uses the running local server and Chrome. The image comparison verifies the scene signature, compressed reference checksum, surface counts and direct lighting. The residual check covers both sides of each sheet and the true flats, cylinders and spherical corners of each slat. The settled moving 4K target remains open. [Transport derivations](TRANSPORT.md) · [Open work and acceptance history](OPEN_WORK.md)

Rebuild the included camera scan converter with Zig.

```sh
zig cc -target wasm32-freestanding -O3 -ffreestanding -c src/fillet-kernel.c -o /tmp/aspect-fillet.o
zig wasm-ld --strip-debug --no-entry --export=renderRuns --export=__heap_base --export-memory -z stack-size=262144 /tmp/aspect-fillet.o -o src/fillet-kernel.wasm
```

The finite lamp and spatial-ceiling checks at the hidden paper use the exact finite source domains and directed scalar arithmetic. The study records the separate source contributions and the full-room path uncertainty. The following commands reproduce the five input cases. [Source input](benchmarks/studio-curved-paper.json) · [Curved domain comparisons](benchmarks/studio-curved-domains.json)

```sh
node scripts/studio-lamp-areas.mjs > /tmp/aspect-lamp-straight.json
node scripts/studio-lamp-areas.mjs --curved-domains --full-reference > /tmp/aspect-lamp-curves.json
node scripts/studio-lamp-areas.mjs --curved-domains --surface-supply > /tmp/aspect-emission.json
uv run --with python-flint --with sympy --with scipy python scripts/check-studio-curved-weight.py /tmp/aspect-lamp-curves.json /tmp/aspect-lamp-straight.json /tmp/aspect-emission.json studio rotated ceiling blind crowded
```

## Fluid research

Watch one continuous liquid bridge divide, push its right lobe or reverse the flow to reconnect it. The experiment advances a synthetic capillary fluid directly in Fourier coefficients. [Try liquid division](http://127.0.0.1:8736/water-study/division.html) · [Independent comparison and cost](FLUID.md#a-continuous-liquid-field-that-divides)

Release the paddle into the returning wave at 6.60 s and follow the cork as it moves across the pool. The two readouts show the cork’s signed sideways displacement and water torque on the paddle. [Play the free release](http://127.0.0.1:8736/water-study/flow-map.html?release) · [Trajectories, torque and wall gap](FLUID.md#releasing-the-paddle-into-the-returning-wave)

Follow the 10 cm paddle stroke to the far wall and back. In the 12 m pool, the reflection lifts an off-center cork about 1.4 mm near 8.9 s. The live readouts show total cork displacement and horizontal water force on the held paddle. [Try the returning wave](http://127.0.0.1:8736/water-study/flow-map.html?echo) · [Independent 3D comparison](FLUID.md#the-far-wall-return-and-the-off-center-cork)

Run the 10 cm mixed paddle stroke in a 12 m × 5 m × 2 m pool. The plan view shows waves spreading across the width, and the lengthwise section shows the finite paddle stroke. The quiet-water control uses the same release. [Open the paddle pool](http://127.0.0.1:8736/water-study/flow-map.html?pool) · [Validation and limits](FLUID.md#a-10-cm-paddle-stroke-in-the-12-m-pool)

The moving-solid experiment derives a material map and reciprocal body impulse from a supplied submerged polygon. With the server running, open the tank and select **Run experiment**. Try the quiet-water control to compare the release impulse. [Open the interactive tank](http://127.0.0.1:8736/water-study/flow-map.html) · [Results and limits](FLUID.md#a-moving-solid-changes-a-continuous-material-map)

The material-independent design asks which functions of the current motion and forcing suffice to predict later forces, flows and changes of connectivity. It includes a family of forced 3D flows with an exact constant-work update and a lower bound on the information an arbitrary fluid can carry. [Mathematics of the fluid state](FLUID.md)

The particle-free shear module advances a prescribed force and returns velocity anywhere in the supported flow. Run `node scripts/stress-fluid-shear.mjs` for the accuracy checks and timed grid comparison. [Module and benchmark results](FLUID.md#runnable-shear-module)

The new water candidate carries thin interfaces as functions of distance and derives pressure, motion and surface traction from one material energy. The research notes include the evolving neck, a 3D cost comparison and the open requirements for a playable engine. [Fluid design and reproducible checks](WATER.md#a-fluid-made-of-continuous-density-and-momentum)

## Two-tuft fur study

With the local server running, open [the fur study](http://127.0.0.1:8736/fur-lab/). **Brush center part** reproduces the measured groom. Drag in **Brush** mode to make your own part. Orbit and zoom, then switch between the CPU appearance, native-pixel individual hairs, and their difference. **Measure at 4K** takes the current groom on a repeatable twelve-view walk and exports per-view costs and image errors. The GPU displays CPU-generated images. The study lives in `fur-lab/` and can also run directly by opening its `index.html` in a WebGL 2 browser.
