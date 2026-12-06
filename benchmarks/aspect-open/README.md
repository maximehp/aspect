# Analytic controls

Use [World](../../world/README.md) for development. These [analytic packets](scenes/README.md)
have different optics from the imported worlds. All are development inputs.
Keep the [distribution notice](NOTICE.md).

Run here with Node, Python 3.12, NumPy, Pillow and a C++17 compiler. Native
controls require Apple Metal. The runner builds in temporary storage and
streams results. Repeat with lockhouse.json and the other layouts separately.

```sh
node scenes/verify.mjs
python3 reference/check.py
python3 run.py hybrid --input scenes/rose.json --frames 32
python3 run.py conventional --input scenes/rose.json --tier 101 --frames 32
python3 run.py hardware --input scenes/rose.json --tier 121 --frames 2
python3 run.py truth-test
```

Hybrid accepts --play for interaction and --fresh to force fresh traversal.
Conventional tiers 101/102, 111/112 and 121/122 select map, ray and path
controls. Long path dispatches have previously stalled. Time separately
from capture. Hybrid exceeded 240 Hz on average in Rose and Lockhouse but
missed 141 and 9 completion deadlines in 10,240 frames respectively.

For explicit exports, reference/render.py produces CPU linear RGB and
reference/refine.py checks paired crops across depth and independent seeds.
The Metal reference has separate transport tests. blender/launch.py runs
Cycles or Eevee via BLENDER with --input and --engine. Logs and captures are
temporary unless you supply --output. Check optical substitutions before comparing.
