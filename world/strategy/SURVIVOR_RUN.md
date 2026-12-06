# Reproducing progressive subtraction

Use the [Progressive setup](PROGRESSIVE.md#reproduction) and [external imports](EXTERNAL_RAY.md#reproduction). Run from `world/strategy` on a ray-capable Mac with the documented Python dependencies, Xcode tools and Blender 4.5.2. Set `BLENDER` for a nonstandard executable path. The original World fingerprint begins `4c11174a`. Each invocation builds opt-in transforms of disposable copies. Sponza defaults to the public import. Supply `--packet` plus the path of an already imported public Sponza packet to avoid fetching it again.

Use an empty temporary `out` folder for compact outputs. Inspect selected images locally and remove the folder on exit. No prior render is required. Run the timed commands alone on stable AC. Only use full two-order results for comparative costs. The explanatory tables in [the study](SURVIVOR.md) name each local mode. Names in other studies differ.

```sh
# One complete native frame after replaying all preceding edits.
python3 -B survivor.py second --modes I64 --still 6 --plate "$out/frame.png"

# Summarize the included measurements without running World.
python3 -B survivor_review.py

# One-order engineering screens. Current audits include additional counters.
python3 -B survivor.py second --frames 4 --orders 1 --table "$out/screen.csv" \
  --modes 'H64 B64 C64 D64 E64 I64 K64 M64 T64 V64 Y64 Z64 R64 J64 A64' --audit 'C64 I64 M64 Z64 J64'
python3 -B survivor.py second --frames 4 --orders 1 --table "$out/lower.csv" \
  --modes 'H64 I64 L64 X64 U64 Q64 W64 P64 O64 I256 O256 J256 P256'

# Opposite orders. Stages, image comparisons and audits run separately from the clock.
python3 -B survivor.py second --modes 'S8 G8 H8 I8 S64 G64 N64 H64 E64 I64 i64 O64 P64 a64 S256 G256 N256 H256 I256 O256 Q256 J256 P256 a256' --frames 4 --images 'H64 S8 G8 I8 S64 G64 I64 O64 P64 a64 S256 G256 N256 H256 I256 O256 Q256 J256 P256 a256' --spot 'I64 P256' --show 'S64 H64 I64 P256' --plate "$out/survivor-kitchen.png" --table "$out/kitchen.csv"
python3 -B survivor.py second --frames 4 --modes 'S16 S64 u64 O64 j64 L64 O256 F256 G256 g256 d256 q256 P256 E256 i256 B256' --stages 'H64 I64 I256 O256 P256' --images 'S64 S16 u64 H64 O64 j64 L64 G256 g256 d256 O256 F256 q256 P256' --table "$out/join.csv"
python3 -B survivor.py second --audit 'S64 N64 H64 E64 I64 O64 S256 G256 H256 I256 O256 F256 d256 P64 a64 B256 E256 i256 g256 q256 P256 a256' --table "$out/kitchen.csv"
python3 -B survivor.py town --frames 4 --modes 'S8 I8 S64 G64 N64 H64 I64 O64 S256 G256 H256 I256 O256 F256 d256 P256 a256 q256' --images 'H64 S8 I8 S64 G64 I64 O64 S256 G256 I256 O256 F256 d256 P256 a256 q256' --audit 'S64 H64 I64 S256 I256 O256 P256 a256' --show 'S64 H64 I64 P256' --plate "$out/survivor-town.png" --table "$out/town.csv"
python3 -B survivor.py sponza --frames 4 --modes 'S8 I8 S64 G64 N64 H64 I64 O64 S256 G256 H256 I256 O256 F256 d256 P256 a256 q256' --images 'H64 S8 I8 S64 G64 I64 O64 S256 G256 I256 O256 F256 d256 P256 a256 q256' --audit 'S64 H64 I64 S256 I256 O256 P256 a256' --show 'S64 H64 I64 P256' --plate "$out/survivor-sponza.png" --table "$out/sponza.csv"
for r in .5 2; do
  python3 -B survivor.py second --frames 4 --modes 'S64 G64 H64 I64 O64 P64' --audit 'S64 H64 I64 O64 P64' --images 'H64 S64 G64 I64 O64 P64' --radius "$r" --table "$out/radius$r.csv"
done
python3 -B survivor_review.py "$out/kitchen.csv" "$out/join.csv" "$out/town.csv" "$out/sponza.csv"

# Revisit postselected extrema via fresh CPU path tracing.
for r in .5 2; do
  python3 -B survivor_extrema.py second --radius "$r" --source "$out/radius$r.csv" --pairs 'S64/O64' --table "$out/extrema$r.csv"
done
python3 -B survivor_extrema.py second --source "$out/join.csv" --pairs 'G256/d256 q256/P256 S64/O64' --table "$out/extrema.csv"

# Instrumented replays. These do not supply any of the frame timings.
python3 -B survivor_linear.py second --modes 'S8 I8 S64 G64 H64 I64 O64 S256 G256 H256 I256 O256 d256 P256 a256 q256' --table "$out/linear.csv"
python3 -B survivor_witness.py second --table "$out/witness.csv"
python3 -B survivor_witness.py second --modes 'O64 H64 I64' --site 7 811 547 --focus 56 --table "$out/focus.csv"
python3 -B survivor_witness.py second --modes 'a256 P256' --site 0 2438 390 --plate "$out/opening.png" --table "$out/narrow.csv"
python3 -B survivor_predicate.py
python3 -B survivor_guard_check.py second --modes 'e64 s64' --table "$out/guard.csv"
python3 -B survivor_guard_check.py second --modes 'j64 u64' --table "$out/allguard.csv"
```

The included half and double radius tables use `small` and `big` respectively. The command above runs each set together. Acquisition separated the timed calls from the untimed diagnostics. Each `--table` path names a timing or standalone result. Optional `--audit`, `--stages` and `--images` write separate suffixed tables. They may also run alone. Keep all desired modes together within each such table. Kitchen's larger audit was collected in disjoint batches then combined by mode and state. A failed earlier q audit caught the absence of its instrument hook. Only the corrected rerun enters that table. The optional lossless two-state animations show selected native crops, slowed to 0.8 seconds per state for inspection at one display pixel per source pixel. They are diagnostics. Playback speed is independent of production frame time.
