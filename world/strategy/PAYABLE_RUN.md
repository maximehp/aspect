# Reproduction of collective positive response

Use the [survivor setup](SURVIVOR_RUN.md) in `world/strategy`, including the public packet imports and Blender 4.5.2. All builds transform disposable copies of World. Names below belong to **payable.py**. See [interpretation](PAYABLE.md) and [prospective gates](PAYABLE_PROTOCOL.md). Default seed shift is zero. Use fresh output names. Preserve only compact results. Run clocks in isolation on stable AC.

```sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

# One complete native frame, including the preceding edits.
python3 -B payable.py second --modes _256 --still 6 --plate "$out/view.png"

# Primary comparisons. Each timing command defaults to both execution orders.
python3 -B payable.py second --frames 4 --modes 'O256 Q256 0256 _256 G256 B256 P256' --table "$out/second.csv"
for s in town sponza; do
  python3 -B payable.py "$s" --frames 4 --modes 'O256 Q256 _256 D256 d256 q256' --table "$out/$s.csv"
done
python3 -B payable.py second --frames 4 --modes 'L256 M256 V256 I256 K256 U256 T256 D256 q256' --table "$out/factors.csv"
python3 -B payable.py second --frames 4 --modes 'S8 _8 O64 _64 D64' --table "$out/low.csv"
python3 -B payable.py second --frames 2 --modes 'S1024 Q1024 R1024' --table "$out/wide.csv"
python3 -B payable.py second --frames 2 --modes 'A1024 G1024' --table "$out/aperture.csv"
python3 -B payable.py second --frames 4 --modes '=256 U256 T256' --table "$out/history.csv"
python3 -B payable.py second --frames 2 --modes 'A1024 Y1024' --table "$out/polar.csv"
python3 -B payable.py second --frames 2 --modes 'S1024 G1024 R1024 Y1024' --table "$out/late.csv"
python3 -B payable.py town --frames 4 --modes E256 --table "$out/cap-town.csv"
python3 -B payable.py second --frames 4 --modes E256 --stages 'O256 Q256 _256 D256' --table "$out/cap-second.csv"

# Replay stored calibration or actually run the candidate probes and selected route.
python3 -B payable_select.py town --table payable_town.csv --allow 'O256 _256'
python3 -B payable_select.py town --pilot --allow 'O256 _256' --plate "$out/selected.png"

# Work, rebound-anchor challenges and independent selected segment replay.
python3 -B payable.py second --audit '=256 6256 _256 U256 T256 Q256 D256' --table "$out/rebind.csv"
PAYABLE_CHECK_DARK=1 python3 -B payable.py second --audit 'A1024 R1024' --table "$out/pages.csv"
for s in town sponza; do
  PAYABLE_CHECK_DARK=1 python3 -B payable.py "$s" --audit '_256 D256' --table "$out/check-$s.csv"
done

# Independent same-launch linear and explicit spherical Cycles image checks.
python3 -B payable.py linear second --modes 'S1024 =1024 Z1024 R1024 A1024 Y1024 G1024 O256 Q256 =256 _256 D256 q256 P256' --table "$out/linear.csv"
python3 -B payable_images.py second --modes 'O256 =256 0256 _256 Q256' --plate "$out/repaired.png" --table "$out/focus.csv"
python3 -B payable_images.py second --modes 'O256 =256 _256 0256 Q256 D256' --focus 757 147 --show 'O256 =256 _256' --plate "$out/correction.png" --table "$out/correction.csv"
python3 -B payable_images.py second --modes 'O256 Q256 _256' --focus 1245 354 --table "$out/peak.csv"
python3 -B payable_images.py second --modes 'S1024 R1024 A1024 Y1024 G1024 S8 _8 S64 _64' --table "$out/deep.csv"
python3 -B payable_images.py second --modes 'O256 _256 D256 U256 T256 P256 q256 G256' --focus 3019 777 --return-check --table "$out/return.csv"
python3 -B payable_images.py town --modes 'O256 _256 Q256 D256 d256 q256 E256' --table "$out/town-images.csv"
python3 -B payable_images.py sponza --modes 'O256 _256 Q256 D256 d256 q256' --table "$out/sponza-images.csv"

# Known fully clear application only, including supplied-moment and quadrature competitors.
for s in second town; do
  python3 -B payable_clear.py "$s" --table "$out/clear-$s.csv"
done
```

Use `--packet` with an already imported public Sponza to avoid repeated downloads. Store a user-selected PNG outside scratch if desired. The shell cleanup removes only that newly created scratch folder. The PNG comparisons with two poses are APNG files. Their playback durations are for inspection only. Audits append a suffix to the table stem and use separate diagnostic builds. Existing result tables with unrelated fingerprints must stay separate.

### Interpreting selectors

The first character is the operation, followed immediately by nominal site count, a power of two. `0256` starts with a zero and `_256` starts with an underscore. Quote the full list. Use 256 for these comparisons except where explicitly varied.

* S, G, O, H, F, d, P and q retain [prior definitions](SURVIVOR.md). S and G also allow long rules. O pays every positive contribution. G and d use stopping heuristics. q draws an ordinary representative per cluster. P also pays selected probes and uses prior contact reduction. Their effective sample counts differ.
* Q uses shared visibility and explicit material on the nominal spiral. `=` changes only material to the four-term corrected model, with U resetting history and T ignoring learned proposals. 6/7 use alternative depth bounds and estimated/exact response. B and D change uncertainty sampling and use four-term or strict six-term response respectively. C is an unverified additional grouped model.
* 0 and underscore use the six-term model at loose or strict held-out tolerance. I and K force complement and direct on the loose path. L reverts to smaller discovery with that model. M uses 30 rather than 62 face slots. V compacts storage. E is the later capped strict experiment.
* Above 256, Q and `=` use 64-site working pages. Z and R share a loose or strict fit over all pages. A adds the early complete query on R. Y applies the 64-point continuous polar control on the admitted whole-clear branch of A. Use A for the corresponding long proof audit. Material audits on long rules require tensor pages. The optional POSITIVE_SHIFT unsigned environment value changes the correction key only. It does not make grouped rank sampling independently randomized.


Set `PAYABLE_CHECK_DARK=1` on an ungrouped short audit to include fully dark early exits among the challenges. It records `extraDarkCalls` alongside the original `darkShape`. Long audits hash one direction per whole exit or active page. Earlier short tables predate explicit conflict counters. They include every disagreement in the recorded witness count or fail on overflow. Current diagnostics count every active conflict and retain up to 256 plus the independent sparse sample for local double checks. The grouped audit also compares its actual output with the ordinary uninstrumented build. A large instrumentation difference invalidates that diagnostic. The saved build field always identifies the uninstrumented source.


The focus, peak and return tables omit repeated full-image metrics already in payable_correction.csv. Regeneration prints the complete fields. Each witness starts with two RGB outputs, then the explicit sphere mean and its two halves for each corresponding pose. In the return table the three `returnSites` in order are state 7 at (811,547), state 7 at (3203,424), state 1 at (3367,1147). The split row stores the mean and halves per site.

To reproduce the failed expression sensitivity diagnostic, in a disposable copy of the grouped observer replace `LiveSet open=allLive(); removeBits(open,u.possible);` with a zero-initialized local followed by `open.w[k]=~u.possible.w[k]` for each word. Similarly construct fixed with `fixed.w[k]=u.possible.w[k]&~u.dark.w[k]`. Leave the actual timed renderer alone. Recheck both the set total and capture comparison. These diagnostic results are disqualified.
