# Queue verification and Grey transfer

Use with [complete Town, Kitchen and Sponza results](COLLECTIVE.md), the [earlier external screen](EXTERNAL_CURRENT.md), its [physical criteria](EXTERNAL_PROTOCOL.md) and the [fourth public check](QUEUE_GREY.md). The last protocol was fixed after the discovery survey but before measuring these Grey candidates, SHA-256 `795ae33cd3b62ee18ca599f5ef73a95fe1a7bc78e0d78e44d8ead289fa4fadbf`. All scenes are public development adaptations. None is unseen validation.

## Grey on battery

Apple M5 Pro, source `5524589809c8f921`, native 3840 × 2160. Each sweep changes camera, translations, materials and two finite spheres over the same four poses. The two orders reverse the configuration order. Every endpoint reported battery, so keep these diagnostics separate from earlier AC clocks. Mean ms and completed FPS span the first update through final offscreen completion, including first draw, preparation, rejected work, output and gaps. No presentation, input latency or sustained distribution was measured. For the estimated lifetimes add mean pre-frame startup divided by frame count. The [aggregates](queue_grey.csv) include distributions over eight frames, assembly, host update, GPU service, both order means, first completion, sampled process and Metal memory and physical errors.

| Direct route at 64 | Mean ms (FPS) | p95 ms | GPU ms | Device MB | 64-frame ms (FPS) | 3,600-frame ms (FPS) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary hardware | 215.45 (4.64) | 245.84 | 214.55 | 164 | 219.61 (4.55) | 215.53 (4.64) |
| Previous 36 | 125.40 (7.97) | 140.90 | 124.42 | 201 | 134.28 (7.45) | 125.56 (7.96) |
| Persistent 46 | 133.84 (7.47) | 152.21 | 132.93 | 232 | 142.86 (7.00) | 134.00 (7.46) |
| Fused F | 114.39 (8.74) | 131.16 | 113.39 | 369 | 127.75 (7.83) | 114.63 (8.72) |
| Clear C | 118.07 (8.47) | 136.41 | 117.12 | 201 | 127.01 (7.87) | 118.23 (8.46) |
| Combined D | 114.31 (8.75) | 133.01 | 113.40 | 369 | 127.62 (7.84) | 114.55 (8.73) |

F and D use the 36 compiler and admit 192,772 partial requests per four poses with no overflow. Peak demand is 50,277, below even the normal 65,536-slot limit. The test reserves 524,288 like Sponza. The additional 168 MB is a capacity cost. F pays 280 ms for one-time compilation and 855 ms total before first update. Its mean gives 1.88× against hardware, but only 1.10× over 36. Their ordering reverses between passes. C uses five directions on qualifying clear support. Its lower startup leaves it marginally ahead over 64 frames. Cache state, short tracks and changing power limit attribution. Preserve 36. There is no evidence here to select the new variants automatically.

All six pass working only on the first two images. Their spatial / signed-change display RMS round to 7.40 / 9.34 against two independent 16-path Cycles draws, split 1.90 / 2.42. The registered crop peak remains 147 against two 64-path CPU draws. Compared to 36, F changes 9,000 pixel-frames and D changes 245,479, both by at most one code. The largest F change at pose zero (222,2) moves red 100 to 99. Both independent 256-path CPU halves give 99/100/101 there. The largest D change at (415,0) raises blue 197 to 198, moving away from 183/190/197 in both halves. This last check was supplemental, adapting the crop to keep all four guard rows below the top edge. Neither selected site nor these aggregate gates establish equivalence, convergence or a general improvement.

On AC the [previous source](EXTERNAL_CURRENT.md) took 118.87 ms (8.41 FPS) on 36 and 123.30 (8.11) on 46 at 64. Its cheaper 36/16 already passed working at 40.98 (24.40). Earlier Godot point at 9.43 (106.08) fails all finite tiers. Cycles 8 on MetalRT at 832.47 (1.20) reaches strict, with lower spatial / change errors of 4.90 / 5.93. These application clocks use different optics and completion, and the reference shares Cycles assumptions. No cross-power speed ratio or equivalent-quality external result is available.

## Kitchen routing and delivery

The previous `65921d670f10` and current `5524589809c8` builds matched at pose zero on the default point packet and unqueued direct 36 and 46 at 16 sites. Four incompatible requests were rejected, including method 45 and invalid capacity and ring settings. Both checks were native and untimed.

Inline, serial, split and fused partial evaluation agreed byte for byte on the 16-site sequence 0, point-only edit, 6, 0. With one slot, attempts were 22,518 / 0 / 31,796 / 22,518, with 1 / 0 / 1 / 1 reservations. The resulting stores agreed with unqueued 36 in this run. Two additional mixed secondary frames at four ordinary and four donor sites matched between inline and fused.

For a separate four-site test, compare the production combined path with a disposable build that marks actual onward calls independently of the primary eligibility bits. Instrument the fused list traversal and atomically mark each native destination. In both direct and isolated diffuse configurations at pose zero, delivered entries and unique destination counts agreed with attempts. There were no out-of-bounds or duplicate writes. With sufficient capacity, stores agreed with production. All three diffuse tests reached 56,372,674 secondary calls after early skips. **None enabled either new primary shortcut.** Direct controls had no such calls.

| Compiler | Delivered primary entries | Secondary requests with unresolved shape after shortcuts | Secondary requests otherwise eligible for the partial queue |
| --- | ---: | ---: | ---: |
| 36 | 22,518 | 56,307,521 | 92 |
| 44 | 22,536 | 27,525,701 | 103,183 |
| 46 | 24,163 | 27,539,387 | 101,643 |

These counts include illuminated donor hits regardless of camera visibility. Earlier [hidden and offscreen classification](EXTERNAL_CURRENT.md#routing-and-actual-hidden-consumers) measures that distinction separately. No diagnosis here proves correct radiance, ordered contacts, hidden acceleration or more than one queued light at a pixel. Direct Cycles and point Godot cannot validate the full secondary operation.

**One-slot overflow is order sensitive.** With the four-site combined rule, production and instrumented stores differed at two pixels by one code. A follow-up read the destination bitset after each completion. Three repeated launches selected (8,64), (0,64), then (8,64). Each store differed from ordinary clear-only fallback just at its actual winner by one code. Switching winners reproduced the two-pixel difference in magnitude. This establishes a cause of nondeterminism under capacity pressure. The first pair did not record both winners. Test deterministic admission or a whole-batch fallback before relying on stability with undersized queues.

## Reproduce

Use the [public setup](EXTERNAL_RAY.md#reproduction). From this directory, the staging commands copy only the public inputs listed by the first. Keep the three relative SDK links when copying the list. Choose a new output path. The commands discard build and capture scratch.

```sh
python3 -B check_signed.py list --domain second
python3 -B check_signed.py imports --domain second
python3 -B check_signed.py queue --domain second
python3 -B check_signed.py queue-grey --domain second --table /path/to/new.csv
python3 -B check_queue.py --overflow
```

The first native check runs `collective.py check second --modes N16` and [independent routing controls](check_queue.py) on Kitchen. The second stages the same public inputs and selects adapted Grey. It requires Blender 4.5.2 with Cycles MetalRT for fresh physical references. The final command checks overflow independently in disposable scratch. Godot 4.7.2 Forward+ Fast and Cycles 8 application clocks are reusable from the earlier screen. No third-party application here consumes the same supplied support. See the [equal-input study](FAIR.md) for component attribution.

The final 270-file local stage passed Python syntax, imports, the double-precision fixture, aggregate reviews and historical source restoration to `65921d67` and `8de63749`. A separate clean installation and independent end-to-end rerun remain open. Review [provenance](../../sdk/PROVENANCE.md) before distribution.
