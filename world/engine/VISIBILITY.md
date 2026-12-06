# Point depth through overlapping cutouts

The [automatic route](CAMERA.md) uses `--query-maps` on dense inputs. It removes the restarted map's layer limit while retaining the analytic texture footprint. After a rejected closest hit it starts a candidate query one representable depth step before that hit, clamped to the near plane. Only accepted surfaces shorten the search. A miss, accepted first hit or entirely opaque scene needs no candidate walk. All light texels are regenerated. Other rays keep their existing behavior.

After building, run `python3 world/engine/check_query.py`. On 4 December both query and layered paths passed the analytic depth and miss checks through 80 rejected sheets, with a moving cutoff-equality sheet behind the stack, behind a wall, in front and coincident with a rejected sheet. This checks selected depths only. Near-coincident numerical behavior, replay, textured edge quality and the limits on other rays remain open in [World failures](../OPEN.md).

## Earlier stage diagnosis before lighting and gradient changes

M5 Pro, macOS 26.4, native forest, 512² faces, default lighting with camera specialization. Replace layered submission with each ray option. Use `--stages` on 48 poses in four-frame blocks beginning at 137 times the block number modulo 480. This sequence repeats states. Means below omit first use and include the current instance hierarchy build in the map stage. Separate waits change scheduling. Power was AC at both ray screening endpoints and unchecked for layered.

| GPU ms | Map | Return | Camera |
|---|---:|---:|---:|
| Previous layered | 13.617 | .148 | 9.376 |
| Previous restarted rays | 3.358 | .138 | 9.586 |
| Candidate query from near plane, discarded | 4.986 | .140 | 9.368 |
| Closest hit then candidate query | 3.691 | .135 | 9.395 |

The retained map stage took 27% of layered time and 110% of restarted time. Mean submitted raster triangles including camera fell from 100.83 million to 17.93 million for both ray routes. Traversal still sees the whole translated scene. Sampled Metal allocation stayed at 5,551 MB.

Godot 4.7.2 Metal Forward+ has no matched split clock here, so a stage ratio is unavailable. Its Fast AC run averaged 42.556 ms over the same 48 native completions including first use, with different lighting and all intervals late. See the [external configuration](../../benchmarks/aspect-world/third-party/RESULTS.md) and [paired whole completions and physical comparisons](../RESULTS.md). Independent physical error cannot be inferred from these stage measurements or the depth fixture.

## Rejected camera ordering

Opaque first, then cutouts by current forward centre depth, cost another 0.03–0.08 ms of host work with unchanged geometry. On AC, native packet 0–47 serialized means including first were 14.404 → 14.414 ms with specialized restarted rays, 14.384 → 13.949 in reverse test order and 14.588 → 14.407 with query maps. Godot Fast took 43.960 ms (about 3× either World route, different lighting). All missed every historical deadline. Ordering changed mixed pixels by up to 146 codes. Moving an opaque triangle onto an earlier accepted cutout flipped 1,036,800 pixels by up to 219 codes. Discarded the implementation.

Across both orders and map paths, pooled Cycles spatial/change RMS rounded to 37.89/41.43 on mixed 0–1 and 36.64/44.09 on 31–32. Godot Fast scored 38.04/45.13 and 37.34/52.24. Reference half-differences were 11.28/15.47 and 11.17/15.76. Separate captures used the full prefix. Original-order query and restart RGB hashes agreed except at 32. See the [common comparison](../RESULTS.md) for reference limits.
