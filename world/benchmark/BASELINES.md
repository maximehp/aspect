# Reusable World clocks

4 December 2026. M5 Pro, macOS 26.4 build 25E246, AC at both ends. Native 3840 × 2160, depth one, prefix from zero, including first use and completion gaps, excluding setup, capture and display. The [lookup](comparison.py) reads the means in ms below. [World results](../RESULTS.md) gives FPS, differences, tails, motion and uncertainty. Input digest is SHA-256 of UTF-8 Python `json.dumps(reference.inputs(scene),sort_keys=True)` substituting the ordered frames digest for overrides. See the [protocol](README.md#comparison-protocol) before reuse.

Previous automatic World source digest starts `f0ab005837fa7bd5` using the same rule on `run.files(engine)`. It uses the default automatic camera and shadow choice. Means are rounded to the precision of the integrated report. Earlier faster build `d272fd248bac8aec` uses `--reflect --normals --glass --layered --ray-donors` and adds `--specialize-camera`. On trail the faster option also replaces `--layered --ray-donors` with `--ray-maps`, which changes visibility. Earlier trial variation matters. Godot 4.7.2 stable Metal Forward+ Fast (player digest prefix `c4bdda1379a904f7`) uses different shadows, constant ambient, no comparable glass and a separate device drain. See [external configuration and replay failures](../../benchmarks/aspect-world/third-party/RESULTS.md). A timing ratio alone cannot establish equivalent quality.

| Packet | Input digest | Count | Previous automatic | Faster option | Godot 4.7.2 Fast |
|---|---|---:|---:|---:|---:|
| first | 723a5f7dbb813ec66f18f7d34d8af746d4ed705f2217fd2541622490fab914fc | 64 | 1.98 | 1.8304 | 4.496172 |
| first-jumps | 87378f99d3755b53efc7eb3d6409d10b5849ea97f9bc2610d10908a86bb6b8c7 | 128 | 1.87 | 1.5653 | 4.206016 |
| second | 33ecc1ca35196df1015763d3b3943a3c54e21f574c1f0fb22ce7bce0f020fd57 | 64 | 3.54 | 3.2099 | 5.613922 |
| second-jumps | fabd22e635e662853c2d1e43d155eb62948e5e576c45fe192e5286b9f48da1fd | 128 | 3.34 | 3.0657 | 5.472164 |
| trail | 31d0d8f73863960f1004e3f27b73844511608661974eaa5a33395e8d48ab006a | 48 | 15.46 | 14.49 | 43.96 |
| trail-mixed | def1d7a26709d746bfa276eada4dfbe1601d593a706e268713d6ee1a544a8351 | 48 | 15.27 | 13.34 | 42.556 |
| trail-jumps | 87a75addbaa64a1815543adb47768d44f7ca55652b985db36b3326b4d7a4d951 | 48 | 14.83 | 13.14 | 41.573 |
| fixture | 36c84ffd11a86f7b3e82a721a0a91167bdecf5b7fd396cfa37546943367446dd | 48 | 2.5495 | – | 3.6565 |
| base | 546a9d4814af6f844117f456906211d235e3063583d264cef0b08a5e34f5f4ad | 48 | 7.4655 | – | 12.086708 |
| canopy | 564c476deb9db5bc55ad16439988bc658c6b038245e06c53f149578f28c166f3 | 48 | 11.7012 | – | 27.747458 |

The last three are garden.py cases. No earlier faster control is recorded. See [tree scaling](GEOMETRY.md#tree-count) for settings and gaps.

Godot Fast missed 30/64 and 64/64 indoors. First and maximum were 23.557 and 27.583 ms. Subsequent mean / maximum were 4.194 / 5.928 and 5.265 / 8.087. Independent permutations missed 28/128 and 128/128, first 19.235 / 23.832, subsequent means 4.088 / 5.328 and maxima 5.553 / 7.835. See the external table for trail tails.

## Historical physical context for routine output

Separate captures, display RGB RMS against Cycles. Smooth and jump refer to 0→1 and 31→32 within the named stream. Common scores for independent permutations and ordinary trail remain missing. Repeat after conversion changes.

* first — Earlier full 15.18/12.48 and 15.50/19.64, automatic f0ab0058 15.18/12.47 and 15.49/19.63, Fast 24.50/15.43 and 28.98/27.75, reference half disagreement 5.97/5.77 and 6.21/8.39.
* second — Earlier full 16.98/14.82 and 17.96/22.18, automatic f0ab0058 16.98/14.82 and 17.97/22.18, Fast 35.61/16.73 and 40.76/33.84, reference half disagreement 8.27/7.25 and 8.14/10.58.
* trail-mixed — Earlier full 37.97/41.50 and 36.71/44.16, previous restart 37.89/41.43 and 36.64/44.09, automatic f0ab0058 36.69/39.85 and 35.38/41.81, Fast 38.04/45.13 and 37.34/52.24, reference half disagreement 11.28/15.47 and 11.17/15.76.
