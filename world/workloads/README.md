# Outdoor workloads

Historical methods only. Generated triangle environments are retired from development, optimization and evaluation. Small fixtures may isolate correctness. Use [real games](../adapters/comparison/README.md) for new results.

[Godot measurements](../../benchmarks/aspect-world/third-party/RESULTS.md) · [Comparison protocol](../benchmark/README.md#comparison-protocol)

Run `world/Launch.command --woodland` or `world/Launch.command --forest`. Both generate disposable scene packets from cached public sources. For a small offline scene use `python3 world/benchmark/routine.py check`.

With a locally built player and an absolute public plant cache, run `sh world/workloads/suite.sh "$ASPECT_PLANTS" base base-jump eight`. This prints timing and removes generated packets and reports. Other cases in [garden.py](garden.py) vary light count, trees, ferns, moving groups and overlap. Use [scratch.py](../benchmark/scratch.py) for manual diagnostics with output paths.

## Scaling failures

On M5 Pro the 6.25-million-triangle woodland averaged 13.02 ms with separate 256² faces, 12.44 ms layered and 35.79 ms tracing direct visibility and donors. At 21 million triangles and 24 points these rose to 166.88, 151.90 and 1079.35 ms. Every measured gap missed the former deadline. Layered and separate faces differed on 22,242 pixels of base pose zero, peaking at 104 codes. Independent draws disagreed by roughly 18 spatial and 19 motion codes RMS.

The 36-million-triangle forest averaged 36.16 ms over 48 changing native poses with layered 1024² maps, sharp reflections and traced donors. Mean GPU service was 33.87 ms. All intervals missed, peaking at 85.09 ms. Peak sampled Metal allocation reached 5.59 GB. Repeat these comparisons at matched quality.

## Inputs and substitutions

[Small Tree 02](https://polyhaven.com/a/tree_small_02) by Rico Cilliers and [Fern 02](https://polyhaven.com/a/fern_02) by Rob Tuytel and Rico Cilliers are [Poly Haven CC0 assets](https://polyhaven.com/license). [Pinned URLs and SHA-256](sources.json) cover the 1K glTF exports, binary geometry, JPEG maps and separate PNG opacity. The downloader rejects changed bytes. Only this exact pair is parsed by the workload builder. For general imports use the [World importer](../import_gltf.py).

The tree keeps full LOD0 geometry, including branch UV1 transformed into the single packet UV channel. Fern catalogue translations are replaced with seeded placements of all four specimens. Copies are rotated and uniformly scaled, then flattened into static triangles. This charges repeated geometry storage. Restored alpha uses a 0.5 cutoff, including conversion of the tree's blend material. ARM green supplies roughness, metal is zero and baked occlusion is omitted. Normal maps use the OpenGL convention. No baked illumination or weather model is supplied. Sky radiance is constant. Lamps are points. The five fins alternate silver and brushed copper. The slab is closed glass. Procedural stone normals perturb the walkway. Floating ornaments isolate object motion from foliage complexity. Intersections and ground penetration can occur. This is a demanding visibility test with stylized surroundings.

The forest adds Poly Haven Shrub 02 and Shrub Sorrel 01 by Rico Cilliers, Mossy Rocks by Kless Gyzen, Forest Ground 04 by Rob Tuytel with adjustments by Rico Cilliers, and Forest Leaves 03 by Dimitrios Savva and Rob Tuytel. See [additional CC0 downloads](trail-sources.json) and [trail construction](trail.py). Free movement has no collision handling.
