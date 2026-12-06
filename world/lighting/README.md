# Direct visibility and donor lighting

See the [forest physical diagnosis](FOREST.md) for the two integrated fixes and direct-ray control. See [World results](../RESULTS.md) for current automatic selection.

See the [directional sky comparison](SKY.md) for the rejected escape estimate, Godot results and moving-edge checks.

Earlier December tests used layered raster and traced donors by default. Ray-generated maps trade repeated geometry projection for a fixed number of light directions. With eight points and 256² maps, earlier M5 Pro warm intervals moved from 22.47 to 14.98 ms in woodland, 9.44 to 8.68 ms in Kitchen and 4.01 to 4.58 ms in Grey & White. Choose by measured geometry and lighting demand.

Depth equivalence failed. Two woodland poses disagreed on hit presence at 600 texels and RGB differences reached 167 codes. Alpha-tested direct rays improved motion slightly while worsening spatial error and raising time from 36.51 to 54.79 ms. Plane repair can miss blockers even when every tap agrees. Check bias, seams, ties, mips, cutout overflow and transmission independently. Sparse diffuse donors also leak through blockers.

After building the player, run the following from the checkout root. The scratch wrapper removes images and logs when the command ends.

```sh
python3 world/lighting/ggx.py
python3 world/benchmark/scratch.py python3 "$PWD/world/lighting/check.py" images images.json
```

[Map comparisons](maps/study.py) take a directory containing generated base and eight woodland packets. The images phase regenerates Cycles references. Use a separate output path per phase. See [benchmark setup](../benchmark/README.md).
