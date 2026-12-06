# Development worlds

Use the [packet contract](../INPUT.md). All distributed worlds are development inputs. The original town camera missed moving geometry in sparse checks. Use town_view.

## Attribution and changes

* [The Grey & White Room](first/LICENSE.txt) by Wig42 and [Country Kitchen](second/LICENSE.txt) by Jay-Artist are [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). Preserve credits, notices, links and modification history with derivatives. These are adaptations of Benedikt Bitterli's [Mitsuba distributions](https://benedikt-bitterli.me/resources/), [first archive](https://benedikt-bitterli.me/resources/mitsuba/living-room.zip) and [second archive](https://benedikt-bitterli.me/resources/mitsuba/kitchen.zip). Original project links are in the attached notices. No endorsement implied. Both undated distribution versions are pinned by the exact archive digests in [SOURCE-SHA256](SOURCE-SHA256). Two HTTPS acquisitions matched. No upstream signatures were supplied.
* [Truck Town](https://github.com/godotengine/godot-demo-projects/tree/281a99f02178db944bcddef39aa694e3bfbe354a/3d/truck_town) by Godot Engine contributors, commit 281a99f02178db944bcddef39aa694e3bfbe354a. Retain [MIT notice](source/town/LICENSE.md) and [credits](source/town/README.md). Only town/model/town_model.gltf, its buffer and two referenced images are used. No separately credited tree, lamp, audio or game scene is imported. Source files and notices matched Git blob IDs in the official recursive tree. SHA-256 pins the downloads. Changes include flattening, texture transcoding and the common motion and lighting below. Carry the notice with either derived packet.
* No CryEngine or restricted testing-only assets are included. Review distribution separately before release.

The two Mitsuba adaptations read scene_v3.xml and every OBJ shape with its world matrix. Authored units are treated as metres. Preserve ordered triangle indices, separate UV/normal seams and object provenance. Flip OBJ V for top-origin sampling. Use inverse transpose normals. Original horizontal FOV and forward seed the view. Replace original illumination, environment and cameras. Omit four kitchen rectangle light shapes. All admitted geometry is two-sided. Retain diffuse or specular RGB or base texture, combine the leaf mask into alpha, and treat conductors and the mirror as metallic. Use square root of authored alpha for roughness when present, otherwise .12 for metal and .67 elsewhere. Missing base defaults to .65 grey. Glass becomes opaque, the kitchen constant opacity mask is omitted, and bump, detailed IOR, transmission, conductor spectra and layered responses are lost. No emission maps or metallic-roughness maps occur in these packets. Compare independent references against these **adapted** operands. Agreement with original art or optics is unverified.

Motion is explicit in [common.py](common.py). World-space translations move named groups of original shapes, with separate frequencies, alongside changing eye, direction, two point positions and intensities, and global linear material tint. Object 0 stays fixed. Jumps enter 32, 48, 64 and each subsequent multiple of 64. The intervening runs are smooth. Independent oscillators share a deterministic clock. This is finite scripted motion with coordinated cuts. It does not establish arbitrary independent edits, collision-free animation, topology replacement or unpredictable inputs. Group membership appears in audit.json and each draw. Mesh splitting, authored shapes, animated groups and unique physical objects are different counts.

## Check or regenerate

Run `python3 verify.py` and `python3 test_import.py` here with NumPy and Pillow.
`python3 rebuild.py` downloads public sources into temporary storage, checks
their hashes, reconstructs all three packets and compares every file. It
removes the downloads and reconstructions on exit. Conversion bytes may vary
with library versions. Use shipped inputs for matched comparisons.
For animated glTF use the [integrated importer](../../../world/README.md).
See [custody](CUSTODY.md) for independent evaluation restrictions.

