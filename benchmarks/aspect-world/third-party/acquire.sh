#!/bin/bash
# Run in a fresh temporary directory. Leave signature and Gatekeeper policy intact.
set -euo pipefail
test ! -e Godot.app
f=Godot_v4.7.2-stable_macos.universal.zip
base=https://github.com/godotengine/godot-builds/releases/download/4.7.2-stable
test ! -e "$f"
curl -fLsS "$base/$f" -o "$f"
curl -fLsS "$base/SHA512-SUMS.txt" -o SHA512-SUMS.txt
echo "c58a24e31d720be9d62f60cb5627c4e695fb72f21b0cfe1bc9ccaa9a3b3ba63e  $f" | shasum -a 256 -c
grep " $f$" SHA512-SUMS.txt | shasum -a 512 -c
ditto -xk "$f" .
codesign --verify --deep --strict --verbose=2 Godot.app
spctl -a -vv Godot.app
Godot.app/Contents/MacOS/Godot --version
