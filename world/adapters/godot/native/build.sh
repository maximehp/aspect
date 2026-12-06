#!/bin/sh
# Invoked only inside the disposable adapter project. Generate the ABI header
# with exactly the executable which loads this extension.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
godot=$1
project=$2
[ "$("$godot" --version)" = "4.7.2.stable.official.ed1daf0bf" ] || { echo "Expected pinned Godot 4.7.2" >&2; exit 1; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' INT TERM HUP
cd "$tmp"
"$godot" --headless --dump-gdextension-interface
xcrun clang++ -dynamiclib -std=c++17 -O3 -fobjc-arc -fobjc-arc-exceptions -fvisibility=hidden -Wall -I. \
    "$here/extension.mm" -framework Cocoa -framework Metal -framework MetalKit -framework QuartzCore -framework ImageIO -lz \
    -o "$project/libaspect.dylib"
cp "$here/aspect.gdextension" "$project/"
cp "$here/bridge.gd" "$project/aspect_bridge.gd"
