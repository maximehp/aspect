#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mkdir "$1"
cd "$1"
cp "$here"/../player/*.{gd,txt,godot,tscn} "$here/present.gdextension" .
"$GODOT" --headless --dump-gdextension-interface
xcrun clang++ -std=c++17 -O2 -fobjc-arc -dynamiclib -I. "$here/present.mm" -framework AppKit -framework Metal -framework QuartzCore -o present.dylib
