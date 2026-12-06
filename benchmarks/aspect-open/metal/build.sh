#!/bin/sh
set -eu
d=$(dirname "$0")
out=${1:-$d/player}
if [ "$#" -gt 0 ]; then shift; fi
clang++ -std=c++17 -O3 -fobjc-arc "$@" "$d/main.mm" -framework Metal -framework QuartzCore -framework Cocoa -o "$out"
