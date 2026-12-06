#!/bin/sh
set -eu
cd "$(dirname "$0")"
xcrun clang++ -std=c++17 -O3 -fobjc-arc -Wall world.mm -framework Cocoa -framework Metal -framework MetalKit -framework QuartzCore -framework ImageIO -o "world.$$"
mv -f "world.$$" world
