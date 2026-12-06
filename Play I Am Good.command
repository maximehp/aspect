#!/bin/zsh
set -eu
cd "${0:A:h}"
echo "I am good · Adrian Bednarek · horror, sudden scares"
echo "Return for World hard rays, a for authored compatibility, g for original Godot, p for experimental indirect lighting."
echo "s tests direct shadows. This overrides authored visibility and can hide gameplay cues in darkness."
echo "Hard rays can leave most of the room nearly black. Opaque lamp housings trap the point lights."
echo "For a playable comparison choose a for authored lighting or g for the original game."
read -r choice
case "$choice" in g|G) mode=original;; p|P) mode=physical;; s|S) mode=shadows;; a|A) mode=aspect;; *) mode=hard;; esac
echo "WASD move · mouse look · Space jump · E interact · R inventory · F equipped flashlight · Esc pause."
echo "Preparing the original project and native gameplay viewport..."
exec python3 -B world/adapters/games/play.py --mode "$mode"
