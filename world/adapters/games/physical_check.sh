#!/bin/bash
# Called by bench.py in disposable capture scratch. Requires Blender 4.5 and Pillow.
set -euo pipefail
src="$(cd "$(dirname "$0")" && pwd)"
app="${BLENDER_CONTENTS:-/Applications/Blender.app/Contents}"
root="$1"
tmp=$(mktemp -d "$root/cycles.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
trap 'exit 130' INT TERM HUP
render() {
    local dest="$1"
    shift
    "$app/MacOS/Blender" -b --factory-startup --python-exit-code 1 -P "$src/physical.py" -- "$root/audit" "$tmp/$dest" "$@" | tail -16
}
score() {
    local dest="$1"
    shift
    set -- --poses "$root/audit" --pil-python python3 "$@"
    if [[ -d "$root/block" ]]; then
        set -- "$root/block" --labels 'Original Godot' 'Aspect compatibility' 'Aspect enhanced' 'Experimental occlusion' "$@"
    fi
    "$app/Resources/4.5/python/bin/python3.11" "$src/physical_score.py" "$tmp/$dest" "$root/original" "$root/aspect" "$root/physical" "$@"
}
render shell --shell --samples 16
render solid --samples 8
render detail --shell --crops --samples 384 --frames 145 275
render loss --shell --crops --loss --samples 384 --frames 275
control() { render "loss-$1" --crops --loss --frames 275 --samples 128 --seeds 2251 "${@:2}"; }
control direct --shell --direct
control art --art
control block --art --block
control spot-block --art --spot-block
control spot-square --art --spot-square
control open-bulb --art --block --open-bulb
control point-square --art --point-square
score solid
set -- --detail "$tmp/detail" --loss-dir "$tmp/loss"
if [[ -n "${HOUSE_PLATE:-}" ]]; then set -- "$@" --plate "$HOUSE_PLATE"; fi
score shell "$@"
