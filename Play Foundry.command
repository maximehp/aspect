#!/bin/zsh
set -eu
cd "${0:A:h}"
py=("${ASPECT_PYTHON:-python3}")
if ! "${py[@]}" -c 'import numpy,PIL' 2>/dev/null; then
    py=(/opt/homebrew/bin/uv run --offline --no-project --with numpy --with pillow python)
fi
echo 'Meridian Foundry · Space animates or pauses the eclipse. Drag to look, WASD moves, Q/E changes height.'
echo 'Tab selects an assembly. Arrows move it. N selects a light, IJKL moves it. R resets. Esc exits.'
exec "${py[@]}" -B world/compiler/gallery/foundry_study.py --play "$@"
