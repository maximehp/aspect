#!/bin/zsh
set -eu
cd "${0:A:h}"
py=("${ASPECT_PYTHON:-python3}")
if ! "${py[@]}" -c 'import numpy,PIL' 2>/dev/null; then
    py=(/opt/homebrew/bin/uv run --offline --no-project --with numpy --with pillow python)
fi
echo 'Analytic Foundry · Space animates, drag to look, WASD moves, Q/E changes height. Esc exits.'
exec "${py[@]}" -B world/compiler/gallery/turned.py --play "$@"
