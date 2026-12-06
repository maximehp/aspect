#!/bin/zsh
# Called by Launch.command with a disposable TMPDIR.
set -eu
here=${0:A:h}
input=$1
shift
run=${ASPECT_SCRATCH:?Use Launch.command}
python_env() {
        py=(python3)
        if [[ -n "${ASPECT_PYTHON:-}" ]]; then
            py=("$ASPECT_PYTHON")
        elif ! python3 -c 'import numpy,PIL' 2>/dev/null; then
            uv=$(command -v uv || true)
            [[ -n "$uv" ]] || uv=/opt/homebrew/bin/uv
            [[ -x "$uv" ]] || { echo 'Set ASPECT_PYTHON to Python with NumPy and Pillow.'; exit 1; }
            py=("$uv" run --offline --no-project --with numpy --with pillow python)
        fi
}
if [[ "$input" == --woodland || "$input" == --forest ]]; then
    echo "Generated triangle environments retired. Choose an external scene or use the live game adapter." >&2
    exit 2
fi
scene=${input:A}
case "${scene:e:l}" in
    gltf|glb)
        python_env
        "${py[@]}" "$here/import_gltf.py" "$scene" "$run/import"
        scene="$run/import/scene.json";;
    json) ;;
    *) echo 'Choose .gltf, .glb or a converted scene.json'; exit 1;;
esac
if (( $# == 0 )) || [[ "$1" == --default ]]; then
    if (( $# )); then shift; fi
    defaults=("${(@f)$(<"$here/default.args")}")
    set -- "${defaults[@]}" "$@"
fi
# Keep benchmark binaries stable when a window opens during development.
mkdir "$run/engine"
cp "$here/engine/"{*.h,*.metal,world.mm,build.sh} "$run/engine/"
sh "$run/engine/build.sh"
player="$run/engine/world"
echo 'Space plays or pauses. Drag to look. WASD moves, Q/E changes height.'
echo '1/2 selects a light. N cycles all lights. IJKL moves it, O/P changes height.'
echo 'Tab selects a mesh group. Arrows move it, comma/period changes height.'
echo 'Brackets change roughness. B toggles return. R resets edits. Esc exits.'
"$player" --scene "$scene" --out "$run/player" --window "$@"
