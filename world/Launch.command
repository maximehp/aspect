#!/bin/zsh
set -eu
here=${0:A:h}
assets=$here/../benchmarks/aspect-world/assets
if (( $# == 0 )); then
    choice=$(osascript -e 'set pick to choose from list {"Grey & White Room", "Country Kitchen", "Truck Town", "Open glTF, GLB or scene.json…"} with title "Aspect World" with prompt "Choose a world" default items {"Grey & White Room"}' -e 'if pick is false then return ""' -e 'return item 1 of pick')
    case "$choice" in
        'Grey & White Room') set -- "$assets/first/scene.json";;
        'Country Kitchen') set -- "$assets/second/scene.json";;
        'Truck Town') set -- "$assets/town_view/scene.json";;
        'Open '*) set -- "$(osascript -e 'POSIX path of (choose file with prompt "Choose glTF, GLB or scene.json")')";;
        *) exit 0;;
    esac
    set -- "$@" --default
fi
exec python3 -B "$here/benchmark/scratch.py" --here /bin/zsh "$here/play.zsh" "$@"
