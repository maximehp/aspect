#!/bin/zsh
set -eu
cd "${0:A:h}"
echo 'Terry Hearst · Marble Game'
echo 'Return for World hard rays, a for authored compatibility, g for original Godot, c for the CPU copy bridge.'
export ASPECT_HARD_RAYS=0
unset ASPECT_LIGHTING
read -r choice
case "$choice" in
  g|G|godot) args=(--mode godot); export ASPECT_NATIVE_ONLY=1 ;;
  c|C|copy) args=(--mode aspect) ;;
  a|A) args=(--mode aspect --native) ;;
  *) args=(--mode aspect --native); export ASPECT_HARD_RAYS=1 ;;
esac
echo 'Choose Play → First Gems. Move with WASD, look with the mouse, jump with Space and pause with Esc.'
exec python3 -B world/adapters/godot/launch.py "${args[@]}" "$@"
