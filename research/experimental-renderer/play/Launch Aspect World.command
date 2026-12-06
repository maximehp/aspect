#!/bin/zsh
set -eu
exec "${0:A:h}/../../../world/Launch.command" "$@"
