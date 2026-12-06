#!/bin/sh
[ "$#" -gt 0 ] || set -- time
exec "${PYTHON:-python3}" -B "$(dirname "$0")/routine.py" "$@"
