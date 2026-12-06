#!/bin/sh
# Run from world/strategy in the documented Python environment.
# Only scalar tables leave scratch. Supply a new destination directory.
set -eu
test "$#" = 1 || { echo 'usage: sh surviving_screen.sh NEW_DIRECTORY' >&2; exit 2; }
mkdir "$1"
out=$(mktemp -d "${TMPDIR:-/tmp}/aspect-surviving.XXXXXXXX")
trap 'python -c "import shutil,sys;shutil.rmtree(sys.argv[1])" "$out"' EXIT
trap 'exit 1' HUP INT TERM
python surviving_test.py
python surviving.py town --audit 'g64 y64 u64 v64 d64 x64 n64 j64 k64 i64 a64 b64 c64 e64 t64 r64 f64 l64 r16 g16 y16 r256 g256 y256' --verify 'g64 y64' --table "$out"/town.csv
python surviving.py second --audit 'g64 y64 r64 u64 j64 k64 x64 a64 c64 r16 g16 y16 r256 g256 y256' --verify 'g64 y64' --table "$out"/second.csv
for x in secondary indirect; do python surviving.py second --$x --secondary-only --audit 'g64 r64 y64' --verify g64 --table "$out"/$x.csv; done
for x in town second; do python surviving.py $x --images 'H64 g64 S64 N64 r64 a64 j64 u64 y64' --plate "$out"/$x.png --table "$out"/$x.csv; done
python surviving.py town --modes 'S16 S64 S256 N64 H64 r64 t64 a64 b64 c64 e64 l64 f64 i64 j64 k64 n64 d64 u64 v64 g64 x64 y64 r16 g16 y16 r256 g256 y256 z16 z64 z256 n16 n256' --stages 'H64 a64 j64 u64 g64 y64' --table "$out"/town.csv
python surviving.py second --modes 'S16 S64 S256 N64 H64 r64 a64 c64 j64 k64 d64 u64 g64 x64 y64 r16 g16 y16 r256 g256 y256 z64 n64' --stages 'H64 g64 y64' --table "$out"/second.csv
python surviving.py sponza --modes 'S64 N64 H64 r64 g64 y64' --audit 'g64 y64 r64' --table "$out"/sponza.csv
python surviving.py second --modes 'z256 y256 g256 n256' --audit 'z256 n256' --table "$out"/secondhigh.csv
python surviving.py second --images 'z256 H64 y256' --plate "$out"/high.png --table "$out"/secondhigh.csv
for x in secondary indirect; do python surviving.py second --$x --secondary-only --modes 'H64 r64 g64 y64' --compare 'H64 r64 y64 g64 g64' --table "$out"/$x.csv; done
for x in town second; do test "$x" = town && modes='z16 z64 z256 n16 n256' || modes='z64 n64'; python surviving.py $x --audit "$modes" --table "$out/${x}matched.csv"; done
python surviving.py second --secondary --secondary-only --compare 'h64 h64 H64 H64 g64 g64' --table "$out"/repeat.csv
python surviving_reduce.py "$out" "$1" town second sponza secondary indirect townmatched secondmatched secondhigh repeat
