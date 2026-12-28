#!/usr/bin/env bash
# Renders ten curves side by side in one 4K video:
#   ./composite.sh [NAME] [scene.py options]
# Each panel is rendered at its full size by render.sh, into out/NAME/CURVE;
# then composite.py joins them into out/NAME.mp4 (default NAME: composite).
# Run it again after an interruption to finish the rest.
set -euo pipefail
cd "$(dirname "$0")"
name=composite
if [[ $# -gt 0 && $1 != --* ]]; then name=$1; shift; fi

compose() { blender -b --factory-startup --python composite.py -- "$@"; }
mkdir -p "out/$name"
read -r size curves < <(python3 composite.py --panels)
for curve in $curves; do
  echo "$(date +%T) $curve"
  FRAMES_ONLY=1 ./render.sh "$name/$curve" --curve "$curve" "$@" --panel --size "$size"
done
echo "$(date +%T) joining the panels"
seconds=60 fps=30 previous=
for arg in "$@"; do
  case $previous in --seconds) seconds=$arg ;; --fps) fps=$arg ;; esac
  previous=$arg
done
compose --frames "out/$name" --seconds "$seconds" --fps "$fps" --encode "out/$name.mp4" \
  > "out/$name/encode.log" 2>&1 || { echo "joining failed; see out/$name/encode.log" >&2; exit 1; }
echo "out/$name.mp4"
