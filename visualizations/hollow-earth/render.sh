#!/usr/bin/env bash
# Renders a whole video: ./render.sh NAME [scene.py options]
#   ./render.sh hilbert --curve hilbert
# Splits the frames among JOBS Blenders (default 3), then joins them into
# out/NAME.mp4. Run it again after an interruption to finish the rest.
# With FRAMES_ONLY=1, it stops short of the video.
set -euo pipefail
cd "$(dirname "$0")"
name=${1:?usage: ./render.sh NAME [scene.py options]}; shift
jobs=${JOBS:-3}
frames_dir=out/$name
mkdir -p "$frames_dir"

# Frames made with other options must not end up in the same video.
if [[ -f $frames_dir/options.txt && "$(cat "$frames_dir/options.txt")" != "$*" ]]; then
  echo "$frames_dir holds frames made with: $(cat "$frames_dir/options.txt")" >&2
  echo "Remove it, or choose another name." >&2
  exit 1
fi
echo "$*" > "$frames_dir/options.txt"

seconds=60 fps=30 previous=
for arg in "$@"; do
  case $previous in --seconds) seconds=$arg ;; --fps) fps=$arg ;; esac
  previous=$arg
done
total=$(python3 -c "print(round($seconds * $fps))")

run() { blender -b --factory-startup --python scene.py -- "$@"; }
pids=()
trap 'kill "${pids[@]}" 2>/dev/null || true' INT TERM
for ((j = 0; j < jobs; j++)); do
  run "$@" --out "$frames_dir" --range $((total * j / jobs + 1)) $((total * (j + 1) / jobs)) \
    > "$frames_dir/job$j.log" 2>&1 &
  pids+=($!)
done
for pid in "${pids[@]}"; do
  wait "$pid" || { echo "a render failed; see $frames_dir/job*.log" >&2; exit 1; }
done
[[ -z ${FRAMES_ONLY:-} ]] || exit 0
run "$@" --out "$frames_dir" --encode "out/$name.mp4" > "$frames_dir/encode.log" 2>&1 ||
  { echo "encoding failed; see $frames_dir/encode.log" >&2; exit 1; }
echo "out/$name.mp4"
