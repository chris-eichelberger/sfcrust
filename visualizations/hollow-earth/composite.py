"""Joins the panels that composite.sh renders into one 4K picture or video.

    blender -b --factory-startup --python composite.py -- --still 900
    python3 composite.py --panels      # the size of a panel, and the curves

Panels are placed pixel for pixel, never scaled.
"""

import argparse
import os
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

# left to right, top row first
CURVES = [
    ["rowmajor", "zorder", "hilbert", "peano", "hexagon"],
    ["gosper", "dragon", "twindragon", "triangle", "sierpinski"],
]
WIDTH, HEIGHT = 3840, 2160
GAP = 10            # between panels
FOOTER = 82         # below them, for the credits
PANEL_W = (WIDTH - GAP * (len(CURVES[0]) - 1)) // len(CURVES[0])
PANEL_H = (HEIGHT - FOOTER - GAP * (len(CURVES) - 1)) // len(CURVES)
CREDIT = ("Earth: NASA Earth Observatory (Blue Marble Next Generation)   |   Relief: NASA Earth Observatory, "
          "GEBCO_08 Grid   |   Stars: NASA/Goddard Space Flight Center SVS")


def parse():
    p = argparse.ArgumentParser(prog="composite.py")
    p.add_argument("--panels", action="store_true", help="print the size of a panel and the curves, and stop")
    p.add_argument("--frames", type=Path, default=HERE / "out" / "composite", help="holds a directory for each curve")
    p.add_argument("--seconds", type=float, default=60)
    p.add_argument("--fps", type=int, default=30)
    p.add_argument("--still", type=int, metavar="FRAME", help="make a picture of this frame, FRAME.png in --frames")
    p.add_argument("--encode", type=Path, metavar="MP4", help="make a video of all frames")
    inside = "--" in sys.argv  # run by Blender
    return p.parse_args(sys.argv[sys.argv.index("--") + 1:] if inside else sys.argv[1:])


def build(args, numbers):
    """The panels' frames `numbers`, side by side, as frames 1 and on."""
    import bpy
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    render = scene.render
    render.fps = args.fps
    render.resolution_x, render.resolution_y = WIDTH, HEIGHT
    render.resolution_percentage = 100
    scene.view_settings.view_transform = "Standard"
    scene.frame_start, scene.frame_end = 1, len(numbers)
    strips = scene.sequence_editor_create().strips

    files = [f"{n:05d}.png" for n in numbers]
    curves = [(curve, row, col) for row, line in enumerate(CURVES) for col, curve in enumerate(line)]
    for channel, (curve, row, col) in enumerate(curves, start=1):
        folder = (args.frames / curve).resolve()
        missing = [f for f in files if not (folder / f).exists()]
        if missing:
            raise SystemExit(f"{len(missing)} frames are missing from {folder}, the first is {missing[0]}")
        strip = strips.new_image(curve, str(folder / files[0]), channel, 1, fit_method="ORIGINAL")
        found = strip.elements[0].orig_width, strip.elements[0].orig_height
        if found != (PANEL_W, PANEL_H):
            raise SystemExit(f"{folder}: frames are {found[0]}x{found[1]}, not {PANEL_W}x{PANEL_H}")
        for f in files[1:]:
            strip.elements.append(f)
        strip.frame_final_duration = len(files)
        strip.blend_type = "ALPHA_OVER"
        # offsets are from the center of the picture to the center of the panel
        strip.transform.offset_x = col * (PANEL_W + GAP) + PANEL_W / 2 - WIDTH / 2
        strip.transform.offset_y = HEIGHT / 2 - row * (PANEL_H + GAP) - PANEL_H / 2

    text = strips.new_effect("Credits", "TEXT", len(curves) + 1, 1, length=len(files))
    text.text = CREDIT
    text.font_size = 28
    text.color = (0.59, 0.64, 0.71, 1)
    text.location = (0.5, FOOTER / 2 / HEIGHT)
    text.anchor_x, text.anchor_y, text.alignment_x = "CENTER", "CENTER", "CENTER"
    text.use_shadow = False
    text.blend_type = "ALPHA_OVER"
    return scene


def main():
    args = parse()
    if args.panels:
        return print(f"{PANEL_W}x{PANEL_H}", *(c for line in CURVES for c in line))
    import bpy
    if args.still:
        render = build(args, [args.still]).render
        render.image_settings.file_format = "PNG"
        render.image_settings.color_mode = "RGB"
        render.filepath = str((args.frames / f"{args.still:05d}.png").resolve())
        bpy.ops.render.render(write_still=True)
    if args.encode:
        render = build(args, range(1, round(args.seconds * args.fps) + 1)).render
        render.image_settings.media_type = "VIDEO"
        render.image_settings.file_format = "FFMPEG"
        render.ffmpeg.format = "MPEG4"
        render.ffmpeg.codec = "H264"
        render.ffmpeg.constant_rate_factor = "HIGH"
        render.ffmpeg.gopsize = args.fps
        render.use_file_extension = False
        render.filepath = str(args.encode.resolve())
        bpy.ops.render.render(animation=True)


try:
    main()
except BaseException:
    traceback.print_exc()
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(1)  # Blender would otherwise report success
