"""A hollow Earth whose cells lift off to show the curve that joins them.

    blender -b --factory-startup --python scene.py -- --curve hilbert --still 900

See README.md for the options and render.sh for whole videos.
"""

import argparse
import array
import math
import struct
import sys
from pathlib import Path

import bpy
from mathutils import Euler, Vector

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cells  # noqa: E402

ASSETS = HERE / "assets"
COLOR = ASSETS / "world.topo.bathy.200407.3x21600x10800.jpg"
LAND = ASSETS / "gebco_08_rev_elev_5400x2700.tif"
OCEAN = ASSETS / "gebco_08_rev_bath_5400x2700.tif"
STARS = ASSETS / "starmap_16k.jpg"
CREDIT = ("Earth: NASA Earth Observatory (Blue Marble Next Generation)   |   Relief: NASA Earth Observatory, "
          "GEBCO_08 Grid   |   Stars: NASA/Goddard Space Flight Center SVS")

EARTH_RADIUS_M = 6_371_000
SHELL = 0.94        # inner radius of the tiles, in Earth radii
FLOOR = 4           # how much coarser the floors of cells that are not boxes are
CURVE = 0.90        # radius of the curve's corners with --curve-stays
BALL = 1.7          # size of the balls at the curve's corners, in pipe radii
CAMERA = 7.6        # the camera's distance from the Earth's center
RAMP = [(0.0, "35d0ff"), (0.35, "7a7cff"), (0.7, "ff4fb0"), (1.0, "ffb52e")]


def parse():
    p = argparse.ArgumentParser(prog="scene.py")
    p.add_argument("--curve", default="zorder", help=f"{', '.join(cells.PRESETS)}, a .csv file or an sfcurve spec")
    p.add_argument("--bits", type=int, default=4, help="latitude bits for the presets (4: 32 x 16 cells)")
    p.add_argument("--title", help="caption, if not the preset's")
    p.add_argument("--seconds", type=float, default=60)
    p.add_argument("--fps", type=int, default=30)
    p.add_argument("--turns", type=float, default=1, help="rotations; whole numbers loop seamlessly")
    p.add_argument("--start", type=float, default=-100, help="the longitude that faces the camera at first")
    p.add_argument("--lift", type=float, default=0.42, help="how far cells rise, in Earth radii")
    p.add_argument("--curve-stays", action="store_true", help="leave the curve inside, rather than on its cells")
    p.add_argument("--shrink", type=float, default=0.72, help="size of a risen cell; 1 keeps its true size")
    p.add_argument("--relief", type=float, default=15, help="vertical exaggeration; 0 for a smooth globe")
    p.add_argument("--size", default="1920x1080")
    p.add_argument("--samples", type=int, default=32)
    p.add_argument("--panel", action="store_true", help="a tall panel for composite.sh: closer, and without the credits")
    p.add_argument("--still", type=int, nargs="+", metavar="FRAME", help="render only these frames")
    p.add_argument("--range", type=int, nargs=2, metavar=("FIRST", "LAST"), help="render only this part")
    p.add_argument("--out", type=Path, default=HERE / "out" / "frames")
    p.add_argument("--save", type=Path, help="also save the scene as a .blend file")
    p.add_argument("--encode", type=Path, metavar="MP4", help="make a video of the frames already in --out")
    return p.parse_args(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])


def rgb(hexa):
    """sRGB hex to linear RGBA."""
    c = [int(hexa[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    return [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in c] + [1.0]


def direction(lon, lat):
    lon, lat = math.radians(lon), math.radians(lat)
    return Vector((math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)))


# --- Relief ---------------------------------------------------------------

def read_gray_tiff(path):
    """Width, height and bytes of an uncompressed 8-bit gray TIFF."""
    data = path.read_bytes()
    if data[:4] != b"II*\0":
        raise SystemExit(f"{path}: not a little-endian TIFF")
    at = struct.unpack_from("<I", data, 4)[0]
    tags = {}
    for i in range(struct.unpack_from("<H", data, at)[0]):
        tag, kind, count = struct.unpack_from("<HHI", data, at + 2 + 12 * i)
        size = {3: 2, 4: 4}.get(kind)
        if size:
            where = at + 10 + 12 * i
            if size * count > 4:
                where = struct.unpack_from("<I", data, where)[0]
            tags[tag] = struct.unpack_from(f"<{count}{'H' if size == 2 else 'I'}", data, where)
    if tags.get(259, (1,))[0] != 1 or tags[258][0] != 8 or tags.get(277, (1,))[0] != 1:
        raise SystemExit(f"{path}: not uncompressed 8-bit gray")
    pixels = b"".join(data[o:o + n] for o, n in zip(tags[273], tags[279]))
    return tags[256][0], tags[257][0], pixels


def heights(nx, ny):
    """Meters above sea level at (nx + 1) x (ny + 1) grid corners, south first.

    NASA scaled the land image to 0..6400 m and the ocean image to -8000..0 m.
    """
    w, h, land = read_gray_tiff(LAND)
    _, _, sea = read_gray_tiff(OCEAN)
    reach_x, reach_y = max(1, w // nx // 2), max(1, h // ny // 2)
    out = []
    for j in range(ny + 1):
        y = (1 - j / ny) * h
        rows = [min(h - 1, max(0, int(y) + d)) * w for d in range(-reach_y, reach_y)]
        line = []
        for i in range(nx):
            x = int(i / nx * w)
            at = [r + (x + d) % w for r in rows for d in range(-reach_x, reach_x)]
            line.append((sum(land[a] for a in at) * 6400 + sum(sea[a] - 255 for a in at) * 8000) / 255 / len(at))
        if j in (0, ny):  # a pole is one point
            line = [sum(line) / nx] * nx
        out.append(line + line[:1])
    return out


def surface(cols, rows, res, relief):
    """Positions and normals at the corners of a grid that all cells share, so
    that neighbors meet exactly and the closed globe shows no seams."""
    nx, ny = cols * res, rows * res
    up = [[direction(-180 + 360 * i / nx, -90 + 180 * j / ny) for i in range(nx + 1)] for j in range(ny + 1)]
    if not relief:
        return up, up
    tall = heights(nx, ny)
    k = relief / EARTH_RADIUS_M
    pos = [[u * (1 + k * m) for u, m in zip(*pair)] for pair in zip(up, tall)]
    normal = []
    for j in range(ny + 1):
        if j in (0, ny):
            normal.append(up[j])
            continue
        line = []
        for i in range(nx):
            n = (pos[j][i + 1] - pos[j][i - 1 if i else nx - 1]).cross(pos[j + 1][i] - pos[j - 1][i])
            line.append(n.normalized())
        normal.append(line + line[:1])
    return pos, normal


class Ground:
    """The same surface at any longitude and latitude, for cells that are not
    boxes. Neighbors sample equal points along their border, so they meet too."""

    NX, NY = 1024, 512

    def __init__(self, relief):
        self.k = relief / EARTH_RADIUS_M
        self.tall = heights(self.NX, self.NY) if relief else [[0] * (self.NX + 1)] * (self.NY + 1)
        # as plain tuples, which are quicker to read one by one
        self.normal = [[tuple(n) for n in line] for line in surface(self.NX, self.NY, 1, relief)[1]]

    def at(self, lon, lat):
        """Position, normal."""
        x, y = (lon + 180) / 360 * self.NX, (lat + 90) / 180 * self.NY
        i, j = min(self.NX - 1, max(0, int(x))), min(self.NY - 1, max(0, int(y)))
        x, y = x - i, y - j
        meters = nx = ny = nz = 0.0
        for b, a, w in ((j, i, (1 - x) * (1 - y)), (j, i + 1, x * (1 - y)), (j + 1, i, (1 - x) * y),
                        (j + 1, i + 1, x * y)):
            meters += self.tall[b][a] * w
            n = self.normal[b][a]
            nx, ny, nz = nx + n[0] * w, ny + n[1] * w, nz + n[2] * w
        return direction(lon, lat) * (1 + self.k * meters), Vector((nx, ny, nz)).normalized()


# --- Materials ------------------------------------------------------------

def material(name):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    m.node_tree.nodes.clear()
    return m, m.node_tree.nodes, m.node_tree.links


def earth_material():
    m, n, link = material("Earth")
    image = n.new("ShaderNodeTexImage")
    image.image = bpy.data.images.load(str(COLOR))
    image.interpolation = "Cubic"
    shader = n.new("ShaderNodeBsdfPrincipled")
    shader.inputs["Roughness"].default_value = 0.75
    shader.inputs["Specular IOR Level"].default_value = 0.15
    # the deep ocean is nearly black in the original; lift the shadows a little
    lift = n.new("ShaderNodeGamma")
    lift.inputs["Gamma"].default_value = 0.8
    link.new(image.outputs["Color"], lift.inputs["Color"])
    link.new(lift.outputs[0], shader.inputs["Base Color"])
    link.new(shader.outputs[0], n.new("ShaderNodeOutputMaterial").inputs["Surface"])
    return m


def plain_material(name, color):
    m, n, link = material(name)
    shader = n.new("ShaderNodeBsdfPrincipled")
    shader.inputs["Base Color"].default_value = rgb(color)
    shader.inputs["Roughness"].default_value = 0.9
    shader.inputs["Specular IOR Level"].default_value = 0.1
    link.new(shader.outputs[0], n.new("ShaderNodeOutputMaterial").inputs["Surface"])
    return m


def glow_material(name, color, strength=1.0):
    m, n, link = material(name)
    shader = n.new("ShaderNodeEmission")
    shader.inputs["Color"].default_value = rgb(color)
    shader.inputs["Strength"].default_value = strength
    link.new(shader.outputs[0], n.new("ShaderNodeOutputMaterial").inputs["Surface"])
    return m


def curve_material(pulses, near, far_side):
    """Colored by position along the curve, with a white pulse running along it."""
    m, n, link = material("Curve")
    t = n.new("ShaderNodeAttribute")
    t.attribute_name = "t"
    ramp = n.new("ShaderNodeValToRGB")
    stops = ramp.color_ramp.elements
    while len(stops) < len(RAMP):
        stops.new(0.5)
    for stop, (at, color) in zip(stops, RAMP):
        stop.position, stop.color = at, rgb(color)
    head = n.new("ShaderNodeValue")
    head.name = "Pulse"
    for frame, value in pulses:
        head.outputs[0].default_value = value
        head.outputs[0].keyframe_insert("default_value", frame=frame)
    # how far behind the pulse's head: 1 at the head, 0 a little way back
    behind = n.new("ShaderNodeMath")
    behind.operation = "SUBTRACT"
    link.new(head.outputs[0], behind.inputs[0])
    link.new(t.outputs["Fac"], behind.inputs[1])
    ahead = n.new("ShaderNodeMath")
    ahead.operation = "GREATER_THAN"
    ahead.inputs[1].default_value = 0
    link.new(behind.outputs[0], ahead.inputs[0])
    tail = n.new("ShaderNodeMapRange")
    tail.inputs["From Min"].default_value, tail.inputs["From Max"].default_value = 0, 0.03
    tail.inputs["To Min"].default_value, tail.inputs["To Max"].default_value = 1, 0
    link.new(behind.outputs[0], tail.inputs["Value"])
    pulse = n.new("ShaderNodeMath")
    pulse.operation = "MULTIPLY"
    link.new(ahead.outputs[0], pulse.inputs[0])
    link.new(tail.outputs[0], pulse.inputs[1])
    mix = n.new("ShaderNodeMix")
    mix.data_type = "RGBA"
    colors = [s for s in mix.inputs if s.type == "RGBA"]
    colors[1].default_value = (1, 1, 1, 1)
    link.new(t.outputs["Fac"], ramp.inputs[0])
    link.new(pulse.outputs[0], mix.inputs[0])
    link.new(ramp.outputs[0], colors[0])
    shader = n.new("ShaderNodeEmission")
    link.new([s for s in mix.outputs if s.type == "RGBA"][0], shader.inputs["Color"])
    # Depth cues: the far side is dimmer, and the pipes look round.
    view = n.new("ShaderNodeCameraData")
    far = n.new("ShaderNodeMapRange")
    for key, value in (("From Min", CAMERA - near), ("From Max", CAMERA + far_side), ("To Min", 1.15), ("To Max", 0.12)):
        far.inputs[key].default_value = value
    link.new(view.outputs["View Distance"], far.inputs["Value"])
    facing = n.new("ShaderNodeLayerWeight")
    rim = n.new("ShaderNodeMapRange")
    rim.inputs["To Min"].default_value, rim.inputs["To Max"].default_value = 1, 0.25
    link.new(facing.outputs["Facing"], rim.inputs["Value"])
    strength = n.new("ShaderNodeMath")
    strength.operation = "MULTIPLY"
    link.new(far.outputs[0], strength.inputs[0])
    link.new(rim.outputs[0], strength.inputs[1])
    link.new(strength.outputs[0], shader.inputs["Strength"])
    link.new(shader.outputs[0], n.new("ShaderNodeOutputMaterial").inputs["Surface"])
    return m


# --- Geometry -------------------------------------------------------------

def tile(name, c, r, cols, rows, res, pos, normal, mats):
    """One cell: textured relief on top, plain sides, and a floor at SHELL."""
    i0, j0, side = c * res, r * res, res + 1
    verts, norms, uvs, faces, which = [], [], [], [], []

    def add(p, n, i, j):
        verts.append(p)
        norms.append(n)
        uvs.append((i / (cols * res), j / (rows * res)))

    for j in range(j0, j0 + side):
        for i in range(i0, i0 + side):
            add(pos[j][i], normal[j][i], i, j)
    for b in range(res):
        for a in range(res):
            k = b * side + a
            faces.append((k, k + 1, k + side + 1, k + side))
            which.append(0)

    floor = {}
    start = len(verts)
    for j in range(j0, j0 + side):
        for i in range(i0, i0 + side):
            u = direction(-180 + 360 * i / (cols * res), -90 + 180 * j / (rows * res))
            floor[i, j] = u * SHELL
            add(u * SHELL, -u, i, j)
    for b in range(res):
        for a in range(res):
            k = start + b * side + a
            faces.append((k + side, k + side + 1, k + 1, k))
            which.append(1)

    lon0, lon1 = (-180 + 360 * (c + e) / cols for e in (0, 1))
    west = -direction(lon0 + 90, 0)
    east = direction(lon1 + 90, 0)
    walls = [
        ([(i0 + res, j0 + k) for k in range(side)], lambda i, j: east),
        ([(i0, j0 + res - k) for k in range(side)], lambda i, j: west),
        ([(i0 + res - k, j0 + res) for k in range(side)],
         lambda i, j: direction(-180 + 360 * i / (cols * res), j / (rows * res) * 180)),
        ([(i0 + k, j0) for k in range(side)],
         lambda i, j: -direction(-180 + 360 * i / (cols * res), j / (rows * res) * 180)),
    ]
    for corners, facing in walls:
        start = len(verts)
        for i, j in corners:
            n = facing(i, j)
            add(floor[i, j], n, i, j)
            add(pos[j][i], n, i, j)
        for k in range(res):
            a = start + 2 * k
            faces.append((a, a + 2, a + 3, a + 1))
            which.append(1)

    return tile_mesh(name, verts, norms, uvs, faces, which, mats)


def middle(outline):
    """The centroid of a polygon."""
    x = y = 0
    for (ax, ay), (bx, by) in zip(outline, outline[1:] + outline[:1]):
        cross = ax * by - bx * ay
        x += (ax + bx) * cross
        y += (ay + by) * cross
    return x / 6 / cells.area(outline), y / 6 / cells.area(outline)


def polygon_tile(name, outline, res, ground, mats):
    """As `tile`, for a convex outline: a fan of triangles around its middle,
    with each side cut into `res` parts, a multiple of FLOOR. The floor has no
    relief, so its sides are cut into only `res / FLOOR`."""
    verts, norms, uvs, faces, which = [], [], [], [], []
    hub = middle(outline)
    sides = list(zip(outline, outline[1:] + outline[:1]))

    def add(p, n, lon, lat):
        verts.append(p)
        norms.append(n)
        uvs.append((lon / 360 + 0.5, lat / 180 + 0.5))

    def along(a, b, k, parts):
        # from the same end for both neighbors, so that they agree exactly
        if b < a:
            a, b, k = b, a, parts - k
        return tuple(u + (v - u) * k / parts for u, v in zip(a, b))

    fine = res
    for top, res in ((True, fine), (False, fine // FLOOR)):
        for a, b in sides:
            start = len(verts)
            for ring in range(res + 1):  # 0 is the hub, res the border
                for k in range(ring + 1):
                    if ring == res:
                        lon, lat = along(a, b, k, res)
                    else:
                        lon, lat = (h + (u - h) * (ring - k) / res + (v - h) * k / res for h, u, v in zip(hub, a, b))
                    up = direction(lon, lat)
                    add(*(ground.at(lon, lat) if top else (up * SHELL, -up)), lon, lat)
            for ring in range(res):
                one, two = start + ring * (ring + 1) // 2, start + (ring + 1) * (ring + 2) // 2
                found = [(one + k, two + k, two + k + 1) for k in range(ring + 1)]
                found += [(one + k, two + k + 1, one + k + 1) for k in range(ring)]
                faces.extend(found if top else [f[::-1] for f in found])
                which.extend([0 if top else 1] * len(found))

    res = fine
    for a, b in sides:
        start = len(verts)
        floor = [direction(*along(a, b, k, res // FLOOR)) * SHELL for k in range(res // FLOOR + 1)]
        floor.append(floor[-1])
        for k in range(res + 1):
            lon, lat = along(a, b, k, res)
            up = direction(lon, lat)
            east, north = direction(lon + 90, 0), direction(lon + 180, 90 - lat)
            ahead = east * (b[0] - a[0]) * math.cos(math.radians(lat)) + north * (b[1] - a[1])
            out = ahead.cross(up).normalized() if ahead.length > 1e-6 else up
            add(floor[k // FLOOR].lerp(floor[k // FLOOR + 1], k % FLOOR / FLOOR), out, lon, lat)
            add(ground.at(lon, lat)[0], out, lon, lat)
        for k in range(res):
            v = start + 2 * k
            faces.append((v, v + 2, v + 3, v + 1))
            which.append(1)
    return tile_mesh(name, verts, norms, uvs, faces, which, mats)


def tile_mesh(name, verts, norms, uvs, faces, which, mats):
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(verts, [], faces)
    for m in mats:
        mesh.materials.append(m)
    mesh.polygons.foreach_set("material_index", which)
    mesh.polygons.foreach_set("use_smooth", [True] * len(faces))
    loops = array.array("i", [0]) * len(mesh.loops)
    mesh.loops.foreach_get("vertex_index", loops)
    mesh.uv_layers.new(name="UVMap").data.foreach_set("uv", [x for v in loops for x in uvs[v]])
    mesh.normals_split_custom_set_from_vertices(norms)
    return mesh


def curve_object(parent, ups, times, travel, base, gain, radius, mat):
    """Straight pipes joined by balls, one ball per cell, in curve order.

    A corner sits `base` from the Earth's center, and `gain` farther once its
    cell has risen. Geometry nodes move it in step with its cell: `times` holds
    the frames at which each cell starts to rise and to fall."""
    mesh = bpy.data.meshes.new("Curve")
    mesh.from_pydata(ups, [(i, i + 1) for i in range(len(ups) - 1)], [])
    for name, values in (("t", [i / max(1, len(ups) - 1) for i in range(len(ups))]),
                         ("rise", [a for a, _ in times]), ("fall", [b for _, b in times])):
        mesh.attributes.new(name, "FLOAT", "POINT").data.foreach_set("value", values)

    tree = bpy.data.node_groups.new("Curve", "GeometryNodeTree")
    tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    n, link = tree.nodes, tree.links

    def math_node(operation, *inputs):
        m = n.new("ShaderNodeMath")
        m.operation = operation
        for socket, value in zip(m.inputs, inputs):
            if isinstance(value, (int, float)):
                socket.default_value = value
            else:
                link.new(value, socket)
        return m.outputs[0]

    frame = n.new("GeometryNodeInputSceneTime").outputs["Frame"]

    def eased(name):  # 0 before, 1 after, and the same sine easing as the cells
        when = n.new("GeometryNodeInputNamedAttribute")
        when.data_type = "FLOAT"
        when.inputs["Name"].default_value = name
        x = math_node("DIVIDE", math_node("SUBTRACT", frame, when.outputs["Attribute"]), travel)
        x = math_node("MINIMUM", math_node("MAXIMUM", x, 0), 1)
        return math_node("MULTIPLY", math_node("SUBTRACT", 1, math_node("COSINE", math_node("MULTIPLY", x, math.pi))),
                         0.5)

    risen = math_node("SUBTRACT", eased("rise"), eased("fall"))
    distance = math_node("ADD", math_node("MULTIPLY", risen, gain), base)
    scale = n.new("ShaderNodeVectorMath")
    scale.operation = "SCALE"
    link.new(n.new("GeometryNodeInputPosition").outputs[0], scale.inputs[0])
    link.new(distance, scale.inputs["Scale"])
    move = n.new("GeometryNodeSetPosition")
    link.new(n.new("NodeGroupInput").outputs[0], move.inputs["Geometry"])
    link.new(scale.outputs[0], move.inputs["Position"])

    split = n.new("GeometryNodeSplitEdges")  # so that each pipe is straight, with no mitered bends
    link.new(move.outputs[0], split.inputs["Mesh"])
    lines = n.new("GeometryNodeMeshToCurve")
    link.new(split.outputs[0], lines.inputs["Mesh"])
    circle = n.new("GeometryNodeCurvePrimitiveCircle")
    circle.inputs["Resolution"].default_value = 10
    circle.inputs["Radius"].default_value = radius
    pipes = n.new("GeometryNodeCurveToMesh")
    link.new(lines.outputs[0], pipes.inputs["Curve"])
    link.new(circle.outputs["Curve"], pipes.inputs["Profile Curve"])

    ball = n.new("GeometryNodeMeshIcoSphere")
    ball.inputs["Radius"].default_value = radius * BALL
    ball.inputs["Subdivisions"].default_value = 3
    balls = n.new("GeometryNodeInstanceOnPoints")
    link.new(move.outputs[0], balls.inputs["Points"])
    link.new(ball.outputs["Mesh"], balls.inputs["Instance"])
    real = n.new("GeometryNodeRealizeInstances")
    link.new(balls.outputs[0], real.inputs[0])

    join = n.new("GeometryNodeJoinGeometry")
    link.new(pipes.outputs[0], join.inputs[0])
    link.new(real.outputs[0], join.inputs[0])
    smooth = n.new("GeometryNodeSetShadeSmooth")
    link.new(join.outputs[0], smooth.inputs[0])
    paint = n.new("GeometryNodeSetMaterial")
    paint.inputs["Material"].default_value = mat
    link.new(smooth.outputs[0], paint.inputs["Geometry"])
    link.new(paint.outputs[0], n.new("NodeGroupOutput").inputs[0])

    o = put("Curve", mesh, parent)
    o.modifiers.new("Curve", "NODES").node_group = tree
    o.visible_shadow = False
    return o


def ease_like_sine(o):
    """Makes an object's keyframes ease as curve_object's corners do."""
    for layer in o.animation_data.action.layers:
        for strip in layer.strips:
            for bag in strip.channelbags:
                for f in bag.fcurves:
                    for key in f.keyframe_points:
                        key.interpolation, key.easing = "SINE", "EASE_IN_OUT"


def put(name, data, parent=None):
    o = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(o)
    o.parent = parent
    return o


# --- Scene ----------------------------------------------------------------

def sky():
    """The star map to the camera, and an even, faint light to everything else.

    The map is in celestial coordinates, with north along +Z, the Earth's axis."""
    world = bpy.data.worlds.new("Sky")
    bpy.context.scene.world = world
    world.use_nodes = True
    n, link = world.node_tree.nodes, world.node_tree.links
    n.clear()
    stars = n.new("ShaderNodeTexEnvironment")
    stars.image = bpy.data.images.load(str(STARS))
    show, fill = n.new("ShaderNodeBackground"), n.new("ShaderNodeBackground")
    link.new(stars.outputs[0], show.inputs[0])
    show.inputs[1].default_value = 0.8
    fill.inputs[0].default_value = rgb("8fa8d0")
    fill.inputs[1].default_value = 0.3
    path, mix = n.new("ShaderNodeLightPath"), n.new("ShaderNodeMixShader")
    link.new(path.outputs["Is Camera Ray"], mix.inputs[0])
    link.new(fill.outputs[0], mix.inputs[1])
    link.new(show.outputs[0], mix.inputs[2])
    link.new(mix.outputs[0], n.new("ShaderNodeOutputWorld").inputs[0])


def caption(camera, text, size, x, y, align, color):
    data = bpy.data.curves.new(text[:20], "FONT")
    data.body, data.size, data.align_x = text, size, align
    o = put("Caption", data, camera)
    o.location = (x, y, -1)
    data.materials.append(glow_material("Caption", color))
    o.visible_shadow = False


def build(args):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    layout = cells.load(args.curve, args.bits, args.title)
    title, cols, rows = layout.title, layout.cols, layout.rows
    print(f"{title}: {layout.note}")

    frames = round(args.seconds * args.fps)
    scene.render.fps = args.fps
    scene.frame_start, scene.frame_end = 1, frames
    at = lambda share: 1 + share * frames  # noqa: E731

    # Cells open in curve order, stay open, then close in curve order. The end
    # matches the beginning, so the video loops.
    opening, closing, travel = (0.05, 0.45), (0.70, 0.90), 0.05
    edit = bpy.context.preferences.edit
    edit.keyframe_new_interpolation_type = "LINEAR"
    pulses = [(at(a), v) for (a, b) in (opening, (opening[1] + travel, closing[0]), closing)
              for a, v in ((a - 1e-3, -0.05), (b, 1.05))]
    # keep the reset between runs instantaneous
    pulses = [p for i in range(0, len(pulses), 2)
              for p in (pulses[i], pulses[i + 1], (pulses[i + 1][0] + 0.5, -0.05))]

    globe = put("Globe", None)
    spin = globe.driver_add("rotation_euler", 2).driver
    spin.expression = f"{math.radians(-args.start)} + {2 * math.pi * args.turns / frames} * (frame - 1)"

    mats = [earth_material(), plain_material("Rock", "26303f")]
    if layout.outlines:
        count = len(layout.outlines)
        ground = Ground(args.relief)
        # the median side, as those cut off at the poles can be much longer
        sides = sorted(math.dist(a, b) for o in layout.outlines for a, b in zip(o, o[1:] + o[:1]))
        res = FLOOR * max(1, round(sides[len(sides) // 2] / 0.4 / FLOOR))  # about as fine as the boxes
        def cell(n, name):  # noqa: E306
            outline = layout.outlines[n]
            return direction(*middle(outline)), polygon_tile(name, outline, res, ground, mats)
    else:
        count = len(layout.order)
        res = max(4, 2 * round(512 / cols))  # even, so that a floor has a middle corner
        pos, normal = surface(cols, rows, res, args.relief)
        def cell(n, name):  # noqa: E306
            c, r = layout.order[n]
            up = direction(-180 + 360 * (c + 0.5) / cols, -90 + 180 * (r + 0.5) / rows)
            return up, tile(name, c, r, cols, rows, res, pos, normal, mats)

    ups, times = [], []
    for n in range(count):
        name = f"Cell {n:05d}"
        up, mesh = cell(n, name)
        o = put(name, mesh, globe)
        t = n / (count - 1)
        rise, fall = (at(a + t * (b - a)) for a, b in (opening, closing))
        ups.append(up)
        times.append((rise, fall))
        for frame, risen in ((rise, 0), (rise + travel * frames, 1), (fall, 1), (fall + travel * frames, 0)):
            size = 1 + risen * (args.shrink - 1)
            o.scale = (size, size, size)
            o.location = up * (1 + risen * args.lift - size)  # shrinks about its own middle
            o.keyframe_insert("scale", frame=frame)
            o.keyframe_insert("location", frame=frame)

        ease_like_sine(o)

    # Each corner's ball just touches the middle of its cell's floor.
    radius = min(0.011, 0.35 / (cols or math.sqrt(2 * count)))
    base = SHELL - radius * BALL
    gain = args.lift + (1 - args.shrink) * (1 - SHELL)
    if args.curve_stays:
        base, gain = CURVE, 0
    mat = curve_material(pulses, base + gain, (base + gain) * 0.67)
    curve_object(globe, ups, times, travel * frames, base, gain, radius, mat)

    lens = bpy.data.cameras.new("Camera")
    lens.lens = 60 if args.panel else 50
    camera = put("Camera", lens)
    away = direction(0, 18)
    camera.location = away * CAMERA
    turn = (-away).to_track_quat("-Z", "Y")
    camera.rotation_euler = (turn @ Euler((0, 0, math.radians(15))).to_quaternion()).to_euler()
    scene.camera = camera

    sun = put("Sun", bpy.data.lights.new("Sun", "SUN"))
    sun.data.energy = 4.6
    sun.data.angle = math.radians(1)
    sun.rotation_euler = direction(-30, 34).to_track_quat("Z", "Y").to_euler()
    sky()

    width, height = map(int, args.size.split("x"))
    if args.panel:  # the lens spans the longer side, the height
        foot = -18 / lens.lens * 0.93
        caption(camera, title, 0.032, 0, foot + 0.026, "CENTER", "f2f5fa")
        caption(camera, layout.note, 0.018, 0, foot, "CENTER", "b4bfd0")
    else:
        edge, foot = 0.36 * 0.96, -0.36 * height / width * 0.94
        caption(camera, title, 0.017, -edge, foot + 0.016, "LEFT", "f2f5fa")
        caption(camera, layout.note, 0.0095, -edge, foot, "LEFT", "b4bfd0")
        caption(camera, CREDIT.replace("   |   ", "\n"), 0.0058, edge, foot + 0.0145, "RIGHT", "96a2b5")

    render = scene.render
    render.engine = "BLENDER_EEVEE"
    render.resolution_x, render.resolution_y = width, height
    render.resolution_percentage = 100
    scene.eevee.taa_render_samples = args.samples
    scene.view_settings.view_transform = "Standard"
    render.image_settings.file_format = "PNG"
    render.image_settings.color_mode = "RGB"
    render.image_settings.compression = 15
    return scene


def encode(args):
    """Joins the frames in --out, refusing if any are missing."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    frames = round(args.seconds * args.fps)
    names = [f"{f:05d}.png" for f in range(1, frames + 1)]
    missing = [n for n in names if not (args.out / n).exists()]
    if missing:
        raise SystemExit(f"{len(missing)} frames are missing from {args.out}, the first is {missing[0]}")
    strip = scene.sequence_editor_create().strips.new_image("Frames", str(args.out / names[0]), 1, 1)
    for n in names[1:]:
        strip.elements.append(n)
    strip.frame_final_duration = frames
    scene.frame_start, scene.frame_end = 1, frames
    render = scene.render
    render.fps = args.fps
    render.resolution_x, render.resolution_y = map(int, args.size.split("x"))
    render.resolution_percentage = 100
    scene.view_settings.view_transform = "Standard"
    render.image_settings.media_type = "VIDEO"
    render.image_settings.file_format = "FFMPEG"
    render.ffmpeg.format = "MPEG4"
    render.ffmpeg.codec = "H264"
    render.ffmpeg.constant_rate_factor = "HIGH"
    render.ffmpeg.gopsize = args.fps
    render.use_file_extension = False
    render.filepath = str(args.encode.resolve())
    bpy.ops.render.render(animation=True)


def main():
    args = parse()
    args.out = args.out.resolve()
    if args.encode:
        return encode(args)
    scene = build(args)
    if args.save:
        bpy.ops.wm.save_as_mainfile(filepath=str(args.save.resolve()))
    frames = args.still or (range(args.range[0], args.range[1] + 1) if args.range else
                            range(1, scene.frame_end + 1) if not args.save else [])
    args.out.mkdir(parents=True, exist_ok=True)
    for f in frames:
        target = args.out / f"{f:05d}.png"
        if target.exists() and not args.still:
            continue  # an interrupted render picks up where it stopped
        scene.frame_set(f)
        part = target.with_suffix(".part.png")
        scene.render.filepath = str(part)
        bpy.ops.render.render(write_still=True)
        part.replace(target)


try:
    main()
except BaseException:
    import traceback
    traceback.print_exc()
    sys.stdout.flush()
    sys.stderr.flush()
    import os
    os._exit(1)  # Blender would otherwise report success
