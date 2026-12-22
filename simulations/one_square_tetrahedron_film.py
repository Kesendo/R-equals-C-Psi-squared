"""Film the walk of Z₁ on the letter cube's tetrahedron, drawn as balls in absorbing water
(docs/THE_ONE_SQUARE.md §7, §8; the gallery entry in visualizations/README.md).

What is calculated: Z₁ under the Heisenberg chain with Z-dephasing at one rate γ on every site (N, J, γ and
the step are those of one_square_tetrahedron.py), string by string. A ball's volume is the sum of the squared
coefficients at its lattice point over their total at t = 0, so the volumes together are ‖ρ(t)‖²/‖ρ(0)‖² and
nothing is renormalised. The ring is the centroid ⟨(k_Z, k_X, k_Y)⟩, weighted by the squared coefficients.

What the water is: a homogeneous absorber of one fixed density, in which a string lies deeper by one unit for each
X or Y letter. Its surface is one unit above the quiet edge, so that the largest ball is under water as a whole; that
unit is one factor common to all. Blender's renderer (Cycles) attenuates the light on its way to a ball and back to
the camera; the sun is parallel and the camera orthographic at a fixed elevation, so both ways grow linearly with the
depth, and two equal balls k_Z apart differ in brightness by exp(−ln 2 · k_Z), point by point. At depth k_Z the
dephasing takes a squared coefficient at the rate 4γk_Z, so this is the part a string held at that depth would keep
of it in the time ln 2/(4γ). The water shows that rate; what has been lost so far is in the volumes alone.

What is a drawing choice: the quiet edge at the top (the page's figures have k_Z upwards), the camera and its swing,
the sun, which turns with it, the hues (all of one luminance), the water's density, the size of volume 1, the balls
casting no shadows, and J, γ and the time span. The highlights of the top balls are clipped in the film's 8 bits. The
captions' times are set by hand for these values, and the texts are written for four sites. The lines and lattice
dots glow by themselves and light nothing; the water dims them on the way to the camera only.

Checked before anything is drawn:
  1. which strings Z₁ can reach, by the letters alone; they sit at even k_Z only, at eight lattice points;
  2. the walk on two routes, the generator between strings and walk()'s 256 × 256 matrix;
  3. in integers: the generator keeps the sum of the coefficients of Z₁ to Z₄, and what it leaves standing of Z₁ is
     ¼(Z₁ + Z₂ + Z₃ + Z₄), a quarter of the square; everything else fades, at any γ > 0 and J ≠ 0;
  4. ln(‖ρ(t)‖²/‖ρ(0)‖²) = −4γ∫⟨k_Z⟩dt: the two sides differ by the trapezoid error, which falls as the square of the
     step, and its ratio per halved step goes to 4 as the square of the step again; what is left falls at every step;
  5. the renderer's law, read off flat discs at all lattice points, the lines, dots and backdrop in place, at three angles
     of the swing, for three densities and for density 0, against the brightness calculated from the sun;
while a picture is rendered, the balls' places and sizes in it, read back from Blender; and after it, frames decoded
from the finished film, each of which has to be nearer to its own picture than to its neighbours' and to its own made
a little brighter, darker, flatter or steeper.

  python simulations/one_square_tetrahedron_film.py                 # about five minutes on one GPU
  python simulations/one_square_tetrahedron_film.py --check         # the checks alone, about 15 seconds
  python simulations/one_square_tetrahedron_film.py --work DIR      # keep the rendered frames in DIR; a second run reuses
                                                                    # them if the walk, the Blender side of this file and
                                                                    # Blender's version are the same

Needs Blender (written with 4.5; its path in the environment variable BLENDER, or `blender` on the PATH).
Writes visualizations/one_square_tetrahedron_film_neon.mp4 and its poster, .png.
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

# ---------------------------------------------------------------- shared by both sides
FPS, FRAMES, STRIDE = 30, 1001, 2                  # frame f shows step STRIDE·f of the walk
HOLD_START, HOLD_END = 75, 105                     # frames the first and the last picture stand still
POSTER = 100
W, H, CROP = 1920, 1080, 1036                      # Blender renders the columns left of CROP; the rest is backdrop
ELEV, TILT = math.radians(19.0), math.radians(48.0)   # camera above the horizon, sun from the vertical
SUN_ASIDE = math.radians(14.0)                     # the sun stands this far to the right of the camera
RATE = math.log(2)                                 # the film's water: one unit deeper is half as bright
SURFACE, DISTANCE = 1.0, 80.0                      # the water above k_Z = 0; the camera from what it looks at
AZIM_FROM, AZIM_TO = -101.0, -67.0                 # the swing, degrees
UNITS_WIDE, SHIFT_RIGHT, SHIFT_DOWN = 13.0, 2.72, 0.12
RADIUS_1, TINY = 0.62, 1e-4                        # radius of volume 1; what stands in for volume 0
EXPOSURE = 1.3
HUES = ["#08f7fe", "#3f9bff", "#7d7bff", "#c25cf0", "#fe53bb"]     # by depth k_Z = 0..4
FLOAT32 = 2.0 ** -24                              # one rounding in single precision, relative
GREY = 0.5                                        # what the probe discs send back
assert RADIUS_1 < SURFACE


def step_of(f):
    return STRIDE * f


def azimuth(f):
    s = f / (FRAMES - 1)
    return math.radians(AZIM_FROM + (AZIM_TO - AZIM_FROM) * s * s * (3 - 2 * s))


def camera_axes(az):
    view = np.array([math.cos(ELEV) * math.cos(az), math.cos(ELEV) * math.sin(az), math.sin(ELEV)])
    right = np.array([-math.sin(az), math.cos(az), 0.0])
    return view, right, np.cross(view, right)


def world(k):
    """Lattice coordinates (k_Z, k_X, k_Y) to Blender's x, y, z: the depth is k_Z."""
    k = np.atleast_2d(np.asarray(k, dtype=float))
    return np.c_[k[:, 1], k[:, 2], -k[:, 0]]


def aim(n, az):
    _, right, up = camera_axes(az)
    return world([n / 2] * 3)[0] + right * SHIFT_RIGHT - up * SHIFT_DOWN


def density(rate):
    """The water that lets exp(−rate·k) come back from depth k, in along the sun and out to the camera."""
    return rate / (1 / math.cos(TILT) + 1 / math.sin(ELEV))


# ================================================================ inside Blender
def in_blender(argv):
    import bpy
    from mathutils import Vector

    def opt(name, default=None):
        return argv[argv.index(name) + 1] if name in argv else default

    job = argv[0]
    if job == "version":
        return print("RESULT", bpy.app.version_string, bpy.app.build_hash.decode())
    if job == "encode":
        return blender_encode(bpy, argv[1], argv[2])
    if job == "decode":
        return blender_decode(bpy, argv[1], argv[2], [int(x) for x in argv[3:]])
    data, out = np.load(argv[1]), argv[2]
    keys, amount, left = data["keys"], data["amount"], data["left"]
    n, probe = int(keys.max()), job == "probe"
    rate = float(opt("--rate", RATE))
    y709 = np.array([0.2126, 0.7152, 0.0722])

    def one_luminance(hexcol, y=0.42):
        """The hue at luminance y, mixed with white until no channel passes 0.95."""
        c = np.array([int(hexcol[i:i + 2], 16) / 255 for i in (1, 3, 5)])
        c = np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
        for w in np.linspace(0, 1, 201):
            q = (1 - w) * c / (c @ y709) + w
            q = q * y / (q @ y709)
            if q.max() <= 0.95:
                return tuple(q)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    sc = bpy.context.scene

    def material(kind, rgb, strength=1.0):
        m = bpy.data.materials.new(kind)
        m.use_nodes = True
        nodes, links = m.node_tree.nodes, m.node_tree.links
        nodes.clear()
        end = nodes.new("ShaderNodeOutputMaterial")
        if kind == "ball":
            b = nodes.new("ShaderNodeBsdfPrincipled")
            b.inputs["Base Color"].default_value, b.inputs["Roughness"].default_value = (*rgb, 1), 0.42
        elif kind == "disc":
            b = nodes.new("ShaderNodeBsdfDiffuse")
            b.inputs["Color"].default_value = (*rgb, 1)
        else:
            b = nodes.new("ShaderNodeEmission")
            b.inputs["Color"].default_value = (*rgb, 1)
            path, times = nodes.new("ShaderNodeLightPath"), nodes.new("ShaderNodeMath")
            times.operation, times.inputs[1].default_value = "MULTIPLY", strength
            links.new(path.outputs["Is Camera Ray"], times.inputs[0])      # seen by the camera, no lamp for the balls
            links.new(times.outputs[0], b.inputs["Strength"])
            m.cycles.emission_sampling = "NONE"
        links.new(b.outputs[0], end.inputs["Surface"])
        return m

    meshes = {}

    def instance(shape, at, scale, mat):
        """Objects share one mesh per shape and carry the material themselves, so a frame rebuilds nothing."""
        if shape not in meshes:
            if shape == "disc":
                bpy.ops.mesh.primitive_circle_add(vertices=48, radius=1, fill_type="NGON")
            else:
                seg = 96 if shape == "ball" else 24
                bpy.ops.mesh.primitive_uv_sphere_add(segments=seg, ring_count=seg // 2, radius=1)
                points = bpy.context.object.data.vertices      # Blender's own are out of round by up to 2·10⁻⁶
                co = np.empty(3 * len(points), np.float32)
                points.foreach_get("co", co)
                co = co.reshape(-1, 3).astype(float)
                points.foreach_set("co", (co / np.linalg.norm(co, axis=1)[:, None]).astype(np.float32).ravel())
            first = bpy.context.object
            for face in first.data.polygons:
                face.use_smooth = shape != "disc"
            first.data.materials.append(None)
            meshes[shape] = first.data
            bpy.data.objects.remove(first)
        o = bpy.data.objects.new(shape, meshes[shape])
        sc.collection.objects.link(o)
        o.location, o.scale, o.visible_shadow = Vector(at), (scale,) * 3, False
        o.material_slots[0].link, o.material_slots[0].material = "OBJECT", mat
        return o

    def rod(a, b, r, mat):
        a, b = Vector(world(a)[0]), Vector(world(b)[0])
        d = b - a
        bpy.ops.mesh.primitive_cylinder_add(vertices=16, radius=r, depth=d.length, location=(a + b) / 2, end_fill_type="NOTHING")
        o = bpy.context.object
        o.rotation_euler, o.visible_shadow = d.to_track_quat("Z", "Y").to_euler(), False
        o.data.materials.append(mat)

    if probe:
        grey = material("disc", (GREY,) * 3)
        for p in world(data["lattice"]):
            instance("disc", p, 0.16, grey)
    drawn = set(sc.objects)
    line, dot = material("line", one_luminance("#dfe8ff"), 0.16), material("dot", one_luminance("#dfe8ff"), 0.45)
    v = dict(I=(0, 0, 0), X=(n, 0, n), Y=(n, n, 0), Z=(0, n, n))
    for a, b in ("IX", "IY", "ZX", "ZY"):
        rod(v[a], v[b], 0.013, line)
    rod(v["I"], v["Z"], 0.028, material("quiet", one_luminance(HUES[0]), 0.55))
    rod(v["X"], v["Y"], 0.028, material("far", one_luminance(HUES[-1]), 0.9))
    for k in range(1, n):                      # the tetrahedron cut at height k, a rectangle k by N − k
        q = [(k, 0, k), (k, n - k, n), (k, n, n - k), (k, k, 0)]
        for a, b in zip(q, q[1:] + q[:1]):
            rod(a, b, 0.007, line)
    for p in world(data["lattice"]):
        instance("dot", p, 0.04, dot)
    if probe:                                      # they stay in the scene, but the camera is to see the discs behind them
        for o in set(sc.objects) - drawn:
            o.visible_camera = False
    else:
        skin = [material("ball", one_luminance(h)) for h in HUES]
        balls = [instance("ball", p, TINY, skin[int(k[0])]) for k, p in zip(keys, world(keys))]

    cam = bpy.data.cameras.new("camera")
    cam.type, cam.ortho_scale, cam.clip_end = "ORTHO", UNITS_WIDE, 500
    co = bpy.data.objects.new("camera", cam)
    sun = bpy.data.lights.new("sun", "SUN")
    sun.energy, sun.angle = math.pi, 0.0
    so = bpy.data.objects.new("sun", sun)
    for o in (co, so):
        sc.collection.objects.link(o)
    sc.camera = co

    sigma, bottom = density(rate), n + 2
    bpy.ops.mesh.primitive_cube_add(size=1, location=(n / 2, n / 2, (SURFACE - bottom) / 2))
    water = bpy.context.object
    water.scale = (80, 80, SURFACE + bottom)
    m = bpy.data.materials.new("water")
    m.use_nodes = True
    m.node_tree.nodes.clear()
    end, vol = m.node_tree.nodes.new("ShaderNodeOutputMaterial"), m.node_tree.nodes.new("ShaderNodeVolumeAbsorption")
    vol.inputs["Color"].default_value, vol.inputs["Density"].default_value = (0, 0, 0, 1), sigma
    m.node_tree.links.new(vol.outputs[0], end.inputs["Volume"])
    water.data.materials.append(m)

    sky = bpy.data.worlds.new("sky")
    sc.world, sky.use_nodes = sky, True
    nodes, links = sky.node_tree.nodes, sky.node_tree.links
    back = nodes["Background"]
    # a backdrop only the camera sees; it lights nothing, neither the balls nor the probe's discs
    coord, split = nodes.new("ShaderNodeTexCoord"), nodes.new("ShaderNodeSeparateXYZ")
    mix, path = nodes.new("ShaderNodeMix"), nodes.new("ShaderNodeLightPath")
    mix.data_type = "RGBA"
    top = np.array([0.0035, 0.0085, 0.0160]) / 2.0 ** EXPOSURE * math.exp(sigma * (SURFACE + bottom) / math.sin(ELEV))
    mix.inputs[6].default_value, mix.inputs[7].default_value = (*(top / 4), 1), (*top, 1)
    links.new(coord.outputs["Window"], split.inputs[0])
    links.new(split.outputs["Y"], mix.inputs[0])
    links.new(mix.outputs[2], back.inputs["Color"])
    links.new(path.outputs["Is Camera Ray"], back.inputs["Strength"])

    r, cy = sc.render, sc.cycles
    r.engine = "CYCLES"
    prefs = bpy.context.preferences.addons["cycles"].preferences
    for kind in ("OPTIX", "CUDA", "HIP", "METAL", "ONEAPI"):
        try:
            prefs.compute_device_type = kind
        except TypeError:
            continue
        prefs.get_devices()
        for d in prefs.devices:
            d.use = d.type == kind
        if any(d.use for d in prefs.devices):
            cy.device = "GPU"
            break
    cy.samples, cy.use_adaptive_sampling, cy.use_denoising = 16, False, False      # a point sun: samples only smooth edges
    cy.max_bounces = cy.diffuse_bounces = cy.glossy_bounces = cy.volume_bounces = 0
    cy.transparent_max_bounces = 16
    r.use_persistent_data = True
    r.resolution_x, r.resolution_y, r.resolution_percentage = W, H, 100

    def place(az):
        view, right, up = camera_axes(az)
        eye = aim(n, az) + DISTANCE * view
        co.location, co.rotation_euler = Vector(eye), Vector(view).to_track_quat("Z", "Y").to_euler()
        level = np.array([math.cos(az), math.sin(az), 0])
        side = level * math.cos(SUN_ASIDE) + right * math.sin(SUN_ASIDE)
        to_sun = side * math.sin(TILT) + np.array([0, 0, math.cos(TILT)])
        so.rotation_euler = Vector(to_sun).to_track_quat("Z", "Y").to_euler()

    if probe:
        sc.view_settings.view_transform = "Raw"
        r.image_settings.file_format, r.image_settings.color_depth = "OPEN_EXR", "32"
        for f in [int(x) for x in opt("--frames").split(",")]:
            place(azimuth(f))
            r.filepath = os.path.join(out, f"probe_{f}.exr")
            bpy.ops.render.render(write_still=True)
            img = bpy.data.images.load(r.filepath)
            img.colorspace_settings.name = "Non-Color"
            a = np.empty(W * H * 4, np.float32)
            img.pixels.foreach_get(a)
            np.save(os.path.join(out, f"probe_{f}_{opt('--tag')}.npy"), a.reshape(H, W, 4)[::-1, :, 1])
        return

    if job != "backdrop":
        r.use_border = r.use_crop_to_border = True
        r.border_min_x, r.border_max_x, r.border_min_y, r.border_max_y = 0, CROP / W, 0, 1
    sc.view_settings.view_transform, sc.view_settings.exposure, r.dither_intensity = "Standard", EXPOSURE, 1.0
    s = r.image_settings
    s.file_format, s.color_mode, s.color_depth, s.compression = "PNG", "RGB", "8", 15
    first, step = int(opt("--first", 0)), int(opt("--step", 1))
    worst, new = 0.0, 0
    for f in ([0] if job == "backdrop" else range(first, FRAMES, step)):
        path = os.path.join(out, "backdrop.png" if job == "backdrop" else f"r{f:05d}.png")
        if os.path.exists(path):
            continue
        i = step_of(f)
        place(azimuth(f))
        for b, a in zip(balls, amount[i]):
            b.scale = (max(RADIUS_1 * float(a) ** (1 / 3), TINY),) * 3
        dg = bpy.context.evaluated_depsgraph_get()
        dg.update()
        placed = [b.evaluated_get(dg).matrix_world.copy() for b in balls]
        assert np.array_equal(np.array([m.translation for m in placed]), world(keys))
        size = np.array([b.evaluated_get(dg).dimensions for b in balls], dtype=float) / (2 * RADIUS_1)
        volume = size.prod(axis=1)
        worst = max(worst, np.abs(volume - amount[i]).max(), abs(volume.sum() - left[i]))
        assert np.all(size == size[:, :1])         # round: one size along x, y and z
        assert worst <= 9 * FLOAT32, (f, worst)    # three sizes, each a scale times an extent: three roundings each
        r.filepath = path + ".part.png"            # a stopped run leaves no half picture under the real name
        bpy.ops.render.render(write_still=True)
        os.replace(path + ".part.png", path)
        new += 1
    print(f"RESULT {new} pictures rendered" + (f"; the balls' places and sizes read back: largest difference in volume {worst:.1e}" if new else ", all there already"))


def display_referred(sc):
    """The frames are finished pictures: no transform may touch them on the way into or out of the film."""
    sc.view_settings.view_transform, sc.view_settings.look = "Standard", "None"
    sc.view_settings.exposure, sc.view_settings.gamma = 0, 1
    sc.render.resolution_x, sc.render.resolution_y, sc.render.resolution_percentage, sc.render.fps = W, H, 100, FPS


def blender_encode(bpy, folder, out):
    names = [f"c{f:05d}.png" for f in range(FRAMES)]
    sc = bpy.context.scene
    strips = sc.sequence_editor_create().strips
    at = 1
    for tag, run, length in (("start", names[:1], HOLD_START), ("walk", names, FRAMES), ("end", names[-1:], HOLD_END)):
        s = strips.new_image(tag, os.path.join(folder, run[0]), 1, at)
        for x in run[1:]:
            s.elements.append(x)
        s.frame_final_duration = length
        at += length
    display_referred(sc)
    sc.frame_start, sc.frame_end = 1, at - 1
    sc.render.image_settings.file_format = "FFMPEG"
    c = sc.render.ffmpeg
    c.format, c.codec, c.constant_rate_factor, c.ffmpeg_preset, c.gopsize, c.audio_codec = "MPEG4", "H264", "MEDIUM", "BEST", 2 * FPS, "NONE"
    sc.render.filepath, sc.render.use_file_extension = out, False
    bpy.ops.render.render(animation=True)
    print(f"RESULT encoded {at - 1} frames, {(at - 1) / FPS:.1f} s")


def blender_decode(bpy, film, folder, frames):
    sc = bpy.context.scene
    s = sc.sequence_editor_create().strips.new_movie("film", film, 1, 1)
    display_referred(sc)
    assert s.frame_duration == HOLD_START + FRAMES + HOLD_END, s.frame_duration
    sc.render.image_settings.file_format = "PNG"

    def load(path):
        img = bpy.data.images.load(path)
        img.colorspace_settings.name = "Non-Color"
        a = np.empty(W * H * 4, np.float32)
        img.pixels.foreach_get(a)
        return a.reshape(H, W, 4)[..., :3] * 255

    for f in frames:
        sc.frame_set(1 + HOLD_START + f)
        sc.render.filepath = os.path.join(folder, f"d{f:05d}.png")
        bpy.ops.render.render(write_still=True)
        back = load(sc.render.filepath)
        own = load(os.path.join(folder, f"c{f:05d}.png"))
        others = {f"picture {g}": load(os.path.join(folder, f"c{g:05d}.png")) for g in (f - 1, f + 1) if 0 <= g < FRAMES}
        for x in (0.95, 1.05):
            others[f"its own times {x}"], others[f"its own to the power {x}"] = own * x, 255 * (own / 255) ** x
        d = {name: float(np.abs(back - o).mean()) for name, o in others.items()}
        mine, near = float(np.abs(back - own).mean()), min(d, key=d.get)
        print(f"RESULT frame {f} out of the film: mean difference {mine:.2f} of 255 to its picture; the next is {near}, {d[near]:.2f}")
        assert mine < d[near], (f, mine, d)


# ================================================================ outside Blender
def reachable(start):
    """The strings the Heisenberg bonds can make of `start`, by the letters alone: a bond term P⊗P moves a pair of
    letters exactly when one of the two anticommutes with P and the other does not (§8), and then multiplies both by P."""
    third = {frozenset("XY"): "Z", frozenset("YZ"): "X", frozenset("XZ"): "Y"}

    def times(p, a):
        return p if a == "I" else "I" if a == p else third[frozenset((p, a))]

    seen, todo = {start}, [start]
    while todo:
        s = todo.pop()
        for l in range(len(s) - 1):
            for p in "XYZ":
                if (s[l] not in "I" + p) != (s[l + 1] not in "I" + p):
                    q = s[:l] + times(p, s[l]) + times(p, s[l + 1]) + s[l + 2:]
                    if q not in seen:
                        seen.add(q)
                        todo.append(q)
    return sorted(seen)


def compute():
    """The walk string by string, with checks 1 to 4 of the module text."""
    from scipy.linalg import expm
    from sympy import Matrix, Rational

    import one_square_tetrahedron as page
    from framework.letter_cube import cube_coords, cube_points

    n, j, g, dt = page.N, page.J, page.GAMMA, page.DT
    assert n == 4 and g > 0 and j != 0, "the texts, the hues and the bars are written for four coupled sites under dephasing"
    steps = STRIDE * (FRAMES - 1)
    strings = reachable("Z" + "I" * (n - 1))
    at = [cube_coords(s) for s in strings]
    keys = sorted(set(at))
    assert all(k[0] % 2 == 0 for k in keys) and len(keys) == 8
    print(f"Z₁ reaches {len(strings)} of {4 ** n} strings, at {len(keys)} of {len(cube_points(n))} lattice points, all at even k_Z")

    # route A: the generator between strings. c_σ is the coefficient of σ, dc/dt = (J·bonds − 2γk_Z) c, bonds in integers
    mats = np.array([page.string(s) for s in strings])
    ham = sum(page.site(p, l, n) @ page.site(p, l + 1, n) for l in range(n - 1) for p in "XYZ")
    bonds = np.einsum("aij,bji->ab", mats, -1j * (ham @ mats - mats @ ham)) / 2 ** n
    assert np.all(bonds.imag == 0) and np.array_equal(bonds.real, np.rint(bonds.real)) and np.array_equal(bonds.real, -bonds.real.T)
    bonds, kz = bonds.real, np.array([k[0] for k in at], dtype=float)
    step = expm((j * bonds - np.diag(2 * g * kz)) * dt)
    c = np.zeros((steps + 1, len(strings)))
    c[0, strings.index("Z" + "I" * (n - 1))] = 1
    for i in range(steps):
        c[i + 1] = step @ c[i]
    square = c ** 2
    member = np.array([[a == k for k in keys] for a in at], dtype=float)
    amount, left = square @ member, square.sum(axis=1)
    centroid = square @ np.array(at, dtype=float) / left[:, None]

    # route B: walk() of one_square_tetrahedron.py, the full matrix, all 35 points
    _, cen, _, lognorm, occ = page.walk()
    order = list(cube_points(n))
    full = (occ * np.exp(lognorm - lognorm[0])[:, None])[:steps + 1]
    apart = max(np.abs(full[:, [order.index(k) for k in keys]] - amount).max(), np.abs(cen[:steps + 1] - centroid).max())
    # a step sums up to 4^N rounded terms and is a contraction, so the coefficients' errors only add: the scale if all went one way
    scale = steps * 4 ** n * 2.0 ** -53
    print(f"two routes: largest difference {apart:.1e}, {apart / scale:.0e} of the rounding scale steps × 4^N × 2⁻⁵³")
    assert apart < scale

    # what remains. ‖c‖² falls at 4γ·Σk_Z c², so what does not fade, standing or turning, has k_Z = 0 only. No bond leads from
    # there back to there, so it cannot turn; it stands where no bond moves it at all: the null space, in integers. The bonds
    # are skew, so what stays of Z₁ is its orthogonal projection on that space
    singles, quiet = [strings.index("I" * l + "Z" + "I" * (n - 1 - l)) for l in range(n)], np.flatnonzero(kz == 0)
    assert np.all(bonds[np.ix_(quiet, quiet)] == 0) and np.all(bonds[singles].sum(axis=0) == 0)
    basis = Matrix.hstack(*Matrix(bonds[:, quiet].astype(int).tolist()).nullspace())
    first = Matrix([int(q == singles[0]) for q in quiet])
    stays = basis * (basis.T * basis).inv() * basis.T * first
    assert list(stays) == [Rational(int(q in singles), n) for q in quiet]                   # (Z₁ + … + Z_N)/N
    rest = stays.dot(stays)
    assert rest == Rational(1, n) and np.all(np.diff(left) < 0) and left[-1] > rest
    print(f"what does not fade: {basis.cols} directions; of Z₁ it holds ({' + '.join(strings[i] for i in singles)})/{n}, {rest} of the square; "
          f"at the end of the film {left[-1]:.5f}, falling at every step")
    print(f"the four coefficients add up to 1: exactly in the generator, along the walk to {np.abs(c[:, singles].sum(axis=1) - 1).max():.1e}")

    def budget_error(h):
        y = centroid[::h, 0]
        return np.abs(np.log(left[::h]) + 4 * g * dt * h * np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) / 2)]))[::8 // h].max()

    ratios = [budget_error(2 * h) / budget_error(h) for h in (1, 2, 4)]
    print("ln(what is left) against −4γ∫⟨k_Z⟩dt: trapezoid error", f"{budget_error(1):.1e},", "ratios per halved step", ", ".join(f"{x:.4f}" for x in ratios))
    off = [abs(x - 4) for x in ratios]             # the orders, read as whole numbers: error ∝ h², and its ratio − 4 ∝ h²
    orders = [round(math.log2(x)) for x in ratios], [round(math.log2(off[i + 1] / off[i])) for i in (0, 1)]
    assert orders == ([2, 2, 2], [2, 2]), (ratios, orders)
    return dict(t=np.arange(steps + 1) * dt, keys=np.array(keys), amount=amount, left=left, centroid=centroid, single=c[:, singles],
                lattice=np.array([k for k in cube_points(n)]), gamma=g, J=j, N=n)


def blender(*args):
    import shutil
    import subprocess
    exe = shutil.which(os.environ.get("BLENDER") or "blender")
    if not exe:
        raise SystemExit("Blender not found: set the environment variable BLENDER to its path")
    run = subprocess.run([exe, "--background", "--factory-startup", "--python-exit-code", "1", "--python", os.path.abspath(__file__), "--", *map(str, args)],
                         capture_output=True, text=True, encoding="utf-8", errors="replace")
    if run.returncode:
        raise SystemExit("Blender failed:\n" + "\n".join(x for x in (run.stdout + run.stderr).splitlines() if not x.startswith("Fra:"))[-3000:])
    return [x[7:] for x in run.stdout.splitlines() if x.startswith("RESULT ")]


def project(k, az, n):
    """Lattice coordinates to pixels."""
    _, right, up = camera_axes(az)
    q, u = world(k) - aim(n, az), W / UNITS_WIDE
    return np.c_[W / 2 + u * (q @ right), H / 2 - u * (q @ up)]


def check_law(data, npz, work):
    """Flat discs at all 35 lattice points instead of balls: what each sends back against GREY·cos(TILT)·exp(−rate·(k + SURFACE))."""
    frames, n, k = (0, FRAMES // 2, FRAMES - 1), int(data["N"]), data["lattice"][:, 0]
    for rate in (0.0, 0.3, RATE, 1.7):
        blender("probe", npz, work, "--rate", rate, "--frames", ",".join(map(str, frames)), "--tag", f"{rate:.3f}")
        # a place is rounded at the camera's distance, so an optical path at density × distance, and each brightness once more:
        # the deviation has to stay at a few of these units whatever the density; 8 is two ways, two ends, two terms
        unit, worst = FLOAT32 * (1 + density(rate) * DISTANCE), 0.0
        for f in frames:
            img = np.load(os.path.join(work, f"probe_{f}_{rate:.3f}.npy")).astype(float)
            read = np.array([img[int(y) - 2:int(y) + 3, int(x) - 6:int(x) + 7] for x, y in project(data["lattice"], azimuth(f), n)])
            if rate == 0:                          # no water: one brightness to the last bit, along both axes of each disc,
                for x, y in project(data["lattice"], azimuth(f), n):   # which are 47 by 15 pixels: so they lie where project() says
                    cross = np.r_[img[int(y), int(x) - 21:int(x) + 22], img[int(y) - 6:int(y) + 7, int(x)]]
                    assert cross.min() == cross.max() == read.min() == read.max(), (f, x, y)
            due = GREY * math.cos(TILT) * np.exp(-rate * (k + SURFACE))
            worst = max(worst, np.abs(read / due[:, None, None] - 1).max())
        print(f"the water at {rate:.3f} per unit of depth: 35 discs from 3 angles, worst deviation {worst:.1e}, {worst / unit:.1f} roundings")
        assert worst <= 8 * unit


SAY = [(0.0, "Z₁ sits on the top edge. Dephasing takes nothing there."),
       (0.01, "The coupling turns it into strings with X and Y, which lie deeper, and back."),
       (1.5, "Below the edge, dephasing takes its share: the deeper, the faster."),
       (6.5, "The coupling moves volume between the balls. Only dephasing takes it away, and for good."),
       (13.0, "What stays in the end: ¼(Z₁ + Z₂ + Z₃ + Z₄), a quarter of the volume at four sites. The coupling cannot move it.")]
TEXT, SOFT, GRID, YELLOW, CYAN, PINK = "#e8f6ff", "#9fb8c8", "#33505f", "#ffe95c", "#7df6fb", "#ff8fcf"
PANEL_X, DEPTH_Y, LEFT_Y, SINGLE_Y, DEEPEST = (1130, 1860), (150, 385), (500, 735), 850, 1.6
_layers = {}


def layers(data, work):
    """The parts that do not change from frame to frame: text and axes, the full curves, the backdrop."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans"})
    t, end = data["t"], data["t"][-1]

    def sheet():
        fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
        fig.patch.set_alpha(0)
        return fig

    def panel(fig, box, ylim):
        ax = fig.add_axes([PANEL_X[0] / W, 1 - box[1] / H, (PANEL_X[1] - PANEL_X[0]) / W, (box[1] - box[0]) / H])
        ax.patch.set_alpha(0)
        ax.set_xlim(0, end)
        ax.set_ylim(*ylim)
        ax.tick_params(colors=SOFT, labelsize=11, length=3)
        for s in ax.spines.values():
            s.set_color(GRID)
        return ax

    def grab(fig):
        fig.canvas.draw()
        a = np.asarray(fig.canvas.buffer_rgba()).copy()
        plt.close(fig)
        return Image.fromarray(a)

    still = sheet()
    j, g = float(data["J"]), float(data["gamma"])
    for x, y, s, col, size in [
            (60, 48, "Z₁ on the Pauli strings of a four-site Heisenberg chain with Z-dephasing", TEXT, 20),
            (PANEL_X[0], 124, r"mean depth $\langle k_Z\rangle$: the number of X and Y letters, averaged", TEXT, 13),
            (PANEL_X[0], 474, r"all volumes together: $\|\rho(t)\|^2/\|\rho(0)\|^2 = \exp(-4\gamma\,\times$ shaded area above$)$", TEXT, 13),
            (PANEL_X[0], 810, "the start point holds four strings; their coefficients add up to 1 (shown rounded)", TEXT, 13),
            (60, 1022, rf"Ball volume: the squared coefficients at a lattice point, over their total at $t=0$.  Yellow ring and line: the centroid.  $J={j:g}$, $\gamma={g:g}$.", SOFT, 11.5),
            (60, 1050, r"The water is the same through the whole film and shows a rate: at depth $k_Z$ a squared coefficient shrinks at $4\gamma k_Z$. One unit deeper a ball is half as bright, and a "
                       rf"string held there keeps half as much after {RATE / 4 / g:.1f} time units.", SOFT, 11.5)]:
        still.text(x / W, 1 - y / H, s, color=col, fontsize=size, va="center")
    ax = panel(still, DEPTH_Y, (DEEPEST, 0))
    ax.set_yticks([0, 0.5, 1, 1.5])
    ax.set_xticklabels([])
    ax.axhline(0, color=CYAN, lw=3)
    ax = panel(still, LEFT_Y, (0, 1.03))
    ax.set_yticks([0, 0.25, 0.5, 1], ["0", "¼", "½", "1"])
    ax.axhline(0.25, color=SOFT, lw=1, ls=(0, (4, 4)))
    ax.set_xlabel("time t", color=SOFT, fontsize=11)
    drawn = sheet()
    ax = panel(drawn, DEPTH_Y, (DEEPEST, 0))
    ax.axis("off")
    ax.fill_between(t, data["centroid"][:, 0], 0, color=YELLOW, alpha=0.20, lw=0)
    ax.plot(t, data["centroid"][:, 0], color=YELLOW, lw=2)
    ax = panel(drawn, LEFT_Y, (0, 1.03))
    ax.axis("off")
    ax.plot(t, data["left"], color=PINK, lw=2.4)
    return grab(still), grab(drawn), Image.open(os.path.join(work, "backdrop.png")).convert("RGBA")


def compose(job):
    """Lay text, readings and the centroid's path over frame f."""
    from PIL import Image, ImageDraw, ImageFont
    from matplotlib import font_manager
    f, npz, work = job
    if not _layers:
        data = dict(np.load(npz))
        face = font_manager.findfont("DejaVu Sans")
        _layers.update(data=data, sheets=layers(data, work), big=ImageFont.truetype(face, 34), mid=ImageFont.truetype(face, 28))
    data, (still, drawn, back), big, mid = _layers["data"], _layers["sheets"], _layers["big"], _layers["mid"]
    i, n, az = step_of(f), int(data["N"]), azimuth(f)
    t, cen, left, single = data["t"], data["centroid"], data["left"], data["single"]
    im = back.copy()
    im.paste(Image.open(os.path.join(work, f"r{f:05d}.png")).convert("RGBA"), (0, 0))
    im.alpha_composite(still)
    now = PANEL_X[0] + (PANEL_X[1] - PANEL_X[0]) * t[i] / t[-1]
    im.alpha_composite(drawn.crop((PANEL_X[0] - 4, 0, max(int(round(now)), PANEL_X[0] - 3), H)), (PANEL_X[0] - 4, 0))

    s, (x0, y0, x1, y1) = 3, (60, 90, 1040, 960)   # the centroid's path, drawn three times as large and scaled down
    layer = Image.new("RGBA", ((x1 - x0) * s, (y1 - y0) * s), (255, 233, 92, 0))
    d = ImageDraw.Draw(layer)
    path = [((x - x0) * s, (y - y0) * s) for x, y in project(cen[:i + 1], az, n)]
    if len(path) > 1:
        d.line(path, fill=(255, 233, 92, 110), width=5, joint="curve")
        d.line(path[-60:], fill=(255, 233, 92, 255), width=9, joint="curve")
    (x, y), r = path[-1], 11 * s
    d.ellipse((x - r, y - r, x + r, y + r), outline=(255, 233, 92, 255), width=8)
    im.alpha_composite(layer.resize((x1 - x0, y1 - y0), Image.LANCZOS), (x0, y0))

    d = ImageDraw.Draw(im)
    middle = project([n / 2] * 3, az, n)[0]
    for name, k in dict(I=(0, 0, 0), X=(n, 0, n), Y=(n, n, 0), Z=(0, n, n)).items():
        p = project(k, az, n)[0]
        p = p + (34 * (p - middle) / np.hypot(*(p - middle)) if name in "IZ" else np.array([-40, 8]) if name == "X" else np.array([40, 8]))
        d.text(tuple(p), f"{name}⁴", font=big, fill=CYAN if name in "IZ" else PINK, anchor="mm")
    for box, part, number, dy, col in ((DEPTH_Y, cen[i, 0] / DEEPEST, f"{cen[i, 0]:.2f}", -26, YELLOW), (LEFT_Y, 1 - left[i] / 1.03, f"{left[i]:.3f}", 24, PINK)):
        y = box[0] + (box[1] - box[0]) * part
        d.ellipse((now - 6, y - 6, now + 6, y + 6), fill=col)
        d.text((PANEL_X[1] - 10, box[0] + dy), number, font=mid, fill=col, anchor="rm")
    wide = (PANEL_X[1] - PANEL_X[0]) / n
    for l in range(n):
        x, full = PANEL_X[0] + wide * l, wide - 70
        d.text((x, SINGLE_Y), "Z" + "₁₂₃₄"[l], font=mid, fill=CYAN, anchor="lm")
        d.text((x + full, SINGLE_Y), f"{single[i, l]:.2f}", font=mid, fill=TEXT, anchor="rm")
        d.rectangle((x, SINGLE_Y + 28, x + full, SINGLE_Y + 46), outline=GRID)
        d.rectangle((x, SINGLE_Y + 28, x + full * single[i, l], SINGLE_Y + 46), fill=CYAN)
    d.text((60, 104), f"t = {t[i]:5.2f}", font=big, fill=YELLOW, anchor="lm")
    d.text((60, 972), [line for since, line in SAY if t[i] >= since][-1], font=mid, fill=TEXT, anchor="lm")
    im.convert("RGB").save(os.path.join(work, f"c{f:05d}.png"), compress_level=1)


def build(work):
    import hashlib
    import shutil

    from PIL import Image
    from concurrent.futures import ThreadPoolExecutor
    from multiprocessing import Pool
    # the walk, the Blender side of this file and Blender's version, so that a second run cannot pick up other frames
    data = compute()
    source = open(os.path.abspath(__file__), encoding="utf-8").read()
    inside = source[source.index("from __future__"):source.index("\n# ================================================================ outside Blender")]
    parts = [inside.encode(), blender("version")[0].encode()] + [k.encode() + np.asarray(v).tobytes() for k, v in sorted(data.items())]
    stamp = hashlib.sha256(b"".join(parts)).hexdigest()[:12]
    work = os.path.join(work, stamp)
    os.makedirs(work, exist_ok=True)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "visualizations")
    npz = os.path.join(work, "walk.npz")
    np.savez(npz, **data)
    reach = max((project(data["keys"], azimuth(f), data["N"])[:, 0] + RADIUS_1 * np.cbrt(data["amount"][step_of(f)]) * W / UNITS_WIDE).max() for f in range(FRAMES))
    assert data["centroid"][:, 0].max() < DEEPEST
    corner = max(project(data["lattice"], azimuth(f), data["N"])[:, 0].max() for f in range(FRAMES))
    assert max(reach, corner + 10) < CROP          # nothing drawn reaches the part that is not rendered
    check_law(data, npz, work)
    if "--check" in sys.argv:
        return
    blender("backdrop", npz, work)
    with ThreadPoolExecutor(3) as pool:
        for lines in pool.map(lambda s: blender("frames", npz, work, "--first", s, "--step", 3), range(3)):
            print(*lines, sep="\n")
    with Pool(min(12, os.cpu_count() or 1)) as pool:
        pool.map(compose, [(f, npz, work) for f in range(FRAMES)], chunksize=16)
    film, poster = (os.path.normpath(os.path.join(out, "one_square_tetrahedron_film_neon" + x)) for x in (".mp4", ".png"))
    new = os.path.join(work, "film.mp4")
    print(*blender("encode", work, new), sep="\n")
    print(*blender("decode", new, work, 0, 20, POSTER, 250, 500, FRAMES - 1), sep="\n")
    shutil.copyfile(new, film)
    Image.open(os.path.join(work, f"c{POSTER:05d}.png")).resize((1600, 900), Image.LANCZOS).save(poster, optimize=True)
    print("wrote", film, f"({os.path.getsize(film) / 1e6:.1f} MB)", "and", poster)


if __name__ == "__main__":
    if "--" in sys.argv and "bpy" in sys.modules:
        in_blender(sys.argv[sys.argv.index("--") + 1:])
    else:
        import tempfile
        sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
        if "--work" in sys.argv:
            folder = os.path.abspath(sys.argv[sys.argv.index("--work") + 1])
            os.makedirs(folder, exist_ok=True)
            build(folder)
        else:
            with tempfile.TemporaryDirectory() as folder:
                build(folder)
