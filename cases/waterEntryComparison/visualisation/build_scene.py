# Realistic render of the three water-entry models side by side.
# Usage:  blender -b -P build_scene.py -- [--frames 1-40] [--samples 64] [--res 1600x680] [--out renders]
# Needs bf.npz, res.npz, unr.npz and spheres.json next to this script.
# Units: 1 Blender unit = 10 mm. Still water level is z = 0.
import bpy, sys, os, json, math, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else []
def arg(name, default):
    return argv[argv.index(name) + 1] if name in argv else default
f0, f1 = map(int, arg('--frames', '1-40').split('-'))
SAMPLES = int(arg('--samples', '64'))
RX, RY = map(int, arg('--res', '1600x680').split('x'))
OUT = os.path.join(HERE, arg('--out', 'renders'))
os.makedirs(OUT, exist_ok=True)

S = 0.1                      # mm -> BU
MODELS = ['bf', 'res', 'unr']
XOFF = {'bf': -3.3, 'res': 0.0, 'unr': 3.3}   # panel centres (BU), 33 mm apart
HALF = 1.2                   # water box half width (12 mm)
ZBOT, ZTOP = -2.0, 0.8       # water box bottom, tank top (BU)
RSPH = 0.248                 # sphere radius (BU), a hair under the 2.5 mm hole

meta = json.load(open(os.path.join(HERE, 'spheres.json')))
data = {m: np.load(os.path.join(HERE, m + '.npz')) for m in MODELS}

# ---------------------------------------------------------------- scene reset
bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene
sc.render.engine = 'CYCLES'
sc.cycles.samples = SAMPLES
try:
    sc.cycles.use_denoising = True
except Exception:
    pass
sc.cycles.max_bounces = 24
sc.cycles.transmission_bounces = 24
sc.cycles.transparent_max_bounces = 24
sc.cycles.glossy_bounces = 8
sc.cycles.caustics_reflective = False
sc.cycles.caustics_refractive = False
sc.render.resolution_x, sc.render.resolution_y = RX, RY
sc.render.resolution_percentage = 100
sc.render.image_settings.file_format = 'PNG'
try:
    sc.view_settings.view_transform = 'AgX'
except Exception:
    sc.view_settings.view_transform = 'Filmic'
sc.view_settings.look = 'None'

def bsdf_input(node, *names):
    for n in names:
        if n in node.inputs:
            return node.inputs[n]
    return None

def principled(name, color, rough=0.0, ior=1.45, trans=0.0, metal=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes['Principled BSDF']
    b.inputs['Base Color'].default_value = (*color, 1)
    b.inputs['Roughness'].default_value = rough
    b.inputs['IOR'].default_value = ior
    b.inputs['Metallic'].default_value = metal
    t = bsdf_input(b, 'Transmission Weight', 'Transmission')
    if t: t.default_value = trans
    return m, b

# water: clear dielectric with a faint blue volume absorption
water, wb = principled('Water', (1, 1, 1), 0.0, 1.333, 1.0)
nt = water.node_tree
vol = nt.nodes.new('ShaderNodeVolumeAbsorption')
vol.inputs['Color'].default_value = (0.55, 0.80, 0.95, 1)
vol.inputs['Density'].default_value = 0.35
nt.links.new(vol.outputs[0], nt.nodes['Material Output'].inputs['Volume'])

glass, _ = principled('TankGlass', (0.95, 1.0, 0.98), 0.0, 1.5, 1.0)
bead, bb = principled('GlassBead', (0.85, 0.95, 0.9), 0.03, 1.52, 1.0)
bv = bead.node_tree.nodes.new('ShaderNodeVolumeAbsorption')
bv.inputs['Color'].default_value = (0.15, 0.55, 0.35, 1)
bv.inputs['Density'].default_value = 6.0
bead.node_tree.links.new(bv.outputs[0], bead.node_tree.nodes['Material Output'].inputs['Volume'])
backdrop, _ = principled('Backdrop', (0.82, 0.83, 0.85), 0.55)
base, _ = principled('Base', (0.08, 0.08, 0.09), 0.35)

# ---------------------------------------------------------------- static geometry
def box(name, cx, cy, cz, sx, sy, sz, mat):
    bpy.ops.mesh.primitive_cube_add(location=(cx, cy, cz))
    o = bpy.context.active_object; o.name = name
    o.scale = (sx / 2, sy / 2, sz / 2); o.data.materials.append(mat)
    return o

T = 0.04   # glass wall thickness (0.4 mm)
G = 0.004  # gap between water and glass
for m in MODELS:
    x0 = XOFF[m]; inner = HALF + G; h = ZTOP - ZBOT; zc = (ZTOP + ZBOT) / 2
    for sgn in (-1, 1):
        box(f'{m}_wx{sgn}', x0 + sgn * (inner + T / 2), 0, zc, T, 2 * inner + 2 * T, h, glass)
        box(f'{m}_wy{sgn}', x0, sgn * (inner + T / 2), zc, 2 * inner, T, h, glass)
    box(f'{m}_floor', x0, 0, ZBOT - G - T / 2, 2 * inner + 2 * T, 2 * inner + 2 * T, T, glass)
    box(f'{m}_base', x0, 0, ZBOT - G - T - 0.06, 2 * inner + 0.3, 2 * inner + 0.3, 0.12, base)

# curved studio backdrop (floor sweeping up into a back wall)
W = 14.0; zf = ZBOT - 0.25; R = 3.0; yback = 4.0; nseg = 24
prof = [(-8.0, zf)]
for i in range(nseg + 1):
    a = (math.pi / 2) * i / nseg
    prof.append((yback - R + R * math.sin(a), zf + R - R * math.cos(a)))
prof.append((yback, zf + 10.0))
verts = []; faces = []
for (y, z) in prof:
    verts += [(-W, y, z), (W, y, z)]
for i in range(len(prof) - 1):
    faces.append((2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1))
me = bpy.data.meshes.new('Backdrop'); me.from_pydata(verts, [], faces); me.update()
for p in me.polygons: p.use_smooth = True
bd = bpy.data.objects.new('Backdrop', me); sc.collection.objects.link(bd); bd.data.materials.append(backdrop)

# ---------------------------------------------------------------- lights, world, camera
def area(name, loc, rot, size, power, color=(1, 1, 1)):
    l = bpy.data.lights.new(name, 'AREA'); l.size = size; l.energy = power; l.color = color
    o = bpy.data.objects.new(name, l); sc.collection.objects.link(o)
    o.location = loc; o.rotation_euler = rot
    return o
area('Key', (-5.0, -6.0, 5.0), (math.radians(55), 0, math.radians(-40)), 5.0, 900)
area('Fill', (6.0, -5.0, 2.0), (math.radians(70), 0, math.radians(50)), 6.0, 350, (0.92, 0.96, 1.0))
area('Back', (0.0, 3.0, 1.5), (math.radians(-80), 0, 0), 8.0, 500)
area('Top', (0.0, 0.0, 6.0), (0, 0, 0), 9.0, 400)

world = bpy.data.worlds.new('World'); sc.world = world; world.use_nodes = True
world.node_tree.nodes['Background'].inputs['Color'].default_value = (0.55, 0.57, 0.60, 1)
world.node_tree.nodes['Background'].inputs['Strength'].default_value = 0.35

cam_d = bpy.data.cameras.new('Cam'); cam_d.lens = 70
cam = bpy.data.objects.new('Cam', cam_d); sc.collection.objects.link(cam); sc.camera = cam
cam.location = (0.0, -24.0, 5.0)
tgt = bpy.data.objects.new('Target', None); sc.collection.objects.link(tgt); tgt.location = (0, 0, -0.75)
c = cam.constraints.new('TRACK_TO'); c.target = tgt; c.track_axis = 'TRACK_NEGATIVE_Z'; c.up_axis = 'UP_Y'
cam_d.dof.use_dof = True; cam_d.dof.focus_object = tgt; cam_d.dof.aperture_fstop = 11

# spheres
spheres = {}
for m in MODELS:
    bpy.ops.mesh.primitive_uv_sphere_add(radius=RSPH, segments=64, ring_count=32)
    o = bpy.context.active_object; o.name = f'{m}_sphere'
    bpy.ops.object.shade_smooth(); o.data.materials.append(bead); spheres[m] = o

# water mesh objects (geometry replaced every frame)
wobj = {}
for m in MODELS:
    me = bpy.data.meshes.new(f'{m}_water'); o = bpy.data.objects.new(f'{m}_water', me)
    sc.collection.objects.link(o); o.data.materials.append(water); o.location = (XOFF[m], 0, 0)
    wobj[m] = o

def set_mesh(o, v, f):
    me = o.data; me.clear_geometry()
    v = (v.astype(np.float32) * S)
    # keep the water a hair inside the tank glass
    v[:, 0] = np.clip(v[:, 0], -HALF, HALF); v[:, 1] = np.clip(v[:, 1], -HALF, HALF)
    v[:, 2] = np.maximum(v[:, 2], ZBOT)
    me.vertices.add(len(v)); me.vertices.foreach_set('co', v.ravel())
    n = len(f)
    me.loops.add(3 * n); me.loops.foreach_set('vertex_index', f.astype(np.int32).ravel())
    me.polygons.add(n)
    me.polygons.foreach_set('loop_start', np.arange(0, 3 * n, 3, dtype=np.int32))
    me.polygons.foreach_set('loop_total', np.full(n, 3, dtype=np.int32))
    me.update(calc_edges=True); me.validate()
    me.polygons.foreach_set('use_smooth', np.ones(n, dtype=bool)); me.update()

for k in range(f0, f1 + 1):
    t0 = time.time()
    for m in MODELS:
        set_mesh(wobj[m], data[m][f'v{k}'], data[m][f'f{k}'])
        zc = meta[m][k - 1][1] * S
        spheres[m].location = (XOFF[m], 0, zc)
    sc.render.filepath = os.path.join(OUT, f'frame_{k:03d}.png')
    bpy.ops.render.render(write_still=True)
    print(f'frame {k} done in {time.time() - t0:.0f} s', flush=True)
