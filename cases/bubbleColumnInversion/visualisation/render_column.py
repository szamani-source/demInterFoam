# Realistic Cycles render of the bubble column (water surface, bubbles, particles).
# Usage: python render_column.py -- --frames DIR --out DIR [--range 0-60] [--samples 32] [--res 720x1280]
# (bpy as a Python module, or blender -b -P render_column.py -- ...)
# Frames come from export.py. Units: 1 Blender unit = 10 mm; column 40 x 40 x 180 mm.
import bpy, sys, os, math, time, glob
import numpy as np

argv = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else []
def arg(name, default):
    return argv[argv.index(name) + 1] if name in argv else default
FR = arg('--frames', 'frames'); OUT = arg('--out', 'renders')
SAMPLES = int(arg('--samples', '32'))
RX, RY = map(int, arg('--res', '720x1280').split('x'))
files = sorted(glob.glob(os.path.join(FR, 'frame_*.npz')))
r0, r1 = map(int, arg('--range', '0-%d' % (len(files) - 1)).split('-'))
os.makedirs(OUT, exist_ok=True)

S = 0.1; HALF = 2.0; ZTOP = 18.0; NLIGHT = 20; RP = 0.1   # particle radius (BU)

bpy.ops.wm.read_factory_settings(use_empty=True)
sc = bpy.context.scene
sc.render.engine = 'CYCLES'
sc.cycles.device = 'CPU'
sc.cycles.samples = SAMPLES
sc.cycles.use_denoising = True
sc.cycles.max_bounces = 16; sc.cycles.transmission_bounces = 16
sc.cycles.transparent_max_bounces = 16; sc.cycles.glossy_bounces = 6
sc.cycles.caustics_reflective = False; sc.cycles.caustics_refractive = False
sc.render.resolution_x, sc.render.resolution_y = RX, RY
sc.render.image_settings.file_format = 'PNG'
sc.view_settings.view_transform = 'AgX'

def principled(name, color, rough=0.0, ior=1.45, trans=0.0, metal=0.0):
    m = bpy.data.materials.new(name); m.use_nodes = True
    b = m.node_tree.nodes['Principled BSDF']
    b.inputs['Base Color'].default_value = (*color, 1)
    b.inputs['Roughness'].default_value = rough
    b.inputs['IOR'].default_value = ior
    b.inputs['Metallic'].default_value = metal
    b.inputs['Transmission Weight'].default_value = trans
    return m, b

water, _ = principled('Water', (1, 1, 1), 0.0, 1.333, 1.0)
vol = water.node_tree.nodes.new('ShaderNodeVolumeAbsorption')
vol.inputs['Color'].default_value = (0.60, 0.84, 0.97, 1)
vol.inputs['Density'].default_value = 0.12
water.node_tree.links.new(vol.outputs[0], water.node_tree.nodes['Material Output'].inputs['Volume'])
glass, _ = principled('Glass', (0.97, 1.0, 0.99), 0.0, 1.5, 1.0)

def shadow_transparent(m):
    # Shadow rays pass straight through (no refractive caustics needed to
    # light the particles inside the water and the glass)
    nt = m.node_tree; out = nt.nodes['Material Output']; b = nt.nodes['Principled BSDF']
    lp = nt.nodes.new('ShaderNodeLightPath'); tr = nt.nodes.new('ShaderNodeBsdfTransparent')
    mix = nt.nodes.new('ShaderNodeMixShader')
    nt.links.new(lp.outputs['Is Shadow Ray'], mix.inputs[0])
    nt.links.new(b.outputs[0], mix.inputs[1]); nt.links.new(tr.outputs[0], mix.inputs[2])
    nt.links.new(mix.outputs[0], out.inputs['Surface'])
shadow_transparent(water); shadow_transparent(glass)
eps, eb = principled('EPS', (0.98, 0.55, 0.08), 0.5)   # dyed EPS (orange) for contrast
eb.inputs['Subsurface Weight'].default_value = 0.3
eb.inputs['Subsurface Radius'].default_value = (0.05, 0.05, 0.05)
eb.inputs['Subsurface Scale'].default_value = 0.02
steel, _ = principled('Steel', (0.30, 0.31, 0.33), 0.3, metal=1.0)
backdrop, _ = principled('Backdrop', (0.80, 0.81, 0.83), 0.6)
base, _ = principled('Base', (0.07, 0.07, 0.08), 0.35)
brass, _ = principled('Sparger', (0.55, 0.42, 0.25), 0.3, metal=1.0)

def box(name, c, s, mat):
    bpy.ops.mesh.primitive_cube_add(location=c)
    o = bpy.context.active_object; o.name = name; o.scale = tuple(x / 2 for x in s)
    o.data.materials.append(mat); return o

T = 0.08; G = 0.005; inner = HALF + G
for sg in (-1, 1):
    box('wx%d' % sg, (sg * (inner + T / 2), 0, ZTOP / 2), (T, 2 * inner + 2 * T, ZTOP), glass)
    box('wy%d' % sg, (0, sg * (inner + T / 2), ZTOP / 2), (2 * inner, T, ZTOP), glass)
box('floor', (0, 0, -G - T / 2), (2 * inner + 2 * T, 2 * inner + 2 * T, T), glass)
box('base', (0, 0, -G - T - 0.4), (2 * inner + 1.2, 2 * inner + 1.2, 0.8), base)
box('sparger', (0, 0, -0.02), (0.8, 0.8, 0.03), brass)

# studio sweep
W = 30.0; zf = -0.8 - G - T; R = 6.0; yb = 9.0
prof = [(-20.0, zf)] + [(yb - R + R * math.sin(a), zf + R - R * math.cos(a))
                        for a in np.linspace(0, math.pi / 2, 25)] + [(yb, zf + 40)]
verts = [v for (y, z) in prof for v in ((-W, y, z), (W, y, z))]
faces = [(2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1) for i in range(len(prof) - 1)]
me = bpy.data.meshes.new('Backdrop'); me.from_pydata(verts, [], faces); me.update()
for p in me.polygons: p.use_smooth = True
bd = bpy.data.objects.new('Backdrop', me); sc.collection.objects.link(bd); bd.data.materials.append(backdrop)

def area(name, loc, rot, size, power, color=(1, 1, 1)):
    l = bpy.data.lights.new(name, 'AREA'); l.size = size; l.energy = power; l.color = color
    o = bpy.data.objects.new(name, l); sc.collection.objects.link(o)
    o.location = loc; o.rotation_euler = tuple(math.radians(a) for a in rot)
area('Key', (-12, -14, 16), (50, 0, -40), 8, 3500)
area('Fill', (14, -12, 8), (70, 0, 50), 10, 1500, (0.92, 0.96, 1.0))
area('Rim', (0, 14, 30), (-35, 0, 0), 12, 2500)
world = bpy.data.worlds.new('W'); sc.world = world; world.use_nodes = True
world.node_tree.nodes['Background'].inputs['Color'].default_value = (0.55, 0.57, 0.6, 1)
world.node_tree.nodes['Background'].inputs['Strength'].default_value = 0.3

cd = bpy.data.cameras.new("Cam"); cd.lens = 100
cam = bpy.data.objects.new('Cam', cd); sc.collection.objects.link(cam); sc.camera = cam
cam.location = (7.0, -56.0, 11.0)
tgt = bpy.data.objects.new('T', None); sc.collection.objects.link(tgt); tgt.location = (0, 0, 8.6)
c = cam.constraints.new('TRACK_TO'); c.target = tgt; c.track_axis = 'TRACK_NEGATIVE_Z'; c.up_axis = 'UP_Y'

d0 = np.load(files[0]); NP = d0['xp'].shape[0]
parts = []
for i in range(NP):
    bpy.ops.mesh.primitive_uv_sphere_add(radius=RP, segments=24, ring_count=12)
    o = bpy.context.active_object; bpy.ops.object.shade_smooth()
    o.data.materials.append(eps if i < NLIGHT else steel); parts.append(o)

wme = bpy.data.meshes.new('water'); wo = bpy.data.objects.new('water', wme)
sc.collection.objects.link(wo); wo.data.materials.append(water)

def set_mesh(me, v, f):
    me.clear_geometry()
    v = v.astype(np.float32) * S
    v[:, 0] = np.clip(v[:, 0], -HALF, HALF); v[:, 1] = np.clip(v[:, 1], -HALF, HALF)
    v[:, 2] = np.maximum(v[:, 2], 0.0)
    me.vertices.add(len(v)); me.vertices.foreach_set('co', v.ravel())
    n = len(f)
    me.loops.add(3 * n); me.loops.foreach_set('vertex_index', f.astype(np.int32).ravel())
    me.polygons.add(n)
    me.polygons.foreach_set('loop_start', np.arange(0, 3 * n, 3, dtype=np.int32))
    me.polygons.foreach_set('loop_total', np.full(n, 3, dtype=np.int32))
    me.update(calc_edges=True); me.validate()
    me.polygons.foreach_set('use_smooth', np.ones(n, dtype=bool)); me.update()

for k in range(r0, r1 + 1):
    t0 = time.time(); d = np.load(files[k])
    set_mesh(wme, d['v'], d['f'])
    for i, o in enumerate(parts):
        x = d['xp'][i]
        o.location = tuple(x * S) if np.all(np.isfinite(x)) else (0, 0, -50)
    sc.render.filepath = os.path.join(OUT, 'frame_%04d.png' % k)
    bpy.ops.render.render(write_still=True)
    print('frame %d (t = %.3f s) %.0f s' % (k, float(d['t']), time.time() - t0), flush=True)
