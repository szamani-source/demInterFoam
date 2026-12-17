#!/usr/bin/env python3
"""Add time and legend labels to rendered frames.
usage: overlay.py FRAMES_NPZ_DIR RENDER_DIR OUT_DIR"""
import sys, os, glob
import numpy as np
from PIL import Image, ImageDraw, ImageFont
fr, rd, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
def font(sz):
    for f in ['/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf',
              '/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf']:
        if os.path.exists(f): return ImageFont.truetype(f, sz)
    return ImageFont.load_default(size=sz)
F1, F2 = font(30), font(19)
for p in sorted(glob.glob(os.path.join(rd, 'frame_*.png'))):
    k = int(p[-8:-4]); t = float(np.load(os.path.join(fr, 'frame_%04d.npz' % k))['t'])
    im = Image.open(p).convert('RGB'); d = ImageDraw.Draw(im)
    d.text((28, 24), 't = %.2f s' % t, fill=(30, 30, 35), font=F1)
    y = 30
    X = im.width - 215
    d.ellipse((X, y, X + 18, y + 18), fill=(222, 130, 30)); d.text((X + 28, y - 2), 'EPS, 100 kg/m3', fill=(30, 30, 35), font=F2)
    d.ellipse((X, y + 32, X + 18, y + 50), fill=(90, 92, 98)); d.text((X + 28, y + 30), 'steel, 7800 kg/m3', fill=(30, 30, 35), font=F2)
    im.save(os.path.join(out, os.path.basename(p)))
