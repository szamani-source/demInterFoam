import json, sys
from PIL import Image, ImageDraw, ImageFont
meta=json.load(open('/mnt/project-files/blender/spheres.json'))
def font(sz,bold=False):
    for p in ['/usr/share/fonts/truetype/dejavu/DejaVuSans%s.ttf'%('-Bold' if bold else '')]:
        try: return ImageFont.truetype(p,sz)
        except Exception: pass
    return ImageFont.load_default()
F1,F2,F3=font(30,True),font(22),font(24)
names={'bf':'Body-fitted (moving mesh)','res':'Resolved (immersed boundary)','unr':'Unresolved (point particle)'}
sub={'bf':'reference','res':'0.5 mm cells','unr':'2.5 mm cells'}
src,dst=sys.argv[1],sys.argv[2]
for k in range(1,41):
    im=Image.open(f'{src}/frame_{k:03d}.png').convert('RGB'); W,H=im.size; d=ImageDraw.Draw(im)
    d.text((40,28),'5 mm glass sphere entering water at 0.3 m/s',font=F1,fill=(25,25,25))
    d.text((W-40,32),f't = {k:2d} ms',font=F3,fill=(25,25,25),anchor='ra')
    for m,cx in zip(['bf','res','unr'],[0.234,0.5,0.766]):
        x=int(cx*W); t,zc,u=meta[m][k-1]
        d.text((x,H-92),names[m],font=F3,fill=(25,25,25),anchor='ma')
        d.text((x,H-58),f'{sub[m]}   ·   speed {u:.3f} m/s',font=F2,fill=(90,90,90),anchor='ma')
    im.save(f'{dst}/f_{k:03d}.png')
