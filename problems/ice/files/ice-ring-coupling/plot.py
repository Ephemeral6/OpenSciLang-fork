"""Plot aggregate losses and split a single counterexample. Uses no remote assets."""
from pathlib import Path
from importlib.util import find_spec
from functools import lru_cache
import sys,csv
from PIL import Image,ImageDraw,ImageFont


def render(root):
    def load(name):
        with (root/(name+'.csv')).open(encoding='utf8') as f:
            return list(csv.DictReader(f))
    rows=load('stats')[:4]
    part=next(t for t in load('partition') if t['trial']=='90i-12-25' and t['policy']=='full')
    img=Image.new('RGB',(2480,1250),'white')
    dr=ImageDraw.Draw(img)
    ink='#172f3f'
    grid='#dde4e7'
    dim='#435966'
    pos='#007966'
    neg='#b14e20'
    @lru_cache(None)
    def face(size,bold):
        p=Path(find_spec('matplotlib').origin).parent/'mpl-data/fonts/ttf'
        return ImageFont.truetype(str(p/('DejaVuSans'+('-Bold' if bold else '')+'.ttf')),2*size)
    def word(x,y,text,size=15,color=ink,bold=False,anchor='lm'):
        dr.text((round(2*x),round(2*y)),text,fill=color,font=face(size,bold),anchor=anchor)
    def box(x,y,u,v,c):
        dr.rectangle((round(2*x),round(2*y),round(2*u),round(2*v)),fill=c)
    word(36,42,'Disjoint water rings   /   What changes when the surroundings can move?',25,ink,True)
    word(36,82,'TIP4P     •     Energy contrasts in kJ/mol     •     Six starting geometries',16,dim)
    box(36,108,1204,109,grid)
    word(36,145,'A    Absolute error vs. sequential relaxation',19,ink,True)
    word(36,178,'36 distance-ranked pairs, excluding the two known switches',15,dim)
    word(649,145,'B    Why the sign can change',19,ink,True)
    word(649,178,'90i-12-25,  full relaxation,  nearest O–O distance 4.44 Å',15,dim)
    for t in range(5):
        x=182+94*t
        box(x,233,x+.6,510,grid)
        word(x,535,f'{.06*t:.2f}',14,dim,False,'mm')
    for x,k,c in [(182,'Mean',pos),(319,'Median','#516d9c')]:
        box(x,204,x+16,216,c)
        word(x+23,210,k,14,dim)
    for j,(name,r) in enumerate(zip(('Set J = 0','Frozen','Rings','Rings + near'),rows)):
        y=265+70*j
        word(36,y,name,15,ink,True)
        for i,(k,c) in enumerate([('mae',pos),('median','#516d9c')]):
            x=182+float(r[k])*94/.06
            z=y-13+26*i
            box(182,z-8,x,z+8,c)
            word(x+5,z,f"{float(r[k]):.3f}",13,ink)
    box(613,133,614,540,grid)
    zero=924
    for t in range(-1,4):
        x=zero+73*t
        box(x,232,x+1,510,dim if not t else grid)
        word(x,535,f'{.5*t:.1f}',14,dim,False,'mm')
    for i,(k,label) in enumerate([('between','Across rings'),('within','Within rings'),
                                  ('environment','Rest involved'),('interaction','Sum')]):
        y=265+70*i
        v=float(part[k])
        x=zero+v*146
        word(649,y,label,15,ink,True)
        box(min(x,zero),y-12,max(x,zero),y+12,ink if i==3 else pos if v>0 else neg)
        word(x+6 if v>0 else x-6,y,f'{v:+.3f}',14,ink,True,'lm' if v>0 else 'rm')
        if i==2:
            box(649,y+34,1204,y+35,grid)
    word(36,587,'Lower is closer to the sequential four-state contrast.',15,dim)
    word(649,587,'Rest includes every pair touching a non-ring molecule.',15,dim)
    img.save(root/'coupling.png',optimize=True)


if __name__=='__main__':
    render(Path(sys.argv[1]))
