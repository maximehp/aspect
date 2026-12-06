"""Render a single comparison from compact review tables."""
import sys
sys.dont_write_bytecode=True
from moment_review import load,fail,veto
from domain_frontier import Image,ImageDraw,sf
def draw(path):
    canvas=Image.new('RGB',(1600,995),'#121f30')
    p=ImageDraw.Draw(canvas)
    white,muted,stroke='#f1f6f8','#bccee0','#33485b'
    def text(x,y,t,size=20,color=white,right=False):
        p.text((x,y),t,font=sf.font(size),fill=color,anchor='rt' if right else 'lt')
    text(40,35,'Sharing finite light across nearby receivers',38)
    text(40,98,'Native 3840 × 2160    /    Apple M5 Pro    /    two moving sphere lights    /    64 nominal directions per light',22,muted)
    names=[('S','Full hardware'),('N','Prior openings'),('P','Local moment'),('B','Narrow bound'),
           ('U','Pooled mask'),('V','Pooled moment'),('F','Fused pool'),('D','Repair mixed'),
           ('Q','Pool + openings'),('H','Depth guard'),('A','Arc integral'),('E','Eight rings'),('W','Arc + pool')]
    for i,(s,title,color) in enumerate([('town','Truck Town','#62d7bc'),('direct','Country Kitchen, reflections disabled','#ffbf76')]):
        rows=load(s)
        x=40+785*i
        text(x,164,title,30,color)
        for at,t in [(435,'Frame ms'),(510,'FPS'),(622,'Motion¹'),(715,'Gate²')]:
            text(x+at,221,t,color=muted,right=True)
        for j,(k,t) in enumerate(names):
            r=rows[k+'64'];b=rows['N64']
            y=261+j*38
            text(x,y,t)
            v=float(r['mean'])
            p.rectangle((x+171,y+4,x+339,y+13),stroke)
            p.rectangle((x+171,y+4,x+171+min(168,v*.54),y+13),color)
            ok=not any(fail(r,b,q) for q in ('model','cycles')) and not veto(r,b,rows['S64'],s)
            for at,z in [(435,v),(510,float(r['fps'])),(622,float(r['cycles_warmMotion']))]:
                text(x+at,y,f'{z:.2f}',right=True)
            text(x+715,y,'base' if k=='N' else ('within' if ok else 'miss'),color=color if ok else muted,right=True)
    p.line((40,782,1540,782),stroke,2)
    lines=['¹ Display RGB motion RMS against independent Cycles on the warm 240 × 240 crop. Lower is better. Reference noise remains.',
           '² Paired tolerances and hard sites against prior openings. Passing cannot establish an absolute quality tier or equal appearance.',
           'Pooling changes local directional support. Complete serial clocks charge dynamic updates and fallback after structural import.',
           'External context only. Four-state Godot point took 8.31 ms (120 FPS) and 10.23 ms (98 FPS), with different optics and clocks.',
           'See MOMENT.md for physical outliers, sample counts, uncertainty, the external ray comparison and stronger conventional alternatives.']
    for i,line in enumerate(lines):text(40,806+34*i,line,20,muted)
    canvas.save(path)
if __name__=='__main__':draw(sys.argv[1])
