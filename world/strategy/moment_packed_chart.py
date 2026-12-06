"""Admitted-only curves from the robustness repeat, including weaker outcomes."""
import sys
sys.dont_write_bytecode=True
from domain_frontier import Image,ImageDraw,sf,here,csv,os,Path,np
def draw(path):
    root=Path(os.getenv('ASPECT_MOMENT_TABLES',here))
    with (root/'moment_packed.csv').open() as h:rows=list(csv.DictReader(h))
    im=Image.new('RGB',(1640,1060),'#0f1e2a')
    pen=ImageDraw.Draw(im)
    white,dim,grid='#f4f8ff','#c5d6e1','#2b4356'
    colors={'S':'#ffbd6a','Sobol':'#ffd7a8','N':'#99b3ff','Band':'#dc9ae5','Trig':'#5be1be'}
    def text(x,y,s,size=20,c=white,a='lt'):pen.text((x,y),s,font=sf.font(size),fill=c,anchor=a)
    text(44,29,'When the visible opening is already known',39)
    text(44,93,'Apple M5 Pro    /    native 4K inputs    /    packed GPU work only    /    lower and farther left is better',23,dim)
    for x,(k,name) in zip([46,335,626,894,1235],zip(colors,['Hardware spiral','Shifted Sobol','Prior method 36','General interval sampler','Integrated moment'])):
        pen.ellipse((x,153,x+14,167),fill=colors[k]);text(x+26,150,name,21)
    for i,(scene,name,admission,choice) in enumerate([('town','Truck Town','0.081%','Trig64'),('second','Country Kitchen','0.189%','Trig64')]):
        d={r['mode']:r for r in rows if r['scene']==scene and not r['mode'].startswith('serial')}
        x=45+810*i
        text(x,213,name,29)
        text(x+755,221,admission+' of eligible calls admit this operation',18,dim,'rt')
        text(x,265,'Linear RGB RMS error',18,dim)
        left=x+87;right=x+723;top=306;bottom=680
        def pos(t,e):
            return (left+(np.log10(float(t))+2)/3*(right-left),top+(-1-np.log10(float(e)))/4*(bottom-top))
        for e in [.1,.01,.001,.0001,.00001]:
            y=pos(1,e)[1];pen.line((left,y,right,y),grid,2)
            text(left-10,y,str(format(e,'.5f')).rstrip('0'),18,dim,'rm')
        for t in [.01,.1,1,10]:
            u=pos(t,1)[0];pen.line((u,top,u,bottom),grid,2);text(u,bottom+12,str(t),18,dim,'mt')
        text((left+right)/2,729,'GPU service per measured queue (ms)',18,dim,'mt')
        for k in colors:
            keys=[j for j in d if j.startswith(k) and (k=='Sobol' or j[len(k):].isdigit())]
            if k!='Sobol':keys.sort(key=lambda j:int(j[len(k):]))
            pts=[pos(d[j]['ms'],d[j]['rms']) for j in keys]
            if k!='Sobol':pen.line(pts,colors[k],3)
            for u,v in pts:pen.ellipse((u-4,v-4,u+4,v+4),fill=colors[k])
        for j,k in enumerate([choice,'S4096']):
            r=d[k];u,v=pos(r['ms'],r['rms'])
            c=colors['Trig' if j==0 else 'S']
            pen.ellipse((u-10,v-10,u+10,v+10),outline=white,width=2)
            label=('Moment '+k[4:] if not j else 'Spiral 4,096')
            text(x+5,788+33*j,label,20,c)
            text(x+171,788+33*j,f"{float(r['ms']):.4f} ms      RMS {float(r['rms']):.3g}      peak {float(r['peak']):.3g}",20)
    pen.line((44,876,1590,876),grid,2)
    lines=['Each queue contains a hash sample of actual partial calls from one pose. Discovery, compaction, scatter and every fallback are excluded.',
           'Error uses two shifted 16,384-site hardware estimates. The circled points lose no positives seen by both draws. Near ties remain uncertain.',
           'The plots show component measurements. Complete native frame tests, external clocks and independent Cycles comparisons are in MOMENT.md.',
           'Godot point lighting cannot price this operation. No equivalent perception or application speedup follows from the curves.']
    for i,line in enumerate(lines):text(44,903+34*i,line,20,dim)
    im.save(path)
if __name__=='__main__':draw(sys.argv[1])
