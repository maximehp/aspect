"""Redraw the opportunity comparison from the report and measured clocks."""
import sys
sys.dont_write_bytecode=True
from contour_review import read
from domain_frontier import Image,ImageDraw,sf,here

def chart(path):
    text=(here/'CONTOUR_ORACLE.md').read_text().splitlines()
    def row(name):
        return next(line.strip('|').split('|')[1:] for line in text if line.startswith('| '+name+' '))
    im=Image.new('RGB',(1580,1024),'#101d2c')
    p=ImageDraw.Draw(im)
    white='#f6f7ff'; muted='#c5d2dd'; faint='#2f4456'
    def label(x,y,s,size=21,c=white,anchor='la'):
        p.text((x,y),s,font=sf.font(size),fill=c,anchor=anchor)
    label(38,24,'How much visibility work could exposed boundaries remove?',37)
    label(40,82,'Aspect World     /     Apple M5 Pro     /     Kitchen includes metallic return. Its replay can record a secondary landing first.',22,muted)
    for j,(name,packet,c) in enumerate([('Truck Town','town','#5bd7bd'),('Country Kitchen','second','#ffc87b')]):
        x=40+770*j
        def bar(y,title,value,scale,desc):
            label(x,y,title)
            p.rectangle((x+302,y+5,x+582,y+17),faint)
            p.rectangle((x+302,y+5,x+302+280*value/scale,y+17),c)
            label(x+707,y+20,desc,21,white,'rs')
        label(x,138,name,30,c)
        label(x,190,'Median count at partially lit receivers',24)
        for i,(k,t) in enumerate([('Mixed candidates,','Candidate triangles'),('Active triangles,','Project onto source'),('Sampled nearest','Nearest blockers seen'),('Exposed supports','Exposed supports')]):
            v=int(row(k)[j].split('/')[0])
            bar(239+i*36,t,v,115,str(v))
        label(x,395,'GPU replay on a native subset, 64 directions per lamp',24)
        for i,(k,t) in enumerate([('Ordinary hardware','Hardware queries'),('Free uniform','Free uniform masks'),('Also simple','Add simple mixed¹'),('All masks','All masks free')]):
            v=float(row(k)[2*j])
            bar(443+i*36,t,v,50,f'{v:.2f} ms')
        head=row('Also simple')[1+2*j].strip().replace('−.','−0.').split(' / ')
        label(x,600,'With simple masks¹, time left for 3×  '+head[0]+' ms       /       5×  '+head[1]+' ms',21,c)
        label(x,672,'Actual complete dynamic native 4K frames, 64 directions',24)
        rows=read('contour_'+packet)
        for i,(k,t) in enumerate([('S64','Hardware'),('T64','Prior tiled compiler'),('N64','Exposed contours')]):
            r=rows[k];v=float(r['mean'])
            bar(718+i*36,t+'   '+format(float(r['fps']),'.2f')+' FPS',v,300,f'{v:.2f} ms')
    for y in (125,377,648,847):p.line((40,y,1516,y),faint,2)
    label(40,870,'Counts use 64 meridians and can miss narrow features. Replay reads correct hardware masks for free and retains material work.',20,muted)
    label(40,904,'¹ Adds mixed calls near a receiver with up to eight observed supports. That leaves too little time for 5× even with free discovery.',20,muted)
    label(40,938,'Complete frame times include dynamic preparation and fallback after structural compilation. Settings have different optical errors.',20,muted)
    label(40,972,'See the comparison for accuracy, construction, power and Godot context. These measurements use different populations and clocks.',20,muted)
    im.save(path)
if __name__=='__main__':chart(sys.argv[1])
