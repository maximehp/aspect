"""Small native-coordinate controls independent of the benchmark scenes."""
import argparse, json, math, struct, subprocess, sys, tempfile
from pathlib import Path
from render import HERE,sha
def packet(kind):
    ball=[50,0,0,.5,.8,.6,.4,0]
    if kind=='ball':ball[0]=0
    if kind=='blocked_ball':ball[:4]=[0,1.6,0,.15]
    lamps=[[0,2,0,10,1,2,3,10],[0,3,0,10,.5,1,1.5,10]]
    mirror=[1,0,2,0,-4,-4,4,4,0,0,0,-1]
    black=[*mirror[:-1],0]
    sheets=[mirror,black]
    if kind=='tie_black':sheets.reverse()
    if kind=='blocked_sheet':sheets.append([1,0,2,1.5,-4,-4,4,4,0,0,0,0])
    if kind=='escape':sheets=[[1,0,2,0,20,20,21,21,0,0,0,0]]
    if kind=='primary':lamps[0][1]=.75;lamps[1][1]=.8;sheets=[black]
    rows=[ball,*lamps,*sheets]
    return dict(width=3840,height=2160,rows=rows,panels=2,delta=[[[0]*len(r) for r in rows] for _ in range(5)])
def main():
    p=argparse.ArgumentParser();p.add_argument('--exe',type=Path,required=True);args=p.parse_args()
    kinds=['mirror','tie_black','blocked_sheet','blocked_ball','escape','primary','ball']
    doc=packet(kinds[0]);doc['replacements']=list(map(packet,kinds[1:]))
    doc['frames']=[dict(packet=i,edit=[0]*5,basis=[0,1,0,3840,0,-1,0,2160,1,0,0,0,0,0,1,0]) for i in range(len(kinds))]
    results={}
    with tempfile.TemporaryDirectory() as tmp:
        file=Path(tmp)/'input.json';file.write_text(json.dumps(doc))
        def draw(i,crop,batch=4):
            path=Path(tmp)/'out'
            subprocess.run([sys.executable,HERE/'render.py',file,str(i),path,'--exe',args.exe,
                '--depth','2','--spp','16','--batch',str(batch),'--crop',*map(str,crop)],check=True,stdout=subprocess.DEVNULL)
            assert not any(Path(str(path)+'.tail').read_bytes()) and not any(Path(str(path)+'.deep').read_bytes())
            return path.read_bytes()
        for i,k in enumerate(kinds):
            b=draw(i,[1920,1080,1,1]);v=struct.unpack('<3f',b)
            results[k]=v
            if k=='mirror':
                F=((1.333-1)/(1.333+1))**2
                assert max(abs(x-F*y) for x,y in zip(v,[1.5,3,4.5]))<1e-6
            elif k=='ball':
                assert max(abs(x-y) for x,y in zip(v,[1.2,1.8,1.8]))<.003
                assert draw(i,[1919,1079,3,3])[48:60]==b
                other=struct.unpack('<3f',draw(i,[1920,1080,1,1],1))
                assert max(abs(x-y) for x,y in zip(v,other))<1e-6
            else:assert max(map(abs,v))==0
    print(json.dumps(dict(checks=results,source={n:sha((HERE/n).read_bytes()) for n in ('check.py','render.py','run.mm','path.metal')}),indent=2))
if __name__=='__main__':main()
