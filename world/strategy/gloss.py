"""Native I Am Good SSR intervention. Run on an idle Mac, without player input."""
import json, os, signal, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
GAME = HERE.parent / 'adapters/games'
sys.dont_write_bytecode = True
sys.path.insert(0, str(GAME))
import bench, play

POSES = (145,146,275,276)
EXPECTED = 'cb47284c1cd44f71f1dd7659757c83cbebc66818a77c160d2a24c6084bf1653e'


def replay(root):
    project = play.setup(root, qa=True)
    level = project / play.LEVEL.removeprefix('res://')
    src = level.read_text()
    marker = 'ssr_max_steps = 51'
    if src.count(marker) != 1 or 'ssr_enabled =' in src:
        raise ValueError('review changed authored settings')
    play.SAMPLES = POSES
    def run(mode, tag, capture=False):
        level.write_text(src.replace(marker, 'ssr_enabled = true\n'+marker) if mode=='ssr' else src)
        rows = bench.run(project, root/tag, 'original' if mode=='ssr' else mode,
                         swap=False, capture=capture, label=tag)
        if bench.fingerprint(rows)!=EXPECTED:
            raise ValueError('changed gameplay')
        return rows
    timed={m:[] for m in ('original','ssr','aspect')}
    for j,order in enumerate([('original','ssr','aspect'),('aspect','ssr','original')]):
        for m in order:
            timed[m].append(run(m,m+str(j)))
    for m,runs in timed.items():
        print('TIME',m,'all',bench.timing(sum(runs,[])),
              'after first',bench.timing(sum((v[1:] for v in runs),[])),
              'peak device bytes',max(r['rd'] for v in runs for r in v),flush=True)
    data={m:run(m,m,True) for m in ('original','ssr','audit','aspect')}
    bench.match(data['audit'],data['aspect'],True)
    for f in POSES:
        if (root/'audit'/f'{f:04}.png').read_bytes()!=(root/'original'/f'{f:04}.png').read_bytes():
            raise ValueError('audit changed original store')
    print('CAPTURE OK',flush=True)


def regions(root):
    from PIL import Image, ImageChops, ImageStat, ImageFilter
    # Fix each first pose's highest SSR change tile, then follow the same screen area.
    tiles={}
    for f in POSES[::2]:
        a,b=(Image.open(root/m/f'{f:04}.png').convert('RGB') for m in ('original','ssr'))
        assert a.size==b.size==(3840,2160)
        diff=ImageChops.difference(a,b)
        scores=sorted((sum(ImageStat.Stat(diff.crop((x,y,x+120,y+120))).sum2),x,y)
                      for x in range(0,3840,120) for y in range(120,2160,120))
        score,x,y=scores[-1]
        if not score:raise ValueError('SSR has no effect')
        print('SCREEN',f,x,y,'peak and global SSR RMS',
              (score/(3*120**2))**.5,(sum(s[0] for s in scores)/(3*3840*2040))**.5,flush=True)
        # Hindsight only. A single byte over the limit survives the 8x8 mean.
        for cap in (0,1):
            union=None
            for i in (f,f+1):
                u,v=(Image.open(root/m/f'{i:04}.png').convert('RGB') for m in ('original','ssr'))
                red,green,blue=ImageChops.difference(u,v).crop((0,120,3840,2160)).split()
                peak=ImageChops.lighter(red,ImageChops.lighter(green,blue))
                mask=peak.point(lambda p:255*(p>cap)).reduce(8)
                if i==f:
                    history=mask.point(lambda p:255*(p>0))
                else:
                    for radius in (0,1,4):
                        active=history.filter(ImageFilter.MaxFilter(2*radius+1)) if radius else history
                        lost=ImageChops.subtract(mask,active)
                        skip=ImageChops.invert(active).resize(peak.size,Image.Resampling.NEAREST)
                        error=ImageChops.darker(peak,skip)
                        print('HISTORY',f,cap,radius,'kept',active.histogram()[255],
                              'missed',union_count(lost),'peak',error.getextrema()[1],flush=True)
                union=mask if union is None else ImageChops.lighter(union,mask)
            print('ORACLE',f,cap,union.histogram()[0],union.width*union.height,flush=True)
        for i in (f,f+1):
            tiles[i]=[x,y]
    (root/'tiles.json').write_text(json.dumps(tiles))


def union_count(mask):
    return mask.width*mask.height-mask.histogram()[0]


def main():
    def stop(*_):raise KeyboardInterrupt
    for s in (signal.SIGHUP,signal.SIGTERM):signal.signal(s,stop)
    with tempfile.TemporaryDirectory(prefix='aspect-gloss-') as tmp:
        root=Path(tmp)
        print('WORK',root,flush=True)
        replay(root)
        regions(root)
        app=os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender')
        subprocess.run([app,'-b','--factory-startup','-Y','--python-exit-code','1','-P',
                        str(HERE/'gloss_cycles.py'),'--',tmp,sys.executable],check=True,cwd=tmp)


if __name__=='__main__':main()
