"""Independent optical sensitivity check for native I Am Good, in disposable scratch."""
import argparse, json, os, signal, subprocess, sys, tempfile
from pathlib import Path
from PIL import Image, ImageDraw
import numpy as np
import bench, play

HERE=Path(__file__).resolve().parent
POSES=(145,146,245,275,276)
FINGERPRINT='cb47284c1cd44f71f1dd7659757c83cbebc66818a77c160d2a24c6084bf1653e'

def enclosures(root,i):
    """Diagnostic winding at light centers in the translated scene, independent of World traversal."""
    packet=root/'scene1'
    scene=json.loads((packet/'scene.json').read_text())
    f=json.loads((root/f'{i:04}.json').read_text())
    vertices=np.fromfile(packet/'vertices.bin','<f4').reshape(-1,8)[:,:3]
    idx=np.fromfile(packet/'indices.bin','<u4')
    points=np.array([l['position'] for l in f['lights'] if 'spot' not in l])
    k=np.arange(1024)+.5
    z=1-2*k/len(k)
    phi=np.pi*(3-np.sqrt(5))*k
    r=np.sqrt(1-z*z)
    rays=np.stack([r*np.cos(phi),r*np.sin(phi),z],axis=1)
    found=[]
    for d in scene['draws']:
        t=f['transforms'][d['object']]
        m=scene['materials'][d['material']]
        if not t or 'skin_offset' in d or 'backlight' not in m or m.get('blend') or m.get('cutoff',-1)>=0:continue
        v=vertices[idx[d['first']:d['first']+d['count']]]
        x=np.einsum('ni,ji->nj',v,np.asarray(t)[:,:3])+np.asarray(t)[:,3]
        for j,p in enumerate(points):
            if np.linalg.norm(x-p,axis=1).max()>.2:continue
            a,b,c=np.moveaxis(((x-p)/np.linalg.norm(x-p,axis=1)[:,None]).reshape(-1,3,3),1,0)
            omega=np.arctan2(np.sum(a*np.cross(b,c),axis=1),1+np.sum(a*b+b*c+c*a,axis=1)).sum()/(2*np.pi)
            if not np.isclose(abs(omega),1) or any(m['emissive']):continue
            # A direction reaches a radial triangle when it lies in the positive cone
            # of its three vertices. Test the three oriented great-circle half spaces.
            sign=np.sign(np.sum(a*np.cross(b,c),axis=1))
            edges=np.stack([np.cross(a,b),np.cross(b,c),np.cross(c,a)],axis=1)*sign[:,None,None]
            hit=np.zeros(len(k),bool)
            for start in range(0,len(edges),128):
                dots=np.einsum('ij,tkj->itk',rays,edges[start:start+128])
                hit|=(dots>0).all(axis=2).any(axis=1)
            if hit.all():found.append(j)
    print(i,'points with unit winding and all',len(k),'directions blocked by one opaque nonemissive backlit mesh',len(set(found)),'of',len(points))

def compare(root,plate,samples):
    project=play.setup(root,qa=True)
    play.SAMPLES=POSES
    runs={}
    for key in tuple(os.environ):
        if key.startswith('ASPECT_'):os.environ.pop(key)
    for mode in ('original','audit','aspect','hard'):
        r=runs[mode]=bench.run(project,root/mode,mode,swap=False,capture=True)
        if bench.fingerprint(r)!=FINGERPRINT:raise ValueError('changed game motion')
    bench.match(runs['audit'],runs['aspect'],True)
    bench.match(runs['audit'],runs['hard'],True)
    if not all(r['metrics']['hard'] and r['metrics']['enhanced'] and not r['metrics']['maps']
               for r in runs['hard']):raise ValueError('wrong optical route')
    for i in POSES:
        if (root/'audit'/f'{i:04}.png').read_bytes()!=(root/'original'/f'{i:04}.png').read_bytes():
            raise ValueError('audit changed original game')
        for mode in ('original','aspect','hard'):
            with Image.open(root/mode/f'{i:04}.png') as image:
                if image.size!=(3840,2160):raise ValueError('resolution')
                y=np.asarray(image.convert('L'))[120:]
                print(i,mode,'gray mean, % at or below 8',round(float(y.mean()),3),round(float((y<=8).mean()*100),3))
    for i in (145,275):enclosures(root/"audit",i)
    blender=Path(os.environ.get('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'))
    for ref,options in [('shell',['--shell']),('solid',[])]:
        out=root/ref
        out.mkdir()
        subprocess.run([blender,'-b','--factory-startup','--python-exit-code','1','-P',HERE/'physical.py','--',
                        root/'audit',out,'--samples',str(samples),*options],check=True,stdout=subprocess.DEVNULL)
        print(ref,'paths per seed',samples,flush=True)
        subprocess.run([sys.executable,HERE/'physical_score.py',out,root/'original',root/'aspect',root/'hard',
                        '--poses',root/'audit','--previews',out],check=True)
        for image in out.glob('*.npy'):image.unlink()
    if plate:
        w,h=448,252
        im=Image.new('RGB',(4*w,2*h+64),(22,25,28))
        draw=ImageDraw.Draw(im)
        for col,(label,mode) in enumerate([('Godot','original'),('World compatibility','aspect'),
                                           ('World hard rays','hard'),(f'Cycles shell, {2*samples} paths','shell')]):
            draw.text((col*w+8,8),label,fill='white',font_size=17)
            for row,i in enumerate((145,275)):
                y=32+row*(h+32)
                with Image.open(root/mode/(f'{i}.png' if mode=='shell' else f'{i:04}.png')) as src:
                    im.paste(src.resize((w,h),Image.Resampling.LANCZOS),(col*w,y))
        draw.text((w, h+40),'I Am Good  /  Adrian Bednarek  /  native 3840 x 2160 before resizing',fill='white',font_size=16)
        draw.text((8,h+40),'After flashlight pickup',fill='white',font_size=16)
        im.save(plate,quality=90)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--samples',type=int,default=8)
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    for sig in (signal.SIGTERM,signal.SIGHUP):signal.signal(sig,lambda *_:sys.exit(143))
    with tempfile.TemporaryDirectory(prefix='aspect-ray-check-') as d:compare(Path(d),a.plate,a.samples)
