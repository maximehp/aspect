"""Isolate the point, return and sky residuals of a native opaque/cutout packet."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmark'))
import reference as ref
from score import display, rgb

def script():
    source=ref.adapter()
    old="    f=frames[i]"
    assert source.count(old)==1
    # Draws keep pose zero and its camera, surfaces and spectral powers.
    return source.replace(old,"""    f=dict(frames[0])
    f['ambient']=[0,0,0]
    c.max_bounces=c.diffuse_bounces=c.glossy_bounces=6 if i==1 else 0
    if i==2:
        for (o,_),d in zip(objects,s['draws']):
            if s['materials'][d['material']]['cutoff']>=0:
                o.visible_shadow=False""")

def render(scene,out):
    mats=ref.load(scene/'scene.json')['materials']
    if any(m.get('transmission',0) or m.get('metallic',0) or any(m.get('emissive',[])) for m in mats):
        raise ValueError('requires opaque or alpha-cutout, nonmetal, nonemitting materials')
    with tempfile.TemporaryDirectory(dir=out.parent) as d:
        py=Path(d)/'points.py'
        py.write_text(script())
        subprocess.run([os.getenv('BLENDER','/Applications/Blender.app/Contents/MacOS/Blender'),
            '-b','--factory-startup','--python-exit-code','1','-P',py,'--',scene,out,
            '--indices','0','1','2','--samples','4'],check=True)

def historical(source,mode):
    """Rebuild only the December camera controls against the current host."""
    if mode=='current': return source
    def sub(a,b):
        nonlocal source
        if source.count(a)!=1: raise ValueError('review historical shader anchor '+a)
        source=source.replace(a,b)
    sub(source[source.index('// Use the same triangle at fixed subpixel offsets'):
               source.index('fragment float4 shade(GradIn h')],'')
    sub('fragment float4 shade(GradIn h','fragment float4 shade(V v')
    sub(source[source.index('    V v={h.clip'):source.index('    float m=saturate(props.x)')],"""    float3 plane=0;
    plane=cross(dfdx(v.p),dfdy(v.p));
    float3 c=baseColor(v,b,t)*a.tint.rgb;
    float2 props=mr.sample(tex,v.uv).bg*b.mrc.xy;
""")
    start=source.index('    float3 V=normalize(a.eye.xyz-v.p),N=normalize(v.n);')
    sub(source[start:source.index('    // A normal map can cross',start)],
        '    float3 V=normalize(a.eye.xyz-v.p),N=surface(v,a,b,normal);\n')
    sub('em.sample(tex,v.uv,gradient2d(dx,dy))','em.sample(tex,v.uv)')
    if mode in ('previous','orientation'):
        sub('    plane=cross(dfdx(v.p),dfdy(v.p));',
            '    #ifdef PLANE_SHADOW\n    plane=cross(dfdx(v.p),dfdy(v.p));\n    #endif')
        start=source.index('        // Reflection stays on the eye side')
        sub(source[start:source.index('        #ifdef PLANE_SHADOW',start)],
            '        if(nl<=0)continue;\n')
    if mode in ('previous','side'):
        start=source.index('    // A normal map can cross')
        sub(source[start:source.index('    float nv=max(dot(N,V)',start)],
            '    if(dot(N,V)<0)N=-N;\n')
    return source

def capture(scene,out,engine,alpha,mode):
    """Use disposable shaders so component reads share ordinary geometry and lights."""
    out.mkdir()
    with tempfile.TemporaryDirectory(dir=out) as d:
        root=Path(d)
        for f in engine.iterdir():
            if f.is_file() and not f.is_symlink() and f.suffix in ('.metal','.h','.mm','.sh'):
                shutil.copyfile(f,root/f.name)
        subprocess.run(['sh',root/'build.sh'],check=True)
        shader=root/'world.metal'
        source=historical(shader.read_text(),mode)
        sky='a.ambient.rgb*escape*(diffuse+f0)'
        both='e.rgb*diffuse+'+sky
        curve='    float3 x=pow(1.65f'
        if any(source.count(s)!=1 for s in (sky,both,curve)):
            raise ValueError('review component taps after shader edits')
        variants=dict(full=source,direct=source.replace(both,'float3(0)'),
            point=source.replace(sky,'float3(0)'),
            mask=source.replace(curve,'    return float4(float(masked),1,0,1);\n'+curve))
        for name,src in variants.items():
            shader.write_text(src)
            subprocess.run([root/'world','--legacy-packet','--scene',scene/'scene.json','--out',out/name,
                '--count','1','--capture','--reflect','--normals','--glass',
                '--specialize-camera',*(['--layered','--ray-donors','--ray-direct','--alpha-rays']
                if alpha else ['--query-maps'])],check=True)

def score(scene,out,cache,full,direct,point,mask):
    inputs=ref.inputs(scene)
    refs,meta=ref.checked(cache,inputs,0)
    events=list(map(json.loads,(out/'events.jsonl').read_text().splitlines()))
    for rows,src in [(events,script()),(meta['events'],ref.adapter())]:
        if rows[0]['inputs']!=inputs or rows[0]['script']!=hashlib.sha256(src.encode()).hexdigest():
            raise ValueError('input or importer mismatch')
        if {r['spp'] for r in rows if 'spp' in r}!={4}:
            raise ValueError('use exactly four samples per draw')
    for i in range(3):
        for seed in (2031,2032):
            row,=[r for r in events if r.get('frame')==i and r.get('seed')==seed]
            if ref.sha(out/f'{i}-{seed}.npy')!=row['raw']:
                raise ValueError('split plane mismatch')
    # Convert each endpoint before taking differences. This signed split
    # telescopes exactly in display codes. Terms depend on the chosen order.
    load=lambda p:rgb(p/'000000.png').astype('f')
    label=load(mask)
    leaf=label[:,:,0]==255
    hit=label[:,:,1]==255
    wd,wp,w=map(load,[direct,point,full])
    wd[~hit]=wp[~hit]=0
    seeds=(2031,2032)
    def plane(i,which):
        samples=[np.load(out/f'{i}-{s}.npy',mmap_mode='r') for s in seeds]
        return display((samples[0]+samples[1])*.5 if which==0 else samples[which-1]).astype('f')
    for j in range(3):
        rd,rp,opened=(plane(i,j) for i in range(3))
        r=refs[j,0].astype('f')
        delta=(opened-rd).mean(2)
        # Restrict to reference pixels with sizeable response to removing leaf
        # blockers. Boundary is a four-neighbour threshold crossing.
        shade=delta>30
        edge=np.zeros_like(shade)
        for axis in (0,1):
            a,b=(slice(1,None),slice(None,-1))
            if axis: a,b=(slice(None),a),(slice(None),b)
            diff=shade[a]!=shade[b]
            edge[a]|=diff
            edge[b]|=diff
        err=w-r
        terms=[wd-rd,wp-wd-rp+rd,w-wp-r+rp]
        assert np.array_equal(sum(terms),err)
        for name,sel in [('all',np.ones_like(hit)),('leaf',leaf),('shaded solid',hit&~leaf&shade),('shadow edge',edge)]:
            if not sel.any(): continue
            e=err[sel]
            z=np.array([t[sel] for t in terms])
            avg=lambda x:x.mean((1,2),dtype='f8')
            print(j,name,int(sel.sum()),'total rms',round(float(np.sqrt(np.mean(e*e,dtype='f8'))),3),
                  'bias',avg(z).round(2),'rms',np.sqrt(avg(z*z)).round(2),
                  'MSE fractions',(avg(z*e)/np.mean(e*e,dtype='f8')).round(3))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--alpha-rays',action='store_true',help='use direct ray control with --capture')
    p.add_argument('--mode',choices=('current','previous','side','orientation','both'),default='current',
                   help='current uses explicit gradients. Other controls use implicit gradients.')
    g=p.add_mutually_exclusive_group()
    g.add_argument('--shader',action='store_true',help='read shader under scene directory and write variant to new out file')
    g.add_argument('--capture',type=Path,metavar='ENGINE_SOURCE')
    g.add_argument('--score',nargs=5,type=Path,metavar=('COMMON0','FULL','DIRECT','POINT','MASK'))
    a=p.parse_args()
    if a.alpha_rays and not a.capture: p.error('--alpha-rays needs --capture')
    if a.mode!='current' and not (a.capture or a.shader): p.error('--mode needs --capture or --shader')
    if a.shader:
        source=historical((a.scene/'world.metal').read_text(),a.mode)
        with a.out.open('x') as f: f.write(source)
    elif a.score: score(a.scene,a.out,*a.score)
    elif a.capture: capture(a.scene.resolve(),a.out.resolve(),a.capture.resolve(),a.alpha_rays,a.mode)
    else: render(a.scene.resolve(),a.out.resolve())
