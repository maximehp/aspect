"""Native hard-ray profiles against identical ray work, maps and external controls."""
import argparse, hashlib, json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
sys.dont_write_bytecode=True
import residual as public
import common, comparison, ordered
from residual import run,ref,np,need,scratch

ordered_flags='--hard-rays --ordered-landings'
routes=dict(prior=ordered_flags+' --no-camera-owner', native=ordered_flags, production='--hard-rays',
            dynamic='--hard-rays --dynamic-mask',
            walk=ordered_flags+' --beam-single',mixed='--hard-rays --mixed-opacity',
            contract='--hard-rays --mixed-opacity --contract-landings',
            hardware='--hard-rays --hardware-landings',
            ceiling='--hard-rays --ceiling-landings',
            window='--hard-rays --window-landings',
            partial=ordered_flags+' --beam-side 32 --beam-witness --beam-residual',
            prefix=ordered_flags+' --beam-side 32 --beam-residual',
            partial_fast='--hard-rays --ceiling-landings --beam-side 32 --beam-witness --beam-residual',
            prefix_fast='--hard-rays --ceiling-landings --beam-side 32 --beam-residual',
            mapped='--mapped-o1')
run.MODES.update(routes)
def glass(t):
    base=f'https://raw.githubusercontent.com/KhronosGroup/glTF-Sample-Assets/{public.REV}/Models/GlassVaseFlowers/glTF/'
    src=t/'source'
    src.mkdir()
    def fetch(name):
        need(Path(name).name==name,'dependency')
        subprocess.run(['curl','-fsSL',base+name,'-o',src/name],check=True)
        return src/name
    p=fetch('GlassVaseFlowers.gltf')
    need(run.sha(p)=='200fbf7a5d0b26dc6ea9a87ed0d5404c9e10c3393436e311e126291ca68011d9','upstream model changed')
    g=json.loads(p.read_text())
    for dep in g['buffers']+g['images']:fetch(dep['uri'])
    # Keep the authored physically transmitting specimen and its flowers.
    # The duplicate on the left uses unsupported artist alpha blending.
    g['scenes'][0]['nodes']=[2,3]
    p.write_text(json.dumps(g))
    subprocess.run([sys.executable,'-B',ref.WORLD/'import_gltf.py',p,t/'vase'],check=True)
    return t/'vase'

def external(d,t,op):
    g=t/('godot-'+op)
    cmd=[sys.executable,'-B',ref.W/'third-party/run.py',d,'fast',op,g,'--poses',','.join(map(str,range(64 if op=='rate' else 2)))]
    if op=='capture':cmd+=['--save','0,1']
    before=public.power()
    subprocess.run(cmd,check=True)
    if op=='rate':print('godot',before,public.power(),run.load(g/'receipt.json')['timing'],flush=True)
    return g

def times(exe,d,t,keys,rounds):
    for j in range(rounds):
        for k in keys[::1 if j%2==0 else -1]:
            if k=='godot':
                with tempfile.TemporaryDirectory(dir=t) as q:external(d,Path(q),'rate')
                continue
            out=t/f'{j}-{k}'
            a=run.invoke(exe,d,k,64,0,out)
            dt=np.diff([0]+[float(v['done_us']) for v in run.read(out/'frames.csv')])
            dt[0]-=float(run.read(out/'frames.csv')[0]['begin_us'])
            print('FRAME',d.name,j,k,*[v.splitlines()[0] for v in a['power']],
                  *[round(a[f],5) for f in ('mean','fps','gpu','launch_first','metal','rss')],
                  np.percentile(dt/1000,[95,99],method='higher'),flush=True)

def split(exe,d,t,keys):
    frames=t/'split.json'
    poses=run.load(d/'frames.json')
    frames.write_text(json.dumps([poses[i] for i in (0,0,1,31,32,33,47,48,62,63)]))
    for k in keys:
        if k=='godot':continue
        before=public.power()
        coverage=[]
        stages=common.split(exe,d,frames,k,10,t/k,coverage)
        need(len(coverage) in (0,10),'incomplete coverage timing')
        stages['coverage_ms']=float(np.mean(coverage[1:])) if coverage else 0.
        print('SPLIT',d.name,k,before,stages,public.power(),flush=True)

def audit(exe,d,t,keys):
    # Change only host image export. Hash the whole BGRA store and discard.
    src=t/'hash'
    shutil.copytree(exe.parent,src)
    mm=src/'world.mm'
    s=mm.read_text()
    i=s.index('    auto provider=CGDataProviderCreateWithCFData')
    j=s.index('\n}',i)
    mm.write_text('#include <CommonCrypto/CommonDigest.h>\n'+s[:i]+'''
    unsigned char h[CC_SHA256_DIGEST_LENGTH];
    CC_SHA256(bytes.bytes,(CC_LONG)bytes.length,h);
    printf("store ");
    for(auto b:h)printf("%02x",b);
    puts("");'''+s[j:])
    subprocess.run(['sh',src/'build.sh'],check=True)
    def stores(k):
        out=subprocess.check_output([src/'world','--scene',d/'scene.json','--out',t/('audit-'+k),
            *routes[k].split(),'--capture','--count','64'],text=True)
        need('point_visibility=ray-segments shadow_maps=0' in out and 'submitted_map_triangles=0 map_draws=0' in out,'ray route changed')
        run.verify_profile(routes[k].split() or ['--hard-rays'],out,run.load(d/'scene.json'))
        h=re.findall(r'^store (\w{64})$',out,re.M)
        need(len(h)==64,'missing frames')
        return h
    truth=stores('native')
    for k in keys:
        if k in ('native','mapped','godot'):continue
        changed=[i for i,(x,y) in enumerate(zip(truth,stores(k))) if x!=y]
        print('AUDIT',d.name,k,len(changed),changed[:12],flush=True)
        if changed:
            ids=changed[:4]
            a,b=[run.invoke(exe,d,m,max(ids)+1,0,t/('diff'+k+m),ids) for m in ('native',k)]
            for i in ids:
                delta=abs(a[i].astype('i2')-b[i])
                print('repeat',k,i,np.any(delta,axis=2).sum(),delta.max(),flush=True)
            need(k!='production','production differs from exhaustive on this trajectory')

def physical(exe,d,t,plate=None):
    g=external(d,t,'capture')
    images={'godot':np.stack([run.rgb(g/f'{i:06d}.png') for i in range(2)])}
    for k in ('mapped','native','hardware','ceiling','contract','production'):
        images[k]=np.stack(list(run.invoke(exe,d,k,2,0,t/k,[0,1]).values()))
    cache=t/'ref.npy'
    ref.prepare(d,0,cache,spp=8,packet_basis=True)
    a,x,y=np.load(cache).astype('i2')
    for k,v in images.items():
        diff=v-a
        print('REFERENCE',k,run.pair_rms(diff),run.tile(diff[1]-diff[0]).max(),flush=True)
    print('REFERENCE split',run.pair_rms((x-y)*.5))
    if plate:
        from PIL import Image,ImageDraw
        out=Image.new('RGB',(4*480,270+30+360))
        for i,(name,v) in enumerate([('Godot Fast',images['godot']),('World mapped O1',images['mapped']),
                                      ('World hard rays',images['production']),('Cycles 16 spp',a)]):
            im=Image.fromarray(v[0].astype('u1'))
            ImageDraw.Draw(out).text((i*480+8,7),name,fill='white')
            out.paste(im.resize((480,270),Image.Resampling.LANCZOS),(480*i,30))
            out.paste(im.crop((1680,900,2160,1260)),(480*i,300))
        out.save(plate,quality=94)

def contacts(exe,d,t,keys):
    txt=subprocess.check_output([exe,'--scene',d/'scene.json','--out',t/'segments',
        '--mixed-opacity','--beam-audit','--count','2'],text=True)
    print('SEGMENTS',d.name,*[x for x in txt.splitlines() if x.startswith(('hardware_opaque','beam_side'))],flush=True)
    a=np.stack(list(run.invoke(exe,d,'native',2,0,t/'truth',[0,1]).values())).astype('i2')
    for k in keys:
        if k in ('native','mapped','godot'):continue
        v=np.stack(list(run.invoke(exe,d,k,2,0,t/k,[0,1]).values()))
        delta=v-a
        print('CONTACT',d.name,k,run.pair_rms(delta),run.worst(run.tile(delta)),abs(delta).max(),
              int((abs(delta)>32).any(axis=3).sum()),int((abs(delta[1]-delta[0])>32).any(axis=2).sum()),flush=True)

def owners(exe,d,t,keys,extended=False):
    # Same shader, ray and AS for each pair. Duplicate the stock reducer
    # with all shortcuts disabled. Discard this slower instrumented build.
    src=t/'owners'
    shutil.copytree(exe.parent,src)
    check=src/'beams.metal'
    token='if(hit!=blocked)atomic_fetch_add_explicit(g.audit+base+3,1,memory_order_relaxed);'
    need(check.read_text().count(token)==1,'mixed audit changed')
    check.write_text(check.read_text().replace(token,token+'''
    if(hit&&!blocked)atomic_fetch_add_explicit(g.audit+12,1,memory_order_relaxed);
    if(!hit&&blocked)atomic_fetch_add_explicit(g.audit+13,1,memory_order_relaxed);
    if(a.features.w==0){
        intersector<triangle_data,instancing> first;
        first.assume_geometry_type(geometry_type::triangle);
        first.accept_any_intersection(true);
        auto h=first.intersect(ray(origin,d/len,start,len-.0002f),scene,255);
        bool native=h.type!=intersection_type::none;
        atomic_fetch_add_explicit(g.audit+14,1,memory_order_relaxed);
        if(native!=blocked)atomic_fetch_add_explicit(g.audit+15,1,memory_order_relaxed);
        if(native!=hit)atomic_fetch_add_explicit(g.audit+16,1,memory_order_relaxed);
    }
'''))
    p=src/'world.metal'
    s=p.read_text().replace('(defined(BEAM_RESIDUAL) && defined(BEAM_CHECK))','defined(BEAM_CHECK)')
    s=s.replace('#ifdef ORDERED_LANDINGS\n// Rank','#if 1\n// Rank')
    i=s.index('Landing land(instance_')
    j=s.index('#ifdef WEIGHTED\n// One SIMD',i)
    k=s.index('float3 metalReturn(',j)
    oracle=s[i:j].replace('Landing land(','Landing exhaustive(')
    p.write_text(s[:j]+'''
#undef FIRST_LANDINGS
#undef WINDOW_LANDINGS
#undef LOCAL_LANDINGS
#undef CONTRACT_LANDINGS
#undef HARDWARE_LANDINGS
#undef ORDERED_LANDINGS
#define ORDERED_LANDINGS 1
'''+oracle+'''
Landing compareContact(device atomic_uint *c,instance_acceleration_structure scene,float3 o,float3 w,
 device const Vertex *v,device const uint *ix,device const uint *starts,device const HitBatch *b,constant Frame &a){
    Landing x=land(scene,o,w,v,ix,starts,b,a),y=exhaustive(scene,o,w,v,ix,starts,b,a);
    atomic_fetch_add_explicit(c+20,1,memory_order_relaxed);
    if(x.hit!=y.hit)atomic_fetch_add_explicit(c+21,1,memory_order_relaxed);
    else if(x.hit&&any(x.owner!=y.owner))atomic_fetch_add_explicit(c+22,1,memory_order_relaxed);
    else if(x.hit&&any(x.p!=y.p))atomic_fetch_add_explicit(c+23,1,memory_order_relaxed);
    return x;
}
'''+s[j:k]+s[k:].replace('=land(scene,','=compareContact(beams.audit,scene,'))
    frames=t/'probes.json'
    poses=run.load(d/'frames.json')
    chosen=[0,1,31,32,47,48,62,63] if extended else [0,1]
    frames.write_text(json.dumps([poses[i] for i in chosen]))
    if extended:
        mm=src/'world.mm'
        mm.write_text(mm.read_text().replace('if(beams.residual){\n                [e setBuffer:beams.atlas',
            'if(beams.audit)[e setBuffer:beams.counts offset:0 atIndex:15];\n            if(beams.residual){\n                [e setBuffer:beams.atlas'))
        s=p.read_text().replace('kernel void traceDonors(', 'kernel void traceDonors(device atomic_uint *dc [[buffer(15)]],')
        s=s.replace('Landing s=land(scene,origin,w,vertices,indices,starts,batches,a);\n#endif\n#ifdef LIVE',
                    'Landing s=compareContact(dc,scene,origin,w,vertices,indices,starts,batches,a);\n#endif\n#ifdef LIVE')
        need('compareContact(dc,' in s,'donor code changed')
        p.write_text(s)
        subprocess.run(['sh',src/'build.sh'],check=True)
    for k in keys:
        if k not in ('hardware','window','ceiling','mixed','contract','native'):continue
        txt=subprocess.check_output([src/'world','--scene',d/'scene.json','--out',t/k,
            *routes[k].split(),'--beam-audit','--frames',frames,'--count',str(len(chosen))],text=True)
        print('OWNER',d.name,k,chosen,*[x for x in txt.splitlines() if x.startswith('beam_side')],flush=True)

def solid_shadow(exe,t):
    # The camera looks along +Z at a white wall. The lamp is offset by 2.
    # The third state intersects the translated solid's box at the central
    # segment but misses the sphere. A box alone must never darken the wall.
    d=t/'solid'
    d.mkdir()
    np.array([[x,y,2,0,0,-1,0,0] for y in (-4,4) for x in (-4,4)],'<f4').tofile(d/'vertices.bin')
    np.array([0,1,2,2,1,3],'<u4').tofile(d/'indices.bin')
    body=dict(center=[1,0,1],u=[1,0,0],v=[0,1,0],material=0,object=1,spheroids=[[0,.25,.25,0]])
    scene=dict(turns=[body],materials=[dict(base=[1]*4,metallic=0,roughness=1,cutoff=-1)],
               draws=[dict(first=0,count=6,object=0,material=0)])
    poses=[dict(eye=[0]*3,forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                lights=[dict(position=[2,0,0],power=[30]*3)],ambient=[0]*3,tint=[1]*3,
                offsets=[[0]*3,offset]) for offset in ([0]*3,[0,1,0],[.20,.23,.20])]
    (d/'frames.json').write_text(json.dumps(poses))
    for leaves in (False,True):
        (d/'scene.json').write_text(json.dumps(dict(scene,turnLeaves=leaves)))
        run.MODES['solid']='--hard-rays --bypass'
        ims=run.invoke(exe,d,'solid',3,0,t/str(leaves),[0,1,2])
        x=[int(im[1080,1920,0]) for im in ims.values()]
        need(x[0]==0 and x[1]>80 and x[1]==x[2],f'solid shadow {x}')
        print('solid shadow',leaves,x,flush=True)

def check(exe,t):
    scene=ref.W/'assets/second/scene.json'
    for j,flags in enumerate(([],['--default'],['--hard-rays'])):
        log=subprocess.check_output([exe,'--scene',scene,'--out',t/f'profile{j}',
                                     '--count','1',*flags],text=True)
        run.verify_profile(['--hard-rays'],log,run.load(scene))
    for j,(flags,reason) in enumerate([
        (['--mapped-o1','--hard-rays'],'choose one World profile'),
        (['--hard-rays','--ray-maps'],'profile conflicts'),
        (['--mapped-o1','--surface-bounce','4'],'surface-bounce requires'),
        (['--hard-rays','--glass-interfaces','4','--shadow-opaque'],'glass interfaces require')]):
        r=subprocess.run([exe,'--scene',scene,'--out',t/f'bad{j}','--count','1',*flags],
                         capture_output=True,text=True)
        need(r.returncode and reason in r.stderr,f'expected rejection of {flags}, got {r.stderr}')
    solid_shadow(exe,t)
    subprocess.run([sys.executable,'-B',ref.WORLD/'check_optics.py','--hard-rays'],
                   env=dict(os.environ,ASPECT_ENGINE=str(exe)),check=True)
    for k in ('native','mixed','contract','window','ceiling','partial','prefix','hardware'):
        run.MODES['ordered']=routes[k]
        (t/k).mkdir()
        if k!='hardware':
            ordered.coplanar(exe,t/k)
            print('ties passed',k,flush=True)
        kitchen=ref.W/'assets/second'
        value=ordered.owner(run.invoke(exe,kitchen,k,1,62,t/k/'contact',[62])[62])
        print('Kitchen 62 near contact',k,value,flush=True)
        if k!='hardware':
            need(value==(97,115,108),'Kitchen 62 reflected contact changed')
            ordered.reverse(exe,kitchen,t/k)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    all_actions=['check','time','split','audit','contacts','owners','extended','physical']
    p.add_argument('--actions',nargs='+',choices=all_actions,default=all_actions)
    p.add_argument('--rooms',nargs='+',choices=['sponza','second','vase','first'],default=['second','sponza','vase'])
    p.add_argument('--routes',nargs='+',choices=[*routes,'godot'],default=list(routes))
    p.add_argument('--rounds',type=int,default=2)
    p.add_argument('--build',type=Path)
    p.add_argument('--prepared',type=Path)
    p.add_argument('--plate',type=Path,help='optional vase overview and central native crop')
    a=p.parse_args()
    def work(t):
        build=a.build or t/'build'
        if not a.build:run.build(build)
        exe=build/'world'
        print('engine',comparison.fingerprint(run.files(build)),flush=True)
        if 'check' in a.actions:check(exe,t)
        if a.actions==['check']:return
        for name in a.rooms:
            if name in ('first','second'):d=ref.W/'assets'/name
            elif a.prepared:d=a.prepared/name
            elif name=='vase':d=glass(t)
            else:
                d=t/name
                public.packet(public.fetch(t),d)
            print('packet',name,comparison.fingerprint(ref.inputs(d)),flush=True)
            keys=[k for k in a.routes if k!='godot' or name=='vase']
            if name=='vase' and a.routes==list(routes):keys.append('godot')
            for action in a.actions:
                if action=='check' or (action=='physical' and name not in ('vase','first')):continue
                with tempfile.TemporaryDirectory(dir=t) as q:
                    if action=='time':times(exe,d,Path(q),keys,a.rounds)
                    elif action=='split':split(exe,d,Path(q),keys)
                    elif action=='audit':audit(exe,d,Path(q),keys)
                    elif action=='contacts':contacts(exe,d,Path(q),keys)
                    elif action=='owners':owners(exe,d,Path(q),keys)
                    elif action=='extended':owners(exe,d,Path(q),keys,True)
                    else:physical(exe,d,Path(q),a.plate if name=='vase' else None)
    return scratch.managed(work)
if __name__=='__main__':sys.exit(main())
