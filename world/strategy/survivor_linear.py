"""Sparse lamp contributions before display, against double CPU triangle transport."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,subprocess
from pathlib import Path
from types import SimpleNamespace
import survivor as s,domain_counts as dc,progress_guard as guard,visibility_transfer as vt
from survivor import np,run,M,need,log,scratch

def instrument(e,extra=None):
    d=e/'domain.metal'
    with d.open('a') as f:f.write('\n// diagnostic anchor if(pick.intersect(\n')
    with (e/'finite.metal').open('a') as f:f.write('\n// diagnostic anchor blocked=anyHit.intersect(\n')
    before=dc.subprocess
    dc.subprocess=SimpleNamespace(run=lambda *a,**kw:None)
    try:dc.instrument(e)
    finally:dc.subprocess=before
    path=e/'beams.metal'
    text=path.read_text()
    i=text.index('\n};',text.index('struct BeamReader {'))
    path.write_text(text[:i]+'\n    device atomic_uint *linearLog;uint linearKey;'+text[i:])
    mark='#if SOURCE_METHOD>=23\n'
    path=e/'world.metal'
    text=path.read_text()
    i=text.index(mark,text.index('BeamReader beams={counts+uint(h.clip.x)'))
    path.write_text(text[:i]+"""    beams.linearLog=counts+4000000;
    beams.linearKey=uint(h.clip.x)+3840*uint(h.clip.y);
"""+text[i:])
    # Ordinary query counters must stay below the sparse report area.
    M.edit(e,'world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+(uint(h.clip.x)+3840*uint(h.clip.y))%4000000u')
    mark='        unsigned long long total=0;'
    M.edit(e,'world.mm',mark,'''        auto *log=qc+4000000;
        check(log[0]<=4096,@"linear sample overflow");
        FILE *file=fopen(join(out,[NSString stringWithFormat:@"linear%d",index]).fileSystemRepresentation,"wb");
        check(file&&fwrite(log+4,13*16,log[0],file)==log[0]&&!fclose(file),@"linear write");
'''+mark)
    for expr in ('intensity*((inside?1/r2:2/(d2*(1+c)))*invPi)*value',
                 'intensity*((inside?1/r2:2/(d2*(1+c)))*invPi/EMITTER_COUNT)*L'):
        M.edit(e,'finite.metal','return '+expr+';', '''float3 measured='''+expr+''';
    uint hash=g.linearKey+0x9e3779b9u*light;
    hash=(hash^(hash>>16))*2246822519u;
    if(!inside&&(hash>>16)==0){
        uint j=atomic_fetch_add_explicit(g.linearLog,1u,memory_order_relaxed);
        if(j<4096){
            device float4 *p=reinterpret_cast<device float4*>(g.linearLog+4)+13*j;
            p[0]=float4(measured,light);p[1]=float4(origin,g.linearKey);
            p[2]=float4(intensity*(2/(d2*(1+c))*invPi),0);
            p[3]=0;p[4]=float4(d,r2);p[5]=0;
            p[6]=float4(X,nv);p[7]=float4(Y,aa);p[8]=float4(N,gv);
            p[9]=float4(V,0);p[10]=float4(plane,0);p[11]=float4(diffuse,0);p[12]=float4(f0,0);
        }
    }
    return measured;''')
    if extra:extra(e)
    s.pa.build(e)

def directions(z,rank):
    i=np.arange(rank)
    rng=np.random.default_rng(int(z[1,3])*2+int(z[0,3])+291)
    u,v=np.vstack([np.column_stack([(i+rng.random())/rank,(i*.6180339887498949+rng.random())%1]) for _ in range(2)]).T
    axis=z[4,:3];r2=z[4,3]
    k=axis/np.linalg.norm(axis)
    X=z[6,:3]-k.dot(z[6,:3])*k;X/=np.linalg.norm(X)
    Y=np.cross(k,X)
    cap=1-np.sqrt(1-r2/axis.dot(axis))
    q=cap*u;rad=np.sqrt(q*(2-q));phi=2*np.pi*v
    w=np.outer(1-q,k)+np.outer(rad*np.cos(phi),X)+np.outer(rad*np.sin(phi),Y)
    t=np.linalg.norm(axis)*(1-q)-np.sqrt(np.maximum(0,r2-axis.dot(axis)*rad*rad))
    v=t[:,None]*w-.0003*z[8,:3]
    length=np.linalg.norm(v,axis=1)
    return guard.rays(z[1,:3],v/length[:,None],length-.0004),guard.brdf(z,w)*z[2,:3]

def reference(d,items,rank):
    # Bound scratch and retain only the weighted reference sum. Use
    # identical independent shifts for corresponding pixel/lamp pairs.
    result=[]
    for j in range(0,len(items),384):
        group=items[j:j+384]
        values=[]
        with (d/'rays').open('wb') as f:
            for z in group:
                rays,v=directions(z,rank)
                rays.astype('<f8').tofile(f);values.append(v)
        subprocess.run([d/'ray'],cwd=d,check=True)
        hit=np.fromfile(d/'hits','<f8').reshape(len(group),2*rank,2)[:,:,0]>=0
        v=np.array(values);v[hit]=0
        result.extend(v.reshape(len(group),2,rank,3).mean(2))
        (d/'rays').unlink();(d/'hits').unlink()
    return result

def score(z,ref):
    actual=z[:,0,:3]
    mid=ref.mean(1);error=actual-mid
    rms=lambda a:round(float(np.mean(a*a)**.5),9)
    open_=np.any(ref>0,axis=2)
    nz=np.any(actual>0,axis=1)
    lost=open_.all(1)&~nz;added=~open_.any(1)&nz
    i=int(abs(error).max(1).argmax())
    site=lambda j:' '.join(map(str,np.r_[z[j,1,3],z[j,0,3],actual[j],ref[j].ravel()]))
    return dict(n=len(z),rms=rms(error),left=rms(actual-ref[:,0]),right=rms(actual-ref[:,1]),
                split=rms((ref[:,0]-ref[:,1])/2),peak=float(abs(error).max()),
                biasRGB=guard.vec(error.mean(0)),lost=int(lost.sum()),added=int(added.sum()),worst=site(i),
                lostSite=site(np.argmax(np.where(lost,mid.max(1),-1))) if lost.any() else '',
                addedSite=site(np.argmax(np.where(added,actual.max(1),-1))) if added.any() else '')

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['town','second','sponza','first'])
    p.add_argument('--modes',required=True)
    p.add_argument('--rank',type=int,default=2048)
    p.add_argument('--packet',type=Path)
    p.add_argument('--radius',type=float,default=1)
    p.add_argument('--table',type=Path,required=True)
    args=p.parse_args()
    modes=args.modes.split()
    s.prepare(d,args,modes)
    guard.build_cpu(d)
    rows={};cache=[{},{}];builds={};manifest={}
    frames=run.load(d/'track.json')
    for k in modes:
        root=s.exe(d,k).parent
        if root not in builds:
            e=d/('linear'+root.name)
            shutil.copytree(root,e);instrument(e);builds[root]=e
        dest=d/('l'+s.p.tag(k))
        s.a.invoke(d,builds[root],k,2,dest.name)
        for i in range(2):
            z=np.fromfile(dest/('linear'+str(i)),'<f4').reshape(-1,13,4).astype(float)
            key=z[:,1,3]*2+z[:,0,3]
            need(len(np.unique(key))==len(key)>0,'duplicate or missing launch')
            z=z[np.argsort(key)]
            need(np.array_equal(manifest.setdefault(i,np.sort(key)),np.sort(key)),'different launch set')
            keys=[a.ravel()[3:].tobytes() for a in z]
            fresh=[j for j,v in enumerate(keys) if v not in cache[i]]
            if fresh:
                vt.triangles(d,run.load(d/'sphere/scene.json'),frames[i])
                for j,value in zip(fresh,reference(d,z[fresh],args.rank)):cache[i][keys[j]]=value
            ref=np.array([cache[i][x] for x in keys])
            r=score(z,ref)
            r.update(scene=args.scene,rank=args.rank,radius=args.radius,build=s.comparison.fingerprint(run.files(root)))
            rows[k+'-'+str(i)]=r
            log('linear',k,i,len(fresh),r)
        M.table(args.table,rows)
if __name__=='__main__':scratch.managed(main)
