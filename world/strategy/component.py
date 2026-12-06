"""Exercise the standalone angular contact compiler inside the second host."""
import sys
sys.dont_write_bytecode=True
import argparse,hashlib,time
from pathlib import Path
import native_host as h
from native_host import need,np,run,M,scratch,here

def extract(s):
    head=(here.parents[1]/'sdk/include/aspect/aperture.h').read_text()
    a=s.index('struct DomainMask {')
    b=s.index('inline bool domainBox(',a)
    s=s[:a]+'''#define ASPECT_VERTICES device const float4 *
#define ASPECT_POINT(p,i) ((p)[i].xyz)
'''+head+'\ntypedef AspectMask DomainMask;\n'+s[b:]
    a=s.index('inline uint domainFace(')
    b=s.index('\n}',a)
    s=s[:s.index('{',a)+1]+'''
    return aspect_subtract(&m,p,as_type<uint>(p->w),o,D,r,.0002f,.0004f,pad);'''+s[b:]
    a=s.index('inline uint sampleSupport(')
    b=s.index('\n}',a)
    return s[:s.index('{',a)+1]+'''
    if(shape==1||shape==3||!m.size)return shape;
    int test=aspect_mask_test(&m,seg,2e-6f);
    return test<0?0u:test>0?3u:shape;'''+s[b:]

def variants(old):
    new=extract(old)
    return {'E':new,'F':'#define ASPECT_FIXED_SLOTS\n'+new,
            'U':'#define ASPECT_FIXED_SLOTS\n#define ASPECT_UNROLL_FOUR\n'+new}

def physical(d,scene,path,full,local):
    # Use exactly the same independently rendered references as Cycles
    # adoption. Rebuild one pair per distinct measured RGB hash.
    d.mkdir()
    rows={r.pop('mode'):r for r in run.read(path)}
    src=h.build(d,run.WORLD/'engine')
    digest,_=h.packet(d,scene,None)
    shader=d/'source';old=shader.read_text();versions=variants(old)
    seen={};u,v=h.x.box[scene]
    for k,row in rows.items():
        need(row['source']==src and row['packet']==digest,'physical host drift')
        text=versions.get(k,old)
        need(row['shader']==hashlib.sha256(text.encode()).hexdigest(),'shader drift')
        key=row['pairRGB']
        if key not in seen:
            shader.write_text(text)
            h.launch(d,('I' if k in versions else k)+'64',2,capture=True)
            pair=np.stack([h.frame(d,i) for i in range(2)])
            need(hashlib.sha256(pair).hexdigest()==key,'image replay drift')
            seen[key]={}
            a=pair.astype('f4')
            h.metrics(seen[key],a-full,a[:,v:v+240,u:u+240]-local)
        row.update(seen[key])
    M.table(path,rows)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['first','second'])
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--smoke',action='store_true')
    a=p.parse_args()
    start=time.perf_counter()
    src=h.build(d,run.WORLD/'engine')
    cost=1000*(time.perf_counter()-start)
    packet,_=h.packet(d,a.scene,None)
    prev={r['mode']:r for r in run.read(here/f'native_{a.scene}.csv')}
    need(src==prev['I64']['source'] and packet==prev['I64']['packet'],'host drift')
    path=d/'source';old=path.read_text();versions=variants(old)
    def launch(k,*args,**kw):
        path.write_text(versions.get(k,old))
        return h.launch(d,('I' if k in versions else k)+'64',*args,**kw)
    if a.smoke:return launch('E',1,audit=2) and None
    keys='HNIEFU'
    clocks={k:[] for k in keys};rows={}
    for order in (keys,keys[::-1]):
        for k in order:clocks[k].append(launch(k))
    for k,((a0,u,p,_),(a1,v,q,_)) in clocks.items():
        t=np.r_[a0,a1];s=(u+v)/2;s[15:17]=np.maximum(u[15:17],v[15:17])
        names='library assets blas assembly atlasMB historyMB startup first update bind encode wait cameraGPU prepareGPU evaluateGPU metalMB rssMB process copy_ms copyMB variant_ms structure triangles patches groups nodes'.split()
        row=rows[k]=dict(source=src,shader=hashlib.sha256(versions.get(k,old).encode()).hexdigest(),
                         packet=packet,buildMs=cost,**dict(zip(names,s.round(6))))
        row.update(ms=t.mean(),fps=1000/t.mean(),p50=np.percentile(t,50),p95=np.percentile(t,95),
                   afterFirst=np.mean(np.r_[a0[1:],a1[1:]]),run1=a0.mean(),run2=a1.mean(),power1=p,power2=q)
        for n in (64,3600):
            ms=t.mean()+(s[17]-4*t.mean()+s[20])/n
            row.update({f'life{n}ms':ms,f'life{n}fps':1000/ms})
    M.table(a.table,rows)
    images={}
    for k in keys:
        launch(k,2,capture=True)
        img=images[k]=np.stack([h.frame(d,i) for i in range(2)])
        rows[k]['pairRGB']=hashlib.sha256(img).hexdigest()
        delta=img.astype('i2')-images['H']
        rows[k].update(peak=abs(delta).max(),changed=np.any(delta!=0,axis=-1).sum())
    for k in 'IEFU':
        data=launch(k,2,audit=2)[3].sum(0)
        rows[k].update({v:data[j] for j,v in h.stats.items() if j not in (13,14,47)})
        rows[k]['records']=data[63]
        for i in range(2):(d/f'sites-{i}.bin').unlink(missing_ok=True)
    M.table(a.table,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
