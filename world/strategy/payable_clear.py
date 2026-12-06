"""Price the actual wholly clear response separately from discovery and mixed masks."""
import sys
sys.dont_write_bytecode=True
import argparse,subprocess,time
from pathlib import Path
import payable as p,survivor_linear as sl,progress_guard as guard
from payable import M,np,s,need,log,here

def extract(e):
    M.edit(e,'finite.metal','    value=domainResponse(scene,g,a,radius,light);','''    value=domainResponse(scene,g,a,radius,light);
    DomainMask test={};
    bool whole=!inside&&wholeRead(g,light,a.origin,a.d-.0003f*a.N,radius,test)==1;''')
    f=e/'finite.metal';src=f.read_text()
    # First branch is under SOURCE_METHOD. The diagnostic also has an
    # inactive baseline hook. Leave all non-compiled branches untouched.
    i=src.index('if(!inside&&(hash>>16)==0)')
    f.write_text(src[:i]+src[i:].replace('if(!inside&&(hash>>16)==0)','if(whole&&(hash>>19)==0)',1))

def shader(d,e):
    src=(d/'engine/source.metal').read_text().split('inline float3 sourceSegment')[0]
    h=(d/'engine/source_controls.metal').read_text()
    src+=h[h.index('inline uint sourceHash'):h.index('inline float2 sourceSite')]
    a=(e/'domain.metal').read_text()
    src+=a[a.index('inline float3 direction('):a.index('inline float4 selected(')]
    src+=a[a.index('inline bool eligible('):a.index('inline float3 price(')]
    need(src.count('CHECK_TOL*peak')==1,'fit gate')
    src=src.replace('Lobe fit(SourceCap a)','Lobe fit(SourceCap a,bool loose)').replace('CHECK_TOL*peak','(loose?.05f:CHECK_TOL)*peak')
    (d/'clear.metal').write_text('#include <metal_stdlib>\nusing namespace metal;\n'+src+(here/'payable_clear.metal').read_text())

def polar(n,shift=0,ratio=2):
    u,w=np.polynomial.legendre.leggauss(n)
    m=ratio*n;phi=2*np.pi*(np.arange(m)+shift)/m
    r=np.repeat((u+1)/2,m);x=np.tile(np.cos(phi),n)*np.sqrt(r);y=np.tile(np.sin(phi),n)*np.sqrt(r)
    return np.column_stack((np.repeat(w/(2*m),m),x,y,r))

def table(d,widths):
    rows=[polar(2,ratio=4),polar(4,ratio=4)]
    need(list(map(len,rows))==[16,64] and all(abs(v[:,0].sum()-1)<1e-13 for v in rows),'Gauss rule layout')
    r=(np.arange(16)+.5)/16
    phi=2*np.pi*(np.arange(16)+.5)*.6180339887498948482
    rows.append(np.column_stack((np.full(16,1/16),np.cos(phi)*np.sqrt(r),np.sin(phi)*np.sqrt(r),r)))
    start={};cost={}
    for n in widths:
        t=time.perf_counter_ns()
        r=(np.arange(n)+.5)/n
        phi=2*np.pi*(np.arange(n)+.5)*.6180339887498948482
        x=np.cos(phi)*np.sqrt(r);y=np.sin(phi)*np.sqrt(r)
        m=[[1,x.mean(),y.mean(),r.mean()],[(x*x-y*y).mean(),(2*x*y).mean(),0,0]]
        start[n]=sum(map(len,rows))
        rows.extend([m,np.column_stack((np.full(n,1/n),x,y,r))])
        cost[n]=(time.perf_counter_ns()-t)/1000
    np.vstack(rows).astype('<f4').tofile(d/'basis')
    return start,cost

def ref(z,n,shift):
    v=polar(n,shift);out=[]
    for b in z.astype(float):
        t=b[4,3]/np.dot(b[4,:3],b[4,:3]);cap=t/(1+np.sqrt(1-t))
        k=b[4,:3]/np.linalg.norm(b[4,:3])
        q=v[:,3]*cap
        w=np.outer(1-q,k)+np.sqrt(cap*(2-q))[:,None]*(np.outer(v[:,1],b[6,:3])+np.outer(v[:,2],b[7,:3]))
        out.append(np.sum(v[:,0,None]*guard.brdf(b,w),axis=0)*b[2,:3])
    return np.asarray(out)

def main(d):
    t=argparse.ArgumentParser()
    t.add_argument('scene',choices=('town','second','sponza'))
    t.add_argument('--packet',type=Path)
    t.add_argument('--table',type=Path,required=True)
    t.add_argument('--widths',default='64 256 1024 4096 16384')
    a=t.parse_args();a.radius=1
    p.install();key='_64';p.prepare(d,a,[key])
    e=p.exe(d,key).parent;shader(d,e)
    import payable_tiles
    payable_tiles.whole(e,M)
    sl.instrument(e,extract);s.a.invoke(d,e,key,2,'real')
    z=np.concatenate([np.fromfile(d/f'real/linear{i}','<f4').reshape(-1,13,4) for i in range(2)])
    z=z[np.argsort(z[:,1,3],kind='stable')]
    need(len(z)>0,'no whole supports')
    widths=list(map(int,a.widths.split()))
    need(widths and all(4<=n<=65536 and not n&(n-1) for n in widths),'unique powers of two from 4 through 65536 required')
    need(len(set(widths))==len(widths),'duplicate width')
    start,cost=table(d,widths)
    subprocess.run(['clang++','-O3','-std=c++17','-fobjc-arc',here/'payable_clear.mm','-framework','Metal','-framework','Foundation','-o',d/'clear'],check=True)
    left=ref(z,32,.125);right=ref(z,64,.4375)
    log('clear',len(z))
    rows={}
    with subprocess.Popen([d/'clear'],cwd=d,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as proc:
        try:
            compileMs=float(proc.stdout.readline().split()[-1])
            def call(g,n,mode,wide,reps):
                g.tofile(d/'input')
                print(len(g),mode,wide,start[n],n,reps,file=proc.stdin,flush=True)
                gpu,cpu,size=map(float,proc.stdout.readline().split())
                v=np.fromfile(d/'value','<f4').reshape(-1,4)
                need(len(v)==len(g) and np.isfinite(v).all(),'invalid delivery')
                return v,(gpu,cpu,size)
            warm,_=call(z,widths[0],1,0,1)
            for subset,active in [('all',np.ones(len(z),bool)),('admitted',warm[:,3]>0)]:
                g=z[active];x=left[active];y=right[active];need(len(g)>0,'empty gate')
                jobs=[(n,m,w) for n in widths for m in range(8) if m<4 or m==7 or n==widths[0] for w in (0,1)]
                results={}
                for order in [jobs,jobs[::-1]]:
                    for n,m,w in order:
                        v,clocks=call(g,n,m,w,max(2,min(48,16000000//(n*len(g)))))
                        results.setdefault((n,m,w),[]).append(clocks)
                        if len(results[n,m,w])<2:continue
                        c=np.mean(results[n,m,w],axis=0)
                        err=v[:,:3]-(x+y)/2
                        rms=lambda z:float(np.sqrt(np.mean(z*z)))
                        name=['dense','discrete','continuous','gatedGauss16','Gauss16','Gauss64','spiral16','loose'][m]
                        rows[f'{subset}-{name}-{n}-{w}']=dict(scene=a.scene,n=len(g),passed=int(v[:,3].sum()),width=n,
                            gpuMs=c[0],order1=results[n,m,w][0][0],order2=clocks[0],batchWallMs=c[1],buffers=int(c[2]),
                            compileMs=compileMs,ruleCPUus=cost[n],rms=rms(err),peak=float(abs(err).max()),split=rms((x-y)/2),
                            left=rms(v[:,:3]-x),right=rms(v[:,:3]-y))
                M.table(a.table,rows)
        finally:proc.stdin.close()
        need(proc.wait()==0,'material replay')
if __name__=='__main__':raise SystemExit(p.scratch.managed(main))
