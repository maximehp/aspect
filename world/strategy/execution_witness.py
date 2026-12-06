"""At an O schedule disagreement, export all nominal segments and consumed positive sites."""
import sys
sys.dont_write_bytecode=True
import argparse,subprocess,shutil
from pathlib import Path
import execution as x
from execution import p,M,s,scratch
from payable import np,run
import visibility_transfer as vt,progress_guard as guard
from PIL import Image

def probe(e,k,u,v,precise):
    def edit(a,b):M.edit(e,'world.mm',a,b)
    edit('    int triangles=0,draws=0,submitted=0;','    id<MTLBuffer> witness;int triangles=0,draws=0,submitted=0;')
    edit('owners=texture(MTLPixelFormatR32Uint,W,H);','owners=texture(MTLPixelFormatR32Uint,W,H);witness=[dev newBufferWithLength:40960 options:MTLResourceStorageModeShared];')
    edit('auto cb=engine.encode(interactive','memset(engine.witness.contents,0,40960);auto cb=engine.encode(interactive')
    edit('if(engine.arcs.jobs)engine.reportArcs(cb);','''if(engine.arcs.jobs)engine.reportArcs(cb);
        FILE *wf=fopen(join(out,@"sites").fileSystemRepresentation,"wb");check(wf&&fwrite(engine.witness.contents,40960,1,wf)==1&&!fclose(wf),@"site export");''')
    M.edit(e,'beams.metal','device atomic_uint *history; uint quadrant;','device atomic_uint *history; uint quadrant;device float4 *witness;')
    def shader(a,b):M.edit(e,'world.metal',a,b)
    if k=='O256':
        edit('if(resolve)[enc setFragmentTexture:owners atIndex:12];','if(resolve){[enc setFragmentTexture:owners atIndex:12];[enc setFragmentBuffer:witness offset:0 atIndex:28];}')
        shader('fragment float4 shade(GradIn h [[stage_in]],','fragment float4 shade(GradIn h [[stage_in]],device float4 *witness [[buffer(28)]],')
        shader('    beams.history=history;', f'    if(all(uint2(h.clip.xy)==uint2({u},{v}))&&!quad_is_helper_thread())beams.witness=witness;beams.history=history;')
    else:
        edit('[e setTexture:owners atIndex:0];','[e setBuffer:witness offset:0 atIndex:10];[e setTexture:owners atIndex:0];')
        shader('device const ExecPoint *points [[buffer(8)]]','device float4 *witness [[buffer(10)]],device const ExecPoint *points [[buffer(8)]]')
        shader('g.positiveKey=id;',f'if(all(xy==uint2({u},{v})))g.witness=witness;g.positiveKey=id;')
    d=e/'domain.metal';src=d.read_text()
    m='    // Instrumentation hook.'
    src=src.replace(m,'''    if(g.witness){
        for(uint j=0;j<256;j++){
            device float4 *z=g.witness+4*(256*light+j);
            float3 t=emitterRule[j],w;
            float3 seg=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
            float h=length(seg);
            bool eligible=dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0;
            z[0]=float4(a.origin,shape+1);
            z[1]=float4(seg/h,h-.0004f);
            z[2]=float4(seg,eligible?(bandClear(scene,a.origin,seg)?1.f:-1.f):0.f);
        }
    }
'''+m)
    src=src.replace('if(bandClear(scene,a.origin,s))sum+=sourceBRDF(a,w);','if(bandClear(scene,a.origin,s)){sum+=sourceBRDF(a,w);}')
    for term in ['sum+=sourceBRDF(a,w);','sum+=weight*sourceBRDF(a,w);']:
        src=src.replace(term,'if(g.witness)g.witness[4*(256*light+j)+3]=float4(sourceBRDF(a,w),1);'+term)
    # Optional diagnostic records the actual first-probe or post-probe
    # hardware direction alongside the independently regenerated rule.
    if precise:
        src=src.replace('auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);',
            'if(g.witness)g.witness[2048+256*light+j]=float4(s/len,len-.0004f);auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);')
        src=src.replace('if(bandClear(scene,a.origin,s)){','if(g.witness)g.witness[2048+256*light+j]=float4(s/length(s),length(s)-.0004f);if(bandClear(scene,a.origin,s)){')
    d.write_text(src);s.pa.build(e)

def main(d):
    t=argparse.ArgumentParser()
    t.add_argument('scene');t.add_argument('--packet',type=Path)
    t.add_argument('--table',type=Path,required=True)
    t.add_argument('--xy',nargs=2,type=int,default=(1245,354));t.add_argument('--pose',type=int,default=0)
    t.add_argument("--actual",action="store_true")
    a=t.parse_args();a.radius=1
    x.install();p.install();keys=['O256','o256']
    p.prepare(d,a,keys);u,v=a.xy;n=a.pose+1
    guard.build_cpu(d)
    vt.triangles(d,run.load(d/'sphere/scene.json'),run.load(d/'track.json')[a.pose])
    rows={}
    for k in keys:
        e=p.exe(d,k).parent
        normal=run.invoke(e/'world',d/'sphere',k,n,0,d/'normal',[a.pose],frames=d/'track.json')[a.pose]
        shutil.rmtree(d/'normal')
        probe(e,k,u,v,a.actual)
        s.a.invoke(d,e,k,n,'record','--capture')
        with Image.open(d/'record'/f'{a.pose:06d}.png') as im:z=np.array(im.convert('RGB'))
        raw=np.fromfile(d/'record/sites','<f4').astype(float)
        f=raw[:8192].reshape(2,256,4,4)
        actual=raw[8192:].reshape(2,256,4)
        shutil.rmtree(d/'record')
        for i,b in enumerate(f):
            valid=b[:,2,3]!=0;w=b[valid]
            if not len(w):continue
            o=w[:,0,:3];seg=w[:,2,:3];l=np.linalg.norm(seg,axis=1)
            rays=np.vstack([guard.rays(o,w[:,1,:3],w[:,1,3]),guard.rays(o,seg/l[:,None],l-.0004)])
            rays.astype('<f8').tofile(d/'rays')
            subprocess.run([d/'ray'],cwd=d,check=True)
            vis=np.fromfile(d/'hits','<f8').reshape(2,-1,2)[:,:,0]<0
            active=w[:,3,3]>0;hw=w[:,2,3]>0
            row=dict(x=u,y=v,pose=a.pose,normal=str(normal[v,u]),observed=str(z[v,u]),peak=int(abs(normal.astype(int)-z).max()),
                shape=int(w[0,0,3]-1),eligible=len(w),used=int(active.sum()),hardware=int(hw.sum()),cpu=int(vis[0].sum()),normalized=int(vis[1].sum()),
                wrongHW=int(sum(active!=hw)),wrongCPU=int(sum(active!=vis[0])),sample=' '.join(map(str,np.flatnonzero(valid)[active!=vis[0]][:8])),
                origin=str(o[0]),sum=str(w[:,3,:3].sum(0)))
            if a.actual and actual[i,221,3]>0:
                obs=actual[i,221:222]
                both=np.vstack((b[221:222,1],obs))
                guard.rays(b[221,0,:3],both[:,:3],both[:,3]).astype('<f8').tofile(d/'rays')
                subprocess.run([d/'ray'],cwd=d,check=True)
                hits=np.fromfile(d/'hits','<f8').reshape(2,2)
                row.update(site221=str(both[1]),maxError=float(abs(both[1]-both[0]).max()),tri=str(hits[:,0]),t=str(hits[:,1]))
                idx=int(hits[0,0])
                if idx>=0:
                    a0,b0,c0=np.fromfile(d/'mesh','<f4',count=9,offset=36*idx).reshape(3,3).astype(float)
                    row['bary']=str([np.linalg.solve(np.column_stack([b0-a0,c0-a0,-ray[:3]]),b[221,0,:3]-a0).tolist() for ray in both])
            rows[k+str(i)]=row;print(k,i,row,flush=True)
        if k==keys[0]:first=f
        else:
            for i in range(2):
                if k+str(i) in rows:
                    rows[k+str(i)].update(directionMax=abs(f[i,:,1]-first[i,:,1]).max(),different=int(sum(f[i,:,3,3]!=first[i,:,3,3])))
    M.table(a.table,rows)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
