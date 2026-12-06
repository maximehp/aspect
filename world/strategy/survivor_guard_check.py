"""Replay every exact rejection and every reopened segment against the full double BVH."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,subprocess
from pathlib import Path
import survivor as s,survivor_linear as linear
from survivor import M,np,run,need,log,scratch
from survivor_linear import vt,guard
from survivor_witness import vec

def patch(e):
    p=e/'beams.metal'
    text=p.read_text()
    mark='    return clear;\n}\ninline bool sxClear'
    need(text.count(mark)==1,'filtered segment hook')
    text=text.replace('    bool depth=distance<.001f;', '''    atomic_fetch_add_explicit(g.linearLog+2,1u,memory_order_relaxed);
    bool depth=distance<.001f;''')
    text=text.replace('    int reason=sxInvalid','    atomic_fetch_add_explicit(g.linearLog+3,1u,memory_order_relaxed);\n    int reason=sxInvalid')
    text=text.replace('    bool clear=true;', '''    bool clear=true;''')
    text=text.replace(mark,'''    uint j=atomic_fetch_add_explicit(g.linearLog+1,1u,memory_order_relaxed);
    if(j<100000){
        device float4 *p=reinterpret_cast<device float4*>(g.linearLog+300000)+9*j;
        p[0]=float4(origin,float(g.linearKey));p[1]=float4(w,hi);p[2]=float4(float(clear),float(reason),distance,float(depth));
        p[3]=float4(uv,float(batch),float(primitive));
        device const HitBatch &b=g.b[batch];
        uint at=b.first+3*primitive;
        for(uint k=0;k<3;k++)p[4+k]=float4(float3(g.v[g.ix[at+k]].p),0);
        p[7]=float4(b.d.offset.xyz,0);
        intersector<triangle_data,instancing> reverse;
        reverse.assume_geometry_type(geometry_type::triangle);
        reverse.force_opacity(forced_opacity::opaque);
        reverse.accept_any_intersection(true);
        p[8]=float4(reverse.intersect(ray(origin+(hi+.0004f)*w,-w,.0004f,hi+.0004f-.0002f),scene,255).type==intersection_type::none);
    }
'''+mark)
    p.write_text(text)
    # Exercise the previously published near-launch contradiction
    # against this same AS. Separate it from all delivered rays.
    m='    float3 origin=p+.0003f*N,L=0;'
    M.edit(e,'finite.metal',m,m+"""
    if((g.linearKey&8191u)==0&&atomic_fetch_add_explicit(g.linearLog+290000,1u,memory_order_relaxed)==0){
        BeamReader witness=g;witness.linearKey=16777215;
        bool ok=sxClear(scene,witness,float3(.492846847f,.824069023f,-.713249981f),
                                     float3(1.21508658f,.818794429f,.824239314f));
        atomic_store_explicit(g.linearLog+290001,ok?2u:1u,memory_order_relaxed);
    }""")
    mark='        unsigned long long total=0;' 
    M.edit(e,'world.mm',mark,'''        check(log[1]<=100000,@"excluded segment capacity");
        FILE *fp=fopen(join(out,[NSString stringWithFormat:@"excluded%d",index]).fileSystemRepresentation,"wb");
        log[4]=log[290000];log[5]=log[290001];check(fp&&fwrite(log,4,6,fp)==6&&fwrite(log+300000,144,log[1],fp)==log[1]&&!fclose(fp),@"exclusion write");
'''+mark)

def actual_triangle(z,rounded):
    v=z[:,4:7,:3]+z[:,7:8,:3]
    if rounded:v=v.astype('f4').astype(float)
    a,b,c=np.moveaxis(v,1,0);w=z[:,1,:3];o=z[:,0,:3]
    dot=lambda x,y:np.sum(x*y,1)
    p=np.cross(w,c-a);q=np.cross(o-a,b-a);det=dot(b-a,p)
    with np.errstate(divide='ignore',invalid='ignore'):
        x=dot(o-a,p)/det;y=dot(q,w)/det;t=dot(q,c-a)/det
    return (x>=0)&(y>=0)&(x+y<=1)&(t>=float(np.float32(.0002)))&(t<=z[:,1,3])

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['town','second','sponza'])
    p.add_argument('--packet',type=Path)
    p.add_argument('--radius',type=float,default=1)
    p.add_argument('--modes',default='e64 s64')
    p.add_argument('--frames',type=int,default=8)
    p.add_argument('--table',type=Path,required=True)
    args=p.parse_args()
    modes=args.modes.split()
    s.prepare(d,args,modes)
    guard.build_cpu(d)
    rows={};frames=run.load(d/'track.json');n=min(args.frames,len(frames))
    for k in modes:
        e=d/('test'+s.p.tag(k));shutil.copytree(s.exe(d,k).parent,e)
        linear.instrument(e,patch)
        out=d/('r'+s.p.tag(k))
        sites=[(7,811,547),(1,3367,1147),(1,1651,96),(1,2658,1267)] if args.scene=='second' else []
        images=run.invoke(e/'world',d/'sphere',k,n,0,out,sorted({i for i,x,y in sites if i<n}),frames=d/'track.json')
        for i in range(n):
            with (out/('excluded'+str(i))).open('rb') as f:
                _,count,blocked,checked,_,probe=np.fromfile(f,'<u4',6)
                z=np.fromfile(f,'<f4').reshape(-1,9,4).astype(float)
            need(len(z)==count,'excluded count')
            test=z[z[:,0,3]==16777215]
            z=z[z[:,0,3]!=16777215];count=len(z)
            row=dict(scene=args.scene,blockedIncludingProbe=int(blocked),checkedIncludingProbe=int(checked),excluded=int(count),
                     probe=int(probe),probeResult=vec(test[:,2]))
            if count:
                vt.triangles(d,run.load(d/'sphere/scene.json'),frames[i])
                guard.rays(z[:,0,:3],z[:,1,:3],z[:,1,3]).astype('<f8').tofile(d/'rays')
                subprocess.run([d/'ray'],cwd=d,check=True)
                h=np.fromfile(d/'hits','<f8').reshape(-1,2)
                cpu=h[:,0]<0;gpu=z[:,2,0]>0;reverse=z[:,8,0]>0
                row.update(behind=int((z[:,2,1]==2).sum()),near=int(z[:,2,3].sum()),
                           exactInputHit=int(actual_triangle(z,False).sum()),roundedInputHit=int(actual_triangle(z,True).sum()),
                           reopened=int(gpu.sum()),replaced=int((~gpu).sum()),wrongReopen=int((gpu&~cpu).sum()),
                           wrongRetain=int((~gpu&cpu).sum()),reverseVetoTrue=int((gpu&cpu&~reverse).sum()),
                           reverseSurvivingWrong=int((gpu&~cpu&reverse).sum()))
                bad=np.flatnonzero(gpu&~cpu)
                if len(bad):
                    j=bad[0];row['firstLeak']=vec(np.r_[z[j,:4].ravel(),h[j]])
            for j,x,y in sites:
                if i!=j:continue
                q=z[z[:,0,3]==3840*y+x]
                row[f'p{x}_{y}']=vec(np.r_[images[i][y,x],len(q),q[:,2,0].sum()])
            rows[f'{k}-{i}']=row;log('filter',k,i,row)
            M.table(args.table,rows)
if __name__=='__main__':scratch.managed(main)
