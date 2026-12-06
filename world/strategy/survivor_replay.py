"""Omission evidence in real production directions. Never active for clocks."""
import sys
sys.dont_write_bytecode=True
import subprocess
import progress_guard as g,visibility_transfer as vt
from survivor import M,np,run,need,log

def patch(e):
    M.edit(e,'beams.metal','struct BeamReader { device atomic_uint *count;',
           'struct BeamReader { device atomic_uint *count; device atomic_uint *probe; uint replayPixel;')
    M.edit(e,'beams.metal','BeamReader g={nullptr,atlas,','BeamReader g={nullptr,nullptr,0,atlas,')
    M.edit(e,'world.metal','+256u*(uint(h.clip.y)%256u)),atlas,',
           '+256u*(uint(h.clip.y)%256u)),counts+64*65536,uint(h.clip.x)+3840*uint(h.clip.y),atlas,')
    d=e/'domain.metal'
    s=d.read_text()
    old='if(challenge(scene,a.origin,v)){'
    need(s.count(old)==2,'expected initial and incremental checks')
    s=s.replace(old,'''bool conflict=challenge(scene,a.origin,v);
                uint code=g.replayPixel*1664525u+light*1013904223u+slot*2654435761u;
                code=(code^(code>>16))*2246822519u;
                if(conflict||(code>>16)==0u){
                    uint n=atomic_fetch_add_explicit(g.probe,1u,memory_order_relaxed);
                    if(n<65536){
                        device float4 *record=reinterpret_cast<device float4*>(g.probe+4)+4*n;
                        float len=length(v);
                        record[0]=float4(a.origin,float(conflict));
                        record[1]=float4(v/len,len-.0004f);
                        record[2]=float4(v,len);
                        record[3]=float4(g.replayPixel%3840,g.replayPixel/3840,light,slot);
                    }
                }
                if(conflict){''')
    d.write_text(s)
    M.edit(e,'world.mm','        printf("events");','''
        auto *seen=qc+64*65536;
        check(seen[0]<=65536,@"sample capacity exceeded");
        FILE *rp=fopen(join(out,[NSString stringWithFormat:@"sample%d",index]).fileSystemRepresentation,"wb");
        check(rp&&fwrite(seen+4,64,seen[0],rp)==seen[0]&&!fclose(rp),@"sample write");
        printf("events");''')
def verify(d,folder,i):
    z=np.fromfile(folder/('sample'+str(i)),'<f4').reshape(-1,4,4).astype(float)
    if not len(z):return dict(replayed=0)
    if not (d/'ray').exists():g.build_cpu(d)
    frame=run.load(d/'track.json')[i]
    vt.triangles(d,run.load(d/'sphere/scene.json'),frame)
    o=z[:,0,:3];v=z[:,2,:3]
    length=np.linalg.norm(v,axis=1)
    q=np.vstack([g.rays(o,z[:,1,:3],z[:,1,3]),g.rays(o,v/length[:,None],length-.0004)])
    q.astype('<f8').tofile(d/'rays')
    subprocess.run([d/'ray'],cwd=d,check=True)
    hit=np.fromfile(d/'hits','<f8').reshape(2,-1,2)[:,:,0]
    flags=z[:,0,3].astype(int)
    known=flags>=2
    opposite=(hit<0)!=(flags>=4)
    grid=dict(gridDark=int(np.sum(flags//2==1)),gridClear=int(np.sum(flags//2==2)),
              gridHardwareConflict=int(np.sum(flags[known]&1)),gridDoubleConflict=int(np.any(opposite[:,known],0).sum()))
    disputed=flags%2!=0
    bad=disputed|np.any(opposite,axis=0)
    sites=[' '.join(map(str,np.r_[z[j,3],flags[j],hit[:,j]].astype(int))) for j in np.flatnonzero(bad)[:4]]
    hit=hit[:,~known]
    return dict(**grid,replayed=int((~known).sum()),hardwareClear=int(disputed[~known].sum()),doubleClear=int((hit[0]<0).sum()),
                renormalizedClear=int((hit[1]<0).sum()),witness=' | '.join(sites))
