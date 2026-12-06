"""Sparse diagnostic. Connected components are relative to the stated disk graph."""
import numpy as np
from pathlib import Path
from progress import M,need
from survivor_lower import clustered_order

def patch(e):
    path=e/'domain.metal'
    s=path.read_text()
    # Complete or retained grid answers, sampled independently of contact work.
    mark='    bool smooth=!a.inside'
    need(s.count(mark)==1,'grid check anchor')
    s=s.replace(mark,'''    uint checkCode=sourceHash(g.replayPixel+light*0x9e3779b9u);
    if((checkCode&2047u)==0){
        uint j=(checkCode>>12)%EMITTER_COUNT;
        float3 t=emitterRule[j],w;
        float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
        uint answer=sampleSupport(shape,m,v);
        if(answer&&dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&length(v)>.0006f){
            bool clear=challenge(scene,a.origin,v);
            uint i=atomic_fetch_add_explicit(g.probe,1u,memory_order_relaxed);
            if(i<65536){
                device float4 *p=reinterpret_cast<device float4*>(g.probe+4)+4*i;
                float len=length(v);
                p[0]=float4(a.origin,float((answer==3?2:4)+int(clear!=(answer!=3))));
                p[1]=float4(v/len,len-.0004f);p[2]=float4(v,len);
                p[3]=float4(g.replayPixel%3840,g.replayPixel/3840,light,j);
            }
        }
    }
'''+mark)
    cluster='constant uint nearby[' in s
    mark='                LiveSet removed=blockedBy(g,bank,a,radius,id,last);'
    s=s.replace(mark,mark+'\n                for(uint ix=0;ix<SW;ix++)gone.w[ix]|=removed.w[ix];')
    mark='    publishContact(g,light,lead,strength);'
    need(s.count(mark)==1,'survivor topology anchor')
    s=s.replace(mark,'''    if((sourceHash(g.replayPixel+0x49ae993du*light)&4095u)==0){
        uint index=atomic_fetch_add_explicit(g.probe+1,1u,memory_order_relaxed);
        if(index<65536){
            device uint *out=reinterpret_cast<device uint*>(g.probe+4+65536*16)+24*index;
            for(uint ix=0;ix<SW;ix++){
                out[ix]=~gone.w[ix];out[8+ix]=live.w[ix];out[16+ix]=0;
            }
            for(uint j=0;j<EMITTER_COUNT;j++){
                float3 t=emitterRule[ORDER],w;
                float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
                if(dot(a.N,w)>0&&dot(a.plane,a.V)*dot(a.plane,w)>=0&&challenge(scene,a.origin,v))
                    out[16+(j>>5)]|=1u<<(j&31);
            }
        }
    }
'''.replace('[ORDER]','[nearby[j]]' if cluster else '[j]')+mark)
    path.write_text(s)
    mark='        printf("events");'
    M.edit(e,'world.mm',mark,'''        check(seen[1]<=65536,@"topology sample capacity");
        rp=fopen(join(out,[NSString stringWithFormat:@"islands%d",index]).fileSystemRepresentation,"wb");
        check(rp&&fwrite(seen+4+65536*16,96,seen[1],rp)==seen[1]&&!fclose(rp),@"topology sample");
'''+mark)

def check(folder,k,i):
    n=int(k[1:])
    q=np.fromfile(folder/('islands'+str(i)),'<u4').reshape(-1,3,8)
    live=np.unpackbits(q.view('u1'),axis=2,bitorder='little')[:,:,:n]
    if k[0] in 'Pa':live=live[:,:,np.argsort(clustered_order(n))]
    # Undirected union of six-nearest neighbors. A hole in this graph
    # says nothing about subsite angular support or continuous topology.
    j=np.arange(n)+.5
    p=np.sqrt(j/n)*np.exp(2j*np.pi*.6180339887498948482*j)
    adj=np.zeros((n,n),bool)
    np.put_along_axis(adj,np.argsort(abs(p[:,None]-p))[:,1:7],True,axis=1)
    adj=adj|adj.T
    bits=lambda row:int.from_bytes(np.packbits(row,bitorder='little').tobytes(),'little')
    links=list(map(bits,adj))
    def components(row):
        rest=bits(row);count=tiny=0
        while rest:
            active=rest&-rest;rest^=active;size=0;count+=1
            while active:
                m=active&-active;active^=m;size+=1
                more=links[m.bit_length()-1]&rest;rest^=more;active|=more
            tiny+=int(size==1)
        return count,tiny
    r=dict(topology=len(q),openRemoved=int(np.sum((1-live[:,0])*live[:,2])))
    for a,name in enumerate(('possible','unpaid','oracle')):
        t=[components(row) for row in live[:,a]]
        r[name+'Split']=sum(c>1 for c,b in t)
        r[name+'Isolated']=sum(b>0 for c,b in t)
    return r
