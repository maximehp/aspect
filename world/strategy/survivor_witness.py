"""Read actual paid launch segments at selected opaque finite-source defects."""
import sys
sys.dont_write_bytecode=True
import argparse,shutil,subprocess
from pathlib import Path
import survivor as s,survivor_linear as linear
from survivor import M,np,run,need,log,scratch
from survivor_linear import guard,vt

def patch(e,sites,focus=None):
    condition='||'.join(f'g.linearKey=={x+y*3840}u' for _,x,y in sites)
    m='inline bool beamCovered('
    M.edit(e,'beams.metal',m,'''inline void observed(instance_acceleration_structure scene,float3 origin,BeamReader g,uint light,uint slot,float3 v,float3 w,bool blocked,uint kind){
    if(!('''+condition+'''))return;
    uint j=atomic_fetch_add_explicit(g.linearLog+1,1u,memory_order_relaxed);
    if(j>=32768)return;
    device float4 *p=reinterpret_cast<device float4*>(g.linearLog+300000)+10*j;
    float len=length(v);
    p[0]=float4(g.linearKey,light,slot,kind);
    p[1]=float4(v/len,len-.0004f);
    p[2]=float4(w,float(blocked));p[3]=float4(v,len);
    intersector<triangle_data,instancing> probe;
    probe.assume_geometry_type(geometry_type::triangle);
    probe.force_opacity(forced_opacity::opaque);
    probe.accept_any_intersection(true);
    auto hit=probe.intersect(ray(origin,v/len,.0002f,len-.0004f),scene,255);
    auto back=probe.intersect(ray(origin+v,-v/len,.0004f,len-.0002f),scene,255);
    probe.accept_any_intersection(false);
    auto nearHit=probe.intersect(ray(origin,v/len,.0002f,len-.0004f),scene,255);
    p[4]=float4(hit.type!=intersection_type::none?hit.distance:-1.f,
                nearHit.type!=intersection_type::none?nearHit.distance:-1.f,
                back.type!=intersection_type::none?back.distance:-1.f,0);
    if(hit.type!=intersection_type::none){
        uint b=g.starts[hit.instance_id]+hit.geometry_id;
        uint at=g.b[b].first+3*hit.primitive_id;
        p[5]=float4(hit.triangle_barycentric_coord,float(at),float(b));
        for(uint k=0;k<3;k++)p[6+k]=float4(float3(g.v[g.ix[at+k]].p)+g.b[b].d.offset.xyz,0);
        p[9]=float4(g.b[b].d.offset.xyz,0);
    }
}
'''+m)
    path=e/'finite.metal'
    text=path.read_text().replace('!inside&&(hash>>16)==0','!inside&&('+condition+')')
    mark='blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;'
    need(text.count(mark)==1,'ordinary path')
    path.write_text(text.replace(mark,mark+'observed(scene,origin,g,light,j,seg,w,blocked,1);'))
    path=e/'domain.metal'
    text=path.read_text()
    mark='auto hit=pick.intersect(ray(a.origin,s/len,.0002f,len-.0004f),scene,255);'
    text=text.replace(mark,mark+'observed(scene,a.origin,g,light,j,s,w,hit.type!=intersection_type::none,2);')
    mark='if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;'
    text=text.replace(mark,'''bool paid=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
                observed(scene,a.origin,g,light,j,seg,w,paid,3);if(paid)continue;''')
    mark='if(bandClear(scene,a.origin,s))sum+=sourceBRDF(a,w);'
    text=text.replace(mark,'''bool clear=bandClear(scene,a.origin,s);
        observed(scene,a.origin,g,light,j,s,w,!clear,4);if(clear)sum+=sourceBRDF(a,w);''')
    mark='    return (sum+sampleRemaining(scene,g,a,light,m,live))/float(EMITTER_COUNT);'
    if mark in text and len(sites)==1:
        # One diagnostic camera coordinate per frame. Encode success
        # separately to distinguish an empty set from another path.
        text=text.replace(mark,'    if('+condition+')atomic_store_explicit(g.linearLog+260000+light,1u+liveCount(live),memory_order_relaxed);\n'+mark)
        f=e/'finite.metal';src=f.read_text()
        need(src.count('p[3]=0;p[4]=float4(d,r2);')==2,'linear slots')
        f.write_text(src.replace('p[3]=0;p[4]=float4(d,r2);','p[3]=float4(float(atomic_load_explicit(g.linearLog+260000+light,memory_order_relaxed))-1.f);p[4]=float4(d,r2);'))
    mark='if(bandClear(scene,a.origin,s))sum+=float(count)*sourceBRDF(a,w);'
    text=text.replace(mark,"""bool clear=bandClear(scene,a.origin,s);
            observed(scene,a.origin,g,light,j,s,w,!clear,10+count);
            if(clear)sum+=float(count)*sourceBRDF(a,w);""")
    if focus is not None:
        # Identify exactly whether this nominal site was already paid,
        # retired by an inward support or skipped by a retained predicate.
        def observe(kind):
            return """
            if("""+condition+"""){
                float3 t=emitterRule["""+str(focus)+"""],w;
                float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
                observed(scene,a.origin,g,light,"""+str(focus)+""",v,w,!bandClear(scene,a.origin,v),"""+str(kind)+""");
            }
"""
        mark='    bool smooth=!a.inside'
        text=text.replace(mark,observe(8)+mark)
        for mark,key,kind in [('    for(uint k=0;k<SW;k++)live.w[k]&=~gone.w[k];','gone',6),
                              ('                for(uint k=0;k<SW;k++)live.w[k]&=~removed.w[k];','removed',7)]:
            bit=f'({key}.w[{focus//32}]&(1u<<{focus%32}))'
            if key=='removed':bit+=f'&&(live.w[{focus//32}]&(1u<<{focus%32}))'
            text=text.replace(mark,'    if('+bit+')'+observe(kind)+mark)
    path.write_text(text)
    mark='        unsigned long long total=0;'
    M.edit(e,'world.mm',mark,'''        check(log[1]<=32768,@"actual segment overflow");
        FILE *fp=fopen(join(out,[NSString stringWithFormat:@"paid%d",index]).fileSystemRepresentation,"wb");
        check(fp&&fwrite(log+300000,160,log[1],fp)==log[1]&&!fclose(fp),@"actual segment write");
'''+mark)

def vec(x):return ' '.join(format(float(v),'.10g') for v in np.ravel(x))
def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=['second','town','sponza'])
    p.add_argument('--packet',type=Path)
    p.add_argument('--radius',type=float,default=1)
    p.add_argument('--modes',default='S64 H64 I64 O64 L64')
    p.add_argument('--site',action='append',type=int,nargs=3,metavar=('FRAME','X','Y'))
    p.add_argument('--focus',type=int)
    p.add_argument('--plate',type=Path)
    p.add_argument('--table',type=Path,required=True)
    args=p.parse_args()
    sites=args.site or [(7,811,547),(1,3367,1147),(1,1651,96),(1,2658,1267)]
    modes=args.modes.split()
    s.prepare(d,args,modes)
    guard.build_cpu(d)
    rows={};builds={};cache={};first={};tiles={}
    if args.plate:
        need(args.scene=='second' and modes==['a256','P256'] and list(sites[0])==[0,2438,390] and len(sites)==1 and args.radius==1 and not args.plate.exists(),'plate needs the registered narrow witness and a fresh path')
    keep=sorted(set(i for i,x,y in sites))
    for k in modes:
        root=s.exe(d,k).parent
        if root not in builds:
            e=d/('detail'+root.name);shutil.copytree(root,e)
            linear.instrument(e,lambda t:patch(t,sites,args.focus))
            builds[root]=e
        out=d/('x'+s.p.tag(k))
        images=run.invoke(builds[root]/'world',d/'sphere',k,max(keep)+1,0,out,keep,frames=d/'track.json')
        if args.plate:tiles[k]=images[0][326:454,2374:2502].copy()
        for i in keep:
            vt.triangles(d,run.load(d/'sphere/scene.json'),run.load(d/'track.json')[i])
            z=np.fromfile(out/('linear'+str(i)),'<f4').reshape(-1,13,4).astype(float)
            actual=np.fromfile(out/('paid'+str(i)),'<f4').reshape(-1,10,4).astype(float)
            for item in z:
                y,x=divmod(int(item[1,3]),3840);lamp=int(item[0,3])
                if (i,x,y) not in map(tuple,sites):continue
                key=(i,x,y,lamp)
                cacheKey=i,item.ravel()[3:].tobytes()
                if cacheKey not in cache:cache[cacheKey]=linear.reference(d,[item],32768)[0]
                ref=cache[cacheKey]
                q=actual[(actual[:,0,0]==item[1,3])&(actual[:,0,1]==lamp)]
                note=(q[:,0,3]>=6)&(q[:,0,3]<10);notes=q[note];q=q[~note]
                r=dict(pixel=vec(images[i][y,x]),value=vec(item[0,:3]),reference=vec(ref),origin=vec(item[1,:3]),queries=len(q))
                if args.focus is not None:
                    # Canonical full-precision angular node on an orthonormal
                    # frame rebuilt from the recorded FP32 axis and tangent.
                    u=(args.focus+.5)/int(k[1:]);phi=2*np.pi*.6180339887498948482*(args.focus+.5)
                    axis=item[4,:3];r2=item[4,3];dist=np.linalg.norm(axis);K=axis/dist
                    X=item[6,:3]-K*(item[6,:3]@K);X/=np.linalg.norm(X);Y=np.cross(K,X)
                    if Y@item[7,:3]<0:Y=-Y
                    cap=1-np.sqrt(1-r2/dist**2);z0=u*cap;b=z0*(2-z0)
                    W=(1-z0)*K+np.sqrt(b)*(np.cos(phi)*X+np.sin(phi)*Y)
                    v=(dist*(1-z0)-np.sqrt(max(0,r2-dist**2*b)))*W-.0003*item[8,:3]
                    n=np.linalg.norm(v)
                    direct=q[q[:,0,2]==args.focus]
                    selected=np.concatenate([direct,notes])
                    rays=guard.rays(item[1,:3],np.vstack([v/n,selected[:,1,:3]]),np.r_[n-.0004,selected[:,1,3]])
                    rays.astype('<f8').tofile(d/'rays')
                    subprocess.run([d/'ray'],cwd=d,check=True)
                    hits=np.fromfile(d/'hits','<f8').reshape(-1,2)[:,0]
                    r.update(focus=args.focus,canonical=vec(v/n),paidFocus=len(direct),types=vec(selected[:,0,3]),
                             blocked=vec(selected[:,2,3]),focusRay=vec(selected[:,1]),cpuFace=vec(hits))
                if len(q):
                    q=q[np.argsort(q[:,0,2])]
                    need(len(set(q[:,0,2]))==len(q),'duplicate paid site')
                    v=q[:,3,:3];length=np.linalg.norm(v,axis=1)
                    rays=np.vstack([guard.rays(item[1,:3],q[:,1,:3],q[:,1,3]),
                                    guard.rays(item[1,:3],v/length[:,None],length-.0004)])
                    rays.astype('<f8').tofile(d/'rays')
                    subprocess.run([d/'ray'],cwd=d,check=True)
                    hit=np.fromfile(d/'hits','<f8').reshape(2,-1,2)[:,:,0]
                    clear=np.vstack([q[:,2,3]==0,hit<0])
                    value=guard.brdf(item,q[:,2,:3])*item[2,:3]/int(k[1:])
                    if k[0] in 'PaJ':
                        if len(sites)==1:r["liveBeforeDraw"]=int(item[3,0])
                        weights=np.maximum(1,q[:,0,3]-10)
                        value*=weights[:,None]
                        r.update(visibleSlots=vec(q[clear[0],0,2]),visibleKinds=vec(q[clear[0],0,3]),
                                 paidWeight=int(weights.sum()),pilots=int((q[:,0,3]==2).sum()))
                    old=first.setdefault(key,{int(v[0,2]):v for v in q})
                    common=[j for j,v in enumerate(q) if int(v[0,2]) in old]
                    prev=np.array([old[int(q[j,0,2])] for j in common]).reshape(-1,10,4)
                    changed=prev[:,2,3]!=q[common,2,3]
                    diff=np.max(abs(prev[:,1]-q[common,1]),1)
                    select=np.flatnonzero(np.any(clear[1:]!=clear[:1],0))
                    where=int(select[0]) if len(select) else int(common[np.argmax(changed)]) if changed.any() else None
                    r.update(kinds=vec(np.unique(q[:,0,3])),clear=vec(clear.sum(1)),mismatch=vec((clear[1:]!=clear[:1]).sum(1)),
                             weightedPaid=vec(clear@value),common=len(common),flips=int(changed.sum()),delta=float(diff.max(initial=0)))
                    if where is not None:
                        j=int(q[where,0,2])
                        r.update(slot=j,ray=vec(q[where,1]),visible=vec(clear[:,where]),triangles=vec(hit[:,where]))
                        r['retry']=vec(q[where,4,:3])
                        if q[where,4,0]>=0:
                            tri=q[where,6:9,:3];nrm=np.cross(tri[1]-tri[0],tri[2]-tri[0])
                            r.update(face=vec(q[where,5]),vertices=vec(tri),
                                     planeDepth=float(nrm@(tri[0]-item[1,:3])/(nrm@q[where,1,:3])))
                        if j in old:r['firstRay']=vec(old[j][1])
                rows[k+'-'+'-'.join(map(str,key))]=r
                log('witness',k,key,r)
        M.table(args.table,rows)
    if args.plate:
        import survivor_images as im
        from PIL import Image,ImageDraw
        tiles['Cycles CPU 512']=im.reference(d,args,(2318,270),True)[0,0,56:184,56:184].astype('u1')
        plate=Image.new('RGB',(576,446),'#121926')
        pen=ImageDraw.Draw(plate)
        def label(x,y,t):pen.text((x,y),t,font=s.p.f.sf.font(16))
        label(12,10,'Kitchen   ·   state 0   ·   native 4K   ·   pixel (2438, 390)')
        for i,(name,tile) in enumerate(tiles.items()):
            x=16+186*i
            label(x,42,dict(a256='No paid learning',P256='Paid subtraction').get(name,name))
            plate.paste(Image.fromarray(tile),(x+16,70))
            plate.paste(Image.fromarray(tile[53:76,53:76]).resize((161,161),Image.Resampling.NEAREST),(x,211))
            label(x,378,' / '.join(map(str,tile[64,64])))
        label(12,414,'Top 1:1   ·   center detail 7×   ·   same-launch linear error remains')
        plate.save(args.plate)
if __name__=='__main__':scratch.managed(main)
