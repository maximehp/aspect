"""Count paid traversal separately from all fresh omission challenges."""
import sys
sys.dont_write_bytecode=True
import re,shutil
from types import SimpleNamespace
import domain_counts,policy_audit as pa
from progress import M,need,log,run
import progress_audit as a

def instrument(e,custom):
    fields=['rays']
    def edit(f,x,y):M.edit(e,f,x,y)
    def inc(name,v='1u'):
        if name not in fields:fields.append(name)
        return f'atomic_fetch_add_explicit(a.count+{fields.index(name)},{v},memory_order_relaxed);'
    d='domain.metal'
    for file in (d,'policy.metal','collective.metal'):
        path=e/file
        s=path.read_text().replace('bandClear(scene,a.origin,','bandClear(scene,a.count,a.origin,')
        if file==d:
            # Leave an uncounted copy solely for independent challenges.
            start=s.index('inline bool bandClear(')
            end=s.index('\n}',start)+2
            old=s[start:end]
            new=old.replace('scene,float3 origin','scene,device atomic_uint *counter,float3 origin').replace(
                'return pick.intersect(ray(origin,','atomic_fetch_add_explicit(counter,1u,memory_order_relaxed);return pick.intersect(ray(origin,')
            s=s.replace(old,old.replace('bandClear(','challenge(')+new)
            if 'if(pick.intersect(' not in s:s+='\n// count hook if(pick.intersect(\n'
        path.write_text(s)
    before=domain_counts.subprocess
    domain_counts.subprocess=SimpleNamespace(run=lambda *args,**kw:None)
    try:domain_counts.instrument(e)
    finally:domain_counts.subprocess=before
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+64u*(uint(h.clip.x)%256u+256u*(uint(h.clip.y)%256u))')
    edit('world.mm','''        unsigned long long total=0;
        for(int j=0;j<W*H;j++)total+=qc[j];
        printf("actual_queries=%llu\\n",total);''','''        printf("events");
        for(int i=0;i<64;i++){
            unsigned long long total=0;
            for(int j=0;j<65536;j++)total+=qc[64*j+i];
            printf(" %llu",total);
        }
        printf("\\n");''')
    mark='    float3 H=normalize(a.V+w);'
    edit('source.metal',mark,inc('brdf')+mark)
    mark='        float3 H=normalize(V+w);'
    edit('finite.metal',mark,inc('brdf').replace('a.count','g.count')+mark)
    mark='    bool smooth=!a.inside' 
    edit(d,mark,inc('requests')+mark)
    if custom:
        def challenge(bits,name):
            return '''
            for(uint c=0;c<SW;c++)for(uint tail=('''+bits+''');tail;tail&=tail-1){
                uint slot=c*32+ctz(tail);
                float3 r0=emitterRule[slot],w0;
                float3 v=sourceSegment(a,r0.x,sqrt(r0.x)*(r0.y*a.X+r0.z*a.Y),w0);
                if(dot(a.N,w0)<=0||dot(a.plane,a.V)*dot(a.plane,w0)<0)continue;
                '''+inc(name)+'''
                if(sampleSupport(0,m,v)!=3){'''+inc(name+'BeyondMask')+'''}
                if(challenge(scene,a.origin,v)){'''+inc(name+'Conflict')+'''}
            }
'''
        mark='    for(uint k=0;k<SW;k++)live.w[k]&=~gone.w[k];'
        edit(d,mark,inc('unresolved')+'if(m.size){'+inc('withMask')+'}'+challenge('gone.w[c]','initial')+mark)
        mark='        uint j=chooseSite(bank,live,i);'
        if mark not in (e/d).read_text():mark=mark.replace('bank,live','bank,unseen')
        if mark not in (e/d).read_text():mark='        uint j=i;'
        edit(d,mark,inc('seek')+mark+'\n        if(j!=liveFirst(live)){'+inc('nonFirst')+'}')
        mark='                LiveSet removed=blockedBy(g,bank,a,radius,id,last);'
        edit(d,mark,inc('hit')+mark+challenge('removed.w[c]&live.w[c]','fresh'))
        mark='                if(score>strength){lead=id;strength=score;}'
        edit(d,mark,'                if(score>1){'+inc('useful')+'}'+mark)
        mark='    publishContact(g,light,lead,strength);'
        edit(d,mark,'if(lead){'+inc('vote')+'}'+inc('remain','liveCount(live)')+'if(!liveCount(live)){'+inc('finished')+'}'+mark)
        mark='        if(bandClear(scene,a.count,a.origin,s))sum+=sourceBRDF(a,w);'
        if mark in (e/d).read_text():edit(d,mark,inc('residual')+'if(bandClear(scene,a.count,a.origin,s)){'+inc('open')+'sum+=sourceBRDF(a,w);}')
    if custom:
        path=e/d
        if "constant uint nearby[" in path.read_text():
            path.write_text(path.read_text().replace("emitterRule[slot]","emitterRule[nearby[slot]]"))
        import survivor_replay
        survivor_replay.patch(e)
    path=e/d
    src=path.read_text()
    mark='if(bandClear(scene,a.count,a.origin,s))sum+=float(count)*sourceBRDF(a,w);'
    if mark in src:
        src=src.replace(mark,inc('draws')+inc('represented','count')+'if(count==1){'+inc('singletons')+'}'+mark)
        path.write_text(src)
    for mark,label in [('if(left<10||(i>=2&&strength<3))break;','economyStop'),
                       ('if(left<8||stale>=2)break;','weakStop')]:
        src=src.replace(mark,mark[:-6]+'{'+inc(label)+'break;}')
    path.write_text(src)
    if custom:
        import survivor_islands
        survivor_islands.patch(e)
    need(len(fields)<=64,'counter range')
    pa.build(e)
    return fields

def measure(d,keys,args):
    import survivor as s
    n=min(args.audit_frames,len(run.load(d/'track.json')))
    rows={}
    builds={}
    for k in keys:
        root=s.exe(d,k).parent
        if root not in builds:
            e=d/('count'+root.name)
            shutil.copytree(root,e)
            builds[root]=e,instrument(e,s.custom(k))
        e,fields=builds[root]
        raw=a.invoke(d,e,k,n,'q'+s.p.tag(k))
        events=re.findall(r'^events ([0-9 ]+)$',raw,re.M)
        need(len(events)==n,'missing frames')
        for i,event in enumerate(events):
            row=dict(zip(fields,map(int,event.split())))
            if s.custom(k):
                import survivor_replay
                import survivor_islands
                row.update(survivor_islands.check(d/('q'+s.p.tag(k)),k,i))
                row.update(survivor_replay.verify(d,d/('q'+s.p.tag(k)),i))
            row.update(scene=args.scene,radius=args.radius,build=s.comparison.fingerprint(run.files(root)))
            rows[k+'-'+str(i)]=row
            log('audit',k,i,row)
        s.write(args,'audit',rows)
    return rows
