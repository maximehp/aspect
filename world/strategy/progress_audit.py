"""Compare two independently compiled programs in one instrumented launch."""
import sys
sys.dont_write_bytecode=True
import shutil,re,subprocess
from types import SimpleNamespace
from progress import tag as unique,exe,p,run,M,np,need,log,labels
import domain_counts,policy_audit as pa

def instrument(e):
    with (e/"domain.metal").open("a") as h:h.write("\n// obsolete counter anchor if(pick.intersect(\n")
    before=domain_counts.subprocess
    domain_counts.subprocess=SimpleNamespace(run=lambda *a,**kw:None)
    try:domain_counts.instrument(e)
    finally:domain_counts.subprocess=before
    edit=lambda f,x,y:M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    d='domain.metal';t='domain_tile.metal';h='domain.h';w='world.metal';host='world.mm'
    edit(w,'counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+64u*(uint(h.clip.x)%256u+256u*(uint(h.clip.y)%256u))')
    edit(host,'''        unsigned long long total=0;
        for(int j=0;j<W*H;j++)total+=qc[j];
        printf("actual_queries=%llu\\n",total);''','''        printf("events");
        for(int i=0;i<64;i++){
            unsigned long long total=0;
            for(int j=0;j<65536;j++)total+=qc[64*j+i];
            printf(" %llu",total);
        }
        printf("\\n");''')
    fields=['queried']
    def inc(key,x='1u'):
        if key not in fields:fields.append(key)
        code=f'atomic_fetch_add_explicit(a.count+{fields.index(key)},{x},memory_order_relaxed);'
        if key.startswith('false'):
            kind=['falseDark','falseClear','falseBit','falseProof'].index(key)
            return '{'+code+f'atomic_fetch_max_explicit(g.witness,{kind}u*1073741824u+1u+((g.flatPixel*2u+light)*64u+j),memory_order_relaxed);'+'}'
        return code
    # Second grid slice builds the original program independently over
    # the same current boxes. It neither reads nor changes the bank.
    edit(h,'(32+192*lights)','(32+384*lights)')
    edit(h,'MTLSizeMake(slots(),a.lightCount,1)','MTLSizeMake(slots(),2*a.lightCount,1)')
    after('beams.metal','uint quadrant;','    uint auditLights,flatPixel;device atomic_uint *witness;')
    after(w,'    beams.history=history;','    beams.auditLights=a.lightCount;beams.flatPixel=uint(h.clip.x)+3840*uint(h.clip.y);beams.witness=counts+63;')
    after(t,')[tid.y*tiles+tid.x];','''    bool fresh=tid.y>=a.lightCount;
    if(fresh)tid.y-=a.lightCount;''')
    before(t,'    uint4 keep=*recent;', '''    Burial v={};
    uint seeds=0;
    cell.reserved=0;
    if(!fresh){''')
    edit(t,'    *recent=keep;\n    cell.reserved=0;\n    Burial v={};\n    uint seeds=0;', '    *recent=keep;')
    before(t,'    while(true){\n        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}', '    }')
    after(t,'    uint4 keep=*recent;', '    bool updated=false;')
    before(t,'        if(next)keep[j]=next;', '        updated|=next!=0;')
    after(t,'    *recent=keep;', '    if(!updated&&any(keep!=0u))cell.reserved.y|=0x80000000u;')
    before(d,'inline float3 domainResponse(','''inline bool expectsMoment(bool smooth,uint shape,thread const DomainMask &m,SourceCap a,float radius){
        if(!smooth)return false;
        bool strip=shape==2&&m.size==2&&m.truth==0xeeee&&
            dot(m.edge[0]+m.edge[1],a.d)<-radius*length(m.edge[0]+m.edge[1]);
        if(!(shape==1||(shape==2&&(m.size==1||strip))))return false;
        float s=radius/a.dist,c=1-a.cap;
        float3 v=shape==1?a.k:apertureMoment(a.k,s,c,-m.edge[0]);
        if(strip)v-=apertureMoment(a.k,s,c,m.edge[1]);
        return dot(a.N,v)>.002f;
    }''')
    marker='    if(shape==3)return 0;\n    if(smooth'
    # Verify new discrete suppressions against the actual hardware segment,
    # even when neither code path asks for its nominal material sample.
    check='''    COUNT(requests)
    DomainMask old={};
    uint prior=a.inside?0:domainRead(g,light+g.auditLights,a.origin,D,radius,old);
    device const float4 *base=reinterpret_cast<device const float4*>(g.atlas);
    device const DomainCell &owner=reinterpret_cast<device const DomainCell*>(base+as_type<uint>(base[0].x)+2*tiles)[light*tiles+g.domainId-1];
    bool learned=owner.n!=11&&owner.reserved.x!=0;
    if(learned)COUNT(learned)
    bool older=learned&&(owner.reserved.y>>31);
    if(older)COUNT(olderOnly)
    if(learned&&(owner.reserved.y&0x7fffffffu))COUNT(burial)
    if(learned){
        bool was=expectsMoment(smooth,prior,old,a,radius);
        bool isNow=expectsMoment(smooth,shape,m,a,radius);
        if(was&&!isNow)COUNT(lostMoment)
        if(!was&&isNow&&prior)COUNT(gainedFromComplete)
    }
    if(!prior&&shape==1)COUNT(newClear)
    if(!prior&&shape==2)COUNT(newPartial)
    if(!prior&&shape==3)COUNT(newDark)
    if(prior&&!shape)COUNT(lostComplete)
    if(!shape&&learned&&m.size)COUNT(partialHints)
    uint recoverable=0;
    if(learned){
        for(uint j=0;j<EMITTER_COUNT;j++){
            float3 rule=emitterRule[j],w;
            float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
            if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
            uint now=sampleSupport(shape,m,s),then=sampleSupport(prior,old,s);
            if(!then&&length(s)>.0006f)recoverable++;
            if(shape==2)now=domainDark(m,s)?3:1;
            if(prior==2)then=domainDark(old,s)?3:1;
            if(now==0||now==then)continue;
            bool clear=bandClear(scene,a.origin,s);
            if(now==3){COUNT(darkExtra) if(older)COUNT(olderDark) if(clear)COUNT(falseDark)}
            if(now==1){COUNT(clearExtra) if(!clear)COUNT(falseClear)}
        }
    }
    if(shape==3)COUNT(dark)
'''
    source=(e/d).read_text()
    if 'learnedIntegral(' in source:
        edit(d,'return learnedIntegral(scene,g,a,light,m.edge[0]);',
             '{'+inc('sampled')+inc('integratedResidual')+'return learnedIntegral(scene,g,a,light,m.edge[0]);}')
        before(d,'            auto h0=cast.intersect(',inc('queried')+inc('integralRays'))
        if 'return sum/count+gain' in source:before(d,'    return sum/count+gain*(predicted-model/count);',
            'if(any(sum/count+gain*(predicted-model/count)<0))'+inc('negative')+
            'if(all(sum==0)&&predicted>model/count)'+inc('positiveWithoutHit')+
            'if(predicted>model/count)'+inc('positiveCorrection')+
            'if(predicted<model/count)'+inc('negativeCorrection'))
    if 'LearnedLight lit' in source:
        check=check.replace('if(learned){','if(learned||lit.complete){')
        before(d,'        prepareLight(record,', 'if(record[7].w!=0)'+inc('proofTried')+'if(record[7].w>0)'+inc('proofBuilt'))
        after(d,'        if(lit.complete){m=lit.excluded;shape=m.size?2:1;}',
            'if(lit.proof.info.x==1){'+inc('hadProof')+'if(length(a.origin-lit.proof.start.xyz)+lit.motion<lit.proof.start.w)'+inc('proofWithinRadius')+'}')
        after(d,'        if(lit.complete){m=lit.excluded;shape=m.size?2:1;}',
              'if(lit.ready){'+inc('proofReady')+'if(record[7].w==1.f)'+inc('proofRetained')+'if(lit.complete)'+inc('proofComplete')+'}')
        after(d,'            bool admitted=lightAdmits(lit,a.origin,seg);',
              'if(admitted){'+inc('proofSites')+'if(!bandClear(scene,a.origin,seg))'+inc('falseProof')+'}')
    head='uint2 headContacts(' in source
    if 'uint2 contactBits(' in source:
        verify='{float3 ww,rr=emitterRule[j];float3 ss=sourceSegment(a,rr.x,sqrt(rr.x)*(rr.y*a.X+rr.z*a.Y),ww);'+             'if(dot(a.N,ww)>0&&dot(a.plane,a.V)*dot(a.plane,ww)>=0&&sampleSupport(0,m,ss)!=3){'+inc('bitSites')+             'if(bandClear(scene,a.origin,ss))'+inc('falseBit')+'}}'
        if head:
            edit(d,'if(skip.x&bit)continue;','if(skip.x&bit){'+verify+'continue;}')
            after(d,'skip=headContacts(scene,g,a,radius,light,m,sum);',
                  'for(uint j=2;j<EMITTER_COUNT;j++)if((skip[j>>5]>>(j&31))&1u)'+verify)
        else:
            edit(d,'        if((skip[j>>5]>>(j&31))&1u)continue;',
                 '        if((skip[j>>5]>>(j&31))&1u){'+verify+'continue;}')
    before(d,marker,re.sub(r'COUNT\((\w+)\)',lambda m:inc(m[1]),check))
    after(d,'        if(projected>.002f){',inc('moment')+'if(!prior){'+inc('newMoment')+inc('momentSites','recoverable')+'if(shape==2)'+inc('newPartialMoment')+'}'+('if(lit.complete)'+inc('proofMoment') if 'LearnedLight lit' in source else ''))
    if head:
        before(d,'    if(g.primaryClear&&!shape&&!a.inside){\n        skip=headContacts',inc('sampled')+'if(!shape)'+inc('residual'))
        after(d,'uint2 mask=contactBits(g,a,r,id,last);',inc('voteSites'))
        before(d,'    if(PROGRESS!=13)publishContact','    if(lead)'+inc('voters'))
        edit(d,'if(bounded&&shape==1)return (1-.5f*a.cap)*sourceBRDF(a,a.k);',
             'if(bounded&&shape==1){'+inc('moment')+inc('bounded')+'if(!prior){'+inc('newMoment')+inc('momentSites','recoverable')+'}return (1-.5f*a.cap)*sourceBRDF(a,a.k);}')
        edit(d,'return policyWarp(scene,a,m);','{'+inc('sampled')+inc('conditioned')+'return policyWarp(scene,a,m);}')
        before('policy.metal','if(sampleSupport(2,m,s)==2||bandClear(scene,a.origin,s))',
               'if(sampleSupport(2,m,s)!=2)'+inc('queried'))
        before('policy.metal','if(mass.y>0&&bandClear','if(mass.y>0)'+inc('queried'))
    else:
        after(d,'    uint lead=0,strength=0;'+('\n    uint2 skip=0;uint last=0;' if 'uint2 contactBits(' in source else ''),inc('sampled')+'if(!shape)'+inc('residual'))
        after(d,'voteContact(id,lead,strength);',inc('voteSites'))
        before(d,'    if(g.primaryClear&&!shape)publishContact(g,light,lead,strength);','    if(lead)'+inc('voters'))
    # CPU reads only after completion. Count active cell use independently
    # of helper invocations. Unoccupied cells are explicitly marked 11.
    after(host,'        auto *qc=(uint32_t*)engine.queryCounts.contents;', '''        auto *base=(uint32_t*)engine.beams.atlas.contents;
        auto *cells=base+4*base[0]+8*32400;
        unsigned long long used=0,closed=0,pruned=0,supported=0,overflow=0,buried=0;
        for(unsigned i=0;i<32400*engine.a.lightCount;i++){
            auto *c=cells+48*i;
            if(c[0]==11)continue;
            used++;closed+=c[0]==12;overflow+=c[0]==13;supported+=c[4]!=0;
            pruned+=(c[5]&0x7fffffffu)>0;buried+=c[5]&0x7fffffffu;
        }
        printf("pages %llu %llu %llu %llu %llu %llu\\n",used,closed,pruned,supported,overflow,buried);''')
    need(len(fields)<=64,'audit width')
    pa.build(e)
    return fields

def audit(d,keys,a):
    rows={}
    frames=run.load(d/'track.json')
    n=min(len(frames),a.audit_frames or a.frames)
    for k in keys:
        need(k[0].upper() in labels,'audit requires history variant')
        e=d/('audit'+unique(k));shutil.copytree(exe(d,k).parent,e)
        fields=instrument(e)
        raw=invoke(d,e,k,n,'census'+unique(k))
        def numbers(key):
            return [list(map(int,x.split()[1:])) for x in raw.splitlines() if x.startswith(key+' ')]
        pages,events=numbers('pages'),numbers('events')
        need(len(pages)==len(events)==n,'incomplete audit')
        for i,(v,x) in enumerate(zip(events,pages)):
            q=dict(zip(fields,v))
            if v[63]:
                z=(v[63]%(1<<30))-1;pixel=z//128
                q.update(kind=v[63]>>30,witnessX=pixel%3840,witnessY=pixel//3840,witnessLamp=z//64%2,witnessSite=z%64)
            q.update(zip('pages closed pruned supported overflow buried'.split(),x))
            need(q['requests']==q['sampled']+q['moment']+q['dark'],'count balance')
            rows[k+'-'+str(i)]=q
            log('audit',k,i,q)
        if a.table:M.table(a.table.with_name(a.table.stem+'_audit.csv'),rows)
    return rows

def invoke(d,e,k,n,tag,extra='',fs=None):
    cmd=[e/'world','--scene',d/'sphere/scene.json','--frames',fs or d/'track.json',
         '--count',str(n),'--out',d/tag,*run.MODES[k].split(),*extra.split()]
    raw=subprocess.check_output(cmd,text=True)
    need('reflection=0' in raw and 'glass=0' in raw and 'indirect=disabled' in raw,'optics')
    return raw

def stages(d,keys,a):
    rows={}
    n=min(8,len(run.load(d/'track.json')))
    for k in keys:
        e=d/('stage'+unique(k));shutil.copytree(exe(d,k).parent,e);pa.split(e)
        tag='ph'+unique(k)
        raw=invoke(d,e,k,n,tag,'--stages')
        frames=run.read(d/tag/'frames.csv')
        def phase(key):
            vals=re.findall(key+r'=([\d.]+)',raw)
            need(len(vals)==n,key)
            return np.array(vals,float)
        def col(key):return np.array([float(z[key]) for z in frames])
        t=dict(prepare=col('map_gpu_ms')+col('return_gpu_ms'),camera=phase('camera_ms'),
               discover=phase('discover_ms'),coverage=phase('coverage_gpu_ms'),delivery=col('gpu_ms'),
               update=(col('updated_us')-col('begin_us'))/1000)
        for label,x in [('cold',slice(0,1)),('moving',slice(1,n))]:
            row={j:round(v[x].mean(),6) for j,v in t.items()}
            rows[k+'-'+label]=row
            log('stages',k,label,row)
    return rows

def dynamic(frames):
    # All parameters come from public states. Independent rates across
    # the pre-cut motion make exact repeats avoidable. One repeat is a
    # dedicated invalidation check and excluded from throughput.
    a,b=frames[0],frames[min(6,len(frames)-1)]
    def mix(x,y,t):
        if isinstance(x,dict):return {k:mix(x[k],y[k],t) for k in x}
        if isinstance(x,list):return [mix(u,v,t) for u,v in zip(x,y)]
        return (1-t)*x+t*y
    def frame(view,motion,lights,material):
        r=dict(a)
        for k in ('eye','forward','right','up'):r[k]=mix(a[k],b[k],view)
        # Normalize the pinhole basis after interpolating the orientation.
        f=np.array(r['forward']);f/=np.linalg.norm(f)
        x=np.array(r['right']);x-=np.dot(x,f)*f;x/=np.linalg.norm(x)
        y=np.cross(x,f)
        if np.dot(y,r['up'])<0:y=-y
        r.update(forward=f.tolist(),right=(x*np.linalg.norm(a['right'])).tolist(),
                 up=(y*np.linalg.norm(a['up'])).tolist())
        for k,t in [('offsets',motion),('lights',lights),('tint',material)]:r[k]=mix(a[k],b[k],t)
        return r
    seq=[a]
    for i in range(1,24):
        t=i/24
        seq.append(frame(t,t**1.35,t**.77,t**1.18))
    # Discontinuous return of camera, followed by independent steps.
    z=seq[-1]
    camera={k:a[k] for k in ('eye','forward','right','up')}
    seq.append(dict(z,**camera))
    seq.append(dict(seq[-1],offsets=a['offsets']))
    seq.append(dict(seq[-1],lights=list(reversed(a['lights']))))
    seq.append(dict(seq[-1],tint=a['tint']))
    seq.append(b)
    seq.append(a)
    return seq

def edits(d,keys,a):
    track=dynamic(run.load(d/'track.json'))
    path=d/'stress.json';run.put(path,track)
    n=len(track)
    names=('cold','next','approach','middle','late','cut','geometry','lights','tint','all','return')
    spans=[(0,1),(1,2),(2,8),(8,16),(16,24),*((j,j+1) for j in range(24,n))]
    rows={}
    runs={k:[] for k in keys}
    state,start=p.power()
    for i,order in enumerate((keys,keys[::-1])[:a.orders]):
        for k in order:
            out=d/f'edit{i}-{unique(k)}'
            run.invoke(exe(d,k),d/'sphere',k,n,0,out,frames=path)
            data=run.read(out/'frames.csv')
            dt=np.diff([float(data[0]['begin_us'])]+[float(z['done_us']) for z in data])/1000
            runs[k].append(dt)
            log('motion',k,dt[:24].mean())
    state2,end=p.power()
    need(state2==state,'mixed power trajectory')
    keep=[0,1,2,7,15,22,23,*range(24,n)]
    previous={}
    finite=p.f.finite
    cache={}
    def check(i,x,y,first,second):
        # Postselected witness across a consecutive pair of edited states.
        # Keep both independent halves and both states, before display deltas.
        left=min(max(2,x-120),3598);top=min(max(2,y-120),1918)
        if x<left or y<top or x>=left+240 or y>=top+240:return 'outside guarded crop'
        key=(i,left,top)
        if key not in cache:
            packet=d/'sphere/frames.json'
            original=packet.read_bytes()
            ref=finite.common.ref
            old=ref.adapter
            ids=finite.ids
            src=old();need('if not a.cpu:' in src,'CPU selector')
            try:
                run.put(packet,track)
                finite.ids=(i-1,i)
                ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
                cache[key]=finite.cycles(d,(left,top))
            finally:
                packet.write_bytes(original)
                ref.adapter=old;finite.ids=ids
        a=[]
        for j in (i-1,i):
            a.extend([*rgb(first[j])[y,x],*rgb(second[j])[y,x],*cache[key][j][:,y-top,x-left].ravel()])
        return ' '.join(map(str,np.array(a,int)))
    need(keys[0]=='N64','motion compares previous 36 first')
    for k in keys:
        t=np.array(runs[k]);q=t[:,:24]
        stats=dict(mean=q.mean(),fps=1000/q.mean(),p95=np.percentile(q,95),p99=np.percentile(q,99),
                   order1=q[0].mean(),order2=q[-1].mean())
        stats.update({name:t[:,lo:hi].mean() for name,(lo,hi) in zip(names,spans)})
        row={j:round(v,6) for j,v in stats.items()}
        row.update(power=state,start=start,end=end)
        out=d/('edit-images'+k)
        files=run.invoke(exe(d,k),d/'sphere',k,n,0,out,keep,frames=path,paths_only=True)
        imgs={i:f.read_bytes() for i,f in files.items()};shutil.rmtree(out)
        if k==keys[0]:previous['N']=imgs
        def rgb(data):
            import io
            from PIL import Image
            with Image.open(io.BytesIO(data)) as z:return np.asarray(z.convert('RGB'),'i2')
        row['returnDelta']=int(np.abs(rgb(imgs[0])-rgb(imgs[n-1])).max())
        if k[0].islower():
            # Reopen the whole World packet, including topology, for separated
            # states. The first completion precedes the optional PNG write.
            startState,startCharge=p.power()
            times=[];worst=0
            for i in [0,23,24,n-1]:
                folder=d/('reopen'+str(i))
                run.put(d/'one-state.json',[track[i]])
                counters={}
                z=run.invoke(exe(d,k),d/'sphere',k,1,0,folder,[0],frames=d/'one-state.json',counters=counters)
                stamp=run.read(folder/'frames.csv')[0]
                times.append((float(stamp['done_us'])/1000,counters.get('domain_compile_us',0)/1000))
                worst=max(worst,int(abs(rgb(imgs[i])-z[0]).max()))
                shutil.rmtree(folder)
            stopState,stopCharge=p.power()
            need(stopState==startState==state,'mixed reopen power')
            cost,setup=np.mean(times,0)
            row.update(reopen=round(cost,6),reopenFPS=round(1000/cost,6),reopenAssembly=round(setup,6),
                       reopenPeak=worst,reopenStart=startCharge,reopenEnd=stopCharge)
        # Put the lower-case forced-reset immediately before its warm peer.
        if k[0].islower():previous['cold']=imgs;previous['kind']=k.upper()
        for name in ('N','cold'):
            if name=='cold' and (k!=previous.get('kind') or k[0].islower()):continue
            last=None;peaks=[];changes=0;motion=-1;site=None
            for i in keep:
                delta=rgb(imgs[i])-rgb(previous[name][i])
                v=np.abs(delta).max(2);peaks.append(int(v.max()));changes+=np.count_nonzero(v)
                if last is not None and last[0]==i-1:
                    t=np.abs(delta-last[1]).max(2)
                    if t.max()>motion:
                        motion=int(t.max())
                        y,x=np.unravel_index(t.argmax(),t.shape)
                        site=(i,int(x),int(y))
                last=i,delta
            if not k[0].islower() and k!='N64' and motion>0:
                row[name+'MotionSite']=' '.join(map(str,site))
                row[name+'MotionRGB']=check(*site,previous[name],imgs)
            row[name+'Peak']=max(peaks);row[name+'Motion']=motion;row[name+'Changed']=changes
            row[name+'Cut']=max(peaks[-6:-1]);row[name+'First']=peaks[0]
        rows[k]=row
        if a.table:M.table(a.table.with_name(a.table.stem+'_edits.csv'),rows)
        log('edits',k,row)
    return rows

def screen(d,keys,a):
    # Same native registration, reference workload and scores as EXTERNAL_RAY.
    need(keys[0]=='N64','screen starts with 36')
    ext=p.x
    (d/'cycles.py').write_text(ext.adapter(False))
    full=ext.cycles(d,16,False,reference=True).astype('f4')
    x,y=ext.box[a.scene]
    crop=ext.cycles(d,64,False,clip=(x,y),reference=True).astype('f4')
    def score(e,c):
        values=[*run.pair_rms(e),run.worst(run.tile(e))[0],run.worst(run.tile(e[1]-e[0]))[0],*run.pair_rms(c),abs(c).max()]
        return dict(zip('spatial motion worst worstMotion crop cropMotion cropPeak'.split(),np.round(values,6)))
    rows={'split':score((full[:,1]-full[:,2])/2,(crop[:,1]-crop[:,2])/2)}
    for k in keys:
        out=d/('screen'+unique(k))
        q=run.invoke(exe(d,k),d/'sphere',k,2,0,out,[0,1],frames=d/'track.json')
        z=np.stack([q[j] for j in range(2)]).astype('f4')
        if k==keys[0]:base=z
        r=score(z-full[:,0],z[:,y:y+240,x:x+240]-crop[:,0])
        delta=z-base
        i,j,h,_=np.unravel_index(np.abs(delta).argmax(),delta.shape)
        r.update(changed=int(np.count_nonzero(np.any(delta,2))),peak=int(abs(delta).max()),
                 peakMotion=int(abs(delta[1]-delta[0]).max()),site=f'{i} {h} {j}',
                 rgb=' '.join(map(str,np.r_[base[i,j,h],z[i,j,h],full[i,:,j,h].ravel()].astype(int))))
        rows[k]=r
        if a.table:M.table(a.table.with_name(a.table.stem+'_screen.csv'),rows)
        log('screen',k,r)
        shutil.rmtree(out)
    return rows

def queries(d,keys,a):
    """Independent actual intersection counts, including all angular repairs."""
    n=min(a.audit_frames or a.frames,len(run.load(d/'track.json')))
    rows={}
    for k in keys:
        need(k in ('N64','S64') or k[0].upper() in labels,'ordinary or progress counts only')
        root=exe(d,k).parent
        e=d/('directCounts'+root.name)
        if not e.exists():
            shutil.copytree(root,e)
            # Count short-circuit repairs at the intersection itself, with
            # the same short-segment rejection as the uninstrumented helper.
            for f in ('domain.metal','policy.metal','collective.metal'):
                path=e/f
                s=path.read_text().replace('bandClear(scene,a.origin,','bandClear(scene,a.count,a.origin,')
                if f=='domain.metal':
                    s=s.replace('inline bool bandClear(instance_acceleration_structure scene,float3 origin,',
                        'inline bool bandClear(instance_acceleration_structure scene,device atomic_uint *counter,float3 origin,')
                    s=s.replace('return pick.intersect(ray(origin,',
                        'atomic_fetch_add_explicit(counter,1u,memory_order_relaxed);return pick.intersect(ray(origin,')
                    s=s.replace('auto h0=cast.intersect(','atomic_fetch_add_explicit(a.count,1u,memory_order_relaxed);auto h0=cast.intersect(')
                    if 'if(pick.intersect(' not in s:s+='\n// old counting anchor if(pick.intersect(\n'
                path.write_text(s)
            domain_counts.instrument(e)
        raw=invoke(d,e,k,n,'ordinary'+unique(k))
        q=list(map(int,re.findall(r'actual_queries=(\d+)',raw)))
        need(len(q)==n and min(q)>0,'counts')
        for i,z in enumerate(q):rows[k+'-'+str(i)]=dict(queried=z)
        if a.table:M.table(a.table.with_name(a.table.stem+'_queries.csv'),rows)
        log('queries',k,*q)
    return rows

def returns(d,keys,a):
    """Same optical state, clean process and full motion prefix. Post hoc."""
    track=run.load(d/'track.json')
    need(len(track)==30 and track[0]==track[-1],'use --stress-audit track')
    run.put(d/'sphere/frames.json',track)
    finite=p.f.finite
    ref=finite.common.ref;src=ref.adapter()
    need('if not a.cpu:' in src,'CPU selector')
    ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    rows={};cache={}
    for k in keys:
        folder=d/('sequence'+k)
        files=run.invoke(exe(d,k),d/'sphere',k,30,0,folder,[0,15,29],frames=d/'track.json',paths_only=True)
        for j in (15,29):
            # State 29 exactly repeats state 0. Reuse this process's first
            # cold frame there. Open mid-motion independently from scratch.
            clean=files[0];row={}
            if j==15:
                cold=d/('middle'+k)
                held=[0,1,4,8,15]
                run.put(d/'middle.json',[track[j]]*16)
                before=p.power()
                counts={}
                frozen=run.invoke(exe(d,k),d/'sphere',k,16,0,cold,held,frames=d/'middle.json',paths_only=True,counters=counts)
                clean=frozen[0]
                after=p.power()
                elapsed=float(run.read(cold/'frames.csv')[0]['done_us'])/1000
                row.update(first=elapsed,fps=1000/elapsed,compile=counts['domain_compile_us']/1000,
                           power=before[0],start=before[1],end=after[1])
                need(before[0]==after[0],'mixed power')
                # Individual begin-to-done intervals omit optional PNG writes
                # between calls. Fixed-state diagnostic only.
                clocks=run.read(cold/'frames.csv')
                dt=np.array([float(q['done_us'])-float(q['begin_us']) for q in clocks])/1000
                row.update(heldCold=dt[0],heldNext=dt[1],held2to4=dt[2:5].mean(),
                           held5to8=dt[5:9].mean(),held9to15=dt[9:].mean())
                for i,h in zip(held,held[1:]):
                    dv=np.abs(run.rgb(frozen[h]).astype('i2')-run.rgb(frozen[i]))
                    row['held'+str(h)+'Peak']=int(dv.max())
                    row['held'+str(h)+'Changed']=int(np.count_nonzero(dv.max(2)))
            x=run.rgb(clean).astype('i2');y=run.rgb(files[j]).astype('i2')
            v=abs(y-x).max(2)
            b,c=np.unravel_index(v.argmax(),v.shape)
            row.update(peak=int(v.max()),changed=int(np.count_nonzero(v)),x=c,y=b)
            colours=np.r_[x[b,c],y[b,c]]
            left=min(max(2,c-120),3598);top=min(max(2,b-120),1918)
            if v.max() and left<=c<left+240 and top<=b<top+240:
                key=(j,left,top)
                if key not in cache:
                    finite.ids=(j,)
                    cache[key]=finite.cycles(d,(left,top))[j]
                colours=np.r_[colours,cache[key][:,b-top,c-left].ravel()]
                if a.plate and k=='P64' and j==29:
                    # Exact same scene. Only structural history differs.
                    from PIL import Image,ImageDraw
                    base=x[top:top+240,left:left+240];prior=y[top:top+240,left:left+240]
                    target=cache[key][0]
                    frames=[]
                    for name,values in [('Fresh assembly',base),('Return after 29 edits',prior)]:
                        im=Image.new('RGB',(790,350),'#101827');pen=ImageDraw.Draw(im)
                        pen.text((14,10),'Kitchen    /    same native 4K state, different structural history',font=p.f.sf.font(19))
                        for n,(title,patch) in enumerate([(name,values),('Cycles CPU, 512 paths',target),
                                              ('Absolute change ×16',np.minimum(255,16*abs(prior-base)))]):
                            u=14+n*259
                            pen.text((u,44),title,font=p.f.sf.font(15))
                            im.paste(Image.fromarray(patch.astype('u1')),(u,71))
                            text=' '.join(map(str,patch[b-top,c-left].astype(int)))
                            pen.text((u,319),f'({c}, {b})   {text}',font=p.f.sf.font(14))
                        frames.append(im)
                    frames[0].save(a.plate,save_all=True,append_images=frames[1:],duration=1100,loop=0)
            row.update(rgb=' '.join(map(str,colours.astype(int))))
            rows[k+'-'+str(j)]=row
            log('return',k,j,row)
            if a.table:M.table(a.table.with_name(a.table.stem+'_returns.csv'),rows)
        shutil.rmtree(folder)
    return rows
