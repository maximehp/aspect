"""Cold, separated diagnostics. Omission replays and dependency controls never enter timing."""
import sys,subprocess
sys.dont_write_bytecode=True
from policy import run,options,exe,M,f,np,log,need,re,shutil

def invoke(d,e,k,n,tag,extra='',fs=None):
    cmd=[e/'world','--scene',d/'sphere/scene.json','--frames',fs or d/'track.json',
         '--count',str(n),'--out',d/tag,*options(k).split(),*extra.split()]
    raw=subprocess.check_output(cmd,text=True)
    need('reflection=0' in raw and 'glass=0' in raw and 'indirect=disabled' in raw,'wrong optical contract')
    return raw

def build(d):M.cached_build(['sh',d/'build.sh'],check=True)

def split(root):
    name='            beams.domain.buildCells(cb,a,z,beams.atlas);'
    M.edit(root,'world.mm',name,'''            boundary(cb,2,begin);
            printf("camera_ms=%.7f\\n",stageGPU[2]);
'''+name+'''
            boundary(cb,2,begin);
            printf("discover_ms=%.7f\\n",stageGPU[2]);''')
    build(root)

def stages(d,modes):
    n=min(8,len(run.load(d/'track.json')))
    rows={}
    for k in modes:
        e=d/('phase'+k)
        shutil.copytree(exe(d,k).parent,e)
        split(e)
        for trial in ('full',) if k[0]=='N' else ('full','withoutResidual'):
            if trial!='full' and 'skip=firstSites' in (e/'domain.metal').read_text():
                m='if(all(skip==uint2(~0u)))return sum/float(EMITTER_COUNT);'
                M.edit(e,'domain.metal',m,'return sum/float(EMITTER_COUNT)+float3(.2f*float(popcount(skip.x^skip.y))/32.f);')
            elif trial!='full':
                anchor='    float cosine=0;'
                M.edit(e,'policy.metal',anchor,anchor+'''
    // Keep the witness, prefix, material decision and walk state live.
    float y=(b.count?b.x.x:0)+(c.count?c.x.x:0)+m.size+m.truth+bounded;
#ifdef POLICY_WALK
    y+=float(m.unknown^m.full);
#endif
    return float3(.1f*fract(y*.017f));''')
            tag=trial+k
            raw=invoke(d,e,k,n,tag,'--stages')
            frames=run.read(d/tag/'frames.csv')
            def phase(name):
                xs=re.findall(name+r'=([\d.]+)',raw)
                need(len(xs)==n,name)
                return np.array(xs[1:],float).mean()
            def avg(name):return np.mean([float(z[name]) for z in frames[1:]])
            row=dict(pre=avg('map_gpu_ms')+avg('return_gpu_ms'),camera=phase('camera_ms'),
                     discovery=phase('discover_ms'),proposal=phase('coverage_gpu_ms'),shade=avg('gpu_ms'))
            rows[k+'-'+trial]={key:round(v,6) for key,v in row.items()}
            log(k,trial,rows[k+'-'+trial])
    return rows

def counts(root):
    import domain_counts
    # Instrument in scratch. Replace the original per-pixel counter sum
    # with hashed bins for separate admission, cost and replay events.
    before=domain_counts.subprocess
    from types import SimpleNamespace
    domain_counts.subprocess=SimpleNamespace(run=lambda *a,**kw:None)
    try:domain_counts.instrument(root)
    finally:domain_counts.subprocess=before
    edit=lambda f,x,y:M.edit(root,f,x,y)
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)',
         'counts+64u*(uint(h.clip.x)%256u+256u*(uint(h.clip.y)%256u))')
    edit('world.mm','''        unsigned long long total=0;
        for(int j=0;j<W*H;j++)total+=qc[j];
        printf("actual_queries=%llu\\n",total);''','''        printf("events");
        for(int i=0;i<64;i++){
            unsigned long long total=0;
            for(int j=0;j<65536;j++)total+=qc[64*j+i];
            printf(" %llu",total);
        }
        printf("\\n");''')
    fields=['ordinaryQueries']
    def inc(key,x='1u'):
        if key not in fields:fields.append(key)
        return f'atomic_fetch_add_explicit(a.count+{fields.index(key)},{x},memory_order_relaxed);'
    f0='domain.metal'
    f1='policy.metal'
    # Independent count bins per tile for the extra compute proposals.
    def tile(key):return inc(key).replace('a.count','bins')
    place='[e setBuffer:hits.starts offset:0 atIndex:3];[e setBuffer:hits.records offset:0 atIndex:4];'
    edit('world.mm',place,place+'[e setBuffer:queryCounts offset:0 atIndex:5];')
    edit(f1,'uint2 tid [[thread_position_in_grid]]){',
         'device atomic_uint *bins [[buffer(5)]],uint2 tid [[thread_position_in_grid]]){bins+=64u*((tid.x+tid.y*tiles)%65536u);')
    edit(f1,'if(cell.n!=13)return;','if(cell.n!=13)return;'+tile('overflowTiles'))
    edit(f1,'auto hit=pick.intersect(ray(X,',''+tile('tileQueries')+'auto hit=pick.intersect(ray(X,')
    edit(f1,'if(hit.type==intersection_type::none)return;', 'if(hit.type==intersection_type::none)return;'+tile('tileHits'))
    edit(f1,'cell.proposal=uint4(ptr,',tile('tileAdmit')+'cell.proposal=uint4(ptr,')
    # Preserve the actual segment and front endpoint, including the lamp
    # inside case. Test the omitted *nominal* paths, never a shifted seed.
    replay='''for(uint j=0;j<EMITTER_COUNT;j++){
        float3 rule=emitterRule[j],w;
        float3 s=sourceSegment(a,rule.x,sqrt(rule.x)*(rule.y*a.X+rule.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0||length(s)<=.0006f)continue;
        CHECK
    }'''
    def dark(label):
        return inc(label)+'if(bandClear(scene,a.origin,s))'+inc(label+'Open')
    edit(f0,'    // Instrumentation hook.\n    if(shape==3)return 0;',
        inc('requests')+'if(shape==3){'+inc('blocked')+replay.replace('CHECK',dark('blockedSites'))+'return 0;}')
    edit(f0,'        if(projected>.002f){','        if(projected>.002f){if(shape==1)'+inc('earlyClear')+'else '+inc('earlyPartial'))
    edit(f0,'if(bounded&&shape==1)return (1-.5f*a.cap)*sourceBRDF(a,a.k);',
         'if(bounded&&shape==1){'+inc('boundedClear')+'return (1-.5f*a.cap)*sourceBRDF(a,a.k);}')
    edit(f0,'return policyWarp(scene,a,m);','{'+inc('warp')+'return policyWarp(scene,a,m);}')
    chain='chainCover(' in (root/f1).read_text()
    if not chain:edit(f0,'if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);',
         'if(!shape){'+inc('residual')+'if(bounded)'+inc('boundedResidual')+
         'if(m.size)'+inc('hasPrefix')+'return policyResidual(scene,g,a,radius,m,bounded,light);}')
    anchor='#if SOURCE_METHOD==32\n    if(!shape'
    edit(f0,anchor,'if(shape==1)'+inc('sampleClear')+'else if(shape==2)'+inc('samplePartial')+'else '+inc('ordinary')+'\n'+anchor)
    if chain and 'skip=firstSites' in (root/f0).read_text():
        edit(f1,'thread uint &prior){','thread uint &prior,thread bool &bent){')
        edit(f1,'    device const float4 *q=p+key;','    device const float4 *q=p+key;bent=as_type<uint>(q[1].w)!=0;')
        edit(f1,'thread const DomainMask &m,thread float3 &sum){',
             'thread const DomainMask &m,thread float3 &sum,thread uint2 &bentMask){')
        edit(f0,'skip=firstSites(scene,g,a,radius,m,sum);','uint2 bentMask=0;skip=firstSites(scene,g,a,radius,m,sum,bentMask);')
        partial=replay.replace('CHECK','if((bentMask[j>>5]>>(j&31))&1u)'+inc('bentSites')+
                              'if(m.size&&sampleSupport(0,m,s)==3)'+inc('alreadyBlocked')+'CHECK')
        verifySites=partial.replace('j=0','j=2').replace('float3 rule=', 'if(!((skip[j>>5]>>(j&31))&1u))continue;float3 rule=').replace('CHECK',dark('chainSites'))
        target='skip=firstSites(scene,g,a,radius,m,sum,bentMask);'
        edit(f0,target,target+inc('chainRequests')+'if(skip.x!=3||skip.y)'+inc('savedRequests')+
                'if(all(skip==uint2(~0u)))'+inc('allSites')+verifySites)
        one=partial.replace('for(uint j=0;j<EMITTER_COUNT;j++){','{').replace('CHECK',dark('chainSites'))
        edit(f1,'if(skip.x&bit)continue;','if(skip.x&bit){'+one+'continue;}')
        for name,cond in [
            ('small','length(hi-lo)*d < .45f*r*length(lo+hi)'),
            ('depth','clearance+r<=.0004f+pad'),
            ('degenerate','!(d-r>8*pad&&c>.05f&&a.cap>1e-10f)')]:
            edit(f1,'if('+cond+')return 0;', 'if('+cond+'){'+inc(name)+'return 0;}')
        edit(f1,'    if(!key||key==prior)return 0;',inc('lookups')+'if(!key||key==prior)return 0;')
        edit(f1,'            if(hit.type!=intersection_type::none){\n#if BIT_ECONOMIC',
             '            if(hit.type!=intersection_type::none){'+inc('firstHits')+'\n#if BIT_ECONOMIC')
        edit(f1,'    prior=key;','    prior=key;'+inc('chainAttempts'))
        edit(f1,'    return mask;','    if(as_type<uint>(q[1].w))'+'{'+inc('bentTests')+'if(any(mask!=0u))'+inc('bentNonempty')+'}if(!any(mask!=0u))'+inc('emptyMask')+'return mask;')
        edit(f1,'skip|=chainCover(g,a,r,batch,hit.primitive_id,s,prior);',
             'bool bent=false;uint2 z=chainCover(g,a,r,batch,hit.primitive_id,s,prior,bent);if(bent)bentMask|=z;'+
             inc('overlapBits','popcount(z.x&skip.x&~3u)+popcount(z.y&skip.y)')+
             'if(any(((z&~skip)&uint2(~3u,~0u))!=0u))'+inc('newCoverage')+'skip|=z;')
    # Count ordinary support checks in the existing conditioned route.
    p=root/f0
    s=p.read_text()
    i=s.index('        uint answer=remap?shape:')
    s=s[:i]+s[i:].replace('bandClear(scene,a.origin,','('+inc('ordinaryQueries')[:-1]+',bandClear(scene,a.origin,').replace('a.origin,v))weight=0','a.origin,v)))weight=0').replace('a.origin,t*test-.0003f*a.N))','a.origin,t*test-.0003f*a.N)))')
    p.write_text(s)
    p=root/f1
    s=p.read_text().replace('if(b.count<0)return 0;', 'if(b.count<0){'+inc('wholeWitness')+replay.replace('CHECK',dark('wholeSites'))+'return 0;}')
    s=s.replace('if(mergeCuts(b,c,a,radius))return 0;','if(mergeCuts(b,c,a,radius)){'+inc('wholeUnion')+replay.replace('CHECK',dark('unionSites'))+'return 0;}')
    s=s.replace('    float cosine=0;', '    if(b.count||c.count)'+inc('partialWitness')+'\n    float cosine=0;')
    s=s.replace('auto hit=pick.intersect(ray(a.origin',(inc('ordinaryQueries') if chain else inc('proposalQueries'))+'auto hit=pick.intersect(ray(a.origin')
    s=s.replace('if(shadowContains(b,s)||shadowContains(c,s))continue;',
        'if(shadowContains(b,s)||shadowContains(c,s)){if(shadowContains(b,s)&&shadowContains(c,s))'+inc('overlap')+dark('witnessSites')+'continue;}')
    s=s.replace('        if(state==3)continue;','        if(state==3){'+dark('retainedSites')+'continue;}'+
        'if(state==1){'+inc('openSites')+'if(!bandClear(scene,a.origin,s))'+inc('openSitesBlocked')+'}')
    s=s.replace('        if(!state&&!bandClear(scene,a.origin,s))continue;',
        '        if(!state&&length(s)>.0006f)'+inc('residualQueries')+
        'if(!state&&!bandClear(scene,a.origin,s))continue;'+inc('visibleResidual')+'if(bounded)'+inc('visibleBounded'))
    s=s.replace('if(sampleSupport(2,m,s)==2||bandClear(scene,a.origin,s))',
        'if(sampleSupport(2,m,s)!=2)'+inc('warpQueries')+'if(sampleSupport(2,m,s)==2||bandClear(scene,a.origin,s))')
    s=s.replace('if(mass.y>0&&bandClear','if(mass.y>0)'+inc('warpQueries')+'if(mass.y>0&&bandClear')
    p.write_text(s)
    need(len(fields)<=64,'counter width')
    build(root)
    return fields

def audit(d,modes):
    frames=run.load(d/'track.json')
    poses=[0,6 if len(frames)>6 else 1]
    fs=d/'audit.json';run.put(fs,[frames[i] for i in poses])
    rows={}
    for k in modes:
        root=d/('audit'+k)
        shutil.copytree(exe(d,k).parent,root)
        fields=counts(root)
        raw=invoke(d,root,k,2,'counts'+k,fs=fs)
        events=np.array([s.split()[1:] for s in raw.splitlines() if s.startswith('events ')],int)
        need(events.shape==(2,64),'missing audit')
        for i,pose in enumerate(poses):
            row=dict(zip(fields,events[i]))
            need(row['requests']==sum(row.get(x,0) for x in ('blocked','earlyClear','earlyPartial','boundedClear','warp','residual','sampleClear','samplePartial','ordinary')),'count balance')
            for name,value in re.findall(r'(chains|bent|reversed|degenerate)=(\d+)',raw):
                row['import'+name.title()]=int(value)
            log(k,pose,{a:b for a,b in row.items() if b})
            rows[k+'-'+str(pose)]=row
    return rows

def diagnose(d,a,modes):
    if a.action=='stages':return stages(d,modes)
    if a.action=='audit':return audit(d,modes)
    if a.action=='rebind':return rebind(d,modes)
    return check(d,modes)

def fixture(d,angle):
    # Isolated correctness only. Four bent strips surround an opening.
    # Opposite windings and duplicated seam vertices stress directed sums.
    # One disconnected flap and one degenerate face share the same group.
    p=d/('ring'+str(angle));p.mkdir()
    v=[];ix=[];draws=[]
    a=np.deg2rad(angle)
    def pt(x,y=0,z=0):
        return [np.cos(a)*x-np.sin(a)*y,np.sin(a)*x+np.cos(a)*y,z]
    def quad(points,reverse=False):
        n=len(v)
        for q in points:v.append([*q,0,0,-1,0,0])
        ix.extend(n+i for i in ([0,2,1,0,2,3] if reverse else [0,1,2,0,2,3]))
    def commit():
        first=sum(q['count'] for q in draws)
        draws.append(dict(first=first,count=len(ix)-first,material=0,object=len(draws)))
    quad([pt(-.012,-.012,4),pt(-.012,.012,4),pt(.012,.012,4),pt(.012,-.012,4)]);commit()
    corners=[(-1,-1),(-1,1),(1,1),(1,-1)]
    outer=[pt(x,y,2+.04*x*y) for x,y in corners]
    inner=[pt(.038*x,.18*y,2+.025*y) for x,y in corners]
    for j in range(4):quad([outer[j-1],outer[j],inner[j],inner[j-1]],True)
    quad([pt(x*.04,y*.08-.16,1.8+.004*x*y) for x,y in corners],True)
    ix.extend([0,0,0]);commit()
    quad([pt(x,y,0) for x,y in corners],True);commit()
    quad([pt(.005*x,.005*y,0) for x,y in corners],True);commit()
    np.asarray(v,'<f').tofile(p/'vertices.bin')
    np.asarray(ix,'<u4').tofile(p/'indices.bin')
    mat=dict(base=[1]*4,roughness=1,metallic=0,cutoff=-1,emissive=[0]*3)
    run.put(p/'scene.json',dict(materials=[mat],draws=draws))
    rows=[]
    for x,z in [(0,-2),(.08,-2),(.16,-2),(.18,.4001),(.18,.3999),(.2,3.9996),(.2,1.6),(0,-2)]:
        # A small separate foreground/contact patch avoids filling the frame.
        dx=1.0 if z>3 else -1.11
        rows.append(dict(eye=[-.25/3840,.140625/2160,3.5],forward=[0,0,1],
            right=[.5,0,0],up=[0,.28125,0],tint=[1]*3,ambient=[0]*3,
            lights=[dict(position=[0,0,0],radius=.4,power=[10]*3)],
            offsets=[[0]*3,pt(x),pt(dx,0,-2 if z>3 else z),pt(0,0,z if z>3 else -2)]))
    run.put(p/'frames.json',rows)
    return p

def check(d,modes):
    from policy import c
    need('N64' in modes and 'C64' in modes,'include N64 and C64')
    changed='uint shape=a.inside?0:domainRead(g,light,a.origin,D,radius,m);'
    e=exe(d,'C64').parent
    for t in [exe(d,'N64').parent,e]:M.edit(t,'domain.metal',changed,'uint shape=0;')
    fields=counts(e)
    rows={}
    for angle in (0,45,90):
        p=fixture(d,angle)
        totals=np.zeros(64,dtype='i8')
        peak=0
        fs=run.load(p/'frames.json')
        for k in ('N64','C64'):
            out=p/k
            raw=subprocess.check_output([exe(d,k),'--scene',p/'scene.json','--frames',p/'frames.json',
                    '--count',str(len(fs)),'--out',out,*sum((['--save-frame',str(j)] for j in range(len(fs))),[]),*options(k).split()],text=True)
            if k=='C64':
                countsByPose=np.array([s.split()[1:] for s in raw.splitlines() if s.startswith('events ')],dtype='i8')
                need(countsByPose.shape==(len(fs),64),'fixture capture')
                totals=countsByPose.sum(0)
                need(int(re.search(r'bent=(\d+)',raw)[1])>0 and int(re.search(r'degenerate=(\d+)',raw)[1])>0,'geometry gates')
        for i in range(len(fs)):
            peak=max(peak,int(np.max(np.abs(f.sf.image(p/'N64'/f'{i:06d}.png')-f.sf.image(p/'C64'/f'{i:06d}.png')))))
        for k in ('N64','C64'):shutil.rmtree(p/k)
        row=dict(zip(fields,totals));row['peak']=peak
        log('fixture',angle,row)
        need(row['chainSites']>0 and row['bentTests']>0,'missing exercised branch')
        need(row['chainSitesOpen']==0 and peak==0,'fixture visibility or image disagreement')
        rows['ring'+str(angle)]=row
    return rows

def rebind(d,modes):
    from policy import c
    fs=run.load(d/'track.json')
    old=fs[0];new=fs[min(6,len(fs)-1)]
    seq=[old,dict(old,lights=[dict(l,radius=0) for l in old['lights']])]
    for field in ('lights','offsets','tint'):
        seq.append(dict(old,**{field:new[field]}))
    seq.extend([dict(old,**{field:new[field] for field in ('eye','forward','right','up')}),new,old])
    track=d/'rebind.json';run.put(track,seq)
    out={}
    need(modes[0]=='N64','begin with N64')
    for k in modes:
        q=run.invoke(exe(d,k),d/'sphere',k,len(seq),0,d/('edits'+k),range(len(seq)),frames=track,paths_only=True)
        if k==modes[0]:base=q
        deltas=[c.metric(run.rgb(base[i]),run.rgb(q[i])) for i in q]
        row=dict(peaks=' '.join(str(t[1]) for t in deltas),changed=sum(t[0] for t in deltas),
                 repeat=c.metric(run.rgb(q[0]),run.rgb(q[len(seq)-1]))[1])
        log('edits',k,row)
        out[k]=row
    return out

def contact(d):
    # Follow up the selected Kitchen discrepancy. i keeps the split
    # hardware loop with all new optical choices inactive. Distinct
    # sentinel colours identify contributing light slots. Markers can
    # change code generation, so keep the untouched control separately.
    row={}
    fs=d/'contact.json';run.put(fs,[run.load(d/'track.json')[7]])
    for name in ('plain','marker','rejoin','choice0','choice1'):
        e=exe(d,'i64').parent
        if name=='marker':
            q=d/'mark';shutil.copytree(e,q);e=q
            M.edit(e,'domain.metal','if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);',
                   'if(!shape)return light?float3(0,10000,0):float3(10000,0,0);')
        k='i64'
        if name=='rejoin':
            q=d/name;shutil.copytree(e,q);e=q
            M.edit(e,'domain.metal','if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);','')
        if name.startswith('choice'):
            # Use M (the untouched policy-4 engine) and encode the selected
            # material branch for one light. Red means ordinary unresolved,
            # green means bounded unresolved, blue means conditioned Warp,
            # magenta means bounded clear. A small result is inconclusive.
            q=d/name;shutil.copytree(d/'engine',q);e=q
            M.edit(e,'domain.metal','if(bounded&&shape==1)return (1-.5f*a.cap)*sourceBRDF(a,a.k);',
                   f'if(bounded&&shape==1)return light=={name[-1]}?float3(10000,0,10000):float3(0);')
            M.edit(e,'domain.metal','return policyWarp(scene,a,m);',
                   f'return light=={name[-1]}?float3(0,0,10000):float3(0);')
            M.edit(e,'domain.metal','if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);',
                   f'if(!shape)return light=={name[-1]}?(bounded?float3(0,10000,0):float3(10000,0,0)):float3(0);')
        result=run.invoke(e/'world',d/'sphere',k,1,0,d/('contact'+name),[0],frames=fs)
        for site,x,y in [('local',811,547),('pooled',605,9)]:
            row[name+site]=' '.join(map(str,result[0][y,x].astype(int)))
    log('pose 7',row)
    return row
