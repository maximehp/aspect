"""Count work on a separate binary. Challenge paid and unpaid signs independently."""
import os,re,shutil,subprocess
from types import SimpleNamespace
from PIL import Image
import domain_counts as dc,progress_guard as guard,visibility_transfer as vt
import survivor as s
from survivor import M,np,run,need,log

def instrument(e):
    fields=['rays']
    def inc(f,n='1u'):
        if f not in fields:fields.append(f)
        return f'atomic_fetch_add_explicit(a.count+{fields.index(f)},{n},memory_order_relaxed);'
    d='domain.metal'
    with (e/d).open('a') as f:f.write('\n// diagnostic hook if(pick.intersect(\n')
    old=dc.subprocess;dc.subprocess=SimpleNamespace(run=lambda *a,**kw:None)
    try:dc.instrument(e)
    finally:dc.subprocess=old
    M.edit(e,'beams.metal','struct BeamReader {','struct BeamReader { device atomic_uint *probe;')
    M.edit(e,'beams.metal','BeamReader g={nullptr,atlas,','BeamReader g={nullptr,nullptr,atlas,')
    M.edit(e,'world.metal','BeamReader beams={counts+uint(h.clip.x)+3840*uint(h.clip.y),atlas,',
           'BeamReader beams={counts+64*65536,counts+64u*(uint(h.clip.x)%256u+256u*(uint(h.clip.y)%256u)),atlas,')
    M.edit(e,'world.mm','''        printf("actual_queries=%llu\\n",total);''','''        auto *seen=qc+64*65536;
        check(seen[0]<=60000,@"positive replay overflow");
        FILE *f=fopen(join(out,[NSString stringWithFormat:@"proof%d",index]).fileSystemRepresentation,"wb");
        check(f&&fwrite(seen+4,64,seen[0],f)==seen[0]&&!fclose(f),@"proof write");
        printf("events");
        for(int i=0;i<64;i++){
            unsigned long long n=0;
            for(int j=0;j<65536;j++)n+=qc[64*j+i];
            printf(" %llu",n);
        }
        printf("\\n");''')
    def before(file,x,y):M.edit(e,file,x,y+x)
    before('source.metal','    float3 H=normalize(a.V+w);',inc('brdf'))
    streamed='float4 mass=0,other=0;' in (e/d).read_text()
    if streamed:
        before(d,'        float3 sum=(linearTerms(p,basis[0])',inc('whole')+inc('represented','EMITTER_COUNT')+inc('corrections','CORRECT'))
        before(d,'    if(n>16&&p.valid)',inc('pages')+inc('positive','n'))
        before(d,'        bool sub=n>32;',inc('basis')+inc('represented','n'))
        before(d,'        LiveSet b=open;', 'if(sub){'+inc('complement')+'}')
        before(d,'                result+=(sourceBRDF(',inc('corrections'))
    else:
        before(d,'    if(!n)return 0;',inc('priced')+inc('positive','n')+'if(!n){'+inc('empty')+'}')
        before(d,'    bool subtract=',inc('basis')+inc('represented','n'))
        before(d,'    float4 mass=', 'if(subtract){'+inc('complement')+'}if(n==EMITTER_COUNT){'+inc('whole')+'}')
        M.edit(e,d,'diff+=sourceBRDF(a,direction(a,v))-lobe(p,v);',
               'float3 term=sourceBRDF(a,direction(a,v))-lobe(p,v);diff+=term;'+inc('corrections')+
               'if(any(term>0)){'+inc('plus')+'}if(any(term<0)){'+inc('minus')+'}')
        before(d,'    return sum/float(EMITTER_COUNT);\n#endif\n}', 'if(any(sum<0)){'+inc('negative')+'}')
    before(d,'    if(shape==3)return 0;',inc('requests')+'if(shape==3){'+inc('darkShape')+'}')
    before(d,'            u=coneSet(',inc('walk'))
    before(d,'        if(++visited>SEARCH_LIMIT)',inc('visits'))
    before(d,'            PositiveSupport v=faceSet(',inc('faces'))
    before(d,'    uint tried=0,', 'LiveSet paid={};'+inc('knownOpen','liveCount(open)')+inc('knownDark','liveCount(u.dark)'))
    before(d,'auto hit=pick.intersect(', 'paid.w[k]|=1u<<bit;')
    before(d,'                        if(score>strength)',inc('probed')+inc('retired','score-1'))
    src=(e/d).read_text()
    grouped='#define RATE ' in src
    need(streamed or '#define TOTAL ' not in src,'only tensor pages have a wide audit')
    if 'uint anchor=cell.reserved.z;' in src:
        before(d,'    uint anchor=cell.reserved.z;',inc('hotTile')+'if(cell.reserved.z){'+inc('anchor')+'}')
    hook='    return price(a,bank,open,'
    proof='''
    for(uint j=0;j<EMITTER_COUNT;j++){
        uint bit=1u<<(j&31);
        bool clear=open.w[j>>5]&bit,actual=paid.w[j>>5]&bit;
        uint hash=sourceHash(sourceHash(g.positiveKey)+j+light*0x9e3779b9u);
        if(EMITTER_COUNT>256&&(hash&7u))continue;
        float3 t=emitterRule[j],w;
        float3 v=sourceSegment(a,t.x,sqrt(t.x)*(t.y*a.X+t.z*a.Y),w);
        if(dot(a.N,w)<=0||dot(a.plane,a.V)*dot(a.plane,w)<0)continue;
        float len=length(v);if(len<=.0006f)continue;
        intersector<triangle_data,instancing> challenge;
        challenge.assume_geometry_type(geometry_type::triangle);
        challenge.force_opacity(forced_opacity::opaque);
        challenge.accept_any_intersection(true);
        bool found=challenge.intersect(ray(a.origin,v/len,.0002f,len-.0004f),scene,255).type==intersection_type::none;
        if(actual){'''+inc('paidChecked')+'''}else if(clear){'''+inc('clearChecked')+'''}else{'''+inc('darkChecked')+'''}
        if(found!=clear||(hash>>19)==0u&&((hash>>3)&255u)==0u){
            uint i=atomic_fetch_add_explicit(g.probe,1u,memory_order_relaxed);
            if(i<60000){
                device float4 *z=reinterpret_cast<device float4*>(g.probe+4)+4*i;
                z[0]=float4(a.origin,uint(clear)+2*uint(found)+4*uint(actual));
                z[1]=float4(v/len,len-.0004f);z[2]=float4(v,len);
                z[3]=float4(g.positiveKey%3840,g.positiveKey/3840,light,j);
            }
        }
    }
'''
    # Count all disagreements even if a faulty mode would exhaust witness
    # storage. Keep the first 256 for independent reconstruction and a
    # separate hashed sample of all signs. No disagreement is excused.
    proof=proof.replace('if(found!=clear||','''bool mismatch=found!=clear;
        uint conflict=0;
        if(mismatch){
            conflict=atomic_fetch_add_explicit(g.probe+1,1u,memory_order_relaxed);
            if(actual){'''+inc('paidConflict')+'''}
            else if(clear){'''+inc('clearConflict')+'''}
            else{'''+inc('darkConflict')+'''}
        }
        if((mismatch&&conflict<256u)||''')
    if streamed:
        proof=proof.replace('for(uint j=0;j<EMITTER_COUNT;j++){','{uint bitId=sourceHash(g.positiveKey+light*0x9e3779b9u+offset*17u)&63u;for(uint once=0;once<1;once++){uint j=offset+bitId;').replace('w[j>>5]','w[bitId>>5]').replace('if(EMITTER_COUNT>256&&(hash&7u))continue;','').replace('(hash>>19)==0u&&((hash>>3)&255u)==0u','(sourceHash(hash+17u)>>18)==0u')+'}'
        before(d,'    uint n=liveCount(open),page=',proof)
        whole=proof.replace('uint bitId=', 'uint offset=0;uint bitId=').replace('&63u;for(uint once','&(EMITTER_COUNT-1);for(uint once').replace('bool clear=open.w[bitId>>5]&bit,actual=paid.w[bitId>>5]&bit;','bool clear=true,actual=false;')
        before(d,'        float3 sum=(linearTerms(p,basis[0])',whole)
        before(d,'    if(shape==3)return 0;', 'if(shape==3){'+whole.replace('bool clear=true,actual=false;','bool clear=false,actual=false;')+'}')
    elif grouped:
        # Observe the actual branch at each draw. Reconstructing accepted
        # signs from a second per-word log failed count conservation.
        body=proof[proof.index('        uint hash='):proof.rindex('    }')].replace('continue;','return;')
        helper="""inline void checkChoice(instance_acceleration_structure scene,ARC_READER g,SourceCap a,
                       uint light,uint j,bool clear,bool actual){
""" +body+'}\n'
        before(d,'inline float3 domainResponse(',helper)
        before(d,'    uint tried=0,',inc('unresolved','liveCount(fixed)')+"""
    for(uint block=0;block<SW;block++){
        for(uint bits=open.w[block];bits;bits&=bits-1)
            checkChoice(scene,g,a,light,nearby[block*32+ctz(bits)],true,false);
        for(uint bits=u.dark.w[block];bits;bits&=bits-1)
            checkChoice(scene,g,a,light,nearby[block*32+ctz(bits)],false,false);
    }
""")
        M.edit(e,d,'if(!(possible&(1u<<bit)))continue;',inc('draws')+'if(!(possible&(1u<<bit))){'+
               inc('drawsRetired')+'checkChoice(scene,g,a,light,nearby[j],false,false);continue;}')
        M.edit(e,d,'if(answer==3)continue;', 'if(answer==3){checkChoice(scene,g,a,light,nearby[j],false,false);continue;}')
        before(d,'                    if(tried++<HINTS', 'checkChoice(scene,g,a,light,nearby[j],false,true);')
        before(d,'            if(!model){partial+=',inc('lightDraw')+inc('lightWeight','size')+
               'checkChoice(scene,g,a,light,nearby[j],true,!answer&&l>.0006f);')
    else:
        before(d,hook,proof)
        if os.getenv('PAYABLE_CHECK_DARK')=='1':
            dark=proof.replace('bool clear=open.w[j>>5]&bit,actual=paid.w[j>>5]&bit;', 'bool clear=false,actual=false;')
            need(dark!=proof,'early dark diagnostic')
            before(d,'    if(shape==3)return 0;', 'if(shape==3){'+inc('extraDarkCalls')+dark+'}')
    need(len(fields)<64,'counter range')
    s.pa.build(e)
    return fields

def check(d,tag,i):
    z=np.fromfile(d/tag/f'proof{i}','<f4').reshape(-1,4,4).astype(float)
    if not len(z):return {}
    if not (d/'ray').exists():guard.build_cpu(d)
    vt.triangles(d,run.load(d/'sphere/scene.json'),run.load(d/'track.json')[i])
    o=z[:,0,:3];v=z[:,2,:3];l=np.linalg.norm(v,axis=1)
    rays=np.vstack([guard.rays(o,z[:,1,:3],z[:,1,3]),guard.rays(o,v/l[:,None],l-.0004)])
    rays.astype('<f8').tofile(d/'rays')
    subprocess.run([d/'ray'],cwd=d,check=True)
    hit=np.fromfile(d/'hits','<f8').reshape(2,-1,2)[:,:,0]
    flags=z[:,0,3].astype(int);paid=(flags&4)>0
    shown=(flags&1)>0;other=(flags&2)>0
    q={}
    for name,p in [('paid',paid),('clear',~paid&shown),('dark',~paid&~shown)]:
        q[name+'Replay']=int(p.sum())
        for key,bad in [('Hardware',shown!=other),('Double',shown!=(hit[0]<0)),('Normalized',shown!=(hit[1]<0))]:
            q[name+key]=int((p&bad).sum())
    ix=np.flatnonzero((shown!=other)|np.any((hit<0)!=shown,0))
    q['sites']=' | '.join(' '.join(map(str,np.r_[z[j,3],flags[j],hit[:,j]].astype(int))) for j in ix[:6])
    return q

def measure(d,keys,args,rows):
    for k in keys:
        src=s.exe(d,k).parent;e=d/('qa'+k);shutil.copytree(src,e)
        fields=instrument(e);tag='audit'+k
        n=min(args.audit_frames,len(run.load(d/'track.json')))
        grouped='lightDraw' in fields
        deliver=grouped or os.getenv('PAYABLE_CHECK_DARK')=='1'
        raw=s.a.invoke(d,e,k,n,tag,'--capture' if deliver else '')
        if deliver:
            normal=run.invoke(src/'world',d/'sphere',k,n,0,d/('normal'+k),range(n),frames=d/'track.json')
        events=re.findall(r'^events ([0-9 ]+)$',raw,re.M)
        need(len(events)==n,'missing states')
        for i,v in enumerate(events):
            row=dict(zip(fields,map(int,v.split())))
            row.update(scene=args.scene,build=s.comparison.fingerprint(run.files(src)),**check(d,tag,i))
            if grouped:
                total=(row['requests']-row['darkShape'])*int(k[1:])
                row['setError']=row['knownOpen']+row['knownDark']+row['unresolved']-total
            if deliver:
                with Image.open(d/tag/f'{i:06d}.png') as im:
                    err=np.asarray(im.convert('RGB'),dtype=int)-normal[i]
                row['changed']=int(np.any(err,axis=2).sum())
                row['peak']=int(abs(err).max())
            rows[k+'-'+str(i)]=row;log('audit',k,i,row)
        s.write(args,'audit',rows)
    return rows
