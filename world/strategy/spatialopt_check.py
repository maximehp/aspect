"""Material and support audit. The challenge queries do not enter the paid counter."""
import re,shutil
import spatialopt as s,survivor_audit as prior
from spatialopt import M,need,log
def instrument(e,spatial,cross=False,fine=False):
    fields=prior.instrument(e,False)
    def inc(name,v='1u'):
        if name not in fields:fields.append(name)
        return f'atomic_fetch_add_explicit(a.count+{fields.index(name)},{v},memory_order_relaxed);'
    def edit(x,y):M.edit(e,'domain.metal',x,y)
    mark='    uint last=0,lead=0,strength=0;'
    edit(mark,inc('unresolved')+inc('left','liveCount(live)')+'if(!liveCount(live)){'+inc('finished')+'}'+mark)
    if not spatial and '// SP_FULL' in (e/'domain.metal').read_text():edit('// SP_FULL',inc('whole','EMITTER_COUNT'))
    if spatial:
        edit('// SP_ENTER',inc('attempt'))
        edit('    if(c.state.x!=1)return;', '    if(c.state.x!=1){'+inc('reject')+
             'if(c.state.w==SP_MAX){'+inc('capacity')+'}return;}')
        edit('// SP_ACCEPT',inc('admit')+inc('faces','c.state.w')+
             'if(c.state.z){'+inc('guarded')+'if(ok){'+inc('passed')+'}'+
             'if(c.state.z>c.state.y){'+inc('fused')+'}}')
        edit('// SP_PROBE',inc('fit'))
        edit('// SP_FITTED',inc('fitPass')+inc('fold','uint(m.x)'))
        parent='spParent(' in (e/'domain_tile.metal').read_text()
        loop='    for(uint k=0;k<SW;k++){\n        uint u=k%SP_N;\n        uint clear=' if parent else '    for(uint k=0;k<SP_N;k++){\n        uint clear='
        edit(loop, '''    bool probe=(sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^sourceHash(as_type<uint>(a.origin.z)))&255u)==0;
    uint nLit=0,nKnown=0;
'''+loop)
        import spatialopt_seams
        meta=''
        if spatialopt_seams.install(e,M):
            meta=inc('bent','popcount(c.bent[k])')+inc('seam','popcount(c.seam[k])')
        edit('// SP_CHECK',meta+inc('clear','popcount(clear)')+inc('dark','popcount(dark)')+
             inc('newGuard','popcount(clear&~c.clear[k])')+inc('joined','popcount(c.hinge[k])')+'''
        for(uint flags=probe?~0u:(clear|dark);flags;flags&=flags-1){
            uint j=k*32+ctz(flags);
            float3 r0=emitterRule[j],w;
            float3 seg=sourceSegment(a,r0.x,sqrt(r0.x)*(r0.y*a.X+r0.z*a.Y),w);
            bool lit=challenge(scene,a.origin,seg),use=(clear>>(j&31))&1u;
            if(lit){nLit++;nKnown+=uint(use);}
            #if SP_RING
            if(probe&&(use||((dark>>(j&31))&1u))){
                float3 cell=spRing(j);
                for(uint z=0;z<5;z++){
                    float x=z<4?((z&1u)?cell.x:cell.y):mix(cell.x,cell.y,.37f);
                    float angle=atan2(r0.z,r0.y)+cell.z*(z<4?((z&2u)?1.f:-1.f):.23f);
                    float3 vec,w1;
                    vec=sourceSegment(a,x,sqrt(x)*(cos(angle)*a.X+sin(angle)*a.Y),w1);
                    '''+inc('offCentre')+'''
                    if(challenge(scene,a.origin,vec)!=use){'''+inc('offConflict')+'''}
                }
            }
            #endif
            if(!lit&&use){'''+inc('falseClear')+'''}
            if(lit&&((dark>>(j&31))&1u)){'''+inc('falseDark')+'''}
        }''')
        if 'uint fittedSet=' in (e/'domain.metal').read_text():
            edit('        uint fittedSet=clear;',inc('overlap','popcount(c.overlap[k%SP_N])')+'        uint fittedSet=clear;')
            if '// SP_FULL' in (e/'domain.metal').read_text():edit('// SP_FULL',inc('whole','EMITTER_COUNT'))
        if parent:
            path=e/'domain.metal';z=path.read_text()
            for name in ('clear','hinge','bent','seam'):z=z.replace('c.'+name+'[k]','c.'+name+'[u]')
            z=z.replace('float3 cell=spRing(j);','float3 cell=spRing(j%64);r0=spParent(j%64);')
            path.write_text(z)
        mark='    }\n}\n\ninline float3 surviving('
        edit(mark,'    }\n    if(probe){'+inc('sampled')+
             'if(nLit&&nLit<EMITTER_COUNT){'+inc('mixed')+inc('mixedLit','nLit')+
             inc('mixedKnown','nKnown')+'}if(nLit&&nLit<=4){'+inc('narrow')+inc('narrowLit','nLit')+
             inc('narrowKnown','nKnown')+'}}\n}\n\ninline float3 surviving(')
    if spatial:
        import spatialopt_probe
        spatialopt_probe.add(e,inc)
        if fine:spatialopt_probe.fine(e,inc)
        if cross:
            import spatialopt_cross
            spatialopt_cross.lower(e,M,inc)
    need(len(fields)<=64,'counter capacity')
    s.v.pa.build(e)
    return fields
def measure(d,keys,a):
    rows={}
    for k in keys:
        e=d/('count'+k);shutil.copytree(s.exe(d,k).parent,e)
        fields=instrument(e,s.own(k) and k[0] not in 'hxAVJ',a.cross and k[0] in 'CDEFIK',a.fine and k[0] in 'qEvIK')
        raw=s.v.a.invoke(d,e,k,a.audit_frames,'q'+k)
        events=re.findall(r'^events ([0-9 ]+)$',raw,re.M)
        need(len(events)==a.audit_frames,'missing states')
        for i,event in enumerate(events):
            row=dict(zip(fields,map(int,event.split())))
            rows[k+'-'+str(i)]=row
            log('audit',k,i,row)
        s.v.write(a,'audit',rows)
    return rows
