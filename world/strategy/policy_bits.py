"""Build a private 64-site chain consumer in disposable World source."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import moment as M
here=Path(__file__).parent
cases=dict(auto=0,visibility=1,plane=2,fixed=3,setup=4,prefix=5,free=6,raw=7,flatfixed=8,rawfixed=9)

def patch(e,k):
    M.need(e.resolve()!=(M.run.WORLD/'engine').resolve(),'disposable source only')
    M.need(k in cases,'unknown chain route')
    def change(f,a,b):M.edit(e,f,a,b)
    host='world.mm'
    condition='if((policyTile()||policy==3||policy==6)&&emitterCount>=32){'
    change(host,condition,'''check(policy==4&&emitterCount==64,@"chain experiment needs 64 and policy 4");
            if(policy==4){''')
    change(host,'beams.domain.cores=valid;','''beams.domain.chains=valid;
                NSString *src=read(@"policy.metal");
                beams.domain.chainMode=[src hasPrefix:@"// raw"]?0:[src hasPrefix:@"// plane"]?1:[src hasPrefix:@"// free"]?2:3;
                beams.domain.cores=valid;''')
    h='domain.h'
    change(h,'    bool cores=false;',(here/'policy_bits.h').read_text()+'    bool cores=false;')
    change(h,'            original+=faces.size();if(merge)weld(faces,p);patches+=faces.size();','''            if(chains){chainBuild(data,faces,p);cores=false;}
            original+=faces.size();if(merge)weld(faces,p);patches+=faces.size();
            if(chains)cores=true;''')
    change(h,'if(cores)links[f.head]=object|addr;','if(cores&&!chains)links[f.head]=object|addr;')
    change(h,'            std::vector<unsigned>().swap(links);','            if(chains)diskBuild(data);\n            std::vector<unsigned>().swap(links);')
    pm='policy.metal'
    change(pm,'#define REDUCE_MATERIAL (OPTICAL_POLICY==1 || OPTICAL_POLICY==2 || OPTICAL_POLICY==4 || OPTICAL_POLICY==6)',
           f'#define REDUCE_MATERIAL {int(k=="auto")}\n#define BIT_ECONOMIC {int(k not in ("fixed","flatfixed","rawfixed"))}\n'+(here/'policy_bits.metal').read_text())
    p=e/pm
    layout={'flatfixed':'plane','rawfixed':'raw'}.get(k,k)
    p.write_text('// '+layout+'\n'+p.read_text())
    # Keep partial support only as one-sided exclusion. The ordinary
    # estimator owns the inner loop, with directions omitted by bit.
    domain='domain.metal'
    change(domain,'        if(!shape)return policyResidual(scene,g,a,radius,m,bounded,light);','// unchanged ordinary loop')
    mark='''    float3 sum=0;
    #pragma clang loop unroll(disable)
    for(uint j=0;j<EMITTER_COUNT;j++){'''
    before='''    uint2 skip=0;
    if(g.primaryClear&&!shape&&!a.inside){
        skip=firstSites(scene,g,a,radius,m,sum);
        if(all(skip==uint2(~0u)))return sum/float(EMITTER_COUNT);
    }'''
    if k=='setup':before=''
    change(domain,mark,'    float3 sum=0;\n'+before+'\n'+mark[len('    float3 sum=0;\n'):]+
           ('' if k=='setup' else '\n        if((skip[j>>5]>>(j&31))&1u)continue;'))
    if k=='prefix':
        p=e/'domain_tile.metal'
        p.write_text(p.read_text().replace('&& OPTICAL_POLICY!=4',''))
    M.cached_build(['sh',e/'build.sh'],check=True)
