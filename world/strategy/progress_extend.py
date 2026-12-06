"""Additional execution organizations of the same learned contact path."""
from pathlib import Path
import moment as M
here=Path(__file__).parent

def patch(e,name):
    edit=lambda f,x,y:M.edit(e,f,x,y)
    def before(f,x,y):edit(f,x,y+'\n'+x)
    def after(f,x,y):edit(f,x,x+'\n'+y)
    d='domain.metal';t='domain_tile.metal';h='domain.h'
    if name in ('immediate','joint','integral','conditional','head','local','response'):
        # Share the old bank generation verbatim. No extra geometry pass.
        bank=(here/'policy_bits.h').read_text().split('    data[0].y=word(unsigned(data.size()));')[1]
        before(h,'    void compile(', '    void bankBuild(std::vector<float4>&data){\n    data[0].y=word(unsigned(data.size()));'+bank)
        before(h,'        if(occupied&&!primaryOnly)charts(nodes,data,b,xyz,ix);','        bankBuild(data);')
        source=(here/'policy_bits.metal').read_text().split('// If all directed boundary')[0]
        before(d,'inline float3 domainResponse(',source+(here/'progress_fixed.metal').read_text())
        after(d,'    uint lead=0,strength=0;','    uint2 skip=0;uint last=0;')
        after(d,'    for(uint j=0;j<EMITTER_COUNT;j++){\n        float3 rule=emitterRule[j];','        if((skip[j>>5]>>(j&31))&1u)continue;')
        before(d,'                    voteContact(id,lead,strength);','''                    if(j<2&&g.primaryClear&&!a.inside)skip|=contactBits(g,a,radius,id,last);''')
        if name in ('integral','conditional'):
            # Reuse the first actual blocker instead of voting every hit.
            edit(d,'    if(!strength)lead=id;\n    strength=lead==id?strength+1:strength-1;','    if(!lead){lead=id;strength=1;}')
    if name=='joint':
        import progress_joint
        progress_joint.patch(e)
    if name in ('integral','conditional'):
        before(d,'inline float3 domainResponse(',(here/'progress_integral.metal').read_text())
        before(d,'    uint lead=0,strength=0;\n    uint2 skip=0;', '''    if(g.primaryClear&&!shape&&smooth&&m.size==1&&m.truth==0xaaaa)
        return learnedIntegral(scene,g,a,light,m.edge[0]);''')

    if name in ('late','head','local','response'):
        import progress_late
        progress_late.patch(e,name)

    if name=='conditional':
        edit(d,'return sum/count+gain*(predicted-model/count);','return sum/count;')
