"""Try a candidate filter without extending either end of a shadow interval."""
from pathlib import Path
import moment as M
here=Path(__file__).parent

def patch(e,ordinary=False,all_candidates=False):
    # Compile the limb operations only on this disposable branch.
    mark='inline bool beamCovered('
    code=(here/'survivor_exact.h').read_text()+(here/'survivor_exact.metal').read_text()
    if all_candidates:
        a=code.index('        if(inst!=q.get_candidate_instance_id()')
        b=code.index('\n    }',a)
        code=code[:a]+"""        uint i=q.get_candidate_instance_id(),j=q.get_candidate_geometry_id(),k=q.get_candidate_primitive_id();
        if(i==inst&&j==geometry&&k==primitive)continue;
        if(!sxInvalid(g,origin,w,g.starts[i]+j,k,true)){clear=false;break;}"""+code[b:]
    M.edit(e,'beams.metal',mark,code+'\n'+mark)
    if ordinary:
        # Keep the exact ordinary direction and weighting.
        mark='blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;'
        M.edit(e,'finite.metal',mark,'''auto hit=anyHit.intersect(path,scene,255);
                blocked=hit.type!=intersection_type::none&&
                    !sxReopen(scene,g,origin,seg/len,len-.0004f,hit.instance_id,hit.geometry_id,
                              hit.primitive_id,hit.distance,hit.triangle_barycentric_coord);''')
        return
    name='domain.metal'
    M.edit(e,name,'if(bandClear(scene,a.origin,s))sum+=sourceBRDF(a,w);',
                  'if(sxClear(scene,g,a.origin,s))sum+=sourceBRDF(a,w);')
    M.edit(e,name,'if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;',
                  'if(!sxClear(scene,g,a.origin,seg))continue;')
    M.edit(e,name,'if(hit.type!=intersection_type::none){\n                uint batch=',
                  '''if(hit.type!=intersection_type::none&&
               !sxReopen(scene,g,a.origin,s/len,len-.0004f,hit.instance_id,hit.geometry_id,hit.primitive_id,
                         hit.distance,hit.triangle_barycentric_coord)){
                uint batch=''')
