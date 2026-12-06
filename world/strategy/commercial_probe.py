"""Same-arrival closure diagnostics for the pinned private Cycles overlay."""
import sys
sys.dont_write_bytecode=True
import hostexec as h
from hostexec import c,patch,replace,np,need
from cycles_patch import here

# Keep source shared despite diagnostic order and control changes.
codes=dict(clean=306,dirty=307,reverse=308,stocktwice=309,fasttwice=310,fresh=311,flipped=312,stockagain=313,fastagain=314)
patch.flags.update(codes)
def install(base,k):
    if k not in codes:return h.install(base,k)
    patch.install(base,'fused')
    root=base/'source/kernel'
    patch.blank_film(root)
    p=root/'device/metal/context_begin.h'
    key='    constant KernelParamsMetal &launch_params_metal;'
    p.write_text(replace(p.read_text(),key,key+'\n    bool standard=false;'))
    p=root/'svm/svm.h'
    p.write_text(replace(p.read_text(),'      hx=int(object_pass_id(kg,sd->object));','      hx=standard?0:int(object_pass_id(kg,sd->object));'))
    p=root/'integrator/shade_surface.h'
    s=replace(p.read_text(),'CCL_NAMESPACE_BEGIN','CCL_NAMESPACE_BEGIN\n'+(here/'hostexec_check.metal').read_text())
    key='      surface_shader_eval<node_feature_mask>(kg, state, &sd, render_buffer, path_flag);'
    trace=(here/'commercial_probe.metal').read_text()
    if codes[k]>=311:
        trace=replace(trace,'-512-306','-512-311')
        trace=replace(trace,'ShaderData saved=sd;','')
        trace=replace(trace,'if(cmp==1)sd.flag=saved.flag;\n      else sd=saved;','integrate_surface_shader_setup(kg,state,&sd);')
        trace=replace(trace,'cmp==2||cmp==3','cmp==1||cmp==2')
        trace=replace(trace,'cmp!=2&&cmp!=4','cmp!=1&&cmp!=3')
        trace=replace(trace,'why?float(1+int(object_pass_id(kg,sd.object))):0.f','fl!=sd.flag?float((fl^sd.flag)&65535):0.f')
        trace=replace(trace,'float3(1.f,float(why)','float3(float(10+cmp),float(why)')
    p.write_text(replace(s,key,trace))
def verify(kind,row,cache):
    if kind not in codes:return h.verify(kind,row,cache)
    text=(cache/'PSO_GENERIC.metal').read_text()
    need(all(v in text for v in ('__METALRT__','hx_material(','hx_read(','int cmp=','hx_albedo(')),'instrumentation missing')
    row['specialized']=h.hashlib.sha256(text.encode()).hexdigest()

def audit(d,a,rows,save):
    for k in a.kinds:
        for level in a.levels:
            need(level!='adaptive','observer changes adaptive')
            r,z=h.checks.image(d,k,level)
            z*=int(level)
            need(np.max(abs(z-np.rint(z)))<.01 and z.min()>=0,'integral counters')
            z=np.rint(z).astype('i4')
            n,m,o=z.sum((0,1,2),dtype='i8')
            if codes[k]>=311:
                factor=10+codes[k]-311
                need(not np.any(z[...,0]%factor),'selector mismatch')
                n//=factor
            need(n>0,'empty')
            sites=np.argwhere(z[...,1]>0)
            def hist(t):
                v,w=np.unique(t,return_counts=True)
                return ' '.join(f'{i}x{j}' for i,j in zip(v[:20],w[:20]))
            result=dict(arrivals=n,sites=len(sites),mask=hist(z[...,1][z[...,1]>0]),tag=hist(z[...,2][z[...,1]>0]),
                first=' '.join(map(str,sites[0])) if len(sites) else '',specialized=r['specialized'])
            print(k,level,result,flush=True)
            rows[f'check-{k}-{level}']=result;save()

def main(d):
    c.install=install;c.render=h.render;c.adapter=h.adapter;c.profile=h.positive.profile
    h.old.verify=verify;c.audit=audit;c.audits=list(codes);c.regular=['stock'];c.extra=[]
    return c.main(d)
if __name__=='__main__':sys.exit(c.scratch.managed(main))
