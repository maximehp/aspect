"""Perturbing serialized GPU stage diagnostic, separate from paid clocks."""
import re,shutil
from spatialopt import M,exe,run,v,need
from progress import np
def split(e,spatial):
    key='            beams.domain.buildCells(cb,a,z,beams.atlas);'
    post=''
    if spatial:
        M.edit(e,'domain.h','''        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
        [e setComputePipelineState:spatial];''','''        [e endEncoding];
    }
    void compileBands(id<MTLCommandBuffer> cb,const Frame &a,id<MTLBuffer> atlas){
        if(!a.lightCount)return;
        auto e=[cb computeCommandEncoder];
        [e setBytes:&a length:sizeof(a) atIndex:0];
        [e setBuffer:atlas offset:0 atIndex:1];
        [e setComputePipelineState:spatial];''')
        post='''
            beams.domain.compileBands(cb,a,beams.atlas);
            boundary(cb,2,begin);printf("bands_ms=%.7f\\n",stageGPU[2]);'''
    M.edit(e,'world.mm',key,'''            boundary(cb,2,begin);printf("camera_ms=%.7f\\n",stageGPU[2]);
'''+key+'''
            boundary(cb,2,begin);printf("gather_ms=%.7f\\n",stageGPU[2]);'''+post)
    v.pa.build(e)
def measure(d,keys,a):
    rows={};n=min(4,len(run.load(d/'track.json')))
    for k in keys:
        e=d/('profile'+k);shutil.copytree(exe(d,k).parent,e)
        spatial='spatialBands' in (e/'domain_tile.metal').read_text()
        split(e,spatial)
        tag='phase'+k;raw=v.a.invoke(d,e,k,n,tag,'--stages')
        frames=run.read(d/tag/'frames.csv')
        def phase(name):
            vals=re.findall('(?:^| )'+name+r'=([\d.]+)',raw,re.M)
            need(len(vals)==n,name)
            return np.array(vals,float)
        def col(name):return np.array([float(z[name]) for z in frames])
        t=dict(prepare=col('map_gpu_ms')+col('return_gpu_ms'),camera=phase('camera_ms'),
               gather=phase('gather_ms'),coverage=phase('coverage_gpu_ms'),last=col('gpu_ms'),
               update=(col('updated_us')-col('begin_us'))/1000)
        if spatial:t.update(bands=phase('bands_ms'))
        if k.startswith('Z'):t.update(pack=phase('pack_gpu_ms'))
        for label,x in [('cold',slice(0,1)),('moving',slice(1,n))]:
            rows[k+'-'+label]={j:round(val[x].mean(),6) for j,val in t.items()}
        v.write(a,'stages',rows)
    return rows
