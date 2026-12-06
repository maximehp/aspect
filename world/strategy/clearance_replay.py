"""Replay one fixed Kitchen segment directly after a fresh World AS build."""
from clearance_run import *
def main(d):
    parser=argparse.ArgumentParser()
    parser.add_argument('--src',type=Path,default=run.WORLD/'engine')
    args=parser.parse_args()
    M.setup(d,'second',['N64'],args.src)
    e=d/'engine'
    with (e/'world.metal').open('a') as f:f.write(r'''
kernel void repeatClear(instance_acceleration_structure scene [[buffer(0)]],
                        device float4 *report [[buffer(1)]],uint j [[thread_position_in_grid]]){
    float3 a=float3(.492846847f,.824069023f,-.713249981f);
    float3 v=float3(1.21508658f,.818794429f,.824239314f);
    float L=length(v);
    float3 w=v/L;
    if(j>=2)w=normalize(v);
    intersector<triangle_data,instancing> z;
    z.assume_geometry_type(geometry_type::triangle);
    z.force_opacity(forced_opacity::opaque);
    z.accept_any_intersection(bool(j&1));
    auto hit=z.intersect(ray(a,w,.0002f,L-.0004f),scene,255);
    report[3*j]=float4(w,L-.0004f);
    bool ok=hit.type!=intersection_type::none;
    report[3*j+1]=ok?float4(hit.distance,hit.triangle_barycentric_coord,1):float4(0);
    report[3*j+2]=ok?float4(float(hit.instance_id),float(hit.geometry_id),float(hit.primitive_id),0):float4(0);
}
''')
    def t(a,b):M.edit(e,'world.mm',a,b)
    t('    Texture owners;', '    Texture owners; id<MTLBuffer> witness; Visibility alone; std::vector<Batch> selected;')
    mark='        if(occlude)rays.init(dev,queue,vertices,indices,placements,batches,turnLeaves,mixedOpacity);'
    t(mark,mark+'''
        selected={batches[placements.at(0).at(44)]};
        check(selected[0].count>=126,@"witness geometry index");
        selected[0].first+=3*41;selected[0].count=3;
        alone.init(dev,queue,vertices,indices,{{0}},selected,false);''')
    mark='        if(occlude)rays.build(cb,batches);'
    t(mark,mark+'''
        selected[0].d=batches[hits.order.at(44)].d;
        alone.build(cb,selected);
        witness=[dev newBufferWithLength:384 options:MTLResourceStorageModeShared];
        for(int pass=0;pass<2;pass++){
        auto &target=pass?alone:rays;
        auto diagnostic=[cb computeCommandEncoder];
        [diagnostic setComputePipelineState:compute(@"repeatClear")];
        [diagnostic setAccelerationStructure:target.top atBufferIndex:0];
        [diagnostic setBuffer:witness offset:192*pass atIndex:1];
        for(id<MTLAccelerationStructure> tree in target.groups)[diagnostic useResource:tree usage:MTLResourceUsageRead];
        [diagnostic dispatchThreads:MTLSizeMake(4,1,1) threadsPerThreadgroup:MTLSizeMake(4,1,1)];
        [diagnostic endEncoding];}''')
    mark='        engine.beams.collect();'
    t(mark,mark+r'''
        auto *outWitness=(float*)engine.witness.contents;
        auto *inst=(MTLAccelerationStructureInstanceDescriptor*)engine.rays.instances.contents;
        for(unsigned j=0;j<8;j++){
            auto *v=outWitness+12*j;
            printf("replay %u dynamic %zu",j,engine.rays.dynamic.size());
            for(unsigned k=0;k<12;k++)printf(" %.9g",v[k]);
            if(v[7]){
                unsigned instance=v[8],geo=v[9],tri=v[10];
                unsigned start=((uint32_t*)engine.hits.starts.contents)[instance];
                unsigned batch=engine.hits.order.at(j<4?start+geo:44);
                if(j>=4)tri+=41;
                printf(" batch %u tree %u matrix",batch,inst[instance].accelerationStructureIndex);
                auto *m=(float*)&inst[instance].transformationMatrix;
                for(unsigned k=0;k<12;k++)printf(" %.9g",m[k]);
                auto *ix=(uint32_t*)engine.indices.contents+engine.batches[batch].first+3*tri;
                auto *vertices=(float*)engine.vertices.contents;
                for(unsigned k=0;k<3;k++)printf(" v%u %.9g %.9g %.9g",ix[k],vertices[8*ix[k]],vertices[8*ix[k]+1],vertices[8*ix[k]+2]);
            }
            printf("\n");
        }''')
    M.cached_build(['sh',e/'build.sh'],check=True)
    run.put(d/'pair.json',[run.load(d/'track.json')[i] for i in (0,6)])
    run.MODES['o']=flags(64,'o')
    raw=invoke(d,e,'o',d/'out')
    for line in raw.splitlines():
        if line.startswith('replay '):print(line)
if __name__=='__main__':sys.exit(scratch.managed(main))
