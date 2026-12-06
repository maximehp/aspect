"""Retarget onward origins or count actual admissions on disposable copies."""
from finite import need,subprocess,shutil,log,run

project='''
inline uint screenCell(float3 p,constant Frame &a){
    float3 r=p-a.eye.xyz;
    float z=dot(a.forward.xyz,r);
    if(!(z>NEAR_Z))return 0;
    float2 q=float2(dot(a.right.xyz,r)/dot(a.right.xyz,a.right.xyz),
                    -dot(a.up.xyz,r)/dot(a.up.xyz,a.up.xyz))/z;
    if(!all(abs(q)<1))return 0;
    uint2 tile=uint2((q+1)*float2(120,67.5f));
    if(any(tile>=uint2(240,135)))return 0;
    return 1+tile.x+240*tile.y;
}
'''
count='''
    uint bucket=g.reader;
    if(bucket){
        float3 r=g.eye-a.origin;
        float len=length(r);
        if(!g.screen)bucket=3;
        else if(len>.0006f){
            intersector<triangle_data,instancing> eyeTest;
            eyeTest.assume_geometry_type(geometry_type::triangle);
            eyeTest.force_opacity(forced_opacity::opaque);
            eyeTest.accept_any_intersection(true);
            if(eyeTest.intersect(ray(a.origin,r/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)bucket=4;
        }
    }
    atomic_fetch_add_explicit(g.counts+6*bucket+shape,1,memory_order_relaxed);
'''
def variant(e,b,retarget,counts):
    shutil.copytree(e.parent,b)
    def edit(file,key,replace):
        p=b/file;s=p.read_text()
        need(s.count(key)==1,'reader audit changed '+key)
        p.write_text(s.replace(key,replace))
    key='inline void surfaceSample('
    edit('world.metal',key,project+key)
    for j,(key,hit) in enumerate([('sum.rgb+=t.em+pointResponse','t'),('return s.em+s.rho*','s')],1):
        code=f'uint targetCell=screenCell({hit}.p,a);'
        if retarget:code+='beams.domainId=targetCell;'
        if counts:code+=f'beams.reader={j};beams.screen=targetCell;'
        edit('world.metal',key,code+key)
    if retarget:
        key='if(any(abs(o-X)>B))'
        edit('domain_tile.metal',key,'if(b[base+2*i].w==0||!all(abs(o-X)<=B))')
    if counts:
        edit('beams.metal','uint domainId;','uint domainId,reader,screen;float3 eye;device atomic_uint *counts;')
        edit('world.metal','fragment float4 shade(GradIn h [[stage_in]],','fragment float4 shade(GradIn h [[stage_in]], device atomic_uint *counts [[buffer(20)]],')
        edit('world.metal','beams.domainId=1+', 'beams.counts=counts;beams.eye=a.eye.xyz;beams.reader=0;beams.domainId=1+')
        edit('domain.metal','// Instrumentation hook.',count)
        edit('domain.metal','float3 w=normalize(moment);','atomic_fetch_add_explicit(g.counts+6*bucket+3+shape,1,memory_order_relaxed);float3 w=normalize(moment);')
        edit('world.mm','    bool needsDepth() const','    id<MTLBuffer> counts;\n    bool needsDepth() const')
        edit('world.mm','            [enc setFragmentBuffer:beams.atlas','            [enc setFragmentBuffer:counts offset:0 atIndex:20];\n            [enc setFragmentBuffer:beams.atlas')
        edit('world.mm','        auto cb=engine.encode(','        if(!engine.counts)engine.counts=[engine.dev newBufferWithLength:120 options:MTLResourceStorageModeShared]; memset(engine.counts.contents,0,120);\n        auto cb=engine.encode(')
        edit('world.mm','        engine.beams.collect();','''        engine.beams.collect();
            printf("readers");for(int k=0;k<30;k++)printf(" %u",((uint32_t*)engine.counts.contents)[k]);puts("");''')
    subprocess.run(['sh',b/'build.sh'],check=True)
    return b/'world'

def audit(e,d,options):
    for r in (False,True):
        version=variant(e,d/f'readers{int(r)}',r,True)
        for i in [0,6]:
            q=subprocess.check_output([version,'--scene',d/'sphere/scene.json','--out',d/f'check{int(r)}-{i}','--start',str(i),'--count','1',*options.split()],text=True)
            for row in q.splitlines():
                if row.startswith('readers '):log(r,i,row)
