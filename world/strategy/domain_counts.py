"""Count actual finite shadow queries in a disposable, untimed World build."""
from finite import need,subprocess,shutil,re,log

def instrument(d):
    def replace(name,a,b):
        p=d/name
        s=p.read_text()
        need(a in s,'count anchor '+a)
        p.write_text(s.replace(a,b))
    replace('world.mm','    Texture owners;', '    Texture owners; id<MTLBuffer> queryCounts;')
    mark='            owners=texture(MTLPixelFormatR32Uint,W,H);'
    replace('world.mm',mark,'''            queryCounts=[dev newBufferWithLength:4ull*W*H options:MTLResourceStorageModeShared];
            check(queryCounts!=nil,@"count buffer");
'''+mark)
    mark='            [enc setFragmentTexture:owners atIndex:12];'
    p=d/'world.mm'
    if mark not in p.read_text():mark='        if(resolve)[enc setFragmentTexture:owners atIndex:12];'
    replace('world.mm',mark,mark+'''
        if(resolve){
            memset(queryCounts.contents,0,queryCounts.length);
            [enc setFragmentBuffer:queryCounts offset:0 atIndex:28];
        }''')
    replace('world.mm','        engine.beams.collect();','''        engine.beams.collect();
        auto *qc=(uint32_t*)engine.queryCounts.contents;
        unsigned long long total=0;
        for(int j=0;j<W*H;j++)total+=qc[j];
        printf("actual_queries=%llu\\n",total);''')
    mark='fragment float4 shade(GradIn h [[stage_in]],'
    replace('world.metal',mark,mark+' device atomic_uint *counts [[buffer(28)]],')
    replace('beams.metal','struct BeamReader {','struct BeamReader { device atomic_uint *count;')
    replace('beams.metal','BeamReader g={atlas,','BeamReader g={nullptr,atlas,')
    replace('world.metal','BeamReader beams={atlas,','BeamReader beams={counts+uint(h.clip.x)+3840*uint(h.clip.y),atlas,')
    replace('source.metal','    bool inside;','    bool inside; device atomic_uint *count;')
    replace('finite.metal','aa,inside};','aa,inside,g.count};')
    add='atomic_fetch_add_explicit(a.count,1u,memory_order_relaxed);'
    replace('source.metal','if(anyHit.intersect(',add+'if(anyHit.intersect(')
    replace('domain.metal','if(pick.intersect(',add+'if(pick.intersect(')
    extra='auto hit=pick.intersect('
    if extra in (d/'domain.metal').read_text():
        replace('domain.metal',extra,add+extra)
    replace('finite.metal','blocked=anyHit.intersect(',add.replace('a.count','g.count')+'blocked=anyHit.intersect(')
    subprocess.run(['sh',d/'build.sh'],check=True)

def count(d,binary,k,flags):
    b=binary(d,k).parent
    t=d/(b.name+'-count')
    if not t.exists():
        shutil.copytree(b,t)
        instrument(t)
    cmd=[t/'world',*flags(k).split(),'--scene',d/'sphere/scene.json','--frames',d/'track.json',
         '--count','2','--out',d/('count'+k)]
    out=subprocess.check_output(cmd,text=True)
    q=list(map(int,re.findall(r'actual_queries=(\d+)',out)))
    need(len(q)==2 and min(q)>0,'counts')
    log('queries',k,*q)
    return dict(zip(('rays0','rays1'),q))
