"""Share a discovered physical endpoint across occupied real receiver launches."""
from clearance_run import *
import shared_run
routes={'o':0,'hints':1,'independent':2,'common':3,'fixed':4,'audit':3,'checkFixed':4}
def select(k):
    os.environ['ASPECT_ENDPOINT']=str(routes[k])
    os.environ.pop('ASPECT_ENDPOINT_AUDIT',None)
    if k in ('audit','checkFixed'):os.environ['ASPECT_ENDPOINT_AUDIT']='1'

def implant(e):
    edit=lambda file,x,y:M.edit(e,file,x,y)
    b=lambda x,y:edit('beams.metal',x,y)
    m=lambda x,y:edit('world.metal',x,y)
    h=lambda x,y:edit('world.mm',x,y)
    f=lambda x,y:edit('domain.metal',x,y)
    code=lambda name:(M.here/name).read_text()
    b('struct BeamReader {','''struct NeighborTap {float4 o,x,n,h;};
struct BeamReader {device NeighborTap *taps;uint tap;''')
    b('BeamReader g={atlas,','BeamReader g={nullptr,16,atlas,')
    mark='fragment float4 shade(GradIn h [[stage_in]],'
    m(mark,mark+' device NeighborTap *nearby [[buffer(28)]],')
    m('BeamReader beams={atlas,','''uint2 xy=uint2(h.clip.xy);
    uint epLane=all((xy&3u)==uint2(2))?((xy.x>>2)&3u)+4*((xy.y>>2)&3u):16;
    BeamReader beams={nearby,epLane,atlas,''')
    mark='inline float3 domainResponse('
    f(mark,'#define EDGE_TIGHT 1\n'+code('clearance.metal')+code('clearance_edge.metal')+code('clearance_neighbor.metal')+'\n'+mark)
    f('    // Instrumentation hook.','''    bool epTap=g.taps!=nullptr&&g.tap<16&&g.domainId&&light<2&&!shape&&!a.inside;
    uint epTried=0,epLit=0;float3 epPoint=0;''')
    mark='                if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;'
    f(mark,'                ++epTried;\n'+mark+'''
                if(!epLit)epPoint=a.origin+seg;
                ++epLit;''')
    mark='    return sum/float(EMITTER_COUNT);\n}'
    f(mark,'''    if(epTap){
        uint i=(light*32400+g.domainId-1)*16+g.tap;
        g.taps[i]=NeighborTap{float4(a.origin,1+epTried),float4(epPoint,epLit),
            float4(a.N,0),float4(sign(dot(a.plane,a.V))*a.plane,m.size)};
    }
'''+mark)
    h('    Texture owners;',code('clearance_neighbor.h')+'\n    Texture owners;')
    mark='            owners=texture(MTLPixelFormatR32Uint,W,H);'
    h(mark,mark+'epInit();')
    mark='        if(resolve)[enc setFragmentTexture:owners atIndex:12];'
    h(mark,mark+'\n        if(resolve)[enc setFragmentBuffer:epInputs offset:0 atIndex:28];')
    h('        raster(cb,-1,dst);return cb;','''        auto zero=[cb blitCommandEncoder];
        [zero fillBuffer:epInputs range:NSMakeRange(0,epInputs.length) value:0];
        [zero endEncoding];
        raster(cb,-1,dst);epExecute(cb,begin);return cb;''')
    h('        engine.beams.collect();','        engine.beams.collect();engine.epReport();')
    M.cached_build(['sh',e/'build.sh'],check=True)

def audit(d,a):
    os.environ['ASPECT_ENDPOINT_REPORT']='1'
    base,_=pair(d,d/'o','o','old')
    hashes=None
    for k in ('independent','fixed','common','checkFixed','audit'):
        image,raw=pair(d,d/k,k,'im'+k)
        reach_sector.diff(a.scene,k,image,base)
        rows=re.findall(r'^ep_digest (.*)$',raw,re.M)
        need(len(rows)==2,'missing comparison')
        for row in rows:log('digest',a.scene,k,row)
        values=[r.split()[:3] for r in rows]
        if hashes is None:hashes=values
        log('same',a.scene,k,values==hashes)
        for i in range(13):
            q=np.array([x.split() for x in re.findall(r'^ep_bin '+str(i)+r' (.*)$',raw,re.M)],float)
            need(q.shape==(2,7),'missing endpoint rows')
            total=q.sum(axis=0)
            log('neighbor',a.scene,k,i,*map(int,total[:5]),round(total[5],6),round(total[6],6))

def split(d,a):
    for k in ('independent','fixed','common'):
        path=d/('split'+k)
        raw=invoke(d,d/k,k,path,['--stages'],'four',4)
        part=lambda name:np.array(re.findall(r'^ep_'+name+r'_gpu=(\S+)',raw,re.M),float)
        read=np.array([float(x['gpu_ms']) for x in run.read(path/'frames.csv')])
        spans=[part(x) for x in ('camera','pick','build')]+[read]
        need(all(len(x)==4 for x in spans),'missing endpoint stage')
        log('extra',a.scene,k,*[round(x.mean(),6) for x in spans])

def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('action',choices=['smoke','check','time','stages','all'])
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--orders',type=int,choices=[1,2],default=2)
    a=p.parse_args()
    need(M.comparison.fingerprint(run.files(a.src)).startswith('4c11174ae76a0ce7'),'source drift')
    M.setup(d,a.scene,['N64'],a.src)
    frames=run.load(d/'track.json')
    run.put(d/'pair.json',[frames[i] for i in (0,6)])
    run.put(d/'four.json',[frames[i] for i in (0,1,5,6)])
    shared_run.control=select
    prior=run.verify_profile
    def checked(options,raw,packet=None):
        prior(options,raw,packet)
        route=int(os.environ['ASPECT_ENDPOINT'])
        if route:need(f'endpoint_route={route} verify=0' in raw,'inactive endpoint route')
    run.verify_profile=checked
    os.environ.pop('ASPECT_ENDPOINT_REPORT',None)
    for k in routes:
        run.MODES[k]=flags(64,'o')
        if k=='o':shutil.copytree(d/'engine',d/k)
        elif k=='hints':
            shutil.copytree(d/'engine',d/k);implant(d/k)
        else:shutil.copytree(d/'hints',d/k)
    a.modes=['o','hints','independent','fixed','common']
    if a.action=='smoke':
        os.environ['ASPECT_ENDPOINT_REPORT']='1'
        raw=invoke(d,d/'audit','audit',d/'smoke',n=1)
        for line in raw.splitlines():
            if line.startswith('ep_'):print(line)
    if a.action in ('time','all'):timed(d,a)
    if a.action in ('stages','all'):split(d,a)
    if a.action in ('check','all'):audit(d,a)
if __name__=='__main__':sys.exit(scratch.managed(main))
