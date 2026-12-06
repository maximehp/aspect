"""Trace one native Kitchen witness. No production changes or persistent outputs."""
import sys
sys.dont_write_bytecode=True
from persistent import (scratch,occupied,domain_scene,edit,host,run,log,need,copy,subprocess,
                        fresh,comparison,argparse,restore,contour_law)
from primary_laws import direct

def instrument(e):
    def f(file,x,y):edit(e.parent,file,x,y)
    f('world.mm','    Texture owners;', '    Texture owners;id<MTLBuffer> trace;')
    k='owners=texture(MTLPixelFormatR32Uint,W,H);'
    f('world.mm',k,k+'trace=[dev newBufferWithLength:2048 options:MTLResourceStorageModeShared];')
    k='if(resolve)[enc setFragmentTexture:owners atIndex:12];'
    f('world.mm',k,k+'''
        if(resolve){memset(trace.contents,0,2048);[enc setFragmentBuffer:trace offset:0 atIndex:28];}''')
    k='        engine.beams.collect();'
    f('world.mm',k,k+r'''
        auto b=(unsigned*)engine.beams.atlas.contents;
        auto p=b+8*b[7];
        unsigned slots=engine.beams.domain.slots(),id=191+72*240;
        auto cell=b+4*(b[0]+slots*2)+48*id;
        auto local=b+4*p[0]+60*(slots*p[2]+id);
        auto words=[](unsigned* q,int n){for(int i=0;i<n;i++)printf(" %u",q[i]);};
        auto real=[](unsigned* q,int n){for(int i=0;i<n;i++)printf(" %.8g",((float*)q)[i]);};
        printf("trace %d local",index);real(local,12);
        for(auto q:{local+12,cell}){
            printf(" status %u",q[0]);
            if(q==cell)words(q+4,3);
            if(q[0]<=10)for(unsigned i=0;i<q[0];i++){printf(" |");words(q+8+i*4,4);}
        }
        auto t=(unsigned*)engine.trace.contents;
        printf(" shape/size/truth/moment");words(t,4);printf(" projected %.8g clear %u response",((float*)t)[3],t[128]);real(t+4,4);puts("");
        if(index==5){
            for(int i=0;i<10;i++)if(t[8+i*4]){
                printf("trace clause %d kind/state/size/truth",i);words(t+8+i*4,4);puts("");
            }
            for(unsigned i=0;i<t[1];i++){
                printf("trace normal");real(t+48+i*4,3);puts("");
            }
            for(int j=0;j<16;j++){
                auto v=t+64+4*j;printf("trace sample %d answer/traced/blocked/weight",j);words(v,3);real(v+3,1);puts("");
            }
        }''')
    f('beams.metal','struct BeamReader {','struct BeamReader {device uint4 *trace;')
    f('beams.metal','BeamReader g={atlas,','BeamReader g={nullptr,atlas,')
    k='fragment float4 shade(GradIn h [[stage_in]],'
    f('world.metal',k,k+'device uint4 *diagnostic [[buffer(28)]],')
    f('world.metal','BeamReader beams={atlas,','BeamReader beams={all(uint2(h.clip.xy)==uint2(3059,1160))?diagnostic:nullptr,atlas,')
    f('world.metal','    float nv=max(dot(N,V),0.001f),aa=rough*rough*rough*rough;', '''    if(onward)beams.trace=nullptr;
    float nv=max(dot(N,V),0.001f),aa=rough*rough*rough*rough;''')
    f('domain.metal','uint size,truth;','uint size,truth,reason;')
    for j,k in enumerate(('!(len>0)','abs(h)<=(.0002f+pad)*len||far<=(r+.0004f+pad)*len','count>4'),1):
        f('domain.metal','if('+k+')return 0;',f'if({k}){{m.reason={j};return 0;}}')
    for op,id in [('outlineRead(p,cell.edge+j,x,D,r,pad,m)',1),('domainFace(p+key.x,x,D,r,pad,m)',2)]:
        k='uint state='+op+';'
        f('domain_tile.metal',k,k+f'if(g.trace&&!light)g.trace[2+j]=uint4({id},state+10*m.reason,m.size,m.truth);')
    k='m.truth|=m.size==0?0xaaaa:m.size==1?0xcccc:m.size==2?0xf0f0:0xff00;'
    f('domain_tile.metal',k,k+'if(g.trace&&!light)g.trace[2+j]=uint4(3,1,m.size+1,m.truth);')
    f('domain.metal','    // Instrumentation hook.', '''    device uint4 *tr=light?nullptr:g.trace;
    if(tr){
        tr[0]=uint4(shape,m.size,m.truth,0);
        uint clear=0;
        for(uint i=0;i<EMITTER_COUNT;i++){
            float3 z=emitterRule[i],w;
            float3 v=sourceSegment(a,z.x,sqrt(z.x)*(z.y*a.X+z.z*a.Y),w);
            if(bandClear(scene,a.origin,v))clear|=1u<<i;
        }
        tr[32].x=clear;
        for(uint i=0;i<m.size;i++)tr[12+i]=as_type<uint4>(float4(m.edge[i],0));
    }
    // Instrumentation hook.''')
    f('domain.metal','        if(projected>.002f){','        if(projected>.002f){if(tr)tr[0].w=as_type<uint>(projected);')
    f('domain.metal','        if(answer==3)continue;','        if(tr)tr[16+j].x=answer; if(answer==3)continue;')
    k='if(pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none)continue;'
    f('domain.metal',k,'''bool blocked=pick.intersect(ray(a.origin,seg/len,.0002f,len-.0004f),scene,255).type!=intersection_type::none;
                if(tr){tr[16+j].y=1;tr[16+j].z=uint(blocked);}
                if(blocked)continue;''')
    k='        sum+=weight*sourceBRDF(a,w);'
    f('domain.metal',k,'        if(tr)tr[16+j].w=as_type<uint>(weight);\n'+k)
    k='value=domainResponse(scene,g,a,radius,light);'
    f('finite.metal',k,k+'if(g.trace&&!light)g.trace[1]=as_type<uint4>(float4(value,1));')
    k='dst.program.n=gatherGroup'
    f('persistent.metal',k,'dst.program.reserved=as_type<uint3>(D);'+k)
    k='copyLaw(dst.program,old[found].program);'
    f('persistent.metal',k,k+'dst.program.reserved=old[found].program.reserved;')
    host(e)

def main(d):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--historical',action='store_true')
    parser.add_argument('--repair',action='store_true')
    parser.add_argument('--track',action='store_true')
    parser.add_argument('--large',action='store_true')
    a=parser.parse_args()
    if a.track:return track(d)
    e=occupied.build(d)
    if a.historical:restore(e.parent)
    log('engine',comparison.fingerprint(run.files(e.parent)))
    instrument(e)
    domain_scene.prepare(d)
    seq=occupied.editSequence(d)[:5]
    f=copy.deepcopy(seq[-1]);f['lights']=f['lights'][:1];f['lights'][0]['radius']*=.31
    frames=d/'edit.json';run.put(frames,seq+[f])
    path=e.parent/'persistent.metal';base=path.read_text()

    k='copyLaw(cell,dst.program);'
    again=base.replace(k,'''if(found<tiles)dst.program.n=gatherGroup(b,p,group,dst.centre.xyz,dst.extent.xyz,
        as_type<float3>(dst.program.reserved),dst.lamp.w,dst.program,0,true);
        '''+k)
    result=[]
    cases=[('warm',base),('same',again),('fresh',fresh(base))]
    if a.repair:cases=[('repair',fresh(base).replace('if(cell.n==11||cell.n==13){','if(true){'))]
    if a.large:cases=[('warm',large(base)),('fresh',fresh(large(base)))]
    for name,src in cases:
        path.write_text(src)
        out=d/name
        opts=(contour_law.options if a.historical else direct)(46,16)
        text=subprocess.check_output([e,'--scene',d/'sphere/scene.json','--frames',frames,'--count','6','--out',out,
                                      '--save-frame','5',*opts.split()],text=True)
        pixel=run.rgb(out/'000005.png')[1160,3059].tolist()
        rows=[s for s in text.splitlines() if s.startswith('trace ')]
        print(name,pixel,*rows,flush=True,sep='\n')
        result.append((pixel,rows))
    if a.large:need(result[0][0]==result[1][0]==[129,75,40],'repair failed')
    elif not a.repair:need(result[0]==result[1],'rebuilding at the same inherited anchor changed witness')
def large(base):return base.replace('if(cell.n==11||cell.n==13){','if(cell.n>4&&cell.n!=12){if(cell.n<=10)cell.reserved.y|=64;')
def track(d):
    from persistent import finite,np,re,stageBuild,shutil
    e=occupied.build(d);stageBuild(e)
    path=e.parent/'persistent.metal';base=path.read_text()
    repair=large(base)
    run.MODES['probe']=direct(46,16)
    for room,setup in [('town',finite.prepare),('second',domain_scene.prepare)]:
        p=d/room;p.mkdir();setup(p)
        seq=run.load(p/'sphere/frames.json')[:8]
        frames=p/'track.json';run.put(frames,seq)
        captures={}
        for name,src in [('old',base),('repair',repair),('newCold',fresh(repair)),('oldCold',fresh(base))]:
            path.write_text(src)
            if 'Cold' not in name:
                q=run.invoke(e,p/'sphere','probe',8,0,p/(name+'clock'),frames=frames)
                log(room,name,'clock',q['mean'],q['gpu'])
            out=p/name
            cmd=[e,'--scene',p/'sphere/scene.json','--frames',frames,'--count','8','--out',out,
                 '--stages',*direct(46,16).split()]
            for i in range(8):cmd+=['--save-frame',str(i)]
            s=subprocess.check_output(cmd,text=True)
            h=np.array([l.split()[2:] for l in s.splitlines() if l.startswith('law 0 ')],int)
            t=np.array(re.findall(r'^coverage_gpu_ms=(\S+)',s,re.M),float)
            log(room,name,'grid',t[1:].mean(),'counts',h.sum(0)[:17])
            captures[name]=out
        run.MODES['dense']=direct(-1,256)
        ref=run.invoke(e,p/'sphere','dense',1,0,p/'dense',[0],frames=frames)[0]
        for a,b in [('old','repair'),('old','oldCold'),('repair','newCold')]:
            n=peak=0;total=0
            for i in range(8):
                x,y=[run.rgb(captures[k]/f'{i:06d}.png').astype('i2') for k in (a,b)]
                v=np.max(abs(x-y),2);n+=np.count_nonzero(v);peak=max(peak,v.max())
                total+=np.mean((x-y).astype(float)**2)
                if i==0 and v.any():
                    u,w=[((z-ref).astype(float)**2).mean(2) for z in (x,y)]
                    log('pose0 changed RMS',u[v>0].mean()**.5,w[v>0].mean()**.5,'better worse',int((u>w).sum()),int((u<w).sum()))
            log(room,a,b,n,peak,(total/8)**.5)
        for out in captures.values():shutil.rmtree(out)
if __name__=='__main__':sys.exit(scratch.managed(main))
