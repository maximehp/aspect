"""Compile bounded endpoint sectors only after a collective tile overflows."""
import sys
sys.dont_write_bytecode=True
from reach_frames import *
from reach_replay import prior
from reach_residual import retain
def install(e,n,consume=True):
    need(n in (8,32),'sector count')
    retain(e)
    H='domain.h'
    M.edit(e,H,'32+192*lights',f'32+192*{1+n}*lights')
    line='        [e dispatchThreads:MTLSizeMake(slots(),a.lightCount,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];'
    M.edit(e,H,line,'''        unsigned pass=0;
        [e setBytes:&pass length:sizeof(pass) atIndex:2];
'''+line+'''
        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
        pass=1;
        [e setBytes:&pass length:sizeof(pass) atIndex:2];
'''+line.replace('a.lightCount,1','a.lightCount,'+str(n)))
    helpers,consumer=(M.here/'reach_sector.metal').read_text().split('// Consumer follows')
    M.edit(e,T,'kernel void domainCells',f'#define SECTORS {n}\n'+helpers+'\nkernel void domainCells')
    M.edit(e,T,'uint2 tid [[thread_position_in_grid]]','constant uint &pass [[buffer(2)]],uint3 tid [[thread_position_in_grid]]')
    M.edit(e,T,'    device DomainCell &cell=reinterpret_cast<device DomainCell*>(b+base+2*tiles)[tid.y*tiles+tid.x];','''
    device DomainCell *allCells=reinterpret_cast<device DomainCell*>(b+base+2*tiles)+(SECTORS+1)*tid.y*tiles+tid.x;
    if(pass&&allCells->n!=13)return;
    device DomainCell &cell=allCells[(pass?tid.z+1:0)*tiles];''')
    M.edit(e,T,'    float3 x=o,l=D-r-pad', '''    if(pass){
        float4 cap=r*sectorCap(tid.z);
        // The unshifted near endpoint q satisfies dot(D-u,q)<=-r*r.
        // Reject only when even this enclosing ball misses every launch.
        if(length(D)>length(B)+r+.0003f+pad&&
           dot(D,cap.xyz)-length(D)*cap.w>(length(B)+.0003f+pad)*r-r*r+pad*(1+length(D))){
            cell.n=11;return;
        }
        D+=cap.xyz;r=cap.w;
    }
    float3 x=o,l=D-r-pad''')
    M.edit(e,T,'float r,thread DomainMask &m){','float r,thread DomainMask &m,uint bank=0){')
    M.edit(e,T,'[light*tiles+i]','[((SECTORS+1)*light+bank)*tiles+i]')
    if consume:
        M.edit(e,D,'    uint size,truth;','    uint size,truth;bool overflow;')
        M.edit(e,T,'if(suffix)n=10;','if(suffix){n=10;m.overflow=true;}')
        M.edit(e,D,'inline float3 domainResponse(',consumer+'\ninline float3 domainResponse(')
        M.edit(e,D,'    // Instrumentation hook.','''    if(m.overflow&&shape!=3)return sectorResult(scene,g,a,light,D,radius,m);
    // Instrumentation hook.''')

def variant(e,k):
    if k in ['o','t','H']:
        patch(e,k);return
    need(k in ('s8','b8','s32','b32','r32'),'unknown sector variant')
    install(e,int(k[1:]),k[0]!='b')
    if k=='r32':
        # Post hoc arithmetic control. Preserve bins and hardware traversal
        # for every prefix survivor, even if the sector would settle it.
        M.edit(e,D,'                // Query counters','                answer=0;')
    M.cached_build(['sh',e/'build.sh'],check=True)
def setup(d,name):
    e=prior(d)
    p=d/'run';p.mkdir()
    M.setup(p,name,['N64'],e)
    f=run.load(p/'track.json')
    run.put(p/'pair.json',[f[0],f[6]])
    run.put(p/'four.json',[f[i] for i in [0,1,5,6]])
    return p
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('action',choices=('smoke','check','time','both','control'))
    p.add_argument('--variants',nargs='+',default=['H','o','t','b32','s32'])
    p.add_argument('--orders',type=int,choices=(1,2),default=2)
    a=p.parse_args()
    d=setup(d,a.scene)
    if a.action=='smoke':
        e=d/'s32';shutil.copytree(d/'engine',e);variant(e,'s32')
        launch(d,e,'smoke',frames=1);log('sector smoke complete')
        return
    if a.action=='control':a.variants=['o','r32','s32']
    for k in a.variants:
        e=d/k;shutil.copytree(d/'engine',e);variant(e,k)
    if a.action in ('time','both'):clock(d,a)
    if a.action in ('check','both','control'):check(d,a)

def audit(e):
    count(e)
    def edit(x,y):M.edit(e,D,x,y)
    marker='inline float3 sectorResult('
    edit(marker,(M.here/'reach_sector_audit.metal').read_text()+'\n'+marker)
    marker='    // Receiver counters'
    edit(marker,'''    uint state=0,yes=0,no=0;
    additional(scene,g,a,light,D,radius,prefix);''')
    edit('        // Sector counters','''        vote(a,3600+shape,popcount(bins[k].x)+popcount(bins[k].y),1,m.size!=0);''')
    edit('                // Query counters','''                bool wrong=answer&&(sectorHardware(scene,a,v)!=(answer!=3));
                uint cls=answer==0?0:answer==3?2:1;
                yes+=cls==1;no+=cls==2;state|=1u<<cls;
                vote(a,3610+3*shape+cls,wrong,1,0);''')
    edit('    // Final counters','    vote(a,3630+state,yes,1,no);')
    edit('if(m.overflow&&shape!=3)return sectorResult(scene,g,a,light,D,radius,m);','''if(m.overflow&&shape!=3){
        a.count+=3*3584;atomic_fetch_add_explicit(a.count+1,1u,memory_order_relaxed);
        return sectorResult(scene,g,a,light,D,radius,m);
    }''')
def diff(scene,k,q,base):
    e=q.astype('i2')-base
    z=np.abs(e).max(3)
    rms=lambda x:float(np.sqrt(np.mean(x.astype(float)**2)))
    log('difference',scene,k,'pixels peak spatial delta',int((z>0).sum()),int(z.max()),rms(e),rms(e[0]-e[1]))
    for i in range(2):
        if z[i].max():
            y,x=np.unravel_index(z[i].argmax(),z[i].shape)
            log('peak',scene,k,6*i,x,y,base[i,y,x],q[i,y,x])
def verify(d,a,k,production):
    e=d/('audit'+k)
    shutil.copytree(d/k,e)
    audit(e)
    out=d/('verify'+k)
    opts=flags(64,k)
    raw=subprocess.check_output([e/'world',*opts.split(),'--scene',d/'sphere/scene.json','--frames',d/'pair.json','--count','2','--save-frame','0','--save-frame','1','--out',out],text=True)
    need(all(x in raw for x in ('native=3840x2160','reflection=0','glass=0','indirect=disabled','shadow_maps=0')),'unexpected scope')
    totals=np.zeros((4096,3),dtype='int64')
    for i,row in enumerate(raw.split('end_buckets')[:-1]):
        for line in re.findall(r'^bucket (.*)$',row,re.M):
            b,n,r,m=map(int,line.split())
            totals[b]+=[r,n,m]
    render=totals[:3585].sum(0)
    log('actual',a.scene,k,'rays requests materials',*render)
    reference={r['mode']:r for r in csv.DictReader((M.here/'reach_variants.csv').open()) if r['scene']==a.scene}
    need(render[1]==int(reference['t']['requests']),'different population')
    new=totals[3610:3622,1].reshape(4,3).sum(0)
    log('fallback open dark',*new,'mismatches',totals[3610:3622,0].sum())
    log('vs t rays delta, savings unexplained by sector decisions',
        render[0]-int(reference['t']['rays']),int(reference['t']['rays'])-render[0]-new[1:].sum())
    log('extra unresolved open dark',totals[3651,1],totals[3652:3654,1].sum(),totals[3654,1],
        'mismatches',totals[3651:3655,0].sum())
    for b in np.nonzero(totals[3584:,1])[0]+3584:log('votes',a.scene,k,b,*totals[b])
    need(totals[3630:3638,1].sum()==totals[3584,1],'receiver count')
    need(totals[3600:3604,0].sum()==totals[3610:3622,1].sum(),'sector count')
    need(totals[3610:3622:3,1].sum()==totals[3584,0],'unresolved ray count')
    q=np.stack([run.rgb(out/f'{i:06d}.png') for i in range(2)])
    diff(a.scene,k+' audit vs timed shader',q,production)
def check(d,a):
    base=None
    for k in a.variants:
        if k.startswith('b') or k=='H':continue
        run.MODES[k]=flags(64,k)
        q=np.stack([*run.invoke(d/k/'world',d/'sphere',k,2,0,d/('im'+k),[0,1],frames=d/'pair.json').values()])
        if k=='o':base=q
        need(base is not None,'include o first')
        diff(a.scene,k,q,base)
        sites=[(1761,1357),(1211,1446)] if a.scene=='town' else [(1917,1116),(2173,902)]
        for x,y in sites:log('site',a.scene,k,x,y,q[0,y,x])
        if k=='r32':grouped=q
        if k.startswith('s'):
            if a.action=='control':diff(a.scene,k+' vs grouped hardware',q,grouped)
            else:verify(d,a,k,q)
def clock(d,a):
    rows={k:[] for k in a.variants}
    for i,order in enumerate([a.variants,a.variants[::-1]][:a.orders]):
        for k in order:
            run.MODES[k]=flags(64,k)
            path=d/(k+str(i));c={}
            q=run.invoke(d/k/'world',d/'sphere',k,4,0,path,frames=d/'four.json',counters=c)
            log('power',a.scene,k,i,*[j.splitlines()[0] for j in q['power']])
            r=run.read(path/'frames.csv')
            t=np.diff([float(r[0]['begin_us'])]+[float(x['done_us']) for x in r])/1e3
            rows[k].append((t,[q['gpu'],q['update'],q['launch_first'],q['metal']/1e6,q['rss']/1e6,c.get('domain_compile_us',0)/1e3]))
            log('pass',a.scene,k,i,t.mean())
    for k,row in rows.items():
        t=np.concatenate([x[0] for x in row])
        log('sectorClock',a.scene,k,*np.round([t.mean(),1000/t.mean(),*np.percentile(t,[50,95]),*np.mean([x[1] for x in row],0)],5))

if __name__=='__main__':sys.exit(scratch.managed(main))
