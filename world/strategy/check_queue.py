"""Replay public Grey and check actual secondary routing in a disposable Kitchen build."""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import collective as c
import external_current
import external_ray as x
import persistent
from collective import run, comparison, need, np, log, scratch
from collective_external import score, cap


def upper_edge(d,pose,u):
    # Follow the Sponza supplemental check. At the top row Blender must
    # receive all four extra guard rows below the requested crop.
    l=max(2,min(3598,u-120))
    needle='    r.border_max_y=1-(y-2.25)/2160'
    src=x.replace(x.adapter(False),needle,needle+'\n    if y==0:r.border_max_y=1;r.border_min_y=1-243.75/2160')
    (d/'cycles.py').write_text(src)
    try:
        p=x.cycles(d,256,False,(l,0),True,poses=(pose,))
        return ' '.join(map(str,p[0,:,0,u-l].ravel()))
    finally:
        (d/'cycles.py').write_text(x.adapter(False))


def paired_clocks(d, modes):
    """Exactly two orders. Keep actual power endpoints even on battery."""
    results = {k:[] for k in modes}
    for i,order in enumerate((modes,modes[::-1])):
        for k in order:
            admissions = []
            def verify(flags, text, packet):
                original(flags,text,packet)
                need('reflection=0 gather=0 normals=1 glass=0' in text and
                     'indirect=disabled' in text,'unexpected optical profile')
                admissions.extend((int(a),int(b)) for a,b in
                    re.findall(r'arc_attempted=(\d+) arc_queued=(\d+)',text))
            counters={}
            out=d/f'clock{i}-{k}'
            original=run.verify_profile
            run.verify_profile=verify
            try:
                q=run.invoke(d/'engine/world',d/'sphere',k,4,0,out,counters=counters)
            finally:
                run.verify_profile=original
            need(len(admissions)==(4 if k[0] in 'FD' else 0) and
                 all(b==min(a,524288) for a,b in admissions),'unexpected admissions')
            frames=run.read(out/'frames.csv')
            startup=float(frames[0]['begin_us'])/1000
            samples=np.diff([startup]+[float(r['done_us'])/1000 for r in frames])
            need(abs(samples.mean()-q['mean'])<1e-5,'clock scope')
            power='/'.join(re.search("from '([^']+)'",z).group(1) for z in q['power'])
            log('pass',i,k,power,q['mean'],admissions)
            metrics=[q['gpu'],q['update'],q['launch_first'],counters.get('domain_compile_us',0)/1000,
                     startup,q['metal']/1e6,q['rss']/1e6]
            results[k].append((samples,power,metrics,admissions))
    rows={}
    for k,((a,p,u,h),(b,q,v,j)) in results.items():
        t=np.r_[a,b]
        uv=np.array([u,v])
        names='mean fps p50 p95 p99 run1 run2 gpu update first compile startup metal rss'.split()
        values=[t.mean(),1000/t.mean(),*np.percentile(t,[50,95,99]),a.mean(),b.mean(),
                *uv.mean(0)[:5],*uv.max(0)[5:]]
        row=rows[k]=dict(zip(names,np.round(values,6)),power1=p,power2=q)
        if h:
            need(h==j,'admission drift')
            row.update(attempts=sum(x for x,_ in h),admitted=sum(y for _,y in h),
                       peakJobs=max(x for x,_ in h))
    return rows


def grey(d, table):
    x.packet(d, 'first', False, None)
    need(comparison.fingerprint(run.inputs(d/'sphere')).startswith('a73eee917c75666d'),
         'Grey input changed')
    e = d/'engine'
    run.build(e)
    source = comparison.fingerprint(run.files(e))
    log('source', source)
    run.put(d/'track.json', run.load(d/'sphere/frames.json'))
    modes = 'S64 N64 L64 F64 C64 D64'.split()
    for k in modes:
        flags = c.options(k)
        run.MODES[k] = flags + (cap if '--collective ' in flags else '')
    rows = paired_clocks(d, modes)
    for r in rows.values():
        r['build'] = source

    # The earlier score is a comparison point only. Obtain current paired
    # images, using exactly the external reference construction.
    (d/'cycles.py').write_text(x.adapter(False))
    full = x.cycles(d, 16, False, reference=True)
    left,top = x.box['first']
    crop = x.cycles(d, 64, False, (left,top), True)
    rows['split'] = {}
    score(rows['split'], (full[:,1].astype('f4')-full[:,2])/2,
          (crop[:,1].astype('f4')-crop[:,2])/2)
    refs = {}
    for k in ['N64', *[k for k in modes if k!='N64']]:
        a = np.stack(list(run.invoke(e/'world', d/'sphere', k, 4, 0, d/k, [0,1]).values()))
        if k=='N64':
            base = a
        r = rows[k]
        score(r, a.astype('f4')-full[:,0],
              a[:,top:top+240,left:left+240].astype('f4')-crop[:,0])
        delta = abs(a.astype('i2')-base).max(-1)
        j = tuple(map(int,np.unravel_index(delta.argmax(),delta.shape)))
        pose,y,u = j
        r.update(changed=int((delta>0).sum()), changed32=int((delta>32).sum()), peak=delta[j],
                 site=f'{pose} {u} {y}', rgb=' '.join(map(str,np.r_[base[j],a[j]])))
        if k in ('F64','D64') and delta[j]:
            l,t = max(2,min(3598,u-120)), max(2,min(1918,y-120))
            if 0<=u-l<240 and 0<=y-t<240:
                if j not in refs:
                    p = x.cycles(d, 256, False, (l,t), True, poses=(pose,))
                    refs[j] = ' '.join(map(str,p[0,:,y-t,u-l].ravel()))
                r['cpu'] = refs[j]
            elif y==0 and 2<=u<3838:
                r['cpu_edge_followup'] = upper_edge(d,pose,u)
        log('image', k, r)
    log('half difference', rows['split'])
    c.M.table(table, rows)


def paired(d):
    c.f.setup(d, 'second', [])
    e = d/'engine'
    log('source', comparison.fingerprint(run.files(e)))
    (d/'previous').mkdir()
    prior = external_current.prior(d/'previous')

    def launch(src, name, opts, point=False, bad=None):
        packet = d/('point' if point else 'sphere')
        out = d/name
        q = subprocess.run([src/'world','--scene',packet/'scene.json','--out',out,
                            '--count','1','--save-frame','0',*opts.split()],
                           text=True,capture_output=True,timeout=240)
        if bad:
            need(q.returncode!=0 and bad in q.stderr, (opts,q.returncode,q.stderr[-500:]))
            return
        need(q.returncode==0,q.stderr[-1200:])
        need('native=3840x2160' in q.stdout, 'wrong resolution')
        run.verify_profile(opts.split() or ['--hard-rays'], q.stdout,run.load(packet/'scene.json'))
        if '--collective ' not in opts:
            need('arc_queued=' not in q.stdout, 'unexpected queue')
        return run.rgb(out/'000000.png'), q.stdout

    for name,opts,point in [('default','',True),('36',c.options('N16'),False),
                            ('46',c.options('L16'),False)]:
        a,_ = launch(prior, 'old'+name, opts, point)
        b,_ = launch(e, 'new'+name, opts, point)
        log('previous vs live',name,c.metric(a,b))
        need(np.array_equal(a,b), 'review changed queue-off store '+name)
    for i,(opts,bad) in enumerate([
        (c.options('F16').replace('method 36','method 45'),'collective integration requires'),
        (c.options('N16')+' --collective-limit 2','collective modifiers'),
        (c.options('F16')+' --collective-limit 0','collective limit'),
        (c.options('F16').replace('rings 64','rings 4097'),'collective rings')
    ]):
        launch(e, 'reject'+str(i), opts, bad=bad)
    log('rejected four unsupported configurations')

    q=diagnostic(d,e)
    for m in (36,44,46):
        base=c.options('D4').replace('method 36','method '+str(m))
        cases=[('direct',base),('diffuse',base.replace('--bypass','--surface-bounce 4 --donor-sky'))]
        if m==36:
            cases.append(('limited',base+' --collective-limit 1'))
        for name,opts in cases:
            label=name+str(m)
            a,raw=launch(e,'base'+label,opts)
            b,s=launch(q,'audit'+label,opts)
            counts=tuple(map(int,re.search(r'secondary (\d+) (\d+) (\d+) (\d+)',s).groups()))
            delivered,owners,duplicates,outside=map(int,re.search(r'delivery (\d+) (\d+) (\d+) (\d+)',s).groups())
            queues=[tuple(map(int,re.search(r'arc_attempted=(\d+) arc_queued=(\d+)',v).groups()))
                    for v in (raw,s)]
            log(label,'secondary / misrouted / arc eligible / unresolved',counts,
                'attempts and queued',queues,'delivered / owners / duplicates / outside',
                delivered,owners,duplicates,outside,'store change',c.metric(a,b))
            need(queues[0][1] and queues[0]==queues[1], 'queue admission')
            need(delivered==queues[1][1] and owners and not (duplicates or outside), 'queue delivery')
            need(not counts[1] and (not any(counts) if name!='diffuse' else counts[0] and counts[3]),
                 'secondary routing')


def diagnostic(d,e):
    # Check actual downstream calls. The existing pointResponse argument
    # distinguishes secondary work independently of the new admission bits.
    q = d/'diagnostic'
    shutil.copytree(e,q)
    def edit(file,a,b):
        persistent.edit(q,file,a,b)
    # Twelve scalar words plus delivery diagnostics and one bit per destination.
    edit('collective.h','newBufferWithLength:32 options',
         'newBufferWithLength:(64+3840*2160/8) options')
    edit('world.mm','*static_cast<uint32_t*>(arcs.args.contents)=0;',
         'memset(arcs.args.contents,0,arcs.args.length);')
    edit('collective.h','if(stages)printf("arc_ms',
         'auto v=static_cast<uint32_t*>(arcs.args.contents);'
         'printf("secondary %u %u %u %u\\n",v[8],v[9],v[10],v[11]);'
         'printf("delivery %u %u %u %u\\n",v[12],v[13],v[14],v[15]);'
         'if(stages)printf("arc_ms')
    edit('collective.metal','void arcEvaluate(device const uint *count',
         'void arcEvaluate(device uint *count')
    edit('collective.metal','if(!lane)deliverArc(dst,pixel,L);','''
        if(!lane){
            auto diag=reinterpret_cast<device atomic_uint *>(count);
            if(pixel.x>=3840||pixel.y>=2160){
                atomic_fetch_add_explicit(diag+15,1u,memory_order_relaxed);
                return;
            }
            uint index=pixel.y*3840+pixel.x, bit=1u<<(index%32);
            if(atomic_fetch_or_explicit(diag+16+index/32,bit,memory_order_relaxed)&bit)
                atomic_fetch_add_explicit(diag+14,1u,memory_order_relaxed);
            atomic_fetch_add_explicit(diag+13,1u,memory_order_relaxed);
            deliverArc(dst,pixel,L);
        }''')
    edit('collective.metal','do{L+=weightedArc(',
         'do{if(!lane)atomic_fetch_add_explicit(reinterpret_cast<device atomic_uint *>(count)+12,1u,memory_order_relaxed);L+=weightedArc(')
    edit('beams.metal','bool arcPrimary;', 'bool arcPrimary,qaSecondary;')
    edit('world.metal','L+=sphereResponse(scene,beams,a.features.w',
         'beams.qaSecondary=onward;L+=sphereResponse(scene,beams,a.features.w')
    edit('domain.metal','// Instrumentation hook.', '''
        if(g.qaSecondary){
            atomic_fetch_add_explicit(g.arcCount+8,1u,memory_order_relaxed);
            if(g.arcPrimary||g.primaryClear)
                atomic_fetch_add_explicit(g.arcCount+9,1u,memory_order_relaxed);
        }
    ''')
    needle='if(g.arcPrimary&&admitArc(a,radius,shape))'
    edit('domain.metal',needle,'''
        if(g.qaSecondary){
            if(admitArc(a,radius,shape))atomic_fetch_add_explicit(g.arcCount+10,1u,memory_order_relaxed);
            if(!shape)atomic_fetch_add_explicit(g.arcCount+11,1u,memory_order_relaxed);
        }
    '''+needle)
    persistent.host(q/'world')
    return q


def overflow(d):
    """Supplemental one-slot test against the original fallback at every other pixel."""
    c.f.setup(d,'second',[])
    e=d/'engine'
    q=diagnostic(d,e)
    persistent.edit(q,'collective.h','if(stages)printf("arc_ms',r'''
        for(unsigned i=0;i<3840*2160/32;i++)if(v[16+i])
            for(unsigned j=0;j<32;j++)if(v[16+i]&(1u<<j))
                printf("winner %u %u\n",(i*32+j)%3840,(i*32+j)/3840);
        if(stages)printf("arc_ms''')
    persistent.host(q/'world')
    run.MODES['clear']=c.options('C4')
    base=run.invoke(e/'world',d/'sphere','clear',1,0,d/'clear',[0])[0]
    stores=[]
    for i in range(3):
        out=d/str(i)
        raw=subprocess.check_output([q/'world','--scene',d/'sphere/scene.json',
            '--out',out,'--count','1','--save-frame','0',*c.options('D4').split(),
            '--collective-limit','1'],text=True)
        x,y=map(int,next(iter(re.findall(r'^winner (\d+) (\d+)$',raw,re.M))))
        need(raw.count('winner ')==1 and 'arc_queued=1' in raw,'wrong one-slot admission')
        a=run.rgb(out/'000000.png')
        delta=abs(a.astype('i2')-base).max(-1)
        log('winner',x,y,base[y,x],a[y,x],'all changes',c.metric(a,base))
        delta[y,x]=0
        need(not delta.max(),'changed outside winner')
        if stores: log('vs first',c.metric(stores[0],a))
        stores.append(a)


def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--grey',type=Path,help='write new Grey aggregate CSV instead of checking routing')
    p.add_argument("--overflow",action="store_true")
    a=p.parse_args()
    if a.overflow:return overflow(d)
    if a.grey:
        need(not a.grey.exists(),'choose a new aggregate path')
        return grey(d,a.grey)
    paired(d)


if __name__=='__main__':
    sys.exit(scratch.managed(main))
