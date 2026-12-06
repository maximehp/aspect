"""Untimed native regression checks on public Truck Town. All edits are disposable."""
import argparse,re,shutil,subprocess,sys
sys.dont_write_bytecode=True
import domain_counts,domain_readers,persistent,policy,shared_walk
from collective import run,comparison,need,np,log,scratch,metric,f


def instrument(e,walk):
    # Use the existing native diagnostic buffer. Slot zero retains the old
    # partial query counter and is deliberately left out of the report.
    domain_counts.instrument(e)
    def edit(name,b,a):persistent.edit(e,name,b,a)
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)',
         'counts+16*((uint(h.clip.x)+3840*uint(h.clip.y))%65536)')
    edit('world.mm','''        unsigned long long total=0;
        for(int j=0;j<W*H;j++)total+=qc[j];
        printf("actual_queries=%llu\\n",total);''','''        printf("routing");
        for(unsigned i=1;i<=12;i++){
            unsigned long long total=0;
            for(int j=i;j<W*H;j+=16)total+=qc[j];
            printf(" %llu",total);
        }
        puts("");''')
    # Position and eye classification are independent of the policy switch.
    edit('beams.metal','bool primaryClear;', 'bool primaryClear;uint secondary;')
    edit('world.metal','float3 pointResponse(float3 p,',domain_readers.project+'float3 pointResponse(float3 p,')
    edit('world.metal','L+=sphereResponse(scene,beams,a.features.w','''
            beams.secondary=0;
            if(onward){
                beams.secondary=1;
                float3 delta=a.eye.xyz-p;
                float distance=length(delta);
                if(!screenCell(p,a))beams.secondary=3;
                else if(distance>.0006f){
                    intersector<triangle_data,instancing> eye;
                    eye.assume_geometry_type(geometry_type::triangle);
                    eye.force_opacity(forced_opacity::opaque);
                    eye.accept_any_intersection(true);
                    if(eye.intersect(ray(p,delta/distance,.0002f,distance-.0004f),scene,255).type!=intersection_type::none)
                        beams.secondary=2;
                }
            }
            L+=sphereResponse(scene,beams,a.features.w''')
    edit('domain.metal','// Instrumentation hook.','''
        atomic_fetch_add_explicit(a.count+1+g.secondary,1u,memory_order_relaxed);
        if(g.secondary&&g.primaryClear)atomic_fetch_add_explicit(a.count+5,1u,memory_order_relaxed);
        if(g.secondary&&!shape)atomic_fetch_add_explicit(a.count+6,1u,memory_order_relaxed);
        if(g.secondary&&m.size)atomic_fetch_add_explicit(a.count+7,1u,memory_order_relaxed);
    '''+('if(g.secondary&&m.overflow)atomic_fetch_add_explicit(a.count+8,1u,memory_order_relaxed);' if walk else ''))
    edit('domain.metal','if(pick.intersect(','''if(g.secondary)atomic_fetch_add_explicit(a.count+9,1u,memory_order_relaxed);
                if(pick.intersect(''')
    edit('policy.metal','if(state==3)continue;', '''
        if(state==3){atomic_fetch_add_explicit(a.count+10,1u,memory_order_relaxed);continue;}
        if(!state&&length(s)>.0006f)atomic_fetch_add_explicit(a.count+11,1u,memory_order_relaxed);''')
    edit('policy.metal','b=readProposal(g,a,radius,light);','''b=readProposal(g,a,radius,light);
    if(b.count)atomic_fetch_add_explicit(a.count+12,1u,memory_order_relaxed);''')
    persistent.host(e/'world')


def peaks(d):
    # Match the CPU split, native film and crop used by collective.compare.
    ref=f.finite.common.ref
    source=ref.adapter()
    need('if not a.cpu:' in source,'CPU selector')
    ref.adapter=lambda:source.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    for scene,i,x,y in [('town',0,1867,1126),('second',1,3367,1147)]:
        t=d/scene;t.mkdir()
        if scene=='town':f.finite.prepare(t)
        else:
            policy.prepare(t,argparse.Namespace(scene=scene),['N64','r64'])
            for k in ('N64','r64'):
                rgb=run.invoke(policy.exe(t,k),t/'sphere',k,i+1,0,t/k.replace('64','-store'),
                               [i],frames=t/'track.json')[i]
                log(scene,i,x,y,k,rgb[y,x].tolist())
        f.finite.ids=(i,)
        a=f.finite.cycles(t,(x-120,y-120))[i]
        log(scene,i,x,y,'pooled, split RGB',a[:,120,120].tolist())


def main(d):
    parser=argparse.ArgumentParser()
    parts=('baseline','guards','secondary','overlap','drift','low')
    parser.add_argument('--part',choices=parts+('peaks',),action='append')

    selected=parser.parse_args().part or parts
    if 'peaks' in selected:
        need(selected==['peaks'],'run the separate physical check alone')
        return peaks(d)
    f.setup(d,'town',[])
    live=d/'engine'
    log('source',comparison.fingerprint(run.files(live)))
    def launch(name,opts,src=live,point=False,bad=None,links=None):
        out=d/('output-'+name)
        packet=d/('point' if point else 'sphere')
        process=subprocess.run([src/'world','--scene',packet/'scene.json','--count','1',
            '--out',out,'--save-frame','0',*opts.split()],capture_output=True,text=True,timeout=180)
        if bad:
            need(process.returncode!=0 and bad in process.stderr,(opts,process.stderr[-500:]))
            return
        text=process.stdout
        need(process.returncode==0,process.stderr[-1800:])
        run.verify_profile(opts.split() or ['--hard-rays'],text,run.load(packet/'scene.json'))
        need('native=3840x2160' in text and re.findall(r'^optical_policy=(\d+)$',text,re.M)
             ==re.findall(r'--optical-policy (\d+)',opts),'selector '+name)
        if links is not None:
            need(re.findall(r'^proposal_links=(\d+)$',text,re.M)==[str(links)],'links '+name)
        return run.rgb(out/'000000.png'),text

    opt=policy.options
    if 'baseline' in selected:
        old=d/'previous'
        shutil.copytree(live,old)
        persistent.prior_policy(old)
        persistent.host(old/'world')
        for label,flags,point in [('point','',True),('36',opt('N64'),False),('queue',policy.c.options('F16'),False)]:
            a=launch(label,flags,point=point)[0]
            b=launch('previous'+label,flags,old,point)[0]
            log('old vs live',label,metric(a,b))
            need(np.array_equal(a,b),'review previous store '+label)

    if 'guards' in selected:
        for i,(flags,bad) in enumerate([
            (opt('N16')+' --optical-policy 8','optical policy 1'),
            (opt('L16')+' --optical-policy 1','optical policy needs'),
            (policy.c.options('F16')+' --optical-policy 1','optical policy needs'),
            (opt('E16')+' --clear-integral 1','optical policy needs'),
            (opt('E16').replace(' --camera-owner',''),'owned 36')
        ]):launch('reject'+str(i),flags,bad=bad)

        log('five incompatible configurations rejected')

        # The nominal count is too low for any extra material or contact work.
        prefix=launch('prefix',opt('P4'))[0]
        for k in ['E4','Q4','V4','D4','B4']:
            a,text=launch(k,opt(k))
            need('proposal_links=' not in text,'unexpected setup')
            log('low vs prefix',k,metric(a,prefix))
        a=launch('N4',opt('N4'))[0]
        log('low material-only vs 36',metric(a,launch('M4',opt('M4'))[0]))

    if 'secondary' in selected:
        # Test the production receiver policy and the separate shared shader
        # transformation. Turn off metallic and glass return to isolate donors.
        names='primary projected eyeBlocked outside misrouted unresolvedSecondary secondaryMask secondaryOverflow secondaryOrdinaryRays residualDark residualRays proposals'.split()
        flags=opt('E32').replace('--bypass','--surface-bounce 4 --donor-sky')
        for walk in (False,True):
            k='shell' if walk else 'policy'
            src=d/k
            shutil.copytree(live,src)
            if walk:shared_walk.patch(src,'shell')
            a,_=launch(k+'base',flags,src,links=1)
            instrument(src,walk)
            b,text=launch(k+'count',flags,src,links=1)
            counts=dict(zip(names,map(int,re.search(r'^routing (.*)$',text,re.M)[1].split())))
            log(k,counts,'instrumented delta',metric(a,b))
            need(counts['eyeBlocked'] and counts['outside'] and counts['secondaryOrdinaryRays']
                 and counts['residualRays'] and counts['residualDark'] and not counts['misrouted'],
                 'routing check '+k)

    if 'overlap' in selected:
        # An identical duplicate span makes a primitive-to-patch map ambiguous.
        # It is an eligibility fixture, never an accuracy or performance input.
        path=d/'sphere/scene.json'
        data=run.load(path)
        data['draws'].append(dict(data['draws'][0],count=3))
        run.put(path,data)
        a=launch('overlap',opt('B32'),links=0)[0]
        b=launch('no-links',opt('P32'))[0]
        log('overlap vs prefix',metric(a,b))
        cut=data['materials'][0]['cutoff']
        data['materials'][0]['cutoff']=.5
        run.put(path,data)
        launch('masked',opt('E32'),bad='rejects cutouts')
        log('cutout rejected')
        # Restore the packet for the independent drift test.
        data['draws'].pop()
        data['materials'][0]['cutoff']=cut
        run.put(path,data)

    if 'low' in selected:
        # Postselected four-site comparison. No coefficient or warp may run.
        n=launch('lowN',opt('N4'))[0]
        m=launch('lowM',opt('M4'))[0]
        errors=np.abs(n.astype('i2')-m).max(2)
        y,x=np.unravel_index(errors.argmax(),errors.shape)
        log('peak xy',int(x),int(y))
        rejoin=d/'rejoin'
        shutil.copytree(live,rejoin)
        persistent.edit(rejoin,'domain.metal','if(!shape)return policyResidual(',
                        'if(!shape&&bounded)return policyResidual(')
        rows=[('N',n),('M',m),('P',launch('lowP',opt('P4'))[0]),
              ('r',launch('lowR',opt('r4'),rejoin)[0]),('ordinary',launch('lowH',opt('S4'))[0])]
        for k,img in rows:
            log('four sites',k,img[y,x].tolist(),'vs N',metric(img,n),'vs M',metric(img,m))

    if 'drift' in selected:
        import policy_bits
        # Keep the chain computation, ignore its answer under a dynamic
        # condition. The root index is a small nonnegative word index.
        e=d/'chain'
        shutil.copytree(live,e)
        policy_bits.patch(e,'visibility')
        track=d/'pose5.json'
        run.put(track,[run.load(d/'track.json')[5]])
        def image(k,src,mode):
            run.MODES[k]=opt(mode)
            return run.invoke(src/'world',d/'sphere',k,1,0,d/('drift'+k),[0],frames=track)[0]
        n=image('N',live,'N64')
        c=image('C',e,'C64')
        call='chainCover(g,a,r,batch,hit.primitive_id,s,prior);'
        persistent.edit(e,'policy.metal','skip|='+call,
            '{uint2 z='+call+'if(g.atlas[3]&0x80000000u)skip|=z;}')
        z=image('Z',e,'C64')
        for name,a,b in [('chain vs 36',c,n),('gated vs 36',z,n),('gated vs chain',z,c)]:
            log(name,metric(a,b),'at 1866 1159',a[1159,1866].tolist(),b[1159,1866].tolist())



if __name__=='__main__':sys.exit(scratch.managed(main))
