"""Separate the display cost of a wrong simple arc representative from a changed rule."""
import sys
sys.dont_write_bytecode=True
import argparse,subprocess,shutil
from pathlib import Path
from types import SimpleNamespace
from PIL import Image
import progress_guard as g,progress_build as b
from progress_guard import p,a,np,run,M,scratch,need,log,vt,vec,here

def display(v):
    x=(1.65*np.maximum(v,0))**1.24
    return 255*(x/(.74+x))**(1/2.2)

def measure(e,fixed):
    # Observation stays outside the timed player. Capture both the linear
    # signal delivered to tone mapping and the exact lamp scale there.
    need(len(fixed)<100,'reserved diagnostic slots')
    start=7000000
    world=[];lamp=[]
    for i,(_,x,y,l,_) in enumerate(fixed):
        pixel=x+3840*y
        world.append(f'    if(beams.flatPixel=={pixel}u)reinterpret_cast<device float4*>(counts+{start})[{2*i}]=float4(L,1);')
        lamp.append(f'    if(g.flatPixel=={pixel}u&&light=={l})reinterpret_cast<device float4*>(g.witness-63+{start})[{2*i+1}]=float4(intensity*((inside?1/r2:2/(d2*(1+c)))*invPi),1);')
    def before(f,x,y):M.edit(e,f,x,y+'\n'+x)
    before('world.metal','// collective end\n    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));','\n'.join(world))
    before('world.metal','    return float4(opticalDisplay(b.emission.rgb+(e*c+ambient)+direct),1);',
           '\n'.join(world).replace('counts+','beams.witness-63+').replace('float4(L,1)','float4(b.emission.rgb+(e*c+ambient)+direct,1)'))
    before('finite.metal' ,'    return intensity*((inside?1/r2:2/(d2*(1+c)))*invPi)*value;','\n'.join(lamp))
    before('world.mm','        printf("events");',f'''
        printf("linear %d",index);
        for(int j=0;j<{8*len(fixed)};j++)printf(" %.9g",((float*)(qc+{start}))[j]);
        printf("\\n");''')
    # The rest of the image still renders and publishes. Extra verification
    # probes are needed only at the selected receivers.
    test='('+'||'.join(f'(a.pixel=={x+3840*y}u&&light=={l})' for _,x,y,l,_ in fixed)+')'
    M.edit(e,'domain.metal','a.observe=learned&&shape==2;','a.observe=learned&&shape==2&&'+test+';')
    M.edit(e,'domain.metal','uint recoverable=0;\n    if(learned){','uint recoverable=0;\n    if(learned&&'+test+'){')

    mark='                    weight=domainArc(a,m,q,t,u,w);'
    M.edit(e,'domain.metal',mark,mark+"""
                    if(a.detail){
                        // Slot one is unused on a simple arc. Keep its kind
                        // zero so it never enters the representative list.
                        device float4 *info=a.detail+32+3*(2*j+1);
                        info[0]=float4(q,t,1-q,sqrt(q*(2-q)));
                        if(prior==2&&(old.size==1||(old.size==2&&old.truth==0xeeee))&&
                           !expectsMoment(smooth,prior,old,a,radius)){
                            float3 w0=0;float f0=domainArc(a,old,q,t,u,w0);
                            info[2]=float4(w0,f0);
                        }
                    }""")

def arc(z,values):
    # Reintegrate the exact same supplied rounded basis and mask in
    # double. Split only at real roots, classify one interior per interval.
    _,t,h,r=values
    a=t*h*z[5,:3]-.0003*z[8,:3]
    x=t*r*z[6,:3];y=t*r*z[7,:3]
    edges=z[13:13+int(z[11,3]),:3]
    roots=[0.,2*np.pi]
    for e in edges:
        A,B,C=e@x,e@y,e@a
        if abs(C)>=np.hypot(A,B):continue
        phi=np.arctan2(B,A);delta=np.arccos(-C/np.hypot(A,B))
        roots.extend([(phi-delta)%(2*np.pi),(phi+delta)%(2*np.pi)])
    roots=np.sort(roots)
    mid=(roots[1:]+roots[:-1])*.5
    seg=a+np.outer(np.cos(mid),x)+np.outer(np.sin(mid),y)
    bits=((seg@edges.T)>=0)@(1<<np.arange(len(edges)))
    return np.sum(np.diff(roots)[((int(z[12,3])>>bits)&1)==0])/(2*np.pi)

def explain(z,out):
    # Attribution is for the same instrumented launch. Compiler choices
    # may change the exact set in a second independent binary.
    raw=z[32:416].reshape(64,2,3,4)
    disputed=raw[(raw[:,0,1,3]==3)&(raw[:,0,2,3]==0)]
    weights=[];masses=[];distances=[];equal=0
    m=int(z[11,3])
    for positive,side in disputed:
        q=side[0];t=q[1]
        weights.append(positive[0,3])
        masses.append(arc(z,q))
        seg=positive[0,:3]
        distances.append(np.min(abs(z[13:13+m,:3]@seg))/np.linalg.norm(seg))
        ref=t*side[2,:3]-.0003*z[8,:3]
        equal+=int(side[2,3]==positive[0,3] and np.linalg.norm(ref-seg)<2e-7*np.linalg.norm(seg))
    out.update(priorSame=equal,prior=int(z[17,1]),oldMass=sum(weights),doubleMass=sum(masses),
               empty=sum(v==0 for v in masses),maxMargin=max(distances,default=0))

def assess(d,site,z,values,img):
    _,x,y,_,_=site
    L,scale=values
    need(L[3]==scale[3]==1,f'missing scale or output {L} {scale}')
    pixel=np.array(img.getpixel((x,y)))[:3]
    need(np.max(abs(display(L[:3])-pixel))<.51,'display mismatch')
    q,work=g.prepare(z)
    q.astype('<f8').tofile(d/'rays')
    subprocess.run([d/'ray'],cwd=d,check=True)
    hit=np.fromfile(d/'hits','<f8').reshape(-1,2)
    r=g.inspect(z,work,hit)
    need(r.get('rings',0)>0,'missing actual return')
    keep=work[0]
    omit=keep[:,1,3]!=2
    weights=keep[:,0,3,None]*keep[:,2,:3]/r['rings']
    bad=omit&(hit[2:2+len(keep),0]>=0)
    hw=omit&(keep[:,2,3]==0)
    out={s:r[s] for s in ('rings','samples','explicit','wrongActive','wrongBypass','delivered','materialDouble','dense','split')}
    explain(z,out)
    out['rgb']=vec(pixel)
    for name,failed in [('cpu',bad),('gpu',hw)]:
        correction=weights[failed].sum(0)
        changed=display(L[:3]-scale[:3]*correction)
        out[name+'Bad']=int(failed.sum())
        out[name+'Linear']=vec(correction)
        out[name+'Codes']=vec(changed-display(L[:3]))
        out[name+'RGB']=vec(np.rint(changed))
    return out

def main(d):
    cli=argparse.ArgumentParser()
    cli.add_argument('--table',type=Path)
    cli.add_argument('--modes',default='P64')
    args=cli.parse_args()
    fixed=set()
    for r in run.read(here/'progress_guard.csv'):
        if r['role']=='13':
            _,i,x,y,l,*_=r['mode'].split('-')
            fixed.add((int(i),int(x),int(y),int(l),0))
    fixed=sorted(fixed)
    g.targets=lambda:set(fixed)
    keys=args.modes.split()
    need(set(keys)<={'O64','P64'},'direct controls')
    p.prepare(d,SimpleNamespace(scene='second'),keys)
    frames=a.dynamic(run.load(d/'track.json'))
    run.put(d/'track.json',frames)
    g.build_cpu(d)
    states=sorted(set(s[0] for s in fixed))
    opts=' '.join('--save-frame '+str(i) for i in states)
    old={r.pop('mode'):r for r in run.read(args.table)} if args.table and args.table.exists() else {}
    for k in keys:
        src=p.exe(d,k).parent
        for repair in (False,True):
            label=('guarded' if repair else 'prior')+k
            e=d/label
            shutil.copytree(src,e)
            if repair:b.repair(e)
            g.install(e,lambda e:measure(e,fixed))
            out='review'+label
            raw=a.invoke(d,e,k,max(states)+1,out,opts)
            light={int(x[1]):np.array(x[2:],float).reshape(-1,2,4) for x in map(str.split,raw.splitlines()) if x and x[0]=='linear'}
            for i in states:
                vt.triangles(d,run.load(d/'sphere/scene.json'),frames[i])
                records=np.fromfile(d/out/('probe'+str(i)),'<f4').reshape(-1,432,4).astype(float)
                with Image.open(d/out/('%06d.png'%i)) as img:
                    for j,s in enumerate(fixed):
                        if s[0]!=i:continue
                        z,=[z for z in records if z[1,3]<=2 and tuple(z[0])==s[1:]]
                        name=label+'-'+'-'.join(map(str,s[:4]))
                        old[name]=assess(d,s,z,light[i][j],img)
                        log(name,old[name])
            shutil.rmtree(d/out)
            if args.table:M.table(args.table,old)

def scan(d,track,plate):
    """Separate unchanged native execution from the instrumented local mechanism check."""
    import io
    from PIL import ImageDraw
    track=tuple(track)
    need(track==tuple(range(8)),'expected original Kitchen motion')
    images=[p.capture(d,k,track,track) for k in ('P64','H64')]
    def image(key,i):
        with Image.open(io.BytesIO(images[key][i])) as im:return np.array(im.convert('RGB'),dtype='i2')
    old=None
    result=dict(changed=0,overOne=0)
    peaks={}
    for i in track:
        delta=image(1,i)-image(0,i)
        for kind,v in [('space',delta)]+([('motion',delta-old)] if old is not None else []):
            err=np.abs(v).max(axis=2)
            y,x=np.unravel_index(err.argmax(),err.shape)
            if kind=='space':
                result['changed']+=int((err>0).sum())
                result['overOne']+=int((err>1).sum())
            if kind not in peaks or err[y,x]>peaks[kind][0]:
                peaks[kind]=(int(err[y,x]),i,int(x),int(y))
        old=delta
    finite=p.f.finite;ref=finite.common.ref
    orig=ref.adapter
    src=orig();need('if not a.cpu:' in src,'CPU selector')
    ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    crops={}
    for kind in ('motion','space'):
        peak,i,x,y=peaks[kind]
        result[kind+'Peak']=peak
        result[kind+'Location']=f'{i} {x} {y}'
        ids=(i-1,i) if kind=='motion' else (i,)
        left=min(max(2,x-120),3598);top=min(max(2,y-120),1918)
        if not left<=x<left+240 or not top<=y<top+240:
            result[kind+'RGB']='outside guarded crop'
            continue
        if not all((j,left,top) in crops for j in ids):
            finite.ids=ids
            for j,r in finite.cycles(d,(left,top)).items():crops[j,left,top]=r
        frames=[];values=[]
        for j in ids:
            cpu=crops[j,left,top]
            images3=[image(k,j)[top:top+240,left:left+240] for k in range(2)]+list(cpu)
            values.extend(np.array([z[y-top,x-left] for z in images3]).ravel().astype(int))
            if plate and kind=='motion':
                im=Image.new('RGB',(768,329),'#121926');pen=ImageDraw.Draw(im)
                def text(x,y,s,size=16):pen.text((x,y),s,font=p.f.sf.font(size))
                text(8,8,f'Kitchen   ·   native 4K crops at ({left}, {top})   ·   state {j}',18)
                for k,label in enumerate(('Previous P','Guarded P','CPU Cycles, 512 paths')):
                    text(8+256*k,36,label)
                    im.paste(Image.fromarray(images3[k].astype('u1')),(8+256*k,62))
                text(8,305,'Largest change in the motion difference   ·   1:1 diagnostic   ·   0.8 seconds per state',14)
                frames.append(im)
        result[kind+'RGB']=' '.join(map(str,values))
        if frames:
            need(not plate.exists(),'use a new plate path')
            frames[0].save(plate,save_all=True,append_images=frames[1:],duration=800,loop=0)
    ref.adapter=orig
    log('native repair',result)
    return result

if __name__=='__main__':scratch.managed(main)
