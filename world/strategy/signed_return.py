"""Dynamic native receiver transfer, with disposable linear return diagnostics."""
import argparse, json, os, shutil, subprocess, sys
sys.dont_write_bytecode=True
import collective_return as cr
from collective_return import sb,run,common,scratch,np,scene,need,rms,log,edit

# First letter specifies ownership. h uses unspecified hardware ties,
# o replays all ordered candidates. The count is sites for d/r/g and
# conditional slices for t/f/s. Every slice pays up to five intersections
# plus all secondary lighting and sky.
def flags(k):
    path,kind,n=k[0],k[1],int(k[2:])
    base=f'--hard-rays --{"ordered" if path=="o" else "hardware"}-landings --shadow-opaque --surface-bounce {n} --donor-sky'
    if kind=='g':return base+' --return-patch 4'
    return base if kind=='d' else base+' --return-control '+str('rtfswcabj'.index(kind)+1)

def setup(d,diag=False):
    exe=d/'engine'
    if not exe.exists():run.build(exe)
    log('input',cr.comparison.fingerprint(run.inputs(scene)),'source',cr.comparison.fingerprint(run.files(exe)))
    if not (d/'op').exists():
        shutil.copytree(exe,d/'op')
        w=d/'op/world.metal'
        for key in ('irradiance','e'):
            s=w.read_text();i=s.index(';',s.index('float4 '+key+'=primaryIncident('))+1
            w.write_text(s[:i]+'return '+key+';'+s[i:])
    if not diag or (d/'linear').exists():return
    # Same camera and raster coordinate system. Return one signed float in the
    # four bytes of BGRA8, before receiver material, tone mapping or clipping.
    # Keep the tiny diagnostic crop in scratch. Never time this instrument.
    p=d/'linear';shutil.copytree(d/'op',p)
    w=p/'world.metal'
    for key in ('irradiance','e'):
        s=w.read_text();i=s.index(';',s.index('float4 '+key+'=primaryIncident('))+1
        w.write_text(s[:i]+f'''
    uint bits=as_type<uint>({key}.r+a.ambient.r*{key}.a);
    return float4((uint4(bits)>>uint4(16,8,0,24))&255u)/255.f;
'''+s[i:])
    edit(p/'conditional.metal','rrBits(RETURN_SEED^','rrBits(uint(a.shadowSize)^RETURN_SEED^')
    m=p/'world.mm'
    edit(m,'engine.update(poses[index],ed);double updated','engine.update(poses[index],ed);engine.a.shadowSize=i+1;double updated')
    edit(m,'enc.label=identify?', '''if(eye)[enc setScissorRect:MTLScissorRect{size_t(atoi(getenv("RX"))),size_t(atoi(getenv("RY"))),64,64}];
        enc.label=identify?''')
    s=m.read_text();a=s.index('    NSMutableData *bytes=',s.index('static void save(Texture t'));b=s.index('\n}',a)
    m.write_text(s[:a]+'''    NSMutableData *bytes=[NSMutableData dataWithLength:64*64*4];
    [t getBytes:bytes.mutableBytes bytesPerRow:64*4 fromRegion:MTLRegionMake2D(atoi(getenv("RX")),atoi(getenv("RY")),64,64) mipmapLevel:0];
    check([bytes writeToFile:path atomically:NO],@"linear crop");'''+s[b:])
    subprocess.run(['sh',p/'build.sh'],check=True)

def linear(d,src,index,xy,k,n,sequence=None):
    out=d/'linear-store'
    f=d/'repeat.json'
    f.write_text(json.dumps([run.load(src/'frames.json')[index]]*n if sequence is None else sequence))
    args=flags(k).split()
    info=subprocess.check_output([d/'linear/world',*args,'--scene',src/'scene.json','--out',out,
                            '--count',str(n),'--frames',f,*sum((['--save-frame',str(i)] for i in range(n)),[])],
                            env=dict(os.environ,RX=str(xy[0]),RY=str(xy[1])),text=True)
    run.verify_profile(args,info,run.load(src/'scene.json'))
    v=np.stack([np.fromfile(out/f'{i:06d}.png','<f4').reshape(64,64) for i in range(n)]).astype(float)
    shutil.rmtree(out)
    need(np.isfinite(v).all(),'invalid signed diagnostic')
    return v

def slot(d,fast,oriented=False):
    # Independent projected cap mass of the rectangle seen from the
    # displaced first launch, integrated over its x extent by Gauss.
    src,verts,_=cr.slot_scene(d)
    np.asarray(verts,'<f4').tofile(src/'vertices.bin')
    x,y=4/3840,-4/3840
    dist=5-.0003
    u,w=np.polynomial.legendre.leggauss(64)
    a=np.hypot(dist,.01*u-x)
    def ant(v,a=a):return v/(2*a*a*(a*a+v*v))+np.arctan(v/a)/(2*a**3)
    # Black side walls end one unit beyond the far shutters.
    top,bottom=(120-y)*dist/(dist+1),(-120-y)*dist/(dist+1)
    exact=.2*dist**2/np.pi*.01*(w@(ant(top)-ant(bottom)))
    log('narrow sky reference',exact)
    for k in (['oa4','ob4','oj4'] if oriented else ['of4'] if fast else ['od16','or16','ot4','of4','os4','ow4','oc4','or64','of16','os16']):
        samples=linear(d,src,2,(1888,1048),k,8 if fast else 128)[:,32,32]
        log('slot',k,'mean, delta, SE, sd, nonzero',samples.mean(),samples.mean()-exact,samples.std(ddof=1)/np.sqrt(len(samples)),samples.std(ddof=1),np.count_nonzero(samples))
        if k=='od16':need(not samples.any(),'historical miss changed')
        if k in ('of4','os4','of16','os16','ow4','oc4','oa4','ob4','oj4'):
            need((samples>0).any(),'missed gap')
            need(abs(samples.mean()-exact)<6*samples.std(ddof=1)/np.sqrt(len(samples))+exact*.04,'slot discrepancy')
    if fast:return
    for k in (('oa4','ob4','oj4') if oriented else ('of4','os4','ow4','oc4')):
        for i,expect in ((0,0),(3,.2),(4,0)):
            a=linear(d,src,i,(1888,1048),k,16)[:,32,32]
            log('closed/open',i,k,a.min(),a.max())
            need(np.max(abs(a-expect))<1e-5,'closed or open')
    # A third shutter crosses only part of the nominally clear gap. Pilot
    # geometry can miss it. Independent hardware correction must subtract it.
    packet=run.load(src/'scene.json');frames=run.load(src/'frames.json')
    ids=np.fromfile(src/'indices.bin','<u4').tolist()
    j=len(verts)
    verts.extend((xx,yy,0,0,0,-1,0,0) for yy in (0,130) for xx in (-.02,.02))
    packet['draws'].append(dict(first=len(ids),count=6,material=1,object=4))
    ids.extend(j+i for i in (0,2,1,2,3,1))
    np.asarray(verts,'<f4').tofile(src/'vertices.bin');np.asarray(ids,'<u4').tofile(src/'indices.bin')
    for f in frames:f['offsets'].append([0,0,0])
    (src/'scene.json').write_text(json.dumps(packet));(src/'frames.json').write_text(json.dumps(frames))
    # y=0 on the near blocker corresponds to this y on the far wall.
    yy=y-y*dist/(4-.0003)
    target=.2*dist**2/np.pi*.01*(w@(ant(yy-y)-ant(bottom)))
    for k in (('oa4','ob4','oj4') if oriented else ('of4','os4','ow4','oc4')):
        a=linear(d,src,2,(1888,1048),k,256)[:,32,32]
        log('overlap',k,target,a.mean(),a.std(ddof=1)/16,a.min(),a.max())
        need(abs(a.mean()-target)<6*a.std(ddof=1)/16+target*.04,'overlap expectation')

    # Replace the near screen with a unit emitter behind both shutters.
    packet['materials'].append(dict(packet['materials'][1],emissive=[1,0,0]))
    packet['draws'][-1]['material']=2
    (src/'scene.json').write_text(json.dumps(packet))
    # Restrict the emission to the gap by moving the plate behind both
    # shutters. At z=-1.01 its y=0 edge projects to yy. Its horizontal
    # extent covers the gap, its vertical extent covers every open ray.
    for j in range(len(verts)-4,len(verts)):verts[j]=(*verts[j][:2],-1.01,*verts[j][3:])
    np.asarray(verts,'<f4').tofile(src/'vertices.bin')
    yy=y-y*dist/(dist+.01)
    lower=dist**2/np.pi*.01*(w@(ant(yy-y)-ant(bottom)))
    emitted=dist**2/np.pi*.01*(w@(ant((120-y)*dist/(dist+.01))-ant(yy-y)))
    target=emitted+.2*lower
    for k in (('oa4','ob4','oj4') if oriented else ('oc4','ow4')):
        a=linear(d,src,2,(1888,1048),k,256)[:,32,32]
        log('hidden emission',k,target,a.mean(),a.std(ddof=1)/16)
        need(abs(a.mean()-target)<6*a.std(ddof=1)/16+target*.04,'positive residual')

def rotate(d):
    # Rotate just the enclosure, leaving the receiver and its basis fixed.
    src,v,_=cr.slot_scene(d)
    poses=run.load(src/'frames.json')
    for degrees in (45,90):
        angle=np.deg2rad(degrees)
        R=np.array([[np.cos(angle),np.sin(angle)],[-np.sin(angle),np.cos(angle)]])
        a=np.asarray(v,'<f4')
        a[4:,:2]=a[4:,:2]@R
        a.tofile(src/'vertices.bin')
        f=json.loads(json.dumps(poses))
        for p in f:
            for o in p['offsets']:o[:2]=np.array(o[:2])@R
        (src/'frames.json').write_text(json.dumps(f))
        for k in ('ot4','oc4','or16'):
            z=linear(d,src,2,(1888,1048),k,128)[:,32,32]
            log('rotated',degrees,k,z.mean(),z.std(ddof=1),np.count_nonzero(z))
    shutil.rmtree(src)

def orientation(d):
    slot(d,False,True)
    shutil.rmtree(d/'slot')
    src,v,_=cr.slot_scene(d)
    poses=run.load(src/'frames.json')
    packet=run.load(src/'scene.json')
    ix=np.fromfile(src/'indices.bin','<u4').tolist()
    for seam,angles in ((None,range(0,180,15)),('cross',(0,45,90)),('rim',(0,45,90))):
        # Preserve exact rectangle support. Split along a transverse or
        # parallel line, forcing discovery to confront nonphysical edges.
        verts=v.copy();ids=ix.copy();q=json.loads(json.dumps(packet))
        if seam:
            for obj in (1,2):
                a,b=(-500.,0.) if obj==1 else (0.,500.)
                x=[a,b] if seam=='cross' else [a,-.1 if obj==1 else .1,b]
                y=[-130.,0.,130.] if seam=='cross' else [-130.,130.]
                q['draws'][obj].update(first=len(ids),count=12)
                for xx,xx1 in zip(x,x[1:]):
                    for yy,yy1 in zip(y,y[1:]):
                        j=len(verts)
                        verts.extend((u,t,-1,0,0,-1,0,0) for t in (yy,yy1) for u in (xx,xx1))
                        ids.extend(j+i for i in (0,2,1,2,3,1))
        (src/'scene.json').write_text(json.dumps(q))
        np.asarray(ids,'<u4').tofile(src/'indices.bin')
        for angle in angles:
            r=np.deg2rad(angle)
            R=np.array([[np.cos(r),np.sin(r)],[-np.sin(r),np.cos(r)]])
            a=np.asarray(verts,'<f4')
            a[4:,:2]=a[4:,:2]@R
            a.tofile(src/'vertices.bin')
            f=json.loads(json.dumps(poses))
            for pose in f:
                for o in pose['offsets']:o[:2]=np.array(o[:2])@R
            (src/'frames.json').write_text(json.dumps(f))
            for k in ('oc4','oa4','ob4','oj4'):
                z=linear(d,src,2,(1888,1048),k,64)[:,32,32]
                log('sweep',seam,angle,k,z.mean(),z.std(ddof=1),sum(z>0),sum(z<0))
    # Translate both physical edges every state, crossing the central ray
    # and closing. Score independent linear mass through the whole tube.
    u,w=np.polynomial.legendre.leggauss(64)
    dist=5-.0003
    (src/'scene.json').write_text(json.dumps(packet))
    np.asarray(ix,'<u4').tofile(src/'indices.bin')
    for degrees in (30,90):
        r=np.deg2rad(degrees)
        R=np.array([[np.cos(r),np.sin(r)],[-np.sin(r),np.cos(r)]])
        a=np.asarray(v,'<f4')
        a[4:,:2]=a[4:,:2]@R
        a.tofile(src/'vertices.bin')
        x,y=np.array([4/3840,-4/3840])@R.T
        frames=[];ref=[]
        for phase in np.arange(120)*(2*np.pi/120):
            c=.2*np.sin(phase)
            h=.012*np.cos(3*phase)+.006
            f=json.loads(json.dumps(poses[2]))
            f['offsets'][1][:2]=([c-h,0]@R).tolist()
            f['offsets'][2][:2]=([c+h,0]@R).tolist()
            frames.append(f)
            b=np.hypot(dist,c+max(0,h)*u-x)
            def ant(t):return t/(2*b*b*(b*b+t*t))+np.arctan(t/b)/(2*b**3)
            ref.append(.2*dist**2/np.pi*max(0,h)*(w@(ant((120-y)*dist/(dist+1))-ant((-120-y)*dist/(dist+1)))))
        ref=np.asarray(ref)
        for k in ('or16','oc4','ob4','oj4'):
            z=linear(d,src,2,(1888,1048),k,len(ref),frames)[:,32,32]
            log('moving',degrees,k,'positive',sum(z[ref>0]>0),'of',sum(ref>0),
                'closed peak',max(abs(z[ref==0])),'RMS',rms(z-ref),rms(np.diff(z-ref)),'mean',z.mean(),ref.mean())
    shutil.rmtree(src)

def guide_cost(d):
    path=d/'guide-cost'
    shutil.copytree(d/'op',path)
    def patch(f):
        edit(f,'    bool guided=rrGuide(p+.0003f*g,n,g,t,v,a,scene,b,lp,rp);',
             '    bool guided=rrGuide(p+.0003f*g,n,g,t,v,a,scene,b,lp,rp);return float4(guided?1.f:0.f,0,0,0);')
    patch(path/'conditional.metal')
    for k in ('hb4','hj4'):
        run.MODES[k]=flags(k)
        log('pair discovery',k,common.split(path/'world',scene,None,k,8,d/('guide-only-'+k)))
    lin=d/'linear/conditional.metal'
    old=lin.read_text()
    try:
        patch(lin)
        for xy in ((2760,1680),(1888,1048)):
            for k in ('hb4','hj4'):
                a=linear(d,scene,31,xy,k,1)
                log('predicted pair fraction',k,xy,a.mean(),a.min(),a.max())
    finally:
        lin.write_text(old)
    for xy in ((2760,1680),(1888,1048)):
        for k in ('ha4','hb4','hj4','hb16','hj16'):
            a=linear(d,scene,31,xy,k,32)
            log('pair variance',xy,k,a.mean(),rms(a.std(0,ddof=1)),np.mean(a<0))

def discovery(d):
    # Forced diagnostic. Only write the number of narrow splits to RGB.
    path=d/'discovery'
    shutil.copytree(d/'op',path)
    def patch(f):
        edit(f,'        if(!gap||cut.y-cut.x>.08f){',
             '        sum.r+=float(gap&&cut.y-cut.x<=.08f);continue;\n        if(!gap||cut.y-cut.x>.08f){')
    patch(path/'conditional.metal')
    run.MODES['hc4']=flags('hc4')
    log('discovery pass',common.split(path/'world',scene,None,'hc4',8,d/'cut-only'))
    lin=d/'linear/conditional.metal'
    old=lin.read_text()
    try:
        patch(lin)
        for xy in ((2760,1680),(1888,1048)):
            a=linear(d,scene,31,xy,'hc4',8)
            log('sampled gap rate',xy,a.mean(),a.min(),a.max())
    finally:
        lin.write_text(old)

def variance(d):
    for xy in ((2760,1680),(1888,1048)):
        ref=linear(d,scene,31,xy,'hr256',64)
        avg=ref.mean(0)
        log('random hardware reference',xy,avg.mean(),rms(ref.std(0,ddof=1))/8)
        for k in ('hr4','hr16','ht4','hf4','hs4','hw4','hc4','hr64','hc16','hf16','hs16','od16','or16','of4'):
            a=linear(d,scene,31,xy,k,32)
            log('linear',xy,k,'delta, noise, RMS vs noisy means, negative',a.mean()-avg.mean(),rms(a.std(0,ddof=1)),rms(a-avg),np.mean(a<0))

modes=('hd16','hg16','hr4','hr16','ht4','hf4','hs4','hw4','hc4','hr64','hc16','or16','oc4')
guide_modes=('hd16','hr4','hc4','ha4','hb4','hj4','hr16','hb16','hj16')
def time(d,modes=modes):
    alltimes={k:[] for k in modes}
    for j,seq in enumerate((modes,modes[::-1])):
        for k in seq:
            run.MODES[k]=flags(k)
            out=d/f't{j}-{k}'
            q=run.invoke(d/'engine/world',scene,k,20,17,out)
            rows=run.read(out/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            shutil.rmtree(out)
            alltimes[k].extend(dt)
            log('time',k,dt.mean(),*[q[f] for f in ('gpu','update','encode','metal','rss','launch_first','power')])
    for k,v in alltimes.items():
        log('whole',k,np.mean(v),1000/np.mean(v),np.percentile(v,[95,99],method='higher'))
    for k in modes:
        log('op',k,common.split(d/'op/world',scene,None,k,8,d/f's-{k}'))
        shutil.rmtree(d/f's-{k}')

def plate(path,images):
    out=cr.Image.new('RGB',(1464,700),'#151d26')
    draw=cr.ImageDraw.Draw(out)
    font=cr.ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',19)
    middle=('Continued edges 4 slices','hj4') if 'hj4' in images else ('Fitted 4 slices','hf4')
    panels=[('Prior spiral 16','hd16'),('Random disk 16','hr16'),middle,('Selective 4 slices','hc4'),('Cycles 32 paths','ref')]
    for row,(x,y,label) in enumerate(((2680,1600,'road'),(3040,1720,'largest local motion error in the previous implementation'))):
        top=350*row
        draw.text((12,top+10),f'Truck Town   /   pose 31   /   native crop ({x}, {y})   /   {label}',font=font,fill='white')
        for i,(name,key) in enumerate(panels):
            left=12+i*289
            draw.text((left,top+38),name,font=font,fill='white')
            out.paste(cr.Image.fromarray(images[key][y:y+280,x:x+280].astype('u1')),(left,top+63))
    out.save(path,quality=95,subsampling=0)

def images(d,path=None,modes=modes):
    sb.ids=(31,32)
    ref=np.stack(list(sb.cycles(d,False).values()),axis=1)
    log('split',run.pair_rms((ref[1].astype(float)-ref[2])*.5))
    gallery={'ref':ref[0,0]}
    for k in modes:
        run.MODES[k]=flags(k)
        q=run.invoke(d/'engine/world',scene,k,2,31,d/k,sb.ids)
        shutil.rmtree(d/k)
        if path and k in ('hd16','hr16','hf4','hc4','hj4'):gallery[k]=q[31]
        e=np.stack([q[i] for i in sb.ids]).astype('i2')-ref[0]
        log('image',k,run.pair_rms(e),run.worst(run.tile(e)),run.worst(run.tile(e[1]-e[0])))

    if path:plate(path,gallery)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['pilot','slot','rotate','discovery','variance','time','images','orientation','guide_cost','guide_time','guide_images'])
    p.add_argument('--plate',type=run.Path)
    args=p.parse_args()
    setup(d,bool(set(args.actions)&{'pilot','slot','rotate','discovery','variance','orientation','guide_cost'}))
    for a in args.actions:
        if a in ('pilot','slot'):
            slot(d,a=='pilot')
            shutil.rmtree(d/'slot')
        elif a=='images':images(d,args.plate)
        elif a=='guide_time':time(d,guide_modes)
        elif a=='guide_images':images(d,args.plate,guide_modes)
        else:globals()[a](d)

if __name__=='__main__':sys.exit(scratch.managed(main))
