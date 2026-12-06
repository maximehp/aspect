"""Primary patch transfer on public Truck Town. Freeze, measure, discard."""
from pathlib import Path
import argparse, json, shutil, sys
sys.dont_write_bytecode=True
import surface_bounce as sb
from surface_bounce import run,common,comparison,scratch,np,need,scene,log,rms,Image,ImageDraw,ImageFont

pairs=(31,48)
modes=('ordered','orderedFast','ceiling','native','four','broadcast','mass','moment','guard','orderedGuard')
def flags(k):
    order='ordered' if k.startswith('ordered') else 'ceiling' if k=='ceiling' else 'hardware'
    opaque='' if k=='ordered' else ' --shadow-opaque'
    patch={'broadcast':1,'mass':2,'moment':3,'guard':4,'orderedGuard':4}.get(k)
    return (f'--hard-rays --{order}-landings{opaque} --surface-bounce {4 if k=="four" else 16} --donor-sky'
            +(f' --return-patch {patch}' if patch else ''))
run.MODES.update({k:flags(k) for k in modes})

def edit(p,old,new,n=1):
    s=p.read_text()
    need(s.count(old)==n,old)
    p.write_text(s.replace(old,new))

def audit_shader(f):
    edit(f,'if(!share)return total/float(SURFACE_BOUNCE);','if(!share)return float4(0,1,1,1);')
    edit(f,'return surfaceIncident(p,normal,face,a,z,scene,beams);','return float4(1,1,0,1);')
    edit(f,'#if RETURN_PATCH == 1 || RETURN_PATCH == 4','return float4(1,0,1,1);\n#if RETURN_PATCH == 1 || RETURN_PATCH == 4')

def freeze(d):
    run.build(d/'engine')
    log('engine',comparison.fingerprint(run.files(d/'engine')),'inputs',comparison.fingerprint(run.inputs(scene)))
    # Return-only camera preserves the incoming float4, raster and output.
    # A separate colour diagnostic counts visible sharing and fallback.
    for variant in ('operation','coverage'):
        path=d/variant
        shutil.copytree(d/'engine',path)
        w=path/'world.metal';f=path/'family.metal'
        if variant=='operation':
            for key in ('irradiance','e'):
                s=w.read_text();i=s.index(';',s.index('float4 '+key+'=primaryIncident('))+1
                w.write_text(s[:i]+'return '+key+';'+s[i:])
        else:
            # Untimed visible coverage audit. Constant colours for full and
            # fallback. Include sky/background in neither count.
            audit_shader(f)
            for name in ('irradiance','e'):
                needle='float4 '+name+'=primaryIncident('
                s=w.read_text();i=s.index(';',s.index(needle))+1
                w.write_text(s[:i]+'return '+name+';'+s[i:])

def timeit(d):
    jobs=[('engine',k) for k in modes]
    pooled={job:[] for job in jobs}
    for j,seq in enumerate((jobs,jobs[::-1])):
        for v,k in seq:
            out=d/f't{j}-{v}-{k}'
            q=run.invoke(d/v/'world',scene,k,64,0,out)
            rows=run.read(out/'frames.csv')
            dt=np.diff([float(rows[0]['begin_us'])]+[float(r['done_us']) for r in rows])/1000
            log(v,k,'mean, GPU, update, encode, launch ms, Metal, RSS, power',dt.mean(),q['gpu'],q['update'],q['encode'],q['launch_first'],q['metal'],q['rss'],q['power'])
            pooled[v,k].extend(dt)
    for job,x in pooled.items():
        log(job,'pooled',np.mean(x),1000/np.mean(x),np.percentile(x,[95,99],method='higher'))
    for k in modes:
        log('split operation',k,common.split(d/'operation/world',scene,None,k,16,d/f's-operation-{k}'))
    return {k:np.mean(pooled['engine',k]) for k in modes}

def references(d):
    for ids in ((31,32),(48,49),()):
        sb.ids=ids
        for i,refs in sb.cycles(d,not ids).items():
            for j,v in enumerate(refs):Image.fromarray(v.astype('u1')).save(d/f"{'ref' if ids else 'crop'}{i}-{j}.png")

def images(d,plate):
    errors={k:[] for k in modes}
    def read(prefix,i):return np.stack([np.asarray(Image.open(d/f'{prefix}{i}-{j}.png').convert('RGB')) for j in range(3)])
    near=read('crop',31)
    log('road split',rms((near[1][sb.road].astype(float)-near[2][sb.road])*.5))
    gallery={}
    for i in pairs:
        ref=np.stack([read('ref',j) for j in (i,i+1)],axis=1)
        log('split',i,run.pair_rms((ref[1].astype(float)-ref[2])*.5))
        def capture(v,k):
            dest=d/f'c-{i}-{v}-{k}'
            q=run.invoke(d/v/'world',scene,k,2,i,dest,[i,i+1])
            shutil.rmtree(dest)
            return np.stack([q[i],q[i+1]])
        for k in ('moment','guard'):
            audit=capture('coverage',k)
            log('visible shared/full/retraced pixels',i,k,*[np.all(audit==rgb,axis=-1).sum() for rgb in ([255,0,255],[0,255,255],[255,255,0])])
        tiles={}
        for k in modes:
            a=capture('engine',k)
            if k=='ordered':base=a
            if k=='native':native=a
            if k=='broadcast':broadcast=a
            err=a.astype('i2')-ref[0]
            motion=err[1]-err[0]
            jumps=np.max(abs(ref[0,1].astype('i2')-ref[0,0]),axis=-1)>64
            log('motion range at >64-code physical changes',i,k,jumps.sum(),motion[jumps].min(),motion[jumps].max())
            tiles[k]=[run.tile(err),run.tile(motion)]
            pair=run.pair_rms(err)
            worst=list(map(run.worst,tiles[k]))
            errors[k].extend([*pair,*(t[0] for t in worst)])
            log(i,k,'RMS, worst, draws',pair,worst,[run.pair_rms(a.astype('i2')-r) for r in ref[1:]])
            for label,b in [('ordered',base)]+([('native',native)] if k in ('four','broadcast','mass','moment','guard','orderedGuard') else [])+([('broadcast',broadcast)] if k in ('mass','moment') else []):
                e=a.astype('i2')-b
                changes=np.max(abs(e),axis=-1)
                log('motion delta vs',label,(e[1]-e[0]).min(),(e[1]-e[0]).max())
                delta=[x-y for x,y in zip(tiles[k],tiles[label])]
                log('vs',label,run.pair_rms(e),changes.max(),(changes>32).sum(),'worst regression',list(map(run.worst,delta)))
            if i==31:
                errors[k].append(rms(a[0][sb.crop][sb.road].astype(float)-near[0][sb.road]))
                log('road',k,errors[k][-1])
            if plate and k in ('native','broadcast','moment','guard'):
                # Keep only one frame in memory per selected route.
                gallery[k]=a[0].copy()
        if plate:
            if i==31:
                road=[x[sb.crop].copy() for x in gallery.values()]+[near[0]]
            else:
                e=gallery['moment'].astype('i2')-ref[0,0]
                b=gallery['native'].astype('i2')-ref[0,0]
                _,x,y=run.worst(run.tile(e)-run.tile(b))
                log('plate regression tile',x,y)
                x=max(0,min(3560,x-80));y=max(0,min(1880,y-80))
                late=[v[y:y+280,x:x+280] for v in [*gallery.values(),ref[0,0]]]
                out=Image.new('RGB',(1472,750),'#151d26')
                draw=ImageDraw.Draw(out)
                font=ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',19)
                for row,(title,imgs) in enumerate([('Truck Town   /   native road crop, pose 31   /   256 reference paths per pixel',road),
                    (f'Pose 48   /   crop ({x}, {y}) around the largest local increase in RMS from native 16 to varying   /   32 reference paths per pixel',late)]):
                    top=12+row*370
                    draw.text((12,top),title,font=font,fill='white')
                    for j,(label,img) in enumerate(zip(('Hardware 16','Shared constant 16','Shared varying 16','Contact guard 16','Cycles'),imgs)):
                        left=12+j*292
                        draw.text((left,top+31),label,font=font,fill='white')
                        out.paste(Image.fromarray(img),(left,top+59))
                out.save(plate,quality=95,subsampling=0)

    return errors

def frontier(cost,errors):
    for k,target in errors.items():
        eligible=[name for name,observed in errors.items()
                  if name not in ('mass','moment') and np.all(np.array(observed)<=target)]
        best=min(eligible,key=cost.get,default=None)
        log('cheapest conventional at observed joint ceilings',k,best,cost.get(best))

def check_variation():
    # Central difference of a fixed visible donor area with a moving
    # receiver and rotating unit normal. No horizon or support changes.
    unit=lambda x:x/np.linalg.norm(x)
    n=np.array([0.,0.,1.])
    dn=np.array([.13,-.08,0.])
    dp=np.array([.08,-.04,.02])
    y=np.array([.3,-.2,2.])
    b=unit(np.array([.7,.1,-1.]))
    w=unit(y)
    derivative=dn@w/(n@w)+dp@(4*w-n/(n@w)-b/(b@w))/np.linalg.norm(y)
    def kernel(t):
        v=y-t*dp
        return -(unit(n+t*dn)@v)*(b@v)/(v@v)**2
    h=1e-5
    need(abs((kernel(h)-kernel(-h))/(2*h*kernel(0))-derivative)<1e-9,'fixed support derivative')

def slot_scene(d):
    # Primary sees sky only through the gap between two black shutters.
    # Black sides close the remaining directions. Move the whole box away
    # for the open-sky test. No sky can reach a donor with positive albedo.
    root=d/'slot';root.mkdir()
    verts=[];indices=[];draws=[]
    def sheet(points,obj):
        j=len(verts)
        verts.extend((*p,0,0,-1,0,0) for p in points)
        draws.append(dict(first=len(indices),count=6,material=int(obj!=0),object=obj))
        indices.extend(j+i for i in (0,2,1,2,3,1))
    sheet([(x,y,4) for y in (-6,8) for x in (-6,9)],0)
    for obj,interval in enumerate(((-500,0),(0,500)),1):
        sheet([(x,y,-1) for y in (-130,130) for x in interval],obj)
    for r in (-120,120):
        sheet([(x,r,z) for z in (-2,5) for x in (-121,121)],3)
        sheet([(r,y,z) for z in (-2,5) for y in (-121,121)],3)
    np.asarray(indices,'<u4').tofile(root/'indices.bin')
    mats=[dict(base=[c,c,c,1],roughness=.8,metallic=0,cutoff=-1,emissive=[0]*3) for c in (1,0)]
    (root/'scene.json').write_text(json.dumps(dict(materials=mats,draws=draws)))
    gaps=[(.1,-.1,0),(0,600,0),(-.01,.01,0),(-600,600,2000),(.1,-.1,0)]
    poses=[dict(eye=[0,0,0],forward=[0,0,1],right=[1,0,0],up=[0,.5625,0],
                lights=[dict(position=[0,0,1],power=[0]*3)],tint=[1]*3,ambient=[.2]*3,
                offsets=[[x,0,0] for x in (0,l,r,b)]) for l,r,b in gaps]
    (root/'frames.json').write_text(json.dumps(poses))
    return root,verts,gaps

def fixture(d):
    check_variation()
    root,verts,gaps=slot_scene(d)
    for slope in (False,True):
        v=np.asarray(verts,'<f4')
        if slope:v[:4,3:6]=[.96,0,-.28]
        v.tofile(root/'vertices.bin')
        for k in ('native','broadcast','mass','moment','guard'):
            out=d/f'slot-{slope}-{k}'
            q=run.invoke(d/'engine/world',root,k,len(gaps),0,out,range(len(gaps)))
            values=[int(q[i][1080,1920,0]) for i in range(len(gaps))]
            log('slot',slope,k,values)
            need(values[0]==values[-1]==0 and 0<values[-2],'closed or open sky failure')
            if not slope:need(0<values[1]<values[3] and values[2]==0,'review partial and missed slot')
            if k in ('mass','moment'):
                expected=int(common.ref.display(np.array(.2*1.04*(.64 if slope else 1.))))
                need(abs(values[-2]-expected)<=1,'open sky cosine mass')
            shutil.rmtree(out)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['time','images','fixture'])
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    freeze(d)
    costs=timeit(d) if 'time' in a.actions else None
    if 'fixture' in a.actions:fixture(d)
    if 'images' in a.actions:
        references(d)
        errors=images(d,a.plate)
        if costs:frontier(costs,errors)

if __name__=='__main__':sys.exit(scratch.managed(main))
