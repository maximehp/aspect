"""The public Sponza expansion screen. All captures use native sampling."""
import sys,shutil
sys.dont_write_bytecode=True
from collective import (Path,argparse,exe,options,run,stages,timing,comparison,need,scratch,M,
                        log,np,f,csv)
import collective_fan,external_ray as x
cap=' --collective-limit 524288'

def score(row,a,b):
    values=[*run.pair_rms(a),run.worst(run.tile(a))[0],run.worst(run.tile(a[1]-a[0]))[0],
            *run.pair_rms(b),abs(b).max()]
    row.update(zip('spatial motion tile tileMotion crop cropMotion cropPeak'.split(),np.round(values,6)))

def images(d,modes,rows,plate,edges=False):
    # For a peak on the upper image border, take all four extra rows
    # from below it. Keep the same native film, integer extraction and
    # sample counts. No shift of the camera or ray origins.
    code=x.replace(x.adapter(False),'    r.border_max_y=1-(y-2.25)/2160',
        '    r.border_max_y=1-(y-2.25)/2160\n    if y==0:r.border_max_y=1;r.border_min_y=1-243.75/2160')
    (d/'cycles.py').write_text(code)
    full=x.cycles(d,16,False,reference=True) if not edges else None
    u,v=x.box['sponza']
    refs={};patches={};blink={}
    if not edges:
        crop=x.cycles(d,64,False,clip=(u,v),reference=True)
        rows['split']={}
        score(rows['split'],(full[:,1].astype('f4')-full[:,2])/2,(crop[:,1].astype('f4')-crop[:,2])/2)
        blink['Cycles CPU 128']=crop[:,0]
    for k in modes:
        a=np.stack(list(run.invoke(exe(d,k),d/'sphere',k,4,0,d/('img'+k),(0,1)).values()))
        shutil.rmtree(d/('img'+k))
        if k in ('N64','H64','W64'):
            title={'N64':'Previous method 36','H64':'Snap42_8','W64':'Warp32'}[k]
            blink[title]=a[:,v:v+240,u:u+240].copy()
        if k.startswith('N'):refs[k[1:]]=a
        row=rows[k]
        if not edges:score(row,a.astype('f4')-full[:,0],a[:,v:v+240,u:u+240].astype('f4')-crop[:,0])
        if k[1:] in refs:
            b=refs[k[1:]]
            t=abs(a.astype('i2')-b).max(-1)
            j=tuple(map(int,np.unravel_index(t.argmax(),t.shape)))
            row.update(peak=t[j],changed=int((t>0).sum()),changed32=int((t>32).sum()),
                       site=' '.join(map(str,[j[0],j[2],j[1]])),rgb=' '.join(map(str,np.r_[b[j],a[j]])))
            if k in ('F64','H64','T64'):
                pose,y,z=j;left=max(2,min(3598,z-120));top=0 if y<2 else max(2,min(1918,y-120))
                if not (0<=z-left<240 and 0<=y-top<240):
                    log('extreme outside guarded crop',k,j)
                    continue
                key=(pose,left,top)
                if key not in patches:patches[key]=x.cycles(d,256,False,(left,top),True,poses=(pose,))[0]
                cpu=patches[key]
                need(0<=z-left<240 and 0<=y-top<240,'extreme outside guarded crop')
                ref=cpu[:,y-top,z-left]
                row['cpu']=' '.join(map(str,ref.ravel()))
                if plate:paint(plate,k,j,b[pose,top:top+240,left:left+240],a[pose,top:top+240,left:left+240],cpu[0],z-left,y-top)
            if k=='D64' and row['site']==rows.get('F64',{}).get('site') and rows.get('F64',{}).get('cpu'):
                row['cpu']=rows['F64']['cpu']
            if k=='K64' and 'fused' in refs:
                t=abs(a.astype('i2')-refs['fused'])
                row.update(packedPeak=t.max(),packedChanged=int((t>0).any(-1).sum()))
        if k=='F64':refs['fused']=a
        if k=='H64':refs['snap']=a
        if k=='W64' and 'snap' in refs:
            t=abs(a.astype('i2')-refs['snap'])
            row.update(peakH=t.max(),changedH=int((t>0).any(-1).sum()),vsH=round(float(np.mean(t.astype('f4')**2,dtype='f8'))**.5,7))
        if k=='A64':refs['hardware']=a
        if k[1:]=='64' and 'hardware' in refs:
            t=abs(a.astype('i2')-refs['hardware'])
            row.update(vsA=round(float(np.mean(t.astype('f4')**2,dtype='f8'))**.5,7),
                       peakA=t.max(),changedA=int((t>0).any(-1).sum()),largeA=int((t>32).any(-1).sum()))
        log('image',k,row)
    if plate and not edges and 'Warp32' in blink:
        # Lossless, native crop. Playback deliberately holds each state.
        frames=[]
        for pose in range(2):
            panel=f.Image.new('RGB',(1008,342),'#101827')
            pen=f.ImageDraw.Draw(panel)
            pen.text((12,10),f'Sponza   /   state {pose}   /   two-state diagnostic, 1 second per state',font=f.sf.font(20),fill='white')
            pen.text((12,39),'Native 4K at 1:1   /   240 px crop at (1800, 960)   /   display exposure unchanged',font=f.sf.font(16),fill='#b8cee3')
            for j,title in enumerate(['Previous method 36','Snap42_8','Warp32','Cycles CPU 128']):
                dx=12+249*j
                pen.text((dx,68),title,font=f.sf.font(17),fill='white')
                panel.paste(f.Image.fromarray(blink[title][pose]),(dx,94))
            frames.append(panel)
        dest=plate.with_name(plate.stem+'-motion.png')
        frames[0].save(dest,save_all=True,append_images=frames[1:],duration=1000,loop=0)
        with f.Image.open(dest) as im:
            need(im.n_frames==2,'motion encoding')
            for i,frame in enumerate(frames):
                im.seek(i)
                need(im.info['duration']==1000 and im.convert('RGB').tobytes()==frame.tobytes(),'motion decode')

def paint(path,k,j,p,q,r,x,y):
    n=['F64','H64','T64'].index(k)
    im=f.Image.open(path).convert('RGB') if n and path.exists() else f.Image.new('RGB',(960,735),'#101827')
    pen=f.ImageDraw.Draw(im)
    pen.rectangle((0,90+215*n,959,89+215*(n+1)),fill="#101827")
    def label(u,v,t,size=17):pen.text((u,v),t,font=f.sf.font(size),fill='#e4effd')
    label(16,12,'Native 4K   /   Sponza   /   largest change from method 36 per route',22)
    h=90+n*215
    label(16,h,k+'   '+{'F64':'Fused','H64':'Oriented fan','T64':'Eight rings'}[k])
    label(16,h+33,f'Pose {j[0]}   ({j[2]}, {j[1]})')
    for m,(title,a) in enumerate(zip(['Previous 36','Candidate','Cycles CPU, 512 paths'],[p,q,r])):
        u=259+228*m;label(u,56,title)
        l=max(0,min(x-85,70));t=max(0,min(y-85,70))
        im.paste(f.Image.fromarray(a[t:t+170,l:l+170]),(u,h))
        pen.rectangle((u+x-l-4,h+y-t-4,u+x-l+4,h+y-t+4),outline='#e5b94a')
        label(u,h+174,'RGB  '+' '.join(map(str,a[y,x])),15)
    im.save(path)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('time','images','stages','audit','edges'))
    p.add_argument('--packet',type=Path)
    p.add_argument('--warp',type=Path,help='write supplemental paired clocks and stages before image scoring')
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--plate',type=Path)
    p.add_argument('--modes',default='N16 S16 F16 D16 N64 S64 A64 V64 I64 J64 P64 F64 H64 G64 K64 B64 C64 D64 T64 U64')
    p.add_argument('--prior-policy',action='store_true')
    a=p.parse_args()
    modes=a.modes.split()
    if a.warp:
        need(a.action=='images' and 'F64' in modes and 'H64' in modes,'supplement needs fused and fan images')
        if 'W64' not in modes:modes.append('W64')
    x.packet(d,'sponza',False,a.packet)
    run.build(d/'engine')
    if a.prior_policy:
        import persistent
        persistent.prior_policy(d/'engine')
        persistent.host(d/'engine/world')
    run.put(d/'track.json',run.load(d/'sphere/frames.json'))
    f.binary=exe
    f.domain_ids={k[0]:36 for k in modes if k[0]!='S'}
    collective_fan.install(d,modes)
    rows={}
    if a.table.exists() and a.action in ('time','images','edges'):
        with a.table.open() as h:rows={r.pop('mode'):r for r in csv.DictReader(h)}
    for k in modes:
        flags=options(k)
        run.MODES[k]=flags+(cap if '--collective ' in flags else '')
        code=comparison.fingerprint(run.files(exe(d,k).parent))
        need(rows.setdefault(k,dict(build=code))['build']==code,'source drift')
    if a.warp:
        controls=['F64','W64','H64']
        measured=timing(d,controls,range(4))
        for k,v in stages(d,controls,4,cap).items():
            m=k.split('-')[0]
            measured[m].update({'phase_'+name:z for name,z in v.items()})
            measured[m]['build']=rows[m]['build']
        M.table(a.warp,measured)
        rows['W64'].update({k:v for k,v in measured['W64'].items() if not k.startswith('phase_')})
    if a.action=='time':
        for k,row in timing(d,modes,range(4)).items():rows[k].update(row)
    if a.action in ('images','edges'):images(d,modes,rows,a.plate,a.action=='edges')
    if a.action=='stages':rows=stages(d,modes,4,cap)
    if a.action=='audit':
        import collective_audit
        rows=collective_audit.audit(d,modes,(0,1),cap)
    M.table(a.table,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
