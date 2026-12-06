"""Postselected physical controls, all input renders remain disposable."""
from reach_frames import *
from PIL import Image,ImageDraw,ImageFont
sites={'town':[(1761,1357),(1211,1446)],'second':[(1917,1116),(2173,902)]}
modes=['H','o','pu','tr','trw']
def cpu(d,name):
    M.f.finite.ids=(0,)
    ref=M.f.finite.common.ref
    src=ref.adapter();need('if not a.cpu:' in src or "c.device='CPU'" in src,'CPU selector')
    ref.adapter=lambda:src.replace('if not a.cpu:',"c.device='CPU'\nif False:")
    for x,y in sites[name]:
        a,b,c=M.f.finite.cycles(d,(x-120,y-120))[0]
        log(name,x,y,'Cycles',a[120,120],b[120,120],c[120,120])
        yield a
def main(d):
    p=argparse.ArgumentParser();p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();data={}
    for name in sites:
        root=d/name;root.mkdir()
        M.setup(root,name,['N64'],a.src)
        data[name]=[[] for _ in sites[name]]
        for k in modes:
            e=root/k;shutil.copytree(root/'engine',e);patch(e,k)
            run.MODES[k]=flags(64,k)
            v=run.invoke(e/'world',root/'sphere',k,1,0,root/('im'+k),[0],frames=root/'track.json')[0]
            for (x,y),row in zip(sites[name],data[name]):
                log(name,x,y,k,v[y,x]);row.append(v[y-120:y+120,x-120:x+120].copy())
    log('GPU_CAPTURE_DONE')
    im=Image.new('RGB',(1516,1188),'#132333');draw=ImageDraw.Draw(im)
    font=lambda n:ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',n)
    def label(x,y,t,n=18,color='white'):draw.text((x,y),t,font=font(n),fill=color)
    label(24,18,'Compiling partial visibility     /     openings recovered and errors introduced',27)
    label(24,60,'Native 3840 × 2160, direct finite illumination, pose 0. Each detail shows 59 × 59 original pixels enlarged. Values are the central RGB pixel.')
    for j,t in enumerate(('Hardware rays','Previous contours','Reduced predicates','Signed residual','Projected residual','Cycles CPU')):
        label(24+248*j,105,t,21)
    i=0
    for name in sites:
        for (x,y),row,z in zip(sites[name],data[name],cpu(d/name,name)):
            top=147+248*i;i+=1
            label(24,top-9,('Truck Town' if name=='town' else 'Country Kitchen')+f'    ({x}, {y})',15,'#a9dce3')
            for j,v in enumerate(row+[z]):
                left=24+248*j
                patchim=Image.fromarray(v[91:150,91:150].astype('uint8')).resize((216,216),Image.Resampling.NEAREST)
                im.paste(patchim,(left+10,top+11))
                draw.rectangle((left+110,top+111,left+125,top+126),outline='#54eac6')
                draw.rectangle((left+10,top+198,left+145,top+227),fill='#132333')
                label(left+17,top+202,'   '.join(map(str,v[120,120].astype(int))),15)
    label(24,1148,'World uses 64 nominal directions per emitter. Cycles uses two independent 256-path renders with different pixel filtering and material response. Selected failures, internal review.',16)
    im.save(a.out,optimize=True)
if __name__=='__main__':sys.exit(scratch.managed(main))
