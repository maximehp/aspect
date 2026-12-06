"""Compile paid-hit survivor rules into temporary native World builds."""
import sys
sys.dont_write_bytecode=True
import argparse,re,shutil
from pathlib import Path
import progress as p,progress_build as b,progress_audit as a,policy_audit as pa
from progress import M,np,run,log,need,scratch,comparison
here=Path(__file__).parent
# paid contact probes, neighborhood selection, direct streaming, compact issue, economics
plans=dict(F=(6,1,1,1,0),O=(6,1,1,0,0),W=(8,0,1,0,0),P=(4,0,1,0,1),L=(6,0,1,0,0),X=(24,0,1,0,1),U=(24,0,1,0,1),J=(4,0,1,0,1),A=(0,0,0,0,0),R=(2,0,1,0,1),Q=(24,1,1,0,1),B=(0,0,0,0,0),C=(2,0,0,0,0),D=(6,0,0,0,0),E=(6,0,1,0,0),
           I=(6,1,1,0,0),K=(6,1,1,1,0),M=(6,1,1,1,1),T=(6,0,1,1,1),
           V=(6,0,1,0,1),Y=(2,0,1,1,0),Z=(2,0,1,0,0))
base=p.exe
def custom(k):return k[0] in "dej" or (k[0] not in "ugsq" and k[0].upper() in plans) or k[0].upper()=='H' and k[1:]!='64'
def exe(d,k):
    if k[0] in ('d','g','q','e','s','j','u'):return d/('stopped'+k)/'world'
    return d/(('surviveCluster' if k[0]=='a' else 'survive')+k.upper())/'world' if custom(k) else base(d,k)
def transform(e,k):
    n=int(k[1:])
    need(1<=n<=256,'supported rule length')
    root=e/'domain.metal'
    h=e/'domain.h'
    s=h.read_text()
    h.write_text(s[:s.index('    void bankBuild(')]+(here/'survivor_bank.h').read_text().replace('SURVIVOR_COUNT',str(n))+s[s.index('    void compile('):])
    M.edit(e,'world.mm','policy==4&&emitterCount==64,@"progress needs 36/64 and policy 4"',f'policy==4&&emitterCount=={n},@"wrong survivor rule"')
    defines=''.join(f'#define {x} {v}\n' for x,v in zip('PROBES INFORMED STREAM_FACE COMPACT ECONOMIC'.split(),plans.get({"d":"F","e":"O","j":"O"}.get(k[0],k[0].upper()),(2,0,0,0,0))))
    s=root.read_text()
    s=s[:s.index('// For the outside-cap spiral')]+defines+(here/'survivor_face.metal').read_text()+(here/'survivor.metal').read_text()+s[s.index('inline float3 domainResponse('):]
    i=s.index('    uint2 skip=0;\n    if(g.primaryClear')
    s=s[:i]+'''    if(g.primaryClear&&!shape&&!a.inside)return surviving(scene,g,a,radius,light,m);
'''+s[s.index('    #pragma clang loop unroll(disable)',i):]
    name='O' if k[0] in 'ej' else k[0].upper()
    import survivor_lower as lower
    if name=='H':s=lower.legacy(s)
    if name in ('X','U','Q'):s=lower.adaptive(s)
    if name=='W':s=lower.spread(s)
    if name in ('L','U'):s=lower.fused(s)
    if name in ('A','J','P'):
        M.edit(e,'beams.metal','    uint domainId;','    uint domainId,sampleID;')
        M.edit(e,'world.metal','    beams.domainId=1+','    beams.sampleID=uint(h.clip.x)+3840*uint(h.clip.y);\n    beams.domainId=1+')
        mark='inline uint chooseSite('
        s=s.replace(mark,(here/'survivor_draw.metal').read_text()+mark)
        mark='    publishContact(g,light,lead,strength);'
        s=s.replace(mark,mark+'\n    return (sum+sampleRemaining(scene,g,a,light,m,live))/float(EMITTER_COUNT);')
    if name=='P' or k[0]=='a':s=lower.cluster(e,s,n)
    if name=='F' or k[0]=='d':s=lower.lanes(s,n)
    if k[0]=='d':s=lower.adaptive_rule(s)
    if name in ('R','O','F') or k[0] in 'dej':
        # Same full rule at all complete and incomplete readers.
        s=s.replace('if(smooth&&(shape==1','if(false&&smooth&&(shape==1')
        s=s.replace('remap=shape==2;','remap=false;')
        M.edit(e,'policy.metal','#define REDUCE_MATERIAL 1','#define REDUCE_MATERIAL 0')
    if name=='Q' and n>64:
        M.edit(e,'policy.metal','for(uint j=0;j<32;j++){\n        float x=M_PI_F*((j+.5f)/32)',
               f'for(uint j=0;j<{n//2};j++){{\n        float x=M_PI_F*((j+.5f)/{n//2})')
        M.edit(e,'policy.metal','return sum/32;',f'return sum/{n//2};')
        s=s.replace('?.0025f:.02f','?.0025f:.0025f')
    root.write_text(s.replace('        if((skip[j>>5]>>(j&31))&1u)continue;',''))
def prepare(d,args,modes):
    for k in modes:
        need(k[0] in (set(plans)|set('SGNHadegijqsu')) and k[1:] in ('8','16','32','64','128','256'),'unknown layout '+k)
    controls=['G'+k[1:] if k[0] in 'gq' else 'S'+k[1:] if k[0] in 'su' else k
              for k in modes if not custom(k)]
    track,xy=p.prepare(d,args,list(dict.fromkeys(controls)))
    for k in modes:
        if k[0] in 'su':
            import survivor_guard
            e=exe(d,k).parent
            shutil.copytree(d/'engine',e)
            survivor_guard.patch(e,True,k[0]=="u")
            run.MODES[k]=run.MODES["S"+k[1:]]
        if k[0]=='q':
            import survivor_lower as lower
            e=exe(d,k).parent
            shutil.copytree(d/'G',e)
            lower.ordinary_cluster(e,int(k[1:]))
            run.MODES[k]=run.MODES['G'+k[1:]]
        if k[0]=='g':
            e=exe(d,k).parent
            shutil.copytree(d/'G',e)
            m='lo=min(lo,v);hi=max(hi,v);pilot+=v*.25f;'
            M.edit(e,'source_controls.metal',m,m+'if(!any(lo>0)||!all(hi-lo<=.08f*hi))break;')
            run.MODES[k]=run.MODES[k.upper()]
        if not custom(k):continue
        e=exe(d,k).parent
        if not e.exists():
            shutil.copytree(d/'engine',e)
            b.patch(e,'response');b.repair(e)
            transform(e,k)
            if k[0] in 'ej':
                import survivor_guard
                survivor_guard.patch(e,False,k[0]=="j")
            pa.build(e)
        run.MODES[k]=p.p.options('M'+k[1:])+(' --empty-history' if k[0].islower() and k[0] not in 'adej' else '')
    p.exe=a.exe=exe
    if args.radius!=1:
        for path in (d/'track.json',d/'sphere/frames.json'):
            frames=run.load(path)
            for f in frames:
                for light in f['lights']:light['radius']*=args.radius
            run.put(path,frames)
    return track,xy
def write(args,name,rows):
    if args.table:M.table(args.table.with_name(args.table.stem+'_'+name+'.csv'),rows)
def main(d):
    t=argparse.ArgumentParser(description=__doc__)
    t.add_argument('scene',choices=('town','second','first','sponza'))
    t.add_argument('--packet',type=Path)
    t.add_argument('--modes',default='')
    t.add_argument('--audit',default='')
    t.add_argument('--stages',default='')
    t.add_argument('--images',default='')
    t.add_argument('--show',default='')
    t.add_argument('--spot',default='')
    t.add_argument('--plate',type=Path)
    t.add_argument('--radius',type=float,default=1)
    t.add_argument('--table',type=Path)
    t.add_argument('--frames',type=int,default=8)
    t.add_argument('--orders',type=int,choices=(1,2),default=2)
    t.add_argument('--audit-frames',type=int,default=2)
    t.add_argument('--still',type=int)
    args=t.parse_args()
    modes=args.modes.split()
    union=list(dict.fromkeys((args.modes+' '+args.audit+' '+args.stages+' '+args.images).split()))
    need(not any(k[0] in 'ejsu' for k in args.audit.split()),'use survivor_guard_check.py for filtered visibility')
    track,xy=prepare(d,args,union)
    rows={r.pop('mode'):r for r in run.read(args.table)} if args.table and args.table.exists() else {}
    for k in union:
        sha=comparison.fingerprint(run.files(exe(d,k).parent))
        rows.setdefault(k,dict(scene=args.scene,build=sha,radius=args.radius))
        need(rows[k]['scene']==args.scene and rows[k]['build']==sha and float(rows[k]['radius'])==args.radius,'configuration drift')
    receipt={}
    p.p.verify_receipts(receipt)
    if args.still is not None:
        need(len(modes)==1 and args.still in track and args.plate and not args.plate.exists(),'expected one mode and a new PNG')
        i=track.index(args.still)
        files=run.invoke(exe(d,modes[0]),d/'sphere',modes[0],i+1,0,d/'out',[i],frames=d/'track.json',paths_only=True)
        shutil.copyfile(files[i],args.plate);return
    p.timing(d,args,modes,track,rows,receipt)
    if args.stages:write(args,'stages',a.stages(d,args.stages.split(),args))
    if args.audit:
        import survivor_audit
        write(args,'audit',survivor_audit.measure(d,args.audit.split(),args))
    if args.images:
        import survivor_images
        write(args,'images',survivor_images.measure(d,args.images.split(),args,xy))
if __name__=='__main__':scratch.managed(main)
