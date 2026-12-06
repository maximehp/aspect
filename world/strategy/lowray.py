"""Native low-sample hard-ray comparisons. See LOWRAY_RUN.md."""
import argparse,os,shutil,sys
from pathlib import Path
sys.dont_write_bytecode=True
import execution as x,execution_schedule as ex
from execution import M,s,p,scratch,need,here
from payable import np,run
variants='SUBIAEDRCTPF'
filtered='DRCTPF'
def exe(d,k):return d/('engine' if k[0]=='S' else 'low'+k[0])/'world'
def flags(k):
    return s.p.p.options('S'+k[1:])+('' if k[0] in 'SU' else ' --emitter-method 1')
def patch(e,v):
    def h(a,b):M.edit(e,'world.mm',a,b)
    def m(a,b):M.edit(e,'world.metal',a,b)
    if v=='S':return
    if v=='U' or v in filtered:
        ex.ordinary(e,'u',1)
        ex.compact(e)
    if v=='U':return
    h('void update(NSDictionary *f,const Edit &ed){','unsigned lowTick=0; Frame lowOld{};\n    void update(NSDictionary *f,const Edit &ed){')
    h('a.ambient=vec(f[@"ambient"]);','a.lampOptions[0].x=float(++lowTick);a.ambient=vec(f[@"ambient"]);')
    opt=dict(EDGE=int(v in 'RCPF'),HISTORY=int(v in 'TP'),FIT=int(v!='C'),RIS=int(v=='I'),ADAPT=int(v in 'AE'),EARLY=int(v=='E'),FILTER=int(v in filtered))
    tags=''.join('#define LR_'+k+' '+str(n)+'\n' for k,n in opt.items())
    M.edit(e,'beams.metal','struct BeamReader {',tags+'struct BeamReader {')
    M.edit(e,'beams.metal','    device const HitBatch *b;','    device const HitBatch *b; uint pixel,tick; device uint *low;')
    M.edit(e,'finite.metal','value=conventionalSource(scene,g,masked,a,seed);','value=conventionalSource(scene,g,masked,a,light);')
    (e/'source_controls.metal').write_text((here/'lowray.metal').read_text())
    if v not in filtered:
        m('#if SOURCE_METHOD>=23\n    beams.domainId=1+', '    beams.pixel=uint(h.clip.x)+3840*uint(h.clip.y);beams.tick=uint(a.lampOptions[0].x);\n#if SOURCE_METHOD>=23\n    beams.domainId=1+')
        return
    temporal=bool(opt['HISTORY'])
    h('id<MTLBuffer> records,masks;', 'id<MTLBuffer> records,masks,prevLow,nextLow;')
    h('masks=[dev newBufferWithLength:4 options:MTLResourceStorageModePrivate];','''masks=[dev newBufferWithLength:NSUInteger(W)*H*BYTES options:MTLResourceStorageModePrivate];
            prevLow=[dev newBufferWithLength:HIST options:MTLResourceStorageModePrivate];
            nextLow=[dev newBufferWithLength:HIST options:MTLResourceStorageModePrivate];
            check(prevLow&&nextLow,@"history");
            deliver=compute(@"lowResolve");'''.replace('BYTES','64' if opt['EDGE'] else '32').replace('HIST','NSUInteger(W)*H*32' if temporal else '4'))
    h('[e setTexture:owners atIndex:0];','''[e setBuffer:prevLow offset:0 atIndex:10];[e setBuffer:nextLow offset:0 atIndex:11];
            [e setBytes:&lowOld length:sizeof(lowOld) atIndex:12];
            [e setTexture:owners atIndex:0];''')
    h('        return cb;\n    }\n','        lowOld=a;std::swap(prevLow,nextLow);return cb;\n    }\n')
    d=e/'world.metal';src=d.read_text()
    i=src.index('kernel void executeLight(');j=src.index('    if(!owner.read',i)
    head=src[i:j]
    src=src[:j]+'''    if(!owner.read(xy).x)return;
    uint id=xy.x+3840*xy.y;
    BeamReader g={atlas,vertices,indices,starts,batches};
    g.pixel=id;g.tick=uint(a.lampOptions[0].x);g.low=visible;
    ExecPoint v=points[id];
    device LowObs *obs=reinterpret_cast<device LowObs *>(visible)+2*id;
    for(uint i=0;i<uint(a.lightCount);++i){
        obs[i]={};
        sphereResponse(scene,g,false,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].xyz,
            v.p,v.n,normalize(a.eye.xyz-float3(v.p)),v.plane,v.diffuse,v.f0,v.aa);
    }
}
'''+(here/'lowray_filter.metal').read_text().replace('LOW_HEAD',head.replace('executeLight','lowResolve').replace('uint2 xy [[thread_position_in_grid]]','device const LowPast *previous [[buffer(10)]], device LowPast *next [[buffer(11)]],constant Frame &old [[buffer(12)]],uint2 xy [[thread_position_in_grid]]'))
    d.write_text(src)
    if v=='F':
        # Price contacts in the geometry fragment, leaving only the resolve.
        m('device ExecPoint *receivers [[buffer(28)]],','device ExecPoint *receivers [[buffer(28)]],device uint *low [[buffer(29)]],')
        h('[enc setFragmentBuffer:records offset:0 atIndex:28];','[enc setFragmentBuffer:records offset:0 atIndex:28];[enc setFragmentBuffer:masks offset:0 atIndex:29];')
        h('for(auto op:{deferred,deliver})if(op){','for(auto op:{deliver})if(op){')
        t=d.read_text()
        for line in t.splitlines():
            if 'if(!quad_is_helper_thread())receivers[' not in line:continue
            m(line,line+'''
        if(!quad_is_helper_thread()){
            uint xy=uint(h.clip.x)+3840u*uint(h.clip.y);
            beams.pixel=xy;beams.tick=uint(a.lampOptions[0].x);beams.low=low;
            ExecPoint w=receivers[xy];
            for(uint i=0;i<uint(a.lightCount);++i){
                reinterpret_cast<device LowObs *>(low)[2*xy+i]={};
                sphereResponse(scene,beams,false,i,a.light[i].xyz,a.lampOptions[i].w,a.power[i].xyz,
                    w.p,w.n,normalize(a.eye.xyz-float3(w.p)),w.plane,w.diffuse,w.f0,w.aa);
            }
        }''')
def prepare(d,a,modes):
    track,xy=s.p.p.prepare(d,a,[])
    for v in dict.fromkeys(k[0] for k in modes):
        need(v in variants,'bad mode '+v)
        if v=='S':continue
        e=d/('low'+v)
        shutil.copytree(d/'engine',e)
        patch(e,v)
        s.pa.build(e)
    for k in modes:
        need(int(k[1:]) in (1,2,4,8,16,32,64,128,256),'bad width')
        run.MODES[k]=flags(k)
    s.p.exe=exe
    return track,xy
def main(d):
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('scene',choices=['town','second','first','sponza'])
    a.add_argument('--packet',type=Path)
    a.add_argument('--modes',required=True)
    a.add_argument('--table',type=Path)
    a.add_argument('--orders',type=int,default=2,choices=[1,2])
    a.add_argument('--frames',type=int,default=4)
    a.add_argument('--still',type=int)
    a.add_argument('--plate',type=Path)
    a.add_argument('--screen',action='store_true')
    a.add_argument('--show',default='S1 D1 R1')
    a.add_argument('--focus',type=int,nargs=2)
    a.add_argument('--images',action='store_true')
    a.add_argument('--counts',action='store_true')
    a.add_argument('--stages',action='store_true')
    a=a.parse_args();modes=a.modes.split()
    p.install()
    track,xy=prepare(d,a,modes)
    rows={r.pop('mode'):r for r in run.read(a.table)} if a.table and a.table.exists() else {}
    receipt={}
    s.p.p.verify_receipts(receipt)
    for k in modes:
        sha=s.comparison.fingerprint(run.files(exe(d,k).parent))
        rows.setdefault(k,dict(scene=a.scene,build=sha,radius=1))
        need(rows[k]['scene']==a.scene and rows[k]['build']==sha,'configuration drift')
    if a.still is not None:
        need(len(modes)==1 and a.plate and not a.plate.exists(),'fresh output and one mode')
        j=track.index(a.still);k=modes[0]
        src=run.invoke(exe(d,k),d/'sphere',k,j+1,0,d/'out',[j],frames=d/'track.json',paths_only=True)
        return shutil.copyfile(src[j],a.plate) and None
    if a.screen or a.images or a.counts or a.stages:
        import lowray_check as c
        return c.measure(d,a,xy,modes,rows)
    s.p.timing(d,a,modes,track,rows,receipt)
if __name__=='__main__':raise SystemExit(scratch.managed(main))
