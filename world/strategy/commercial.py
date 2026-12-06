"""Executable paid host study. Use only temporary overlays of pinned Cycles."""
import sys
sys.dont_write_bytecode=True
import argparse,hashlib,json,os,shutil,time
from pathlib import Path
import hostexec as h,commercial_patch as patch,commercial_weight as weight
from hostexec import c,need,replace,np
from cycles_adopt import run,x,comparison,here

def adapter(base,adaptive=False):
    if base.name in ('fused','oldpair'):
        h.patch.flags['oldpair']=50
        return h.adapter(base,adaptive)
    s=h.positive.adapter(base,adaptive)
    if base.name in ('stock','forward'):return s
    # Same authored graph proof, but metallic and roughness remain arbitrary
    # live maps, the alpha/emission constraints do not change. No borrowed slots.
    guard=h.guard.split('def hx_bind')[0]
    guard=guard[:guard.index("        if (m.get('normal')")]+"""        if m.get('normal') or m.get('ior',1.5)!=1.5:raise RuntimeError('graph')
"""+guard[guard.index('        bs=o.data'):]
    s=replace(s,"    if not devices: raise RuntimeError('missing Metal')",
              "    if len(devices)!=1 or not devices[0].startswith('Apple M5 Pro'):raise RuntimeError('review device')")
    if base.name=='same':
        s=replace(s,'tints=[]','for lamp in lights:lamp.data.cycles.max_bounces=1023\ntints=[]')
        s=replace(s,'l.data.cycles.max_bounces!=1024','l.data.cycles.max_bounces!=1023')
    return replace(s,'for i in a.indices:\n    t0=time.perf_counter()',guard+'\nfor i in a.indices:\n    t0=time.perf_counter()')

def verify(k,r,cache):
    if k in ('forward','fused'):return h.verify(k,r,cache)
    text=(cache/'PSO_GENERIC.metal').read_text()
    need('aspect_terminal_miss(' in text and '#define __METALRT__' in text,'missing host branch')
    need(('hx_line(' in text)==(k in ('late','native') or k in weight.modes),'early support')
    if k in weight.modes:need('cm_drop' in text and 'hx_read(' in text,'missing pair')
    r['specialized']=hashlib.sha256(text.encode()).hexdigest()

def render(d,k,*args,**kwargs):
    return (h.render if k=='fused' else h.raw_render)(d,k,*args,**kwargs)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action')
    p.add_argument('scene',choices=['first','second','chess'])
    p.add_argument('--packet',type=Path)
    p.add_argument('--kinds',nargs='+',default=['stock','forward','native'])
    p.add_argument('--levels',nargs='+',default=['1','2','4','8','16','adaptive','32'])
    p.add_argument('--table',type=Path,required=True)
    p.add_argument('--plate',type=Path)
    a=p.parse_args()
    need(all(v in ('stock','forward','fused','material','native','late')+weight.modes for v in a.kinds),'mode')
    cache=Path(os.environ.get('ASPECT_DISPOSABLE_CYCLES_CACHE',d/'cache')).resolve()
    cache.mkdir(exist_ok=True)
    for flag in ('CYCLES_METAL_PROFILING','CYCLES_METAL_DEBUG','CYCLES_DEBUG_METAL_CAPTURE_KERNEL'):
        os.environ.pop(flag,None)
    os.environ.update(CYCLES_CACHE_PATH=str(cache),XDG_CACHE_HOME=str(cache),BLENDER_USER_CACHE=str(cache),
                      BLENDER_USER_CONFIG=str(d/'prefs'),TMPDIR=str(d),TMP=str(d),TEMP=str(d),PYTHONDONTWRITEBYTECODE='1')
    root=Path(x.blender).resolve().parents[1]/'Resources/4.5/scripts/addons_core/cycles/source'
    need(run.sha(Path(x.blender))==c.binary and c.fingerprint(root)==c.source,'unreviewed host')
    if a.scene=='chess':
        need(a.packet and not set(a.kinds)&{'fused','oldpair'},'public opaque Chess required, Fused unsupported')
        x.packet(d,'sponza',False,a.packet.resolve())
        x.box['chess']=x.box['sponza']
    else:x.packet(d,a.scene,False,None)
    packet=comparison.fingerprint(run.inputs(d/'sphere'))
    if a.scene=='chess':need(packet=='a9b4c78b916cbdcf83aba8bb44d4ca731e3311f57ec89f48deb73541d628c34b','chess drift')
    if a.scene!='chess':need(packet==run.read(here/f'native_{a.scene}.csv')[0]['packet'],'packet drift')
    rows={r.pop('mode'):r for r in run.read(a.table)} if a.table.exists() else {}
    def save():c.M.table(a.table,rows)
    c.adapter=adapter;c.profile=h.positive.profile;h.old.verify=verify
    try:
        for k in dict.fromkeys(['stock']+a.kinds):
            start=time.perf_counter()
            b=d/k;shutil.copytree(root,b/'source');(weight.install if k in weight.modes else patch.install)(b,k)
            ms=1000*(time.perf_counter()-start)
            key='source-'+k;f=c.fingerprint(b/'source')
            if key in rows:need((rows[key]['packet'],rows[key]['source'])==(packet,f),'source drift')
            else:rows[key]=dict(packet=packet,source=f,copyPatch=ms)
            for flag in (True,False):compile(adapter(b,flag),str(b/'run.py'),'exec')
        if a.action=='check':return
        if a.action=='warm':
            for k in a.kinds:
                r,z,_=render(d,k,'1',1,True,True)
                print(k,r['surfaceThreads'],r['shadowThreads'],z.mean(),flush=True)
            return
        if a.action=='audit':
            for k in a.kinds:
                need(k in weight.modes,'observer only')
                for n in a.levels:
                    r,z,_=render(d,k,n,2,True,True)
                    q=rows['audit-'+k+'-'+n]=dict(specialized=r['specialized'])
                    weight.check(q,z,n);save()
            return
        raise ValueError(a.action)
    finally:need(c.fingerprint(root)==c.source,'installed source changed')
if __name__=='__main__':sys.exit(c.scratch.managed(main))
