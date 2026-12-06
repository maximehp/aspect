"""Charge private native host overlays against stock and Forward. See HOST_EXEC.md."""
import sys
sys.dont_write_bytecode=True
import hashlib,json,os,re
import cycles_positive as positive
import cycles_adopt as c
import cycles_moment_patch as old
import hostexec_patch as patch
import hostexec_checks as checks
from cycles_adopt import np,replace,need
from pathlib import Path
original_verify=old.verify

# This is the closed graph accepted by this experiment. Unsupported input
# must stay on stock. Host constructors create the only permitted routes.
guard="""
def hx_validate():
    for d,(o,j) in zip(s['draws'],objects,strict=True):
        m=s['materials'][d['material']]
        if (m.get('normal') or m.get('mrTexture') or m.get('ior',1.5)!=1.5 or
            m['metallic'] not in (0,1) or not 0<=m['roughness']<=1 or
            (m.get('texture') and m['base'][:3]!=[1,1,1])):raise RuntimeError('unsupported graph')
        bs=o.data.materials[0].node_tree.nodes['Principled BSDF']
        if bs.distribution!='MULTI_GGX':raise RuntimeError('distribution')
        for name,v in {'IOR':1.5,'Alpha':1,'Specular IOR Level':.5,'Subsurface Weight':0,
                       'Transmission Weight':0,'Sheen Weight':0,'Coat Weight':0,'Anisotropic':0,
                       'Thin Film Thickness':0,'Thin Film IOR':1.33,'Diffuse Roughness':0}.items():
            q=bs.inputs[name]
            if q.is_linked or abs(q.default_value-v)>1.e-6:raise RuntimeError('unexpected '+name)
        if tuple(bs.inputs['Specular Tint'].default_value[:3])!=(1,1,1):raise RuntimeError('specular tint')
        if o.pass_index:raise RuntimeError('pass field unavailable')
hx_validate()
def hx_bind(f):
    for d,(o,j) in zip(s['draws'],objects,strict=True):
        m=s['materials'][d['material']]
        tex=bool(m.get('texture'))
        if not (ROUTE & (32 if tex else 16)):continue
        # Use the same float32 coefficient product as the pinned graph.
        # Textured input is restricted to a unit base multiplier.
        rgb=np.asarray(m['base'][:3],dtype='f4')*np.asarray(f['tint'][:3],dtype='f4')
        v=(*map(float,rgb),float(np.float32(m['roughness'])))
        if tuple(o.color)!=v:o.color=v
        tag=(1200 if tex else 1100)+int(m['metallic'])
        if o.pass_index!=tag:o.pass_index=tag
        if tuple(o.color)!=v or o.pass_index!=tag:raise RuntimeError('coefficient binding')
"""
def adapter(base,adaptive=False):
    s=positive.adapter(base,adaptive)
    if base.name in ('stock','forward'):return s
    route=patch.flags[base.name.removeprefix('audit_')]
    s=replace(s,"    if not devices: raise RuntimeError('missing Metal')",
              "    if len(devices)!=1 or not devices[0].startswith('Apple M5 Pro'):raise RuntimeError('review host layout')")
    s=replace(s,'tints=[]',f'for lamp in lights:lamp.data.cycles.max_bounces={512+route}\ntints=[]')
    s=replace(s,'l.data.cycles.max_bounces!=1024',f'l.data.cycles.max_bounces!={512+route}')
    s=replace(s,'for i in a.indices:\n    t0=time.perf_counter()',guard.replace('ROUTE',str(route))+
              '\nfor i in a.indices:\n    t0=time.perf_counter()')
    s=replace(s,'hx_validate()\ndef hx_bind','hx_start=time.perf_counter_ns()\nhx_validate()\nhx_validation=time.perf_counter_ns()-hx_start\nhx_updates=[]\ndef hx_bind')
    s=replace(s,'    for t in tints:', '    hx_start=time.perf_counter_ns()\n    hx_bind(f)\n    hx_updates.append(time.perf_counter_ns()-hx_start)\n    for t in tints:')
    return s+f"\nPath({str(base.parent / 'hx_bind.json')!r}).write_text(json.dumps([hx_validation,hx_updates]))\n"

raw_render=c.render
costs={}
def render(d,kind,level,*args,**kwargs):
    log=d/'hx_bind.json'
    log.unlink(missing_ok=True)
    # On later profile captures retain only the startup landmark and the
    # number of progress reports with or without optimized kernels.
    launch=c.subprocess.run
    status={}
    def inspect(*aa,**kw):
        r=launch(*aa,**kw)
        if aa and isinstance(aa[0],list) and '--debug-cycles' in aa[0] and r.stdout:
            progress=re.findall(r'(?m)^Fra:.*?Time:(\d+):([.\d]+).*?Rendered .*?Sample [^\n]+',r.stdout)
            lines=[v for v in r.stdout.splitlines() if v.startswith('Fra:') and 'Rendered ' in v and 'Sample ' in v]
            if progress:
                status.update(firstProgressSec=60*int(progress[0][0])+float(progress[0][1]),
                    progressLines=len(lines),optimizedLines=sum('Using optimized kernels' in v for v in lines))
        return r
    if len(args)>=3 and args[2]:c.subprocess.run=inspect
    try:row,z,w=raw_render(d,kind,level,*args,**kwargs)
    finally:c.subprocess.run=launch
    row.update(status)
    expected=os.environ.get('ASPECT_HOST_POWER')
    if expected:need(all(v.startswith(expected) for v in row['power'].split('/')),'power change, repeat this clock pair')
    if kind not in ('stock','forward'):
        validation,updates=json.loads(log.read_text())
        need(len(updates)==len(w),'binding clock count')
        samples=costs.setdefault((kind,level,z is not None),[])
        samples.append((validation,np.mean(updates)))
        row['validateMs'],row['bindMs']=np.mean(samples,axis=0)/1.e6
    return row,z,w

def verify(kind,row,cache):
    if kind=='forward':return original_verify(kind,row,cache)
    mode=kind.removeprefix('audit_')
    text=(cache/'PSO_GENERIC.metal').read_text()
    for mark in ('#define __METALRT__','hx_material(','hx_pre(','aspect_terminal_miss('):
        need(mark in text,'missing host specialization '+mark)
    need(('hx_contact(' in text)==(mode in patch.shared),'contact source')
    need(('#define ASPECT_AUDIT 1' in text)==kind.startswith('audit_'),'audit source')
    for mark,present in [('hx_flat(',mode in ('direct','countdirect')),('hx_prepare(',mode in patch.curves),
                         ('int4 leader=simd_broadcast_first(key)',mode in patch.cell),
                         ('hx_near(',mode in patch.proofs),
                         ('#define HX_COUNTS 1',mode!='countdirect' and mode.startswith(('count','traffic')))]:
        need((mark in text)==present,'wrong expression '+mark)
    row['specialized']=hashlib.sha256(text.encode()).hexdigest()

def install(base,kind):
    patch.install(base,kind)
    if sys.argv[1]!='check':return
    for adaptive in (False,True):
        code=adapter(base,adaptive)
        compile(code,str(base/'adapter.py'),'exec')
        need('use_soft_falloff' in code and 'max_bounces!=0' in code,'optical gate')
        if kind not in ('stock','forward'):
            need('hx_bind(f)' in code and 'review host layout' in code,'missing admission')
    if kind in ('stock','forward'):return
    mode=kind.removeprefix('audit_')
    root=base/'source/kernel'
    compaction=(root/'integrator/shadow_state_template.h').read_text()
    need(('ASPECT_COMPACT_COPY' in compaction)==(mode in patch.shared|patch.curves),'opaque slot ownership')
    need(512+patch.flags[mode]<=1024,'host selector range')

def main(d):
    c.adapter=adapter
    c.render=render
    c.install=install
    old.verify=verify
    c.profile=positive.profile
    c.regular=['stock','forward',*[k for k in patch.flags if k not in patch.proofs and not k.startswith(('count','traffic'))]]
    c.extra=[]
    c.images=checks.compare
    c.audit=checks.audit
    if sys.argv[1]=="peak":sys.argv[1]="images";c.images=checks.peak
    if sys.argv[1]=="resume":sys.argv[1]="images";c.images=checks.resume
    if sys.argv[1]=="primed":sys.argv[1]="images";c.images=checks.primed
    if sys.argv[1]=="stabilize":sys.argv[1]="images";c.images=checks.stabilize
    if sys.argv[1]=="smoke":sys.argv[1]="images";c.images=checks.smoke
    if sys.argv[1]=="images" and c.images==checks.compare and "forward" not in sys.argv:raise ValueError("include forward")
    c.audits=['audit_'+k for k in ('latehit','early','tile')]+list(patch.proofs)+['countcell','countsubset','countcurve','countkey','countdirect']+list(patch.traffic)
    if sys.argv[1] not in ('warm','time','images','audit','check'):raise ValueError('choose warm, time, images, audit, smoke or check')
    if '--kinds' not in sys.argv:raise ValueError('select --kinds explicitly')
    return c.main(d)
if __name__=='__main__':sys.exit(c.scratch.managed(main))
