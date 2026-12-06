"""In-process extension to the pinned Cycles comparison, with private overlays."""
import sys,re
sys.dont_write_bytecode=True
import cycles_adopt as c
import cycles_moment_patch as p
import sphere_lights,cycles_moment_checks
from cycles_adopt import replace
original=c.adapter
def adapter(base,adaptive=False):
    s=original(base,adaptive)
    if base.name not in ('defaultbranch','legacy'):
        s=sphere_lights.explicit(s,disk=base.name in ('diskbranch','disk'))
    if base.name in p.modes or base.name in p.terminal.names or base.name=='forward':
        code=(201+p.modes.index(base.name) if base.name in p.modes else
              301+p.terminal.names.index(base.name) if base.name in p.terminal.names else 1024)
        s=replace(s,'tints=[]',f'for lamp in lights:lamp.data.cycles.max_bounces={code}\ntints=[]')
        s=replace(s,"    if not devices: raise RuntimeError('missing Metal')",
                    "    if len(devices)!=1 or not devices[0].startswith('Apple M5 Pro'):raise RuntimeError('review scheduler')")
    else:code=1024
    s=replace(s,'    bpy.context.view_layer.update()',"""    if len(lights)!=2 or r.resolution_x!=3840 or r.resolution_y!=2160 or c.max_bounces!=0 or c.use_denoising or c.sample_clamp_direct or c.sample_clamp_indirect or not c.use_light_tree or not scene.view_layers[0].use_pass_combined:raise RuntimeError('review the direct packet')
    if any(f['ambient']) or scene.render.film_transparent or c.use_adaptive_sampling!=bool(ADAPT) or not bg.inputs[1].default_value==1:raise RuntimeError('world or adaptive mode')
    if any(m.get('transmission',0) or m.get('cutoff',-1)>=0 or any(m.get('emissive',[])) or m.get('emissiveTexture') for m in s['materials']):raise RuntimeError('unreviewed material')
    if any(l.data.type!='POINT' or not l.data.cycles.use_multiple_importance_sampling or l.data.shadow_soft_size<=0 or l.data.cycles.max_bounces!=ROUTE for l in lights):raise RuntimeError('lamp route')
    layer=scene.view_layers[0]
    if any(getattr(layer,n) is True for n in dir(layer) if n.startswith('use_pass_') and n not in ('use_pass_combined','use_pass_cryptomatte_accurate')) or len(layer.aovs) or len(layer.lightgroups):raise RuntimeError('extra output')
    bpy.context.view_layer.update()""".replace('ADAPT',repr(adaptive)).replace('ROUTE',str(code)))
    return s
stock_profile=c.profile
def profile(row,s,n):
    # Optional queue compaction can disappear with shorter paths. A
    # malformed existing line must still fail the upstream parser.
    if not re.search(r'(?m)^integrator_compact_shadow_states\b',s):
        row['compactLineAbsent']=1
        s+='\nintegrator_compact_shadow_states 0 0 0 0 0\n'
    stock_profile(row,s,n)
    # Keep the ordinary forward-light path separate from next-event work.
    events=re.findall(r'(?m)^(integrator_\w+)\s+(\d+)\s+(\d+)\s+\d+\s+([.\d]+)\s+[.\d]+',s)
    row['integratorMs']=sum(float(t)*1000/n for _,_,_,t in events)
    row['forwardThreads']=sum(int(v) for k,v,_,_ in events if k=='integrator_shade_light')
    row['forwardMs']=sum(float(t)*1000/n for k,_,_,t in events if k=='integrator_shade_light')

def main(d):
    if sys.argv[1] not in ('warm','check','time','images','repeat','branch','algebra','counts','arccount','terminalproof','proofrepeat'):raise ValueError('choose warm, check, time, images, repeat, branch, algebra, counts, arccount, terminalproof or proofrepeat')
    c.adapter=adapter
    c.install=p.install
    c.profile=profile
    action=sys.argv[1]
    if action in ('branch','algebra','counts','arccount','terminalproof','proofrepeat'):
        sys.argv[1]='images'
        kinds=(['branch','diskbranch','defaultbranch','legacy','disk'] if action=='branch' else p.modes[:10])
        if action=='counts':kinds=p.modes[15:19]
        if action=='arccount':kinds=['admission','sign','learncount']
        if action in ('terminalproof','proofrepeat'):kinds=['guardcheck','stock','forward']
        sys.argv.extend(['--kinds',*kinds])
        c.images=getattr(cycles_moment_checks,action)
    else:
        c.images=cycles_moment_checks.compare
        if '--kinds' not in sys.argv:sys.argv.extend(['--kinds','stock','spatial','total','pick','safe','sum'])
    c.regular=['stock','spatial','legacy','disk','forward']+p.modes+p.terminal.names
    if action in ('terminalproof','proofrepeat'):c.regular.append('guardcheck')
    c.extra=[]
    c.audits=[]
    return c.main(d)
if __name__=='__main__':sys.exit(c.scratch.managed(main))
