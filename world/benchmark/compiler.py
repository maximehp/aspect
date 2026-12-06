"""Two-factor World comparison on external interiors. Emits aggregates, discards scratch."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
import common, comparison, reference as ref, run, scratch
from run import np, need

ROOMS = ('first', 'second')
IDS = (0, 1, 31, 32)
N = 64
EXT = ref.W/'third-party'
SOURCE = Path(__file__).resolve()


def emit(label, **data):
    print(json.dumps(dict(kind=label, **data), allow_nan=False), flush=True)
    return data


def lifetime(rows,poses,limit,max_code,optical=False):
    """Retrospective diagnostic. Restrict to tested compiler routes with paired checks."""
    for room in sorted({r['room'] for r in rows}):
        scores = {}
        for row in rows:
            if row['room']!=room or 'mean_ms' not in row or row['mode'] in ('query','bound_geometry','combined','geometry'):
                continue
            k = row['mode']
            if (row['plan'] or {}).get('tolerance' if optical else 'max_bound',0)>limit:
                continue
            controls = [r for r in rows if r['room']==room and r['mode']==k]
            pairs = [r for r in controls if 'delta_peak' in r]
            replay = [r for r in controls if 'pixels' in r]
            if (sorted(r['pair'] for r in pairs)!=list(common.PAIRS)
                    or max(max(r['delta_peak']) for r in pairs)>max_code
                    or len(replay)!=1 or any(replay[0]['pixels'])):
                continue
            m = row['mean_ms']
            scores[k] = m['launch_first']+(poses-1)*m['after_first']
        emit('diagnostic',room=room,poses=poses,**{('optical_limit' if optical else 'geometry_limit'):limit},
             peak_code_limit=max_code,
             predicted_total_ms=scores,lowest_sampled_cost=min(scores,key=scores.get) if scores else None,
             caution='Retrospective only. Four images and two changes cannot prove equivalent quality. '
                     'Assumes one load with the same warm costs and no new compilation. Ignore small gaps.')


def grid(errors, efforts):
    need(errors and all(math.isfinite(e) and e >= 0 for e in errors), 'nonnegative finite error')
    need(efforts and set(efforts) <= {1, 2}, 'supported efforts 1, 2')
    need(len(set(errors)) == len(errors) and len(set(efforts)) == len(efforts), 'duplicate coordinate')
    run.MODES['merge'] = run.MODES['legacy']+' --math-effort 2 --math-error 0 --math-merge-only'
    modes = ['legacy', 'query', 'merge']
    for effort in efforts:
        for e in errors:
            k = f'E{effort}@{e or 0}'
            run.MODES[k] = f"{run.MODES['legacy']} --math-effort {effort} --math-error {e}"
            modes.append(k)
    return modes


def optical_grid(errors):
    need(errors and len(set(errors))==len(errors)
         and all(math.isfinite(e) and e>=0 for e in errors),'distinct nonnegative optical errors')
    # E1 does no error-dependent rewrite. Keep one control and always test E2 at zero.
    run.MODES['generic'] = run.MODES['legacy']+' --full-camera'
    modes = ['legacy','generic']
    for effort, e in [(1,0),(2,0)]+[(2,e) for e in errors if e]:
        k = f'O{effort}@{e:g}'
        need(k not in modes,'optical error labels collide')
        run.MODES[k] = run.MODES['legacy']+f' --optical-effort {effort} --optical-error {e}'
        modes.append(k)
    g = ' --math-effort 2 --math-error 0'
    run.MODES['geometry'] = run.MODES['legacy']+g
    run.MODES['bound_geometry'] = run.MODES['O1@0']+g
    run.MODES['combined'] = run.MODES['O2@0']+g
    return modes+['geometry','bound_geometry','combined']


def operation_counts(exe,scene,k,root):
    key = 'count-'+k
    run.MODES[key] = run.MODES[k]+' --optical-counts'
    try:
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            dest = Path(tmp)/'count'
            run.invoke(exe,scene,key,N,0,dest)
            info = ref.load(dest/'optical.json')
            need(info['counts'] and info['shade_calls']>0,'missing optical counters')
            return {p:info[p] for p in ('shade_calls','specialized_calls','field_calls','field_reads','bounded_skips','blocked_ggx')}
    finally:
        del run.MODES[key]


def sequence_error(left,right,budget):
    # Histograms of maximum channel displacement per pixel, including every
    # adjacent transition. Keep only the previous signed difference in memory.
    hist = np.zeros((2,511),np.int64)
    previous = None
    peak = 0
    location = None
    for i in range(len(left)):
        delta = run.rgb(right[i]).astype('i2')-run.rgb(left[i])
        for j,x in enumerate([delta] if previous is None else [delta,delta-previous]):
            a,b,c = np.abs(x).transpose(2,0,1)
            codes = np.maximum(np.maximum(a,b),c).ravel()
            hist[j] += np.bincount(codes,minlength=511)
            if j==0 and codes.max()>peak:
                peak=int(codes.max())
                y,x=divmod(int(codes.argmax()),delta.shape[1])
                location=[i,x,y]
        previous=delta
    return dict(peak=[int(np.flatnonzero(h)[-1]) for h in hist],peak_frame_xy=location,
                changed=[int(h[1:].sum()) for h in hist],
                above=[int(h[math.ceil((j+1)*budget)+1:].sum()) for j,h in enumerate(hist)],
                observations=[int(h.sum()) for h in hist])


def check_sequence(root,scene,modes):
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        def store(k):
            return run.invoke(root/'build/world',scene,k,N,0,Path(tmp)/k,range(N),paths_only=True)
        exact=store('O2@0')
        def repeat(k,first):
            # This penultimate pose exposed intermittent edge differences.
            # Check the same prefix again. One agreement cannot prove stability.
            i=N-2
            second=run.invoke(root/'build/world',scene,k,i+1,0,Path(tmp)/(k+'-repeat'),[i])[i]
            d=second.astype('i2')-run.rgb(first[i])
            y,x,_=np.unravel_index(np.abs(d).argmax(),d.shape)
            emit('prefix_repeat',room=scene.name,mode=k,frame=i,
                 peak=int(np.abs(d).max()),pixels=int(np.any(d!=0,axis=-1).sum()),
                 xy=[int(x),int(y)] if np.any(d) else None)
        repeat('O2@0',exact)
        for k in ['legacy','O1@0']+[m for m in modes if m.startswith('O2@') and m!='O2@0']:
            test=store(k)
            repeat(k,test)
            e=float(k.split('@')[1]) if k.startswith('O2@') else 0
            emit('sequence',room=scene.name,mode=k,versus='O2@0',
                 **sequence_error(exact,test,e))
            if k=='legacy':
                base=test
                continue
            if k=='O1@0':
                emit('sequence',room=scene.name,mode=k,versus='legacy',**sequence_error(base,test,0))
                for p in base.values():
                    p.unlink()
            for p in test.values():
                p.unlink()


def references(root, scene):
    # Redirect Blender's verbose output. The script and every draw are checked again below.
    command = [sys.executable, ref.HERE/'common.py', scene, root, 'draw', '--spp', '16']
    with tempfile.TemporaryFile(mode='w+t') as log:
        proc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        if proc.returncode:
            log.seek(0)
            raise RuntimeError(log.read()[-2400:])
    subprocess.run([sys.executable, EXT/'run.py', scene, 'fast', 'capture',
                    root/('godot-'+scene.name), '--poses', ','.join(map(str,range(33))),
                    '--save', ','.join(map(str,IDS))], check=True)


def godot(root, scene, hashes):
    d = root/('godot-'+scene.name)
    m = ref.load(d/'receipt.json')
    need(m['inputs']==hashes and m['poses']==list(range(33)) and m['tier']=='fast' and
         m['mode']=='capture' and m['exit']==0, 'Godot inputs')
    src = {p.name:ref.sha(p) for p in (EXT/'player').iterdir() if p.is_file() and not p.name.startswith('.')}
    need(m['source']==src, 'Godot adapter changed')
    for i in IDS:
        need(ref.sha(d/f'{i:06d}.png')==m['png'][str(i)], 'Godot capture checksum')
    return d, m['binary_sha256']


def load_refs(root, scene, hashes):
    refs = {}
    for i in common.PAIRS:
        pair, m = ref.checked(root/f'{scene.name}{i}.npy', hashes, i)
        events = m['events']
        need(events[0]['script']==ref.sha(ref.W/'review/cycles.py') and
             sorted((e['frame'],e['seed'],e['spp']) for e in events if 'seed' in e) ==
             [(k,s,16) for k in (i,i+1) for s in (2031,2032)], 'Cycles settings')
        noise = (pair[1].astype('i2')-pair[2])*.5
        emit('reference', room=scene.name, pair=i, blender=events[0]['version'],
             digest=m['digest'], half_rms=run.pair_rms(noise))
        refs[i] = pair
    return refs


def payback(candidate,control):
    """Model compiler-only premiums under repeated warm pose updates. No runtime policy."""
    saved = [a['after_first']-b['after_first'] for a,b in zip(control,candidate,strict=True)]
    premium = float(np.mean([b.get('build_ms',0)-a.get('build_ms',0)
                             for a,b in zip(control,candidate,strict=True)]))
    gain = float(np.mean(saved))
    result = dict(extra_build_ms=premium,warm_saved_ms=gain,faster_runs=sum(x>0 for x in saved),
                  poses_to_repay=math.ceil(max(premium,0)/gain) if gain>0 else None)
    if all('launch_first' in q for q in candidate+control):
        extra = float(np.mean([b['launch_first']-a['launch_first']
                               for a,b in zip(control,candidate,strict=True)]))
        result.update(extra_launch_first_ms=extra,
                      total_frames_to_repay=1+math.ceil(max(extra,0)/gain) if gain>0 else None,
                      saving_ms_at_frames={n:(n-1)*gain-extra for n in (240,14400,144000)})
    return result


def time_modes(root, scene, hashes, modes, repeats, binary):
    exe = root/'build/world'
    samples = {k:[] for k in modes}
    plan = {}
    costs = []
    for trial in range(repeats):
        for k in (modes if trial%2==0 else reversed(modes)):
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                dest = Path(tmp)/'clock'
                counters = {}
                q = run.invoke(exe,scene,k,N,0,dest,counters=counters)
                q['submitted'] = counters
                rows = run.read(dest/'frames.csv')
                end = np.array([float(r['done_us']) for r in rows])
                ts = np.diff(np.r_[float(rows[0]['begin_us']),end])/1000
                need(set(counters)=={'submitted_map_triangles','map_draws'}, 'missing map counters')
                if k.startswith('O') or k in ('combined','bound_geometry'):
                    info = ref.load(dest/'optical.json')
                    effort,error={'bound_geometry':'O1@0','combined':'O2@0'}.get(k,k)[1:].split('@')
                    need(info['effort']==int(effort) and math.isclose(info['tolerance'],float(error),rel_tol=1e-6),
                         'wrong optical cell')
                    q['build_ms'] = info.pop('build_ms')
                    q['compiler_update_ms'] = info.pop('update_ms')/N
                    q['other_times'] = {key:info.pop(key) for key in list(info) if key.endswith('_ms')}
                    if k in ('combined','bound_geometry'):
                        geometry=ref.load(dest/'math.json')
                        q['build_ms']+=geometry.pop('build_ms')
                        info['geometry']=geometry
                    need(plan.setdefault(k,info)==info, 'unstable optical plan '+k)
                if k.startswith('E') or k in ('merge','geometry'):
                    info = ref.load(dest/'math.json')
                    if k.startswith('E'):
                        effort,error=k[1:].split('@')
                        need(info['effort']==int(effort) and math.isclose(info['tolerance'],float(error),rel_tol=1e-6)
                             and info['max_bound']<=info['tolerance'], 'wrong grid cell or exceeded geometry budget')
                    q['build_ms'] = info.pop('build_ms')
                    q['compiler_update_ms'] = info.pop('update_ms')/N
                    need(plan.setdefault(k,info)==info, 'unstable plan '+k)
                q['samples'] = ts
                samples[k].append(q)
    controls = [q for s in samples.values() for q in s]
    cfg = dict(clock=comparison.CLOCK, count=N, scene=scene.name, inputs=hashes, flags=run.MODES)
    ctx = comparison.baseline(cfg,samples['legacy'][0],'legacy')
    device = samples['legacy'][0]['device']
    ac = all("from 'AC Power'" in p for q in controls for p in q['power'])
    if not ac or any(q['device']!=device for q in controls) or not binary.startswith('c7cccbf8fb143e34'):
        ctx = None
    emit('comparison',room=scene.name,device=device,ac=ac,godot_capture_binary=binary,
         historical_ms_fps=dict(zip(('previous_auto','earlier_fast','godot_fast'),
                                     [(v,1000/v) for v in ctx])) if ctx else None,
         qualification='Historical clocks only. Different optics and sync. See BASELINES.md.'
                       if ctx else 'No validated historical comparison for this setup. Re-establish clocks.')
    control = np.mean([q['mean'] for q in samples['legacy']])
    for k,qs in samples.items():
        ts = np.concatenate([q['samples'] for q in qs])
        need(all(q['submitted']==qs[0]['submitted'] for q in qs),'submission changed')
        avg = float(np.mean(ts))
        mean = {key:float(np.mean([q[key] for q in qs])) for key in
                ('first','after_first','launch_first','process','gpu','update','encode','wait',
                 'build_ms','compiler_update_ms') if key in qs[0]}
        for key in qs[0].get('other_times',{}):
            mean[key] = float(np.mean([q['other_times'][key] for q in qs]))
        split = common.split(exe,scene,None,k,N,root/('split-'+scene.name+'-'+k))
        counts = operation_counts(exe,scene,k,root) if k.startswith('O') or k in ('combined','bound_geometry') else None
        costs.append(emit('cost',room=scene.name,mode=k,flags=run.MODES[k],n=len(ts),ms=avg,fps=1000/avg,
             separate_counts=counts,
             launch_first_by_run=[q['launch_first'] for q in qs],warm_by_run=[q['after_first'] for q in qs],
             per_run=[q['mean'] for q in qs],p50_95_99_max=np.percentile(ts,[50,95,99,100]).tolist(),
             late=int((ts>25/6).sum()),rss=max(q['rss'] for q in qs),metal=max(q['metal'] for q in qs),
             mean_ms=mean,plan=plan.get(k),submitted=qs[0]['submitted'],separate_split=split,default_over_ms=control/avg,
             payoff={b:payback(qs,samples[b]) for b in ('legacy','merge','O1@0','bound_geometry') if b in samples},
             historical_over_ms=[v/avg for v in ctx] if ctx else None))
    return costs


def score_pair(room,k,i,pair,images,control,panels):
    c = np.stack([images[i],images[i+1]])
    q,tiles = run.measure(c,pair,control[i][1] if i in control else None)
    control.setdefault(i,(c,tiles))
    d = c.astype('i2')-control[i][0]
    motion = d[1]-d[0]
    noise = (pair[1].astype('i2')-pair[2])*.5
    nt = (run.tile(noise),run.tile(noise[1]-noise[0]))
    q['noise_at_worst'] = [float(t[y//120,x//120]) for t,(_,x,y) in zip(nt,q['worst'])]
    loss = q.pop('vs_maps',None)
    if panels and k!='godot' and loss and np.any(d):
        for j,stat in enumerate(loss):
            _,x,y = stat['max_loss']
            run.panel(panels/f'{room}-{k}-{i}-{j}.png',c,pair[0],(x,y))
    return emit('fidelity',room=room,mode=k,pair=i,**q,tile_vs_default=loss,
         delta_rms=run.pair_rms(d),delta_peak=[int(np.abs(x).max()) for x in (d,motion)],
         changed_px=[int(np.any(x!=0,axis=-1).sum()) for x in (d,motion)])


def crop(best,k,i,c,base,truth,ext):
    # Select the greatest local departure from default, independently of reference.
    d = c.astype('i2')-base
    for frame,z in enumerate(d):
        score,x,y = run.worst(run.tile(z))
        if not best or score>best['score']:
            a,b,t = [v[frame,y:y+120,x:x+120].copy() for v in (base,c,truth)]
            g = run.rgb(ext/f'{i+frame:06d}.png')[y:y+120,x:x+120].copy()
            best.update(score=score,mode=k,frame=i+frame,x=x,y=y,
                        tiles=[g,t,a,b,np.clip(128+4*(b.astype('i2')-a),0,255).astype('u1')])


def plate(path,rows,baseline="Historical map control",candidate="Compiled"):
    from PIL import Image,ImageDraw,ImageFont
    f = ImageFont.truetype('/System/Library/Fonts/Supplemental/Arial.ttf',18)
    out = Image.new('RGB',(1040,52+246*len(rows)),'#181c22')
    draw = ImageDraw.Draw(out)
    for j,label in enumerate(('Godot Fast','Cycles · 32 spp',baseline,candidate,'4× delta + 128')):
        draw.text((14+j*204,14),label,font=f)
    for n,(room,best) in enumerate(rows.items()):
        title = {'first':'Grey & White','second':'Kitchen'}[room]
        y = 52+n*246
        emit('plate',room=room,**{k:v for k,v in best.items() if k!='tiles'})
        draw.text((14,y),f"{title}   /   {best['mode']}   /   frame {best['frame']}   /   120 px from ({best['x']}, {best['y']})   /   largest tile change vs {baseline}",font=f)
        for j,tile in enumerate(best['tiles']):
            out.paste(Image.fromarray(tile).resize((192,192),Image.Resampling.NEAREST),(14+204*j,y+33))
    with path.open('xb') as stream:
        out.save(stream,format='PNG')


def sweep(root,rooms,modes,repeats,panels=None,inspection=None,sequence=False):
    run.build(root/'build')
    build = run.files(root/'build')
    binary_hash = ref.sha(root/'build/world')
    emit('source',digest=comparison.fingerprint(build),harness=ref.sha(SOURCE),
         packet_clock=comparison.CLOCK,repeats=repeats)
    if panels:
        panels.mkdir(parents=True,exist_ok=False)
    frozen = {}
    summary = []
    for room in rooms:
        scene = (ref.W/'assets'/room).resolve()
        hashes = ref.inputs(scene)
        emit('inputs',room=room,digest=comparison.fingerprint(hashes),changes=run.changes(scene,N))
        ext,binary = godot(root,scene,hashes)
        frozen[room] = (scene,hashes,ext,load_refs(root,scene,hashes))
        summary.extend(time_modes(root,scene,hashes,modes,repeats,binary))
    picks = {}
    for room,(scene,hashes,ext,refs) in frozen.items():
        control = {}
        exact = {}
        for k in modes+['godot']:
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                if k=='godot':
                    images = {i:run.rgb(ext/f'{i:06d}.png') for i in IDS}
                else:
                    images = run.invoke(root/'build/world',scene,k,33,0,Path(tmp)/'captures',IDS)
                    cold = run.invoke(root/'build/world',scene,k,2,31,Path(tmp)/'cold',(31,32))
                    changes = [images[i].astype('i2')-cold[i] for i in cold]
                    summary.append(emit('replay',room=room,mode=k,pixels=[int(np.any(d!=0,axis=2).sum()) for d in changes],
                         peak=[int(np.abs(d).max()) for d in changes]))
                    del cold, changes
                for i,pair in refs.items():
                    summary.append(score_pair(room,k,i,pair,images,control,panels))
                    if k=='O2@0':
                        exact[i] = np.stack([images[i],images[i+1]])
                    elif k.startswith('O2@'):
                        e = float(k.split('@')[1])
                        d = np.stack([images[i],images[i+1]]).astype('i2')-exact[i]
                        emit('budget_check',room=room,mode=k,pair=i,versus='O2@0',
                             peak=[int(np.abs(x).max()) for x in (d,d[1]-d[0])],
                             pixels_above=[int(np.any(np.abs(x)>m,axis=-1).sum())
                                           for x,m in ((d,e),(d[1]-d[0],2*e))])
                    if inspection and k.startswith(('E','O')):
                        crop(picks.setdefault(room,{}),k,i,np.stack([images[i],images[i+1]]),
                             control[i][0],pair[0],ext)
        if sequence:
            emit('warning',message='Legacy unordered replay diagnostic only. Use ordered.py check for omission testing.')
            check_sequence(root,scene,modes)
        need(ref.inputs(scene)==hashes and run.files(root/'build')==build
             and ref.sha(root/'build/world')==binary_hash,
             'inputs or frozen build changed during sweep, discard results')
        if run.files(ref.WORLD/'engine')!=build:
            emit('checkout_changed',room=room,tested=comparison.fingerprint(build),
                 warning='Results apply only to the frozen copy. Recheck the current source separately.')
    if inspection:
        plate(inspection,picks)
    return summary


def main(worker=False):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rooms',nargs='+',choices=ROOMS,default=ROOMS)
    p.add_argument('--optical',action='store_true',help='sweep optical operations instead of shadow geometry')
    p.add_argument('--check-sequence',action='store_true',help='legacy replay diagnosis only, use ordered.py check to test omission budgets')
    p.add_argument('--errors',nargs='+',type=float,help='geometry distances or optical budgets with --optical')
    p.add_argument('--efforts',nargs='+',type=int,help='geometry search levels (both by default)')
    p.add_argument('--repeats',type=int,default=4,help='even number, alternating order')
    p.add_argument('--panels',type=Path,help='optional fresh export directory for changed adverse crops')
    p.add_argument('--plate',type=Path,help='optional new PNG with largest changed native crops')
    p.add_argument('--lifetimes',nargs='+',type=int,default=[],help='diagnostic pose counts per loaded scene')
    p.add_argument('--limit',type=float,default=0,help='diagnostic cap on realized geometric bound or requested optical budget')
    p.add_argument('--max-code',type=int,default=0,help='maximum sampled spatial or change deviation from default')
    a = p.parse_args()
    if a.repeats<2 or a.repeats%2 or len(set(a.rooms))!=len(a.rooms):
        p.error('need unique rooms and even repeats >=2')
    if any(n<1 for n in a.lifetimes) or not math.isfinite(a.limit) or a.limit<0 or a.max_code<0:
        p.error('need positive pose counts and nonnegative finite limits')
    if not os.environ.get('GODOT'):
        p.error('set GODOT to the official 4.7.2 executable for fresh matched images')
    if a.optical and a.efforts:
        p.error('--efforts applies to geometry only')
    if a.check_sequence and not a.optical:
        p.error('--check-sequence requires --optical')
    modes = optical_grid(a.errors or [0,1,4]) if a.optical else grid(a.errors or [0,.0005,.005],a.efforts or [1,2])

    if not worker:
        return scratch.managed(lambda root:scratch.execute(
            [sys.executable,'-B','-c',
             f'import sys; sys.path.insert(0,{str(ref.HERE)!r}); import compiler; compiler.main(worker=True)',
             *sys.argv[1:]],root))
    root = Path(os.environ['ASPECT_SCRATCH'])
    for room in a.rooms:
        references(root,(ref.W/'assets'/room).resolve())
    rows = sweep(root,a.rooms,modes,a.repeats,a.panels,a.plate,a.check_sequence)
    for n in a.lifetimes:
        lifetime(rows,n,a.limit,a.max_code,a.optical)


if __name__=='__main__':
    sys.exit(main())
