"""Historical depth-one context. Never infer store identity or physical parity."""
import hashlib,json,math
from pathlib import Path

TABLE=Path(__file__).with_name('BASELINES.md')
DEVICE='device=Apple M5 Pro os=Version 26.4 (Build 25E246)'
CLOCK='native-3840x2160-serial-first-with-gaps'
FLAGS='--reflect --normals --glass --layered --ray-donors'
AUTO='--reflect --normals --glass --auto'
GUIDE='See world/benchmark/BASELINES.md, world/RESULTS.md and benchmarks/aspect-world/third-party/RESULTS.md.'

def fingerprint(inputs):
    return hashlib.sha256(json.dumps(inputs,sort_keys=True).encode()).hexdigest()

def adapter_id():
    folder=TABLE.parents[2]/'benchmarks/aspect-world/third-party/player'
    h=hashlib.sha256()
    try:
        if folder.is_symlink(): return None
        for p in sorted(folder.glob('*')):
            if p.is_symlink() or not p.is_file(): return None
            h.update(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  player/{p.name}\n'.encode())
    except OSError:
        return None
    return h.hexdigest()[:16]

def baseline(config,clock,mode):
    power=clock.get('power',[])
    if (clock.get('device')!=DEVICE or config['count']!=clock['n']
            or config.get('clock')!=CLOCK or config['flags'].get(mode) not in ('--hard-rays','--hard-rays --ordered-landings','--mapped-o1',FLAGS,AUTO,AUTO+' --cluster',AUTO+' --whole-draw',FLAGS+' --specialize-camera',
                '--reflect --normals --glass --specialize-camera --query-maps',
                '--reflect --normals --glass --specialize-camera --ray-maps')
            or len(power)!=2 or not all("from 'AC Power'" in x for x in power)):
        return None
    try: record=TABLE.read_text()
    except OSError: return None
    version=adapter_id()
    if not version or f'player digest prefix `{version}`' not in record: return None
    lines=record.splitlines()
    if '| Packet | Input digest | Count | Previous automatic | Faster option | Godot 4.7.2 Fast |' not in lines:
        return None
    rows=[s.strip('| ').split(' | ') for s in lines if s.startswith('| '+config['scene']+' | ')]
    digest=fingerprint(config['inputs'])
    rows=[row for row in rows if len(row)==6 and row[1]==digest and row[2]==str(clock['n'])]
    if len(rows)!=1:
        return None
    old,fast,godot=rows[0][3:]
    try: pair=(float(old),None if fast=='–' else float(fast),float(godot))
    except ValueError: return None
    return pair if all(math.isfinite(v) and v>0 for v in pair if v is not None) else None

def ratios(config,clock,mode):
    pair=baseline(config,clock,mode)
    if pair is None: return 'missing'
    return ' / '.join('missing' if x is None else f'{x/clock["mean"]:.2f}×' for x in pair)

def rate(ms):
    if not math.isfinite(ms) or ms<=0: raise ValueError('invalid completion interval')
    return f'{ms:.3f} ms ({1000/ms:.1f} FPS)'

def context(config,clock,mode):
    pair=baseline(config,clock,mode)
    if pair is None:
        return ('Matched previous Aspect and Godot missing for this configuration. '
                'Check mode, inputs, clock, device, power and baseline version. Measure missing rows. '+GUIDE)
    old,fast,godot=pair
    now=clock['mean']
    faster=('earlier fast option missing' if fast is None else
            f'earlier fast option {rate(fast)} ({fast/now:.2f}× current time)')
    prefix='* '+config['scene']+' — '
    notes=[line[len(prefix):] for line in TABLE.read_text().splitlines() if line.startswith(prefix)]
    quality=('Historical Cycles RGB space/change RMS, smooth then jump. '+notes[0]+' '
             if len(notes)==1 else 'Historical common physical scores missing. ')
    return (f'4 Dec 2026 AC baselines, native depth one, {clock["n"]} requests including first and gaps. '
            f'Current {rate(now)}. Historical automatic mapped Aspect {rate(old)} '
            f'({old/now:.2f}× current time), {faster}, Godot 4.7.2 Forward+ Fast {rate(godot)} '
            f'({godot/now:.2f}× current time). Equivalent quality unverified. '
            'Cache state may differ. Fast omits indirect return. '+
            quality+'The stored comparisons cover older optics. They cannot measure a gain against equivalent hardware ray work. These rates have no verified per-frame image join. Check stored outputs and replay before claiming parity. '+GUIDE)
