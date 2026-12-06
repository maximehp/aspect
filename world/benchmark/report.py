"""Compact the temporary tile matrices and derive independent per-pair frontiers."""
import argparse
from comparison import context,ratios,rate
from run import put,worst
from power import on_ac
from reference import Path,load,np,need

CEILINGS=[4,8,10,12,16,24,32,64]
BUDGETS=[25/6,1000/120,1000/60,33.333,100,500,1000]
CONTRASTS=[('ordered-hard','default'),('mapped-o1','default'),('accelerated','legacy'),('accelerated','specialized'),('specialized','legacy'),('practical','accelerated'),('practical','detail'),('optics','detail'),('detail','combined'),('maps','return'),('maps','mirror'),('mirror','both'),('return','both'),
           ('return','local'),('local','near'),('both','near'),('both','visible'),
           ('probes','full'),('full','near'),('near','rough'),('near','hard'),
           ('near','plane'),('plane','repair'),('hard','repair'),('near','traced'),('near','normal'),('near','glass'),
           ('near','optics'),('near','combined'),('return','layered'),('near','layeredNear')]

def frontier(points):
    # All values use identical phase and clock within each frontier.
    def pick(rows):
        return min(rows,default=(0,0,None))[2]
    # Match both measured errors separately, with no interpolation.
    matched={k:pick((u,max(f),h) for h,u,f in points if h!=k and f[0]<=e[0] and f[1]<=e[1])
             for k,t,e in points}
    efficient=[k for k,t,e in points if not any(
        u<=t and f[0]<=e[0] and f[1]<=e[1] and (u<t or f!=e)
        for h,u,f in points)]
    return dict(other_matching_both=matched,efficient=efficient,fastest=[pick((t,max(e),k) for k,t,e in points if max(e)<=q) for q in CEILINGS],
                best=[pick((max(e),t,k) for k,t,e in points if t<=b) for b in BUDGETS])

def reduce(data):
    cfg=data['config']
    modes=list(cfg['flags'])
    for stage in ['rates','repeat','quality']:
        need(set(data[stage])==set(modes),f'incomplete {stage}')
    data['curves']={}
    data['contrasts']={}
    for i in cfg['pairs']:
        j=str(i)
        q={k:data['quality'][k][j] for k in modes}
        tiles={k:np.asarray(v.pop('tiles')) for k,v in q.items()}
        changes={}
        for a,b in CONTRASTS:
            if a not in q or b not in q:
                continue
            changes[a+' to '+b]=[dict(max_loss=worst(t),max_gain=worst(-t),worse=int((t>0).sum()))
                                  for t in tiles[b]-tiles[a]]
        data['contrasts'][j]=changes
        curves={}
        for stage in ('rates','repeat'):
            for draw in ('mean','A','B'):
                points=[(k,data[stage][k]['mean'],q[k]['rms'] if draw=='mean' else
                         q[k]['draws'][int(draw=='B')]) for k in modes]
                curves[stage+'-'+draw]=frontier(points)
        ac=dict(data['repeat'],**data.get('power_check',{}))
        if all(on_ac(ac[k]) for k in modes):
            curves['AC-reverse-mean']=frontier([(k,ac[k]['mean'],q[k]['rms']) for k in modes])
        data['curves'][j]=curves
    return data

def tables(d):
    cfg=d['config']
    yield '## '+cfg['scene']
    yield ''
    yield '| Mode | Mean / repeat | GPU ms | p99 / max ms | Late | Metal / RSS MiB | Previous / faster option / Godot relative to first mean | RMS space / change by pair |'
    yield '|---|---:|---:|---:|---:|---:|---:|---|'
    for k in cfg['flags']:
        t=d['rates'][k]
        rep=d['repeat'][k]
        e=' · '.join('%.3f / %.3f'%tuple(d['quality'][k][str(i)]['rms']) for i in cfg['pairs'])
        yield (f"| {k} | {rate(t['mean'])} / {rate(rep['mean'])} | {t['gpu']:.3f} | "
               f"{t['p99']:.3f} / {t['maximum']:.3f} | {t['late']} | "
               f"{t['metal']/2**20:.1f} / {t['rss']/2**20:.1f} | {ratios(cfg,t,k)} | {e} |")
    k='default' if 'default' in cfg['flags'] else next(iter(cfg['flags']))
    yield ''
    yield 'Missing rows need matched measurements for their settings. Comparison basis for '+k+' (first order). '+context(cfg,d['rates'][k],k)
    for i in cfg['pairs']:
        j=str(i)
        yield ''
        yield f'### {cfg["scene"]} {i} and {i+1}'
        yield ''
        yield 'Half-difference RMS %.3f spatial and %.3f change.'%tuple(d['refs'][j]['noise'])
        yield ''
        for mode,pairs in d['quality'].items():
            for offset,delta in enumerate(pairs[j].get('cold',[])):
                if delta['pixels']:
                    yield (f"Replay mismatch for {mode}, pose {i+offset}. "
                           f"{delta['pixels']} changed pixels, peak {delta['peak']} codes.")
                    yield ''
        yield '| Clock and draw | Fastest by ceiling | Best by budget |'
        yield '|---|---|---|'
        fmt=lambda a:' / '.join(k or '–' for k in a)
        for key,v in d['curves'][j].items():
            yield f"| {key} | {fmt(v['fastest'])} | {fmt(v['best'])} |"
        yield ''
        yield 'No strictly dominating measured alternative in time and both errors on the first clock and mean reference for '+', '.join(d['curves'][j]['rates-mean']['efficient'])+'.'

    yield ''

def main():
    p=argparse.ArgumentParser()
    p.add_argument('scratch',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    lines=['# Native comparisons','',
           'Each rate process traversed 64 poses once. Repeat reverses mode order. Other clock columns use the first run. Indoor errors list 0/1 then 31/32. All errors are RGB display codes.','',
           'Diagnostic frontiers only. Review joint speed and accuracy by environment in the comparison protocol. Ceilings require both errors ≤ 4, 8, 10, 12, 16, 24, 32, 64 respectively. Budgets minimize the larger error at ≤ 25/6, 1000/120, 1000/60, 33.333, 100, 500, 1000 ms. A dash means no eligible sample. A and B use separate reference draws.','']
    for name in ('first','second'):
        d=reduce(load(a.scratch/(name+'.json')))
        put(a.out/(name+'.json'),d)
        lines.extend(tables(d))
    (a.out/'TABLES.md').write_text('\n'.join(lines))
if __name__=='__main__':
    main()
