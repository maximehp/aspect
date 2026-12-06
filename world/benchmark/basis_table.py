"""Tabulate the physically aligned fixture sensitivity alongside original errors."""
from reference import HERE,Path,load
import sys
def table(root,records):
    yield '# Planar normal-map basis'
    yield ''
    yield 'Use these fixture scores for the packet derivative convention. Errors are spatial / change RMS. Each clock is the original first-order mean. Curves require an exact repeated candidate store.'
    for w in ('fixture','jump'):
        d=load(records/(w+'.json'))
        aligned=load(root/(w+'-basis.json'))
        yield ''
        yield '## '+w
        yield ''
        yield 'Reference half-difference %.3f / %.3f.'%tuple(aligned['noise'])
        yield ''
        yield '| Mode | Mean ms | Original basis | Packet basis | Same stores |'
        yield '|---|---:|---:|---:|---|'
        fmt=lambda x:'%.3f / %.3f'%tuple(x)
        for k,q in aligned['scores'].items():
            yield f"| {k} | {d['rates'][k]['mean']:.3f} | {fmt(d['quality'][k]['0']['rms'])} | {fmt(q['rms'])} | {q['same_store']} |"
        yield ''
        yield 'Ceilings and budgets follow the same order. A dash means no match.'
        yield ''
        yield '| Clock and draw | Fastest by ceiling | Best by budget |'
        yield '|---|---|---|'
        names=lambda a:' / '.join(v or '–' for v in a)
        for k,q in aligned['curves'].items():
            yield f"| {k} | {names(q['fastest'])} | {names(q['best'])} |"
if __name__=='__main__':
    print('\n'.join(table(Path(sys.argv[1]),Path(sys.argv[2]))))
