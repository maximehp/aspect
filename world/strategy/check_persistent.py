"""Untimed native checks of packet routing and actual readers on the live source."""
import re
import subprocess
import sys

sys.dont_write_bytecode = True
import occupied
from check_signed import without_physical_lookup
from finite import comparison, log, need, np, run, scratch
from primary_laws import direct


def check(d, scene):
    (occupied.finite if scene == 'town' else occupied.domain_scene).prepare(d)
    engine = occupied.build(d)
    log('source', comparison.fingerprint(run.files(engine.parent)))
    packet = d/'sphere'
    data = run.load(packet/'scene.json')
    metal = any(m['metallic'] != 0 for m in data['materials'])
    need(not any(m.get('transmission') for m in data['materials']), 'unexpected transmission')

    def launch(exe, name, flags, source=packet, count=1):
        return subprocess.run([exe, '--scene', source/'scene.json', '--out', d/name,
                               '--count', str(count), '--save-frame', '0', *flags.split()],
                              capture_output=True, text=True, timeout=180)

    def image(name, flags, primary=None, source=packet, exe=engine, count=1):
        p = launch(exe, name, flags, source, count)
        need(p.returncode == 0, p.stderr[-1000:])
        run.verify_profile((flags or '--hard-rays').split(), p.stdout, run.load(source/'scene.json'))
        need('native=3840x2160' in p.stdout and
             len(run.read(d/name/'frames.csv')) == count, name)
        expected = 'reflection=%d gather=0 normals=1 glass=%d' % (
            '--no-reflect' not in flags, '--no-glass' not in flags)
        need(expected in p.stdout, expected)
        if primary is not None:
            need(re.findall(r'^primary_laws_only=(\d)$', p.stdout, re.M) ==
                 [str(int(primary))], name)
        a = run.rgb(d/name/'000000.png')
        need(a.shape == (2160,3840,3) and a.min() < a.max(), 'bad image')
        log(name, run.digest(a)[:12], 'primary-only', primary)
        return a, p.stdout

    def delta(label, a, b):
        diff = np.abs(a.astype('i2')-b).max(axis=2)
        log(label, 'changed / peak', np.count_nonzero(diff), diff.max())
        if diff.max():
            y,x = np.unravel_index(diff.argmax(),diff.shape)
            log('first peak', x, y, a[y,x], b[y,x])

    point = image('default', '', source=d/'point')[0]
    need(np.array_equal(point, image('hard', '--hard-rays', source=d/'point')[0]),
         'implicit point profile changed')
    f = direct(46, 4)
    a = image('direct', f, True)[0]
    b = image('glass-ineligible', f.replace(' --no-glass', ''), True)[0]
    delta('ineligible glass', a, b)
    old = f.replace(' --no-reflect --no-glass', '')
    delta('legacy bypass', a, image('legacy', old, not metal)[0])

    # Diffuse redistribution is the only enabled secondary consumer here.
    # The unmodified renderer must retain physical laws. A disposable
    # instrumented copy also compares predicted omissions to hardware.
    indirect = occupied.flags(46, 4)+' --no-reflect --no-glass'
    base = image('onward', indirect, False)[0]
    delta('repeat', base, image('onward-repeat', indirect, False)[0])
    forced = without_physical_lookup(d,engine)/'world'
    delta('disable physical lookup', base, image('trace', indirect, False, exe=forced)[0])
    diag = occupied.instrument(d, engine, True)
    # The older audit charges ordinary segments. Method 46 can also trace
    # displaced arc samples. Charge those too, excluding validation probes.
    metal_source = diag.parent / 'domain.metal'
    code = metal_source.read_text()
    for needle, replacement, n in (
        ('bool bandClear(instance_', 'bool bandClear(thread uint &traced,instance_', 1),
        ('if(len<=.0006f)return true;', 'if(len<=.0006f)return true; traced++;', 1),
        ('bandClear(scene,a.origin,', 'bandClear(traced,scene,a.origin,', 3),
    ):
        need(code.count(needle)==n, 'mapped audit source changed')
        code = code.replace(needle, replacement)
    metal_source.write_text(code)
    audit, out = image('audited', indirect, False, exe=diag, count=2)
    delta('instrumented first store', base, audit)
    rows = np.asarray([s.split()[1:41] for s in out.splitlines()
                       if s.startswith('readers ')], dtype=np.int64)
    need(rows.shape == (2,40), 'reader counters')
    stats = rows.sum(0).reshape(4,10)
    actual = np.asarray([s.split()[-6:] for s in out.splitlines()
                         if s.startswith('expanded uncertain flagged')], dtype=np.int64)
    need(actual.shape == (2,6), 'hardware counters')
    log('uncertain / caught, actual production shadow calls by bucket', actual.sum(0).tolist())
    for name, row in zip(('primary','projected','eye-blocked','outside'), stats):
        log(name, 'unresolved clear partial dark addressed eligible omitted wrong otherMoments partialMoments',
            row.tolist())
    need(stats[2:,4].sum() and stats[2:,5].sum() and stats[2:,0].sum(),
         'did not exercise hidden consumers and unresolved fallback')
    if scene == 'second':
        need(stats[2:,6].sum() > 0, 'no predicted omissions on hidden Kitchen receivers')

    # Routing only. Change an immutable packet factor and create a new
    # engine for each case. This never enters an optical or timing table.
    data['materials'][0]['transmission'] = .5
    run.put(packet/'scene.json', data)
    image('possible-glass', f.replace(' --no-glass', ''), False)
    image('excluded-glass', f, True)
    for i, (flags, reason) in enumerate([
        (f+' --glass', 'glass'), (f+' --glass-interfaces 2', 'glass'),
        ('--mapped-o1 --no-glass', 'requires packet hard rays'),
        (f.replace(' --camera-owner',''), 'require primary coverage'),
        (f.replace(' --emitter-aperture',''), 'source experiments'),
    ]):
        p = launch(engine, 'reject'+str(i), flags)
        need(p.returncode != 0 and reason in p.stderr, (flags,p.stderr))
    data['materials'][0]['cutoff'] = .5
    run.put(packet/'scene.json', data)
    p = launch(engine, 'cutout', f)
    need(p.returncode != 0 and 'rejects cutouts' in p.stderr, p.stderr)
    log('rejected six incompatible profiles')
    need(not stats[:,7].sum(), 'sampled visibility disagreements')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('scene', choices=['town','second'])
    args = parser.parse_args()
    sys.exit(scratch.managed(lambda d:check(d,args.scene)))
