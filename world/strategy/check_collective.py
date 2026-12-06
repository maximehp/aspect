"""One disposable World build. Check routing and fallback, without timing claims."""
import os
import subprocess
import sys

sys.dont_write_bytecode = True
import collective_light as light
import collective_glass as glass
from collective_return import flags, scene
from finite import comparison, need, np, run, scratch


def check(t):
    build = t/'engine'
    run.build(build)
    exe = build/'world'
    print('engine', comparison.fingerprint(run.files(build)), flush=True)
    light.modes(t)
    sphere = t/'sphere'
    vase = glass.glass(t)

    def frame(packet, name, options, pose=0):
        run.MODES[name] = options
        image = run.invoke(exe, packet, name, 1, pose, t/name, [pose])[pose]
        need(image.shape == (2160,3840,3) and image.max() > image.min(), name)
        print(name, run.digest(image)[:12], flush=True)
        return image

    def reject(packet, name, options, reason):
        p = subprocess.run([exe,'--scene',packet/'scene.json','--out',t/name,
                            '--count','1',*options.split()],
                           timeout=30, capture_output=True, text=True)
        need(p.returncode != 0 and reason in p.stderr, (name,p.stderr))
        print('rejected',name)

    hard = frame(scene,'hard','--hard-rays')
    out = t/'bare'
    log = subprocess.check_output([exe,'--scene',scene/'scene.json','--out',out,
                                   '--count','1','--save-frame','0'], text=True)
    run.verify_profile(['--hard-rays'], log, run.load(scene/'scene.json'))
    need(np.array_equal(hard,run.rgb(out/'000000.png')),'implicit profile changed')
    subprocess.run([sys.executable,'-B',run.WORLD/'check_optics.py','--hard-rays'],
                   env=dict(os.environ,ASPECT_ENGINE=str(exe)),check=True)
    frame(scene,'mapped','--mapped-o1')
    for mode in ('native','mass','moment','guard','orderedGuard'):
        a = frame(scene,'return-'+mode,flags(mode),48)
        if mode in ('native','guard','orderedGuard'):
            b = frame(scene,'again-'+mode,flags(mode),48)
            delta = np.abs(a.astype('i2')-b).max(axis=2)
            print(mode,'repeat changed pixels and peak',np.count_nonzero(delta),delta.max())
    a = frame(sphere,'light-hardware',run.MODES['opaque16'])
    b = frame(sphere,'light-blocked',run.MODES['class16'])
    need(np.array_equal(a,b),'review blocked shortcut')
    a = frame(sphere,'light-parallel',run.MODES['cap16'])
    b = frame(sphere,'light-serial',run.MODES['serial16'])
    need(np.array_equal(a,b),'review aperture scheduling')
    onward = run.MODES['cap4'].replace('--bypass','--surface-bounce 4 --donor-sky')
    frame(sphere,'light-onward',onward)
    # Require requested controls on one ordinary build, including operation
    # at the historical low-count outlier. Equality there remains open.
    for method in (1, 2, 3, 10, 11, 12, 13, 14, 15, 16):
        source = run.MODES['cap4' if method in (13,16) else 'opaque4']
        options = source + f' --emitter-method {method} --emitter-seed 37'
        rgb = frame(sphere,'signed-light-'+str(method),options,31)
        print('edge',method,rgb[1242,1668])
    frame(sphere,'signed-onward',onward+' --emitter-method 16 --emitter-coherent')
    # A box is only an accelerator. A fresh process must recompile its
    # moving bounds for the requested pose, independent of earlier frames.
    for method in range(20,25):
        rgb = frame(sphere,'domain-'+str(method),
                    run.MODES['cap4']+f' --emitter-method {method}',31)
        print('edge',method,rgb[1242,1668])
        if method==23:
            keep=rgb
    moving='domain-moving'
    run.MODES[moving]=run.MODES['domain-23']
    frames=run.invoke(exe,sphere,moving,2,30,t/moving,[31])
    need(np.array_equal(keep,frames[31]),'translated domain cold disagreement')
    frame(sphere,'domain-onward',onward+' --emitter-method 23')
    for mode in range(1,10):
        frame(scene,'signed-return-'+str(mode),
              '--hard-rays --ordered-landings --surface-bounce 4 --donor-sky '
              f'--return-control {mode} --return-seed 23',31)
    for mode in ('fan','vector','both'):
        frame(vase,'glass-'+mode,glass.routes[mode])
    a = frame(vase,'glass-control',glass.routes['plain'])
    b = frame(vase,'glass-invalid',glass.routes['fallback'])
    need(np.array_equal(a,b),'review invalidated glass fallback')
    reject(sphere,'mixed-return',onward+' --return-patch 4','patch return needs')
    reject(sphere,'mixed-glass',onward+' --glass-interfaces 8 --glass-family 1','glass chart tests')
    reject(scene,'no-radius','--emitter-aperture','positive packet light radius')
    reject(vase,'no-map','--glass-interfaces 8 --glass-packed','glass diagnostics')
    reject(sphere,'needs-list',run.MODES['opaque4']+' --emitter-method 16','source experiments')
    reject(sphere,'no-list',run.MODES['cap4']+' --emitter-method 14','source experiments')
    reject(sphere,'both-signed',onward+' --emitter-method 16 --return-control 3','conditional return')
    reject(scene,'live-seed','--serve 0 --return-seed 3','--return-seed requires')
    reject(sphere,'domain-random',run.MODES[moving]+' --emitter-coherent','deterministic spiral')
    reject(sphere,'domain-width',run.MODES[moving]+' --emitter-serial','deterministic spiral')
    reject(sphere,'domain-plan',run.MODES['opaque4']+' --emitter-method 23','source experiments')
    reject(sphere,'domain-no-depth',run.MODES[moving].replace(' --camera-owner',''),
           'receiver domains require primary coverage')
    reject(scene,'live-domain','--serve 0 --emitter-method 23','packet rendering')
    for name, option in [('live-glass','--glass-family 1'),('live-return','--return-patch 1'),
                         ('live-light','--emitter-serial')]:
        reject(scene,name,'--serve 0 '+option,'packet rendering')
    need(run.files(build) == run.files(run.WORLD/'engine'),'engine changed during check')


if __name__ == '__main__':
    sys.exit(scratch.managed(check))
