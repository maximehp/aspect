"""Optional disposable perceptual screen on town.py inputs."""
import csv, secrets, sys, tempfile
from pathlib import Path

import numpy as np
from PIL import Image


def image(t, k, i):
    with Image.open(t/f'still-{k}/{i:06d}.png') as im:
        return np.asarray(im.convert('RGB'))


def measures(a, b):
    import flip_evaluator
    err, _, params = flip_evaluator.evaluate(
        a.astype('f') / 255, b.astype('f') / 255, 'LDR', inputsRGB=True,
        applyMagma=False, parameters={'ppd': 67.})
    assert abs(params['ppd'] - 67.) < 1e-4
    return err.reshape(2160, 3840)


def screen(t, order, refs, stream):
    w = csv.writer(stream, lineterminator='\n')
    w.writerow(('mode', 'pair', 'mean', 'p99', 'worst_tile', 'x', 'y', 'pose'))
    for k in [*order, 'split', 'O1_vs_default']:
        for i, label in [(0, 'smooth'), (31, 'jump')]:
            def inputs(j):
                if k == 'split':
                    return refs[i][1,j], refs[i][2,j]
                if k == 'O1_vs_default':
                    return image(t, 'default', i+j), image(t, 'O1', i+j)
                return refs[i][0,j], image(t, k, i+j)
            errors = np.stack([measures(*inputs(j)) for j in (0, 1)])
            assert np.isfinite(errors).all()
            tiles = errors.reshape(2,18,120,32,120).mean((2,4),dtype='d')
            j,y,x = np.unravel_index(tiles.argmax(),tiles.shape)
            w.writerow((k,label,*[f'{e:.8f}' for e in (
                errors.mean(dtype='d'), np.percentile(errors,99), tiles.max())],120*x,120*y,i+j))
            stream.flush()


def inspect(t, refs, a, b):
    """Temporary blind A/B toggle images alongside the common reference."""
    if not sys.stdin.isatty():
        raise ValueError('Interactive inspection requires a terminal')
    with tempfile.TemporaryDirectory(dir=t) as d:
        key = {}
        for i in (0,31):
            key[i] = (a,b) if secrets.randbits(1) else (b,a)
            for j in (0,1):
                for tag,k in zip('AB',key[i]):
                    Image.fromarray(image(t,k,i+j)).save(Path(d)/f'{i+j}-{tag}.png')
                Image.fromarray(refs[i][0,j]).save(Path(d)/f'{i+j}-R.png')
        print(f'Observer opens {d} at native size and fixed normal exposure. R is reference.',
              'Record anonymous preferences, defects and uncertainty for each pair.',file=sys.stderr)
        input_msg = 'Return to reveal order and discard images. '
        print(input_msg,file=sys.stderr,flush=True)
        if not sys.stdin.readline():
            raise ValueError('Inspection cancelled')
        print('A/B order by first pose',key,file=sys.stderr)
