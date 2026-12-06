"""Exercise the current launch preset in a native window. Preserve adverse events."""
import csv,json,subprocess,tempfile
from pathlib import Path
import os
from PIL import Image
import numpy as np
root=Path(__file__).resolve().parent
engine=Path(os.environ.get('ASPECT_ENGINE',root/'engine/world')).resolve()
options=Path(os.environ.get('ASPECT_PRESET',root/'default.args')).read_text().split()
report=dict(options=options)
for name in ['first','second']:
    scene=root.parent/'benchmarks/aspect-world/assets'/name/'scene.json'
    with tempfile.TemporaryDirectory() as t:
        out=Path(t)/'exercise'
        log=subprocess.check_output([engine,'--scene',scene,'--out',out,'--exercise',*options],text=True)
        rows=list(csv.DictReader((out/'frames.csv').open()))
        callbacks=list(csv.DictReader((out/'present.csv').open()))
        assert len(rows)==9
        stamps={int(r['iteration']):float(r['present_s']) for r in callbacks}
        changes=[]
        for j in range(9):
            with Image.open(out/f'{j:06}.png') as im:
                assert im.size==(3840,2160)
                a=np.asarray(im.convert('RGB'))
            if j:changes.append(int((prev!=a).any(2).sum()))
            else:first=a
            prev=a
        report[name]=dict(poses=[int(r['frame']) for r in rows],changed_pixels=changes,
            reset_delta=int((first!=a).any(2).sum()),callbacks=len(callbacks),
            missing_or_zero=[i for i in range(9) if stamps.get(i,0)<=0],
            distinct_positive=len({x for x in stamps.values() if x>0}),drained='pending_callbacks=0' in log)
print(json.dumps(report,indent=2))
