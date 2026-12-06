import sys,json,subprocess,tempfile
from pathlib import Path
import numpy as np
from PIL import Image
root=Path(sys.argv[1])
s=json.loads((root/'scene.json').read_text())
d=s['draws'][int(sys.argv[2])]
m=s['materials'][d['material']]
v=np.memmap(root/s.get('vertices','vertices.bin'),dtype='<f4',mode='r').reshape(-1,8)
ix=np.memmap(root/s.get('indices','indices.bin'),dtype='<u4',mode='r')
alpha=np.asarray(Image.open(root/m['texture']).convert('RGBA'))[:,:,3] if m.get('texture') else np.full((1,1),255,'u1')
cut=m.get('cutoff',-1)/max(m['base'][3],1e-30)
with tempfile.TemporaryDirectory() as tmp:
    exe=Path(tmp)/'layers'
    subprocess.run(['c++','-std=c++17','-O3',Path(__file__).with_suffix('.cpp'),'-o',exe],check=True)
    with subprocess.Popen([exe],stdin=subprocess.PIPE) as p:
        p.stdin.write(f"{alpha.shape[1]} {alpha.shape[0]} {d['count']//3} 512 {cut}\n".encode())
        p.stdin.write(alpha.tobytes())
        for i in range(d['first'],d['first']+d['count'],120000):
            p.stdin.write(v[ix[i:min(i+120000,d['first']+d['count'])]].tobytes())
        p.stdin.close()
        if p.wait():raise RuntimeError('layer census failed')
