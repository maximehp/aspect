"""Public A Beautiful Game packet, ASWF / Ed Mackey CC BY 4.0. See JOINT_OPT.md."""
import sys
sys.dont_write_bytecode=True
import json,math,subprocess,tempfile,urllib.parse
from pathlib import Path
import external_ray,residual
from external_ray import run,need,np

rev='e124e8d8d7330a5372bc2b4d00d39a4a9d7997ea'
base='https://raw.githubusercontent.com/KhronosGroup/glTF-Sample-Assets/'+rev+'/Models/ABeautifulGame/glTF/'
asset='ABeautifulGame.gltf'
sha='2e1b63ae34173c6e3251f749b1b8b97a32e92517aab2cfd4bfffd9158f4dd278'
def fetch(p):
    def get(n):
        f=urllib.parse.unquote(n)
        need(Path(f).name==f,'nonlocal glTF dependency')
        subprocess.run(['curl','-fsSL','--retry','2','-o',p/f,base+n],check=True)
    get(asset);src=p/asset
    need(run.sha(src)==sha,'source changed')
    data=run.load(src)
    for i in data['buffers']+data['images']:get(i['uri'])
    return src
def packet(src,out):
    need(run.sha(src)==sha and not out.exists(),'source or output')
    subprocess.run([sys.executable,'-B',residual.ref.WORLD/'import_gltf.py',src,out,
        '--eye','4.1','2.6','1.1','--target','0','.45','.45','--scale','2','--move-node','28'],check=True)
    a=out/'vertices.bin';v=np.fromfile(a,'<f4').reshape(-1,8);v[:,:3]*=10;v.tofile(a)
    opaque(out)
    poses=run.load(out/'frames.json')[:64]
    for i,p in enumerate(poses):
        t=.31*i;p['offsets'][1]=[0,0,-.62*(.5-.5*math.cos(t))]
        p['lights']=[dict(position=[x+.20*math.sin(t+j),y+.12*math.cos(.8*t+j),z+.28*math.sin(.9*t+j)],
                  power=[c*s*(1+.12*math.cos(t+j)) for c in rgb])
                  for j,(x,y,z,s,rgb) in enumerate([(1.8,2.4,2.95,17,[1,.84,.7]),(-1.4,1.85,-2.6,26,[.72,.86,1])])]
    run.put(out/'frames.json',poses)
    (out/'SHA256SUMS').unlink()
    print('chess',run.sha(a),run.sha(out/'frames.json'),flush=True)
def opaque(out):
    s=run.load(out/'scene.json')
    glass=[m for m in s['materials'] if m.get('transmission',0)]
    need(sorted(m['name'] for m in glass)==['Pawn_Top_Black','Pawn_Top_White'],'changed transmission')
    for m in glass:m['transmission']=0
    run.put(out/'scene.json',s)
def acquire(out):
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as t:
        p=Path(t);packet(fetch(p),p/'raw');(p/'raw').rename(out)
if __name__=='__main__':acquire(Path(sys.argv[1]))
