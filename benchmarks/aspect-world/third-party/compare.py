"""Compare every generation across clocks and independently fingerprint saved RGB."""
import sys, argparse, hashlib, json, struct, subprocess, tempfile
from pathlib import Path
from PIL import Image

def load(path):
    data=json.loads((path/'receipt.json').read_text())
    assert data['exit']==0
    return data

def records(p):
    r=list(struct.iter_unpack('<321I',(p/'witness.bin').read_bytes()))
    assert [x[0]-1 for x in r]==load(p)['poses']
    return r

def compare(p,exe,frames,serial_only):
    ref=load(p/'rate')
    modes=['serial','capture'] if serial_only else ['pipeline','audit','serial','capture']
    for name in modes:
        d=load(p/name)
        for key in ['inputs','source','binary_sha256','tier','scene']:
            assert ref[key]==d[key],(p,name,key)
        assert d['poses']==(ref['poses'][:len(d['poses'])] if name=='capture' else ref['poses'])
    serial=records(p/'serial')
    assert hashlib.sha256(frames.read_bytes()).hexdigest()==ref['inputs']['frames.json']
    states=json.loads(frames.read_text())
    first={}
    repeats=[]
    for i,row in enumerate(serial):
        state=json.dumps(states[row[0]-1],sort_keys=True)
        j=first.setdefault(state,i)
        if serial[j][65:]!=row[65:]:
            repeats.append([j,i])
    out=dict(distinct_states=len(first),repeat_mismatch=repeats,
             distinct_full=len(set(r[65:] for r in serial)),png_checked=[],png_vs_serial=[])
    if not serial_only:
        sparse,full=[records(p/name) for name in ['pipeline','audit']]
        out.update(sparse_vs_audit=[i for i in range(len(full)) if sparse[i][:65]!=full[i][:65]],
                   audit_vs_serial=[i for i in range(len(full)) if full[i]!=serial[i]],png_vs_audit=[])
    for key,sha in load(p/'capture')['png'].items():
        i=int(key)
        file=p/'capture'/f'{i:06}.png'
        assert hashlib.sha256(file.read_bytes()).hexdigest()==sha
        with Image.open(file) as image:
            assert image.size==(3840,2160)
            code=struct.unpack('<320I',subprocess.check_output([exe],input=image.convert('RGB').tobytes()))
        out['png_checked'].append(i)
        if serial[i][1:]!=code: out['png_vs_serial'].append(i)
        if not serial_only and full[i][1:]!=code: out['png_vs_audit'].append(i)
    return out

if __name__=='__main__':
    if not __debug__: raise RuntimeError('enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',type=Path)
    p.add_argument('tier',choices=['fast','quality','indirect'])
    p.add_argument('--count',type=int,default=64)
    p.add_argument('--frames',type=Path)
    p.add_argument('--serial-only',action='store_true')
    a=p.parse_args()
    frames=a.frames or a.scene/'frames.json'
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        exe=root/'fingerprint'
        subprocess.run(['xcrun','clang','-O2',Path(__file__).with_name('fingerprint.c'),'-o',exe],check=True)
        modes=['rate','serial','capture'] if a.serial_only else ['rate','pipeline','audit','serial','capture']
        for mode in modes:
            extra=['--save','0,1,31,32'] if mode=='capture' and a.serial_only and a.count>=33 else []
            subprocess.run([sys.executable,Path(__file__).with_name('run.py'),a.scene,a.tier,mode,root/mode,
                            '--frames',frames,'--poses',','.join(map(str,range(a.count))),*extra],check=True)
        result=compare(root,exe,frames,a.serial_only)
        print(json.dumps(result,indent=2))
        if any(result.get(k) for k in ('repeat_mismatch','sparse_vs_audit','audit_vs_serial','png_vs_serial','png_vs_audit')):
            raise SystemExit('Godot replay disagreement')
