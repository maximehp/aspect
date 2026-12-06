"""Isolated correctness. A moving skinned square and its shadow must move together."""
import argparse,json,os,secrets,socket,struct,subprocess,tempfile,time
from pathlib import Path

def T(x):
    return [[1,0,0,x],[0,1,0,0],[0,0,1,0]]

def run(root,exe):
    draws=[]
    with (root/'vertices.bin').open('wb') as v,(root/'indices.bin').open('wb') as ix:
        for j,(z,r) in enumerate([(0,4),(1,.18)]):
            for x,y in [(-r,-r),(r,-r),(r,r),(-r,r)]:
                v.write(struct.pack('<8f',x,y,z,0,0,1,0,0))
            ix.write(struct.pack('<6I',*(4*j+i for i in (0,1,2,0,2,3))))
            draws.append(dict(first=j*6,count=6,material=j,object=j))
    draws[1].update(skin_offset=0,vertex_start=4,vertex_count=4)
    (root/'weights.bin').write_bytes(4*struct.pack('<8H8f',0,0,0,0,0,0,0,1,.5,0,0,0,0,0,0,.5))
    mats=[dict(base=c,metallic=0,roughness=1,cutoff=-1) for c in ([1]*4,[1,0,0,1])]
    scene=root/'scene.json'
    scene.write_text(json.dumps(dict(instances=True,draws=draws,materials=mats)))
    key=secrets.token_hex(32)
    proc=subprocess.Popen([exe,'--serve','0','--scene',scene,'--out',root/'out'],
        env=dict(os.environ,ASPECT_TOKEN=key))
    try:
        port=root/'out'/'port'
        for _ in range(600):
            if port.exists():break
            if proc.poll() is not None:raise RuntimeError('renderer startup')
            time.sleep(.05)
        with socket.create_connection(('127.0.0.1',int(port.read_text())),timeout=30) as s:
            s.sendall(key.encode())
            with s.makefile('rb') as f:
                for x,updates in [(-.5,1),(.5,1),(.5,0),(-.5,1)]:
                    # Light travels diagonally toward +X and -Z. Shadow at x+0.5.
                    pose=dict(eye=[0,0,3],forward=[0,0,-1],right=[2,0,0],up=[0,1.125,0],
                        ortho=True,ambient=[0]*3,enhanced=False,output='linear',
                        lights=[dict(direction=[.5,0,-1],power=[3]*3)],
                        transforms=[T(0),T(0)],skin=[None,[T(0),T(2*x)]])
                    data=json.dumps(pose).encode()
                    s.sendall(struct.pack('<I',len(data))+data)
                    stats=json.loads(f.read(struct.unpack('<I',f.read(4))[0]))
                    pixels=f.read(stats['bytes'])
                    assert stats['refits']==updates and stats['deformed_vertices']==4*updates
                    def rgb(a):
                        i=4*(1080*3840+1920+round(960*a))
                        return tuple(pixels[i:i+3])
                    assert rgb(x)[0]>100 and rgb(x)[1]<50,rgb(x)
                    assert max(rgb(x+.5))<5,rgb(x+.5)
                    assert min(rgb(.5-x))>100,rgb(.5-x)
        assert proc.wait(timeout=5)==0
    finally:
        if proc.poll() is None:proc.kill();proc.wait()

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path,nargs='?',default=Path(__file__).with_name('world'))
    with tempfile.TemporaryDirectory() as d:run(Path(d),p.parse_args().exe.resolve())
    print('Pose, shadow, unchanged palette and reversal passed.')
