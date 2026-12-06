"""Exercise GLB optics, nested translation bases, STEP endpoints and rejection."""
import io,json,struct,subprocess,sys,tempfile
from pathlib import Path
from PIL import Image
import numpy as np
with tempfile.TemporaryDirectory() as folder:
    tmp=Path(folder)
    data=bytearray()
    doc=dict(asset=dict(version='2.0'),bufferViews=[],accessors=[],scenes=[dict(nodes=[1])],
        nodes=[dict(mesh=0,translation=[1,0,0]),dict(scale=[2,1,1],children=[0])],
        textures=[dict(source=0)],extensionsRequired=['KHR_materials_transmission','KHR_materials_ior'])
    def view(raw):
        data.extend(bytes(-len(data)%4))
        doc['bufferViews'].append(dict(buffer=0,byteOffset=len(data),byteLength=len(raw)))
        data.extend(raw)
        return len(doc['bufferViews'])-1
    def acc(rows,kind):
        doc['accessors'].append(dict(bufferView=view(np.array(rows,'<f4').tobytes()),count=len(rows),componentType=5126,type=kind))
        return len(doc['accessors'])-1
    pic=io.BytesIO();Image.new('RGB',(2,2),(165,128,245)).save(pic,'PNG')
    doc['images']=[dict(bufferView=view(pic.getvalue()),mimeType='image/png')]
    doc['materials']=[dict(normalTexture=dict(index=0,scale=.6),pbrMetallicRoughness=dict(metallicFactor=0),
        extensions=dict(KHR_materials_transmission=dict(transmissionFactor=.8),KHR_materials_ior=dict(ior=1.4)))]
    doc['meshes']=[dict(primitives=[dict(material=0,attributes=dict(
        POSITION=acc([[-1,0,0],[1,0,0],[0,1,0]],'VEC3'),TEXCOORD_0=acc([[0,0],[1,0],[.5,1]],'VEC2')))])]
    times=acc([0,1],'SCALAR')
    clip=dict(samplers=[dict(input=times,output=acc([[1,0,0],[2,0,0]],'VEC3')),
                        dict(input=times,output=acc([[0,0,0],[0,1,0]],'VEC3'),interpolation='STEP')],
              channels=[dict(sampler=j,target=dict(node=j,path='translation')) for j in range(2)])
    doc['animations']=[clip];doc['buffers']=[dict(byteLength=len(data))]
    def chunk(k,b,pad):
        b+=pad*(-len(b)%4)
        return struct.pack('<I4s',len(b),k)+b
    def run(name,*flags):
        body=chunk(b'JSON',json.dumps(doc).encode(),b' ')+chunk(b'BIN\0',bytes(data),b'\0')
        src=tmp/'test.glb';src.write_bytes(struct.pack('<4sII',b'glTF',2,len(body)+12)+body)
        return subprocess.run([sys.executable,Path(__file__).with_name('import_gltf.py'),src,tmp/name,'--animation','0','--fps','2',*flags],capture_output=True)
    result=run('out');assert result.returncode==0,result.stderr
    out=tmp/'out'
    mat=json.loads((out/'scene.json').read_text())['materials'][0]
    assert (out/mat['normal']).is_file() and [mat[k] for k in ('normalScale','transmission','ior')]==[.6,.8,1.4]
    frames=json.loads((out/'frames.json').read_text())
    assert [f['offsets'][1] for f in frames]==[[0,0,0],[1,0,0],[2,1,0]]
    # Repeat the primitive under translated, sheared and mirrored parents.
    # Equal handedness shares a span, opposite handedness reverses winding.
    doc['nodes'][1]['children'] += [2,3]
    doc['nodes'] += [dict(mesh=0,matrix=[1,0,.2,0, .3,1,.4,0, 0,0,1,0, 0,1,0,1]),
                     dict(mesh=0,scale=[-1,2,1])]
    for name,flags in [('flat',[]),('packed',['--instances'])]:
        result=run(name,*flags)
        assert result.returncode==0,result.stderr
    draws=json.loads((tmp/'packed'/'scene.json').read_text())['draws']
    assert [d['first'] for d in draws]==[0,0,3]
    subprocess.run([sys.executable,Path(__file__).parent/'engine/check_instances.py',tmp/'flat',tmp/'packed'],check=True)
    clip['channels'][0]['target']['path']='rotation'
    assert b'only one translation' in run('bad').stderr and not (tmp/'bad').exists()
    print('GLB optics, nested translation, STEP, LINEAR and rotation rejection passed')
