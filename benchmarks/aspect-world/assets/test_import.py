from common import *
from PIL import Image
import io,struct,subprocess,sys,tempfile,base64
def chunk(k,b,pad):
    b+=pad*(-len(b)%4); return struct.pack('<I',len(b))+k+b
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp); out=p/'world'; im=io.BytesIO(); Image.new('RGBA',(1,1),(12,64,192,128)).save(im,format='PNG')
    v=np.array([[0,0,0,1,1,0,0,0],[1,0,0,1,1,0,1,0],[0,1,0,1,1,0,0,1]],'<f4')
    b=v.tobytes()+bytes([0,1,2,0])+im.getvalue()
    d=dict(asset=dict(version='2.0'),scenes=[dict(nodes=[0])],nodes=[dict(translation=[1,2,3],children=[1,2]),dict(mesh=0,scale=[-2,1,1]),dict(mesh=0)],
        buffers=[dict(byteLength=len(b))],bufferViews=[dict(buffer=0,byteLength=96,byteStride=32),dict(buffer=0,byteOffset=96,byteLength=3),dict(buffer=0,byteOffset=100,byteLength=len(b)-100)],
        accessors=[dict(bufferView=0,byteOffset=o,count=3,type=t,componentType=5126) for o,t in [(0,'VEC3'),(12,'VEC3'),(24,'VEC2')]]+[dict(bufferView=1,count=3,type='SCALAR',componentType=5121)],
        meshes=[dict(primitives=[dict(attributes=dict(POSITION=0,NORMAL=1,TEXCOORD_0=2),indices=3,material=0)])],
        images=[dict(bufferView=2,mimeType='image/png')],textures=[dict(source=0)],materials=[dict(doubleSided=True,alphaMode='MASK',emissiveFactor=[1,.5,.2],emissiveTexture=dict(index=0),pbrMetallicRoughness=dict(baseColorTexture=dict(index=0),metallicRoughnessTexture=dict(index=0)))])
    def run(file,dst,ok=True):
        q=subprocess.run([sys.executable,str(Path(__file__).with_name('import_gltf.py')),file,dst],capture_output=True,text=True)
        assert (q.returncode==0)==ok and dst.exists()==ok,q.stderr
        if not ok: print(q.stderr.splitlines()[-1])
    g=chunk(b'JSON',json.dumps(d).encode(),b' ')+chunk(b'BIN\0',b,b'\0')
    file=p/'test.glb'; file.write_bytes(struct.pack('<4sII',b'glTF',2,len(g)+12)+g); run(file,out)
    a=np.fromfile(out/'vertices.bin','<f4').reshape(-1,8)
    assert np.allclose(a[1,:3],[-1,2,3]) and np.allclose(a[0,3:6],unit(np.array([-.5,1,0])))
    assert np.fromfile(out/'indices.bin','<u4').tolist()==[0,2,1,3,4,5]
    m=json.loads((out/'scene.json').read_text())['materials'][0]
    assert m['cutoff']==.5 and m['mrTexture']==m['emissiveTexture']==m['texture'] and (out/m['texture']).read_bytes()==im.getvalue()
    print('GLB nested mirrored nonuniform transform, winding, normals, repeated instances, interleaved accessors, mask and channel bindings passed')
    d['buffers'][0]['uri']='data:application/octet-stream;base64,'+base64.b64encode(b).decode()
    file=p/'test.gltf'; save(file,d); run(file,p/'embedded')
    for f in ['vertices.bin','indices.bin','scene.json','frames.json']: assert (out/f).read_bytes()==(p/'embedded'/f).read_bytes()
    print('data URI parity passed')
    d['accessors'][0]['count']=100;save(file,d);run(file,p/'bad',False)
    d['accessors'][0]['count']=3;d['nodes'][1]['scale']=[0,1,1];save(file,d);run(file,p/'bad',False)
    d['buffers'][0]['uri']='../outside.bin';save(file,d);run(file,p/'bad',False)
    d['extensionsRequired']=['KHR_draco_mesh_compression'];save(file,d);run(file,p/'bad',False)
