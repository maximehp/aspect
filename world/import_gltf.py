"""Convert a local, trusted glTF 2 triangle scene to the Aspect world contract."""
import argparse,base64,io,struct,sys,urllib.parse as url,tempfile,shutil
from PIL import Image
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'benchmarks/aspect-world/assets'))
from common import *

def require(ok,msg):
    if not ok: raise ValueError(msg)
def at(a,i):
    require(type(i)==int and 0<=i<len(a),f'invalid reference {i}')
    return a[i]
def vec(x,n):
    v=np.asarray(x,dtype=float)
    require(v.shape==(n,) and np.isfinite(v).all(),'invalid vector')
    return v
def transform(n):
    if 'matrix' in n:
        require(not set(n)&{'translation','rotation','scale'},'matrix with TRS')
        return vec(n['matrix'],16).reshape(4,4).T
    q=vec(n.get('rotation',[0,0,0,1]),4)
    require(abs(np.linalg.norm(q)-1)<.001,'rotation must be a unit quaternion')
    x,y,z,t=unit(q); R=np.array([[1-2*(y*y+z*z),2*(x*y-z*t),2*(x*z+y*t)],
        [2*(x*y+z*t),1-2*(x*x+z*z),2*(y*z-x*t)],
        [2*(x*z-y*t),2*(y*z+x*t),1-2*(x*x+y*y)]])
    T=np.eye(4); T[:3,:3]=R*vec(n.get('scale',[1]*3),3); T[:3,3]=vec(n.get('translation',[0]*3),3)
    return T

def convert(args,path):
    src=args.input.resolve(); raw=src.read_bytes(); deps={src.name:digest(raw)}; blob=None
    if raw[:4]==b'glTF':
        version,size=struct.unpack_from('<II',raw,4)
        require(version==2 and size==len(raw),'bad GLB header')
        chunks=[]; pos=12
        while pos<size:
            n,k=struct.unpack_from('<I4s',raw,pos); pos+=8
            require(n%4==0 and pos+n<=size,'bad GLB chunk')
            chunks.append((k,raw[pos:pos+n])); pos+=n
        require(chunks and chunks[0][0]==b'JSON' and len(chunks)<=2,'expected JSON and optional BIN')
        if len(chunks)==2:
            require(chunks[1][0]==b'BIN\0','expected BIN'); blob=chunks[1][1]
        raw=chunks[0][1]
    d=json.loads(raw); require(d['asset']['version']=='2.0','requires glTF 2.0')
    require(not set(d.get('extensionsRequired',[]))-{'EXT_texture_webp','KHR_materials_transmission','KHR_materials_ior'},'unsupported required extensions '+str(d.get('extensionsRequired')))
    notes=set('ignored optional extension '+k for k in d.get('extensionsUsed',[]) if k not in ('EXT_texture_webp','KHR_materials_transmission','KHR_materials_ior'))
    if d.get('animations') and args.animation is None: notes.add('authored animations replaced by benchmark motion')
    if d.get('cameras'): notes.add('authored cameras replaced')
    def data(uri):
        if uri.startswith('data:'):
            h,b=uri.split(',',1); b=url.unquote_to_bytes(b)
            return base64.b64decode(b,validate=True) if h.endswith(';base64') else b
        u=url.urlsplit(uri); require(not (u.scheme or u.netloc or u.query or u.fragment),'local relative resources only')
        f=(src.parent/url.unquote(u.path)).resolve()
        require(f.is_relative_to(src.parent),'resource escapes input directory')
        b=f.read_bytes(); deps[str(f.relative_to(src.parent))]=digest(b); return b
    buffers=[]
    for j,b in enumerate(d.get('buffers',[])):
        v=data(b['uri']) if 'uri' in b else (blob if j==0 else None)
        n=b['byteLength']; require(v is not None and 0<n<=len(v),'missing or short buffer')
        buffers.append(v[:n])
    def view(i):
        v=at(d['bufferViews'],i); b=at(buffers,v['buffer']); a=v.get('byteOffset',0); n=v['byteLength']
        require(a>=0 and n>0 and a+n<=len(b),'bufferView outside buffer')
        return memoryview(b)[a:a+n],v.get('byteStride')
    def acc(i,kind):
        a=at(d['accessors'],i); require('sparse' not in a and 'bufferView' in a,'sparse or absent accessor data unsupported')
        b,s=view(a['bufferView']); t=a['componentType']; norm=a.get('normalized',False)
        dim={'TIME':1,'SCALAR':1,'VEC2':2,'VEC3':3}[kind]
        require(a['type']==('SCALAR' if kind=='TIME' else kind) and ((kind=='SCALAR' and t in (5121,5123,5125) and not norm) or
            (kind!='SCALAR' and ((t==5126 and not norm) or (kind=='VEC2' and t in (5121,5123) and norm)))),'unsupported accessor format for '+kind)
        dt=np.dtype({5121:'u1',5123:'<u2',5125:'<u4',5126:'<f4'}[t]); k=dt.itemsize
        count=a['count']; off=a.get('byteOffset',0); stride=dim*k if s is None else s
        require(count>0 and off>=0 and off%k==0 and stride>=dim*k and stride%k==0 and off+(count-1)*stride+dim*k<=len(b),'invalid accessor span or stride')
        x=np.ndarray((count,dim),dt,b,off,(stride,k))
        return x.astype(float)/np.iinfo(dt).max if norm else x
    w=World(path); images={}; mats={}; seen=set(); instance=[]; unique={}; moving=set(args.move_node or [])
    tracks={}; parents={}
    if args.animation is not None:
        require(not moving and np.isfinite(args.fps) and args.fps>0,'animation needs positive fps and no --move-node')
        clip=at(d.get('animations',[]),args.animation)
        for channel in clip['channels']:
            target=channel['target']; j=target['node']; node=at(d['nodes'],j)
            require(target['path']=='translation' and 'matrix' not in node and j not in tracks,
                    'only one translation track per TRS node supported')
            sample=at(clip['samplers'],channel['sampler']); mode=sample.get('interpolation','LINEAR')
            require(mode in ('LINEAR','STEP'),'only LINEAR and STEP supported')
            times=acc(sample['input'],'TIME').ravel().astype(float)
            values=acc(sample['output'],'VEC3').astype(float)
            require(len(times)==len(values) and np.isfinite(times).all() and np.isfinite(values).all()
                    and times[0]>=0 and (np.diff(times)>0).all(),'invalid keyframes')
            tracks[j]=(times,values-vec(node.get('translation',[0]*3),3),mode)
        require(tracks,'empty animation')
        moving=set(tracks)
    group_for={node:i+1 for i,node in enumerate(sorted(moving))}
    def texture(info):
        if info is None: return None
        require(info.get('texCoord',0)==0 and not info.get('extensions'),'only untransformed TEXCOORD_0 supported')
        t=at(d['textures'],info['index']); i=t.get('extensions',{}).get('EXT_texture_webp',t)['source']
        if 'sampler' in t:
            s=at(d['samplers'],t['sampler'])
            require(all(s.get(k,10497)==10497 for k in ('wrapS','wrapT')),'only repeat wrapping supported')
            if 'minFilter' in s or 'magFilter' in s: notes.add('sampler filters replaced by common filtering')
        if i not in images:
            im=at(d['images'],i); b=data(im['uri']) if 'uri' in im else bytes(view(im['bufferView'])[0])
            with Image.open(io.BytesIO(b)) as pic:
                require(pic.format in ('PNG','JPEG','WEBP'),'only PNG/JPEG/WebP images supported')
                pic.load(); ext=pic.format.lower()
                if ext=='webp':
                    stream=io.BytesIO(); pic.convert('RGBA').save(stream,format='PNG')
                    b=stream.getvalue(); ext='png'
            images[i]='map-'+digest(b)+'.'+ext; (w.path/images[i]).write_bytes(b)
        return images[i]
    def material(i):
        if i in mats: return mats[i]
        m={} if i is None else at(d['materials'],i); p=m.get('pbrMetallicRoughness',{})
        require(m.get('alphaMode','OPAQUE') in ('MASK','OPAQUE'),'BLEND unsupported')
        ext=m.get('extensions',{})
        tr=ext.get('KHR_materials_transmission',{})
        require('transmissionTexture' not in tr,'transmissionTexture unsupported')
        transmission=float(tr.get('transmissionFactor',0))
        ior=float(ext.get('KHR_materials_ior',{}).get('ior',1.5))
        scale=float(m.get('normalTexture',{}).get('scale',1))
        require(0<=transmission<=1 and 1<=ior and np.isfinite([scale,ior]).all(),'invalid optics')
        if transmission: notes.add('transmission approximated by limited interface tracing with --glass')
        if 'normalTexture' in m: notes.add('UV triangle tangents reconstructed with --normals')
        for k in ['occlusionTexture']:
            if k in m: notes.add('ignored '+k)
        if not m.get('doubleSided'): notes.add('single-sided faces made two-sided')
        base=vec(p.get('baseColorFactor',[1]*4),4); em=vec(m.get('emissiveFactor',[0]*3),3)
        metal=float(p.get('metallicFactor',1)); rough=float(p.get('roughnessFactor',1))
        cut=float(m.get('alphaCutoff',.5)) if m.get('alphaMode')=='MASK' else -1
        require(np.all((base>=0)&(base<=1)) and np.all(em>=0) and 0<=metal<=1 and 0<=rough<=1 and (cut>=0 or m.get('alphaMode')!='MASK'),'invalid material factors')
        mats[i]=len(w.materials)
        w.materials.append(dict(name=m.get('name',''),base=base.tolist(),texture=texture(p.get('baseColorTexture')),
            metallic=metal,roughness=rough,cutoff=cut,mrTexture=texture(p.get('metallicRoughnessTexture')),
            normal=texture(m.get('normalTexture')),normalScale=scale,transmission=transmission,ior=ior,
            emissive=em.tolist(),emissiveTexture=texture(m.get('emissiveTexture'))))
        return mats[i]
    compact=getattr(args,'instances',False)
    prototypes={}
    lo=np.full(3,np.inf)
    hi=-lo
    def walk(j,parent,group):
        require(j not in seen,'cycle or multiply parented node'); seen.add(j)
        n=at(d['nodes'],j); T=parent@transform(n)
        require('skin' not in n and 'EXT_mesh_gpu_instancing' not in n.get('extensions',{}),'skin or extension instancing unsupported')
        if j in moving:
            parents[j]=(group,parent[:3,:3].copy())
            group=group_for[j]
        if 'mesh' in n:
            mi=n['mesh']; mesh=at(d['meshes'],mi); instance.append(dict(node=j,mesh=mi,world=T.tolist()))
            if not moving: group=1+(len(instance)-1)%8
            for pi,p in enumerate(mesh['primitives']):
                require(p.get('mode',4)==4 and not p.get('targets'),'only static TRIANGLES supported')
                a=p['attributes']; pos=acc(a['POSITION'],'VEC3').astype(float)
                idx=acc(p['indices'],'SCALAR').ravel() if 'indices' in p else np.arange(len(pos))
                require(len(idx)>0 and len(idx)%3==0 and idx.max()<len(pos),'bad triangle indices')
                idx=idx.reshape(-1,3); unique[(mi,pi)]=len(idx)
                mat=material(p.get('material')); m=w.materials[mat]
                require('TEXCOORD_0' in a or not any(m[k] for k in ['texture','mrTexture','emissiveTexture','normal']),'textured primitive missing UV0')
                uv=acc(a['TEXCOORD_0'],'VEC2') if 'TEXCOORD_0' in a else np.zeros((len(pos),2))
                require(len(uv)==len(pos),'UV count mismatch')
                for k in set(a)-{'POSITION','NORMAL','TEXCOORD_0'}: notes.add('ignored attribute '+k)
                if 'NORMAL' in a: normal=acc(a['NORMAL'],'VEC3')
                else:
                    notes.add('missing normals generated flat, vertices expanded')
                    tri=pos[idx]; normal=np.repeat(unit(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])),3,axis=0)
                    pos=tri.reshape(-1,3); uv=uv[idx.ravel()]; idx=np.arange(len(pos)).reshape(-1,3)
                if not compact:
                    w.add(pos,normal,uv,idx,T,mat,group,node=j,mesh=mi,primitive=pi)
                else:
                    A=T[:3,:3]
                    require(np.allclose(T[3],[0,0,0,1]) and abs(np.linalg.det(A))>0,'singular or non-affine placement')
                    rev=np.linalg.det(A)<0
                    key=(mi,pi,rev)
                    if key not in prototypes:
                        w.add(pos,normal,uv,idx[:,[0,2,1]] if rev else idx,np.eye(4),mat,group)
                        prototypes[key]=dict(w.draws[-1])
                    else:
                        w.draws.append(dict(prototypes[key]))
                    w.draws[-1].update(object=group,node=j,mesh=mi,primitive=pi,affine=T[:3].tolist())
                    placed=(pos@A.T+T[:3,3]).astype('<f4')
                    np.minimum(lo,placed.min(0),out=lo)
                    np.maximum(hi,placed.max(0),out=hi)
        for c in n.get('children',[]): walk(c,T,group)
    scene=args.scene if args.scene is not None else d.get('scene',0)
    for j in at(d['scenes'],scene).get('nodes',[]): walk(j,np.eye(4),0)
    require(w.v and moving<=seen,'empty scene or missing moving node')
    groups=max(x['object'] for x in w.draws)
    if tracks: groups=len(tracks)
    else: require(groups and (not moving or set(range(1,len(moving)+1))<={x['object'] for x in w.draws}),'moving node has no geometry')
    p=np.array([lo,hi]) if compact else np.concatenate(w.v)[:,:3].astype(float); center=(p.max(0)+p.min(0))/2
    scale=args.scale or np.linalg.norm(np.ptp(p,axis=0))*.25
    require(scale>0 and 0<args.hfov<179,'invalid motion scale or horizontal FOV')
    eye=vec(args.eye,3) if args.eye else center+[0,.5*scale,4.5*scale]
    f=(vec(args.target,3) if args.target else center)-eye
    if tracks and len(d['animations'])>1: notes.add('only the selected translation clip was sampled')
    if args.strict: require(not notes,'lossy conversion: '+str(sorted(notes)))
    frames=motion(eye,f,math.tan(math.radians(args.hfov)/2),scale,0 if tracks else groups)
    if tracks:
        last=math.ceil(max(t[-1] for t,_,_ in tracks.values())*args.fps)
        require(last<1024,'clip exceeds 1024 poses, reduce --fps')
        frames=frames[:last+1]
        for i,frame in enumerate(frames):
            offsets=np.zeros((groups+1,3)); time=i/args.fps
            # Traversal order ensures that a nested track inherits all ancestor displacement.
            for j,(parent,basis) in parents.items():
                t,v,mode=tracks[j]
                delta=(v[max(0,np.searchsorted(t,time,side='right')-1)] if mode=='STEP'
                       else np.array([np.interp(time,t,c) for c in v.T]))
                offsets[group_for[j]]=offsets[parent]+basis@delta
            frame['offsets']=offsets.tolist()
    w.finish(frames,scene=scene,dependencies=deps,animation=args.animation,fps=args.fps if tracks else None,
        instances=instance,uniqueMeshTriangles=sum(unique.values()),substitutions=sorted(notes),
        motion=dict(eye=eye.tolist(),forward=f.tolist(),scale=scale,hfov=args.hfov,moveNodes=args.move_node))
    if compact:
        scene_data=json.loads((path/'scene.json').read_text())
        save(path/'scene.json',dict(scene_data,instances=True))
        audit=json.loads((path/'audit.json').read_text())
        save(path/'audit.json',dict(audit,bounds=[lo.tolist(),hi.tolist()],
             placedTriangles=sum(x['count']//3 for x in w.draws),instancesFormat=True))
        (path/'SHA256SUMS').write_text(''.join(digest(f.read_bytes())+'  '+f.name+'\n'
            for f in sorted(path.iterdir()) if f.name!='SHA256SUMS'))
    for note in sorted(notes): print('warning:',note,file=sys.stderr)

def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('input',type=Path); a.add_argument('output',type=Path)
    a.add_argument('--scene',type=int); a.add_argument('--eye',type=float,nargs=3); a.add_argument('--target',type=float,nargs=3)
    a.add_argument('--hfov',type=float,default=70); a.add_argument('--scale',type=float,help='motion and light distance unit in metres')
    a.add_argument('--move-node',type=int,action='append',help='move this node subtree, repeat for independent groups. Default cycles mesh instances through eight groups')
    a.add_argument('--animation',type=int,help='sample this zero-based translation clip instead of procedural object motion')
    a.add_argument('--fps',type=float,default=60,help='authored samples per second, up to 1024 poses')
    a.add_argument('--strict',action='store_true',help='reject reported substitutions')
    a.add_argument('--instances',action='store_true',help='World-only shared mesh packet')
    args=a.parse_args()
    try:
        require(not args.output.exists(),'output already exists')
        with tempfile.TemporaryDirectory(dir=args.output.parent) as t:
            path=Path(t)/'world'; convert(args,path); path.rename(args.output)
    except Exception as e: a.error(f'{type(e).__name__}: {e}')
if __name__=='__main__': main()
