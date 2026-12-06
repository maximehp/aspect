"""Independent double replay of the actual shifted contacts exported by Cycles."""
from native_host import np,need,run

def packet_faces(d,i):
    p=d/'sphere'
    scene=run.load(p/'scene.json')
    pose=run.load(p/'frames.json')[i]
    offsets=np.asarray(pose['offsets'],'f4')
    v=np.fromfile(p/'vertices.bin','<f4').reshape(-1,8)[:,:3]
    ids=np.fromfile(p/'indices.bin','<u4')
    faces=[v[ids[g['first']:g['first']+g['count']]].reshape(-1,3,3)+offsets[g['object']] for g in scene['draws']]
    return np.concatenate(faces)

def canonical(a):
    # Sort three vertices, normalize signed zero and compare exact float
    # encodings. Recognize both winding orders without a tolerance match.
    order=np.lexsort((a[:,:,2],a[:,:,1],a[:,:,0]))
    p=np.ascontiguousarray(a[np.arange(len(a))[:,None],order]+np.float32(0))
    return p.reshape(-1,9).view('V36').reshape(-1)

def check(d,i,img):
    a=img.reshape(-1,8,3)[:,::-1]
    chosen=a[:,0,0]>0
    need(chosen.any() and (a[chosen,0]==[1,2,3]).all() and not a[~chosen].any(),'packed film alignment')
    a=a[chosen].copy()
    matched=np.isin(canonical(a[:,4:7]),canonical(packet_faces(d,i)))
    x=a.astype('f8')
    hw=x[:,1,0]>0;lo=x[:,1,1];hi=x[:,1,2]
    o=x[:,2];direction=x[:,3];v=x[:,4:7]
    dot=lambda u,v:np.einsum('ij,ij->i',u,v)
    n=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])
    t=dot(n,v[:,0]-o)/dot(n,direction)
    hit=o+t[:,None]*direction
    valid=(t>lo)&(t<hi)
    for j in range(3):
        valid&=dot(n,np.cross(v[:,(j+1)%3]-v[:,j],hit-v[:,j]))>0
    return dict(records=len(a),packetMissing=int((~matched).sum()),wrongGeometry=int((~valid).sum()),
                wrongHardware=int((~hw).sum()),minParamSlack=min((t-lo).min(),(hi-t).min()))
