"""Build a surface-area split tree and launch the offline Metal integrator."""
import argparse, array, hashlib, json, math, os, pathlib, resource, struct, subprocess, sys, tempfile, time
P=pathlib.Path
HERE=P(__file__).resolve().parent
def sha(b):return hashlib.sha256(b).hexdigest()
def bounds(items):
    return ([min(r[k] for _,r in items)-.00002 for k in range(3)],
            [max(r[4+k] for _,r in items)+.00002 for k in range(3)])
def area(items):
    a,b=bounds(items)
    x,y,z=[j-i for i,j in zip(a,b)]
    return len(items)*(x*y+y*z+x*z)
def tree(items,nodes):
    lo,hi=bounds(items)
    pos=len(nodes)
    nodes.append(None)
    leaf=-1
    if len(items)==1:leaf=items[0][0]
    else:
        choices=[]
        for k in range(3):
            order=sorted(items,key=lambda t:t[1][k]+t[1][k+4])
            for i in range(1,len(order)):
                l,r=order[:i],order[i:]
                choices.append((area(l)+area(r),l,r))
        _,l,r=min(choices,key=lambda t:t[0])
        tree(l,nodes)
        tree(r,nodes)
    nodes[pos]=[*lo,leaf,*hi,len(nodes)]
def build(doc,index):
    f=doc['frames'][index]
    s=[doc,*doc['replacements']][f['packet']]
    assert (s['width'],s['height'])==(3840,2160)
    rows=[r.copy() for r in s['rows']]
    for scale,change in zip(f['edit'],s['delta'],strict=True):
        for i,d in enumerate(change):
            rows[i]=[v+scale*x for v,x in zip(rows[i],d,strict=True)]
    n=s['panels']
    data=f['basis']+rows[0]
    for row in rows[1:n+1]:data.extend(row)
    sheets=[]
    for k,u,v,h,a,d,b,e,R,G,B,m in rows[n+1:]:
        k,u,v=map(int,(k,u,v))
        assert [u,v]==[i for i in range(3) if i!=k] and a<b and d<e and m in (-1,0,1)
        lo=[h]*3;hi=lo.copy()
        lo[u],lo[v],hi[u],hi[v]=a,d,b,e
        r=[*lo,k,*hi,0,R,G,B,m]
        data.extend(r);sheets.append(r)
    nodes=[]
    tree(list(enumerate(sheets)),nodes)
    return n,len(nodes),array.array('f',data).tobytes(),array.array('f',sum(nodes,[])).tobytes()
def main():
    start=time.monotonic()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=P);p.add_argument('frame',type=int);p.add_argument('output',type=P)
    p.add_argument('--exe',type=P,required=True)
    for name,val in dict(spp=16,batch=1,depth=256,seed=0).items():p.add_argument('--'+name,type=int,default=val)
    p.add_argument('--crop',nargs=4,type=int,default=[0,0,3840,2160])
    p.add_argument('--pixels',type=P,help='JSON array of [x,y] pairs in storage order')
    a=p.parse_args()
    side=math.isqrt(a.spp)
    assert sys.byteorder=='little' and side*side==a.spp and 0<side<=32768 and a.batch>0 and a.depth>0
    raw=a.input.read_bytes()
    doc=json.loads(raw)
    assert 0<=a.frame<len(doc['frames'])
    lamps,nodes,data,treebytes=build(doc,a.frame)
    x,y,w,h=a.crop
    assert min(x,y)>=0 and min(w,h)>0 and x+w<=3840 and y+h<=2160
    pixels=array.array('I')
    if a.pixels:
        for i,j in json.loads(a.pixels.read_text()):
            assert 0<=i<3840 and 0<=j<2160
            pixels.append(3840*j+i)
    else:
        for j in range(y,y+h):pixels.extend(range(j*3840+x,j*3840+x+w))
    count=len(pixels)
    # Frame salt decorrelates temporal uncertainty. Different packet files may
    # share random numbers at identical frame/seed, never within a replica pair.
    key=(a.seed+0x9e3779b9*a.frame)&0xffffffff
    buf=struct.pack('<8I',count,lamps,nodes,key,side,0,a.batch,a.depth)
    for b in (data,treebytes,pixels.tobytes()):buf+=struct.pack('<I',len(b))+b
    prep=time.monotonic()-start
    with tempfile.TemporaryFile() as tmp:
        run=subprocess.run([a.exe.resolve(),HERE/'path.metal'],input=buf,stdout=tmp,stderr=subprocess.PIPE)
        if run.returncode:sys.exit(run.stderr.decode() or str(run.returncode))
        meta=json.loads(run.stderr.decode().splitlines()[-1])
        assert tmp.tell()==36*count
        tmp.seek(0)
        for ext,k in [('', 'sha256'),('.tail','tail_sha256'),('.deep','deep_sha256')]:
            b=tmp.read(12*count)
            path=P(str(a.output)+ext)
            with tempfile.TemporaryDirectory(dir=path.parent) as stage:
                f=P(stage)/'plane'
                f.write_bytes(b)
                os.replace(f,path)
            meta[k]=sha(b)
    meta.update(input=sha(raw),frame=a.frame,seed=a.seed,spp=a.spp,batch=a.batch,depth=a.depth,
        crop=None if a.pixels else a.crop,pixels=sha(pixels.tobytes()),count=count,prep_s=prep,
        wall_s=time.monotonic()-start,child_peak_rss_bytes_macos=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        source={n:sha((HERE/n).read_bytes()) for n in ('render.py','run.mm','path.metal')},binary=sha(a.exe.read_bytes()))
    line=json.dumps(meta)
    P(str(a.output)+'.json').write_text(line+'\n')
    print(line)
if __name__=='__main__':main()
