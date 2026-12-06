"""Independent transport. Each band uses absolute pixel and replicate keys."""
import argparse, concurrent.futures as futures, hashlib, json, math, os, pathlib, subprocess, sys, tempfile, time
P=pathlib.Path
src=P(__file__).with_name('trace.cpp')
sha=lambda b:hashlib.sha256(b).hexdigest()
def compile_to(exe):
    subprocess.run(['c++','-std=c++17','-O3','-ffp-contract=off',src,'-o',exe],check=True)
def operands(doc,i):
    if not 0<=i<len(doc['frames']): raise ValueError('frame')
    f=doc['frames'][i]
    p=[doc,*doc['replacements']][f['packet']]
    rows=[r.copy() for r in p['rows']]
    for a,delta in zip(f['edit'],p['delta'],strict=True):
        for r,d in zip(rows,delta,strict=True):
            for k,v in enumerate(d):r[k]+=a*v
    n=p['panels']
    yield f['basis']
    yield [*rows[0][:7],n,len(rows)-1-n]
    for r in rows[1:n+1]:yield [*r[:3],2*r[3],2*r[7],*r[4:7]]
    for k,u,v,h,a,d,b,e,R,G,B,m in rows[n+1:]:
        if [u,v]!=[j for j in range(3) if j!=k] or not (a<b and d<e):raise ValueError('axes or support')
        yield [int(k),h,a,b,d,e,R,G,B,int(m)]
def stream(doc,i):
    return ''.join(' '.join(map(str,row))+'\n' for row in operands(doc,i)).encode()
def band(exe,data,crop,spp,seed,depth,ch):
    side=math.isqrt(spp)
    if side*side!=spp or not 1<=side<=32768 or not 0<=seed<2**31:raise ValueError('square spp and nonnegative int31 seed required')
    out=subprocess.check_output([exe,*map(str,(*crop,side,seed,depth,ch))],input=data)
    if len(out)!=4*ch*crop[2]*crop[3]:raise IOError('short band')
    return out
def ordered_bands(pool,work,rows,jobs):
    # Bound completed buffers even if one early band takes much longer.
    from collections import deque
    pending=deque()
    for row in rows:
        pending.append(pool.submit(work,row))
        if len(pending)>=jobs:
            yield pending.popleft().result()
    while pending:
        yield pending.popleft().result()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=P);p.add_argument('frame',type=int);p.add_argument('output',type=P)
    for k,v in dict(spp=1,seed=0,depth=16,jobs=4).items():p.add_argument('--'+k,type=int,default=v)
    p.add_argument('--crop',type=int,nargs=4,default=[0,0,3840,2160])
    p.add_argument('--components',action='store_true');p.add_argument('--exe',type=P)
    a=p.parse_args();b=a.input.read_bytes();data=stream(json.loads(b),a.frame)
    x,y,w,h=a.crop;ch=13 if a.components else 3
    if sys.byteorder!='little' or min(x,y)<0 or min(w,h)<1 or x+w>3840 or y+h>2160:raise ValueError('platform or crop')
    meta=dict(input=sha(b),frame=a.frame,source=sha(src.read_bytes()),spp=a.spp,seed=a.seed,depth=a.depth,crop=a.crop,channels=ch,jobs=a.jobs)
    with tempfile.TemporaryDirectory() as tmp:
        exe=a.exe.resolve() if a.exe else P(tmp)/'trace'
        if not a.exe:compile_to(exe)
        meta['binary']=sha(exe.read_bytes())
        start=time.monotonic()
        def work(j):return band(exe,data,(x,j,w,min(16,y+h-j)),a.spp,a.seed,a.depth,ch)
        digest=hashlib.sha256()
        with tempfile.TemporaryDirectory(dir=a.output.parent) as stage:
            path=P(stage)/'rgb'
            with futures.ThreadPoolExecutor(a.jobs) as pool, path.open('wb') as out:
                for buf in ordered_bands(pool,work,range(y,y+h,16),a.jobs):
                    out.write(buf)
                    digest.update(buf)
            meta.update(seconds=time.monotonic()-start,sha256=digest.hexdigest())
            os.replace(path,a.output)
        P(str(a.output)+'.json').write_text(json.dumps(meta)+'\n')
        print(json.dumps(meta))
if __name__=='__main__':main()
