"""Check disputed first contacts on flat rigid packets. Disposable native instrumentation."""
import sys, shutil, subprocess, tempfile
sys.dont_write_bytecode=True
from fractions import Fraction
from collections import Counter
from pathlib import Path
import selective, run
from run import np,need

targets={'first':[(11,1053,846),(38,1014,1112),(60,1014,579)],
         'second':[(6,781,1145),(9,763,1073),(20,891,679),(20,672,1039),(35,1790,1280),
                   (36,1063,743),(37,726,1137),(38,970,834),(39,1054,882),(39,992,1191),
                   (41,933,791),(43,1021,1439)]}

def instrument(src,d):
    d.mkdir()
    for name in run.files(src):shutil.copy2(src/name,d/name)
    def swap(file,key,val):
        path=d/file
        s=path.read_text()
        need(s.count(key)==1,'review trace hook '+key)
        path.write_text(s.replace(key,val))
    swap('shared.h','fog,fogOptions,tone,grade;','''fog,fogOptions,tone,grade;
#ifdef __METAL_VERSION__
    device atomic_uint *stats;
#else
    uint64_t stats;
#endif
''')
    def host(key,add):swap('world.mm',key,key+add)
    host('id<MTLDevice> dev=MTLCreateSystemDefaultDevice();',
         'id<MTLBuffer> stats=[dev newBufferWithLength:65536 options:MTLResourceStorageModeShared];')
    host('draws=submitted=0;','a.stats=stats.gpuAddress;')
    host('[enc setFragmentBuffer:hits.starts offset:0 atIndex:7];[enc setFragmentBuffer:hits.records offset:0 atIndex:8];\n                ',
         '[enc useResource:stats usage:MTLResourceUsageRead|MTLResourceUsageWrite stages:MTLRenderStageFragment];')
    host('[e setBuffer:hits.starts offset:0 atIndex:7];','[e useResource:stats usage:MTLResourceUsageRead|MTLResourceUsageWrite];')
    host('if(countOptics)engine.optical.collect();','''
        auto words=(uint32_t*)engine.stats.contents;
        check(words[0]<1000,@"trace overflow");
        for(unsigned i=0;i<words[0];i++){
            printf("ray");for(int j=0;j<10;j++)printf(" %u",words[1+i*10+j]);puts("");
        }
        words[0]=0;
''')
    def shader(k,v):swap('world.metal',k,v)
    shader('Frame &a,float limit=1e20f) {','Frame &a,float limit=1e20f,uint2 pixelID=uint2(~0u)) {')
    for call,pix in [('p+N*.0003f,w','pixel'),('v.p,wr','v.clip.xy'),('v.p,w','v.clip.xy'),('end.p,w','v.clip.xy')]:
        k='land(scene,'+call+',vertices,indices,starts,batches,a)'
        shader(k,k[:-1]+',1e20f,uint2('+pix+'))')
    test='||'.join(f'all(pixelID==uint2({x},{y}))' for rows in targets.values() for _,x,y in rows)
    k='uint j=b.first+3*h.primitive_id;\n        float2 uv=0,bc=h.triangle_barycentric_coord;'
    shader(k,k+'''
        if('''+test+'''){
            uint i=atomic_fetch_add_explicit(a.stats,1u,memory_order_relaxed);
            if(i<1000){
                uint data[10]={pixelID.x,pixelID.y,j,as_type<uint>(h.distance),
                               as_type<uint>(origin.x),as_type<uint>(origin.y),as_type<uint>(origin.z),
                               as_type<uint>(w.x),as_type<uint>(w.y),as_type<uint>(w.z)};
                for(uint k=0;k<10;k++)atomic_store_explicit(a.stats+1+i*10+k,data[k],memory_order_relaxed);
            }
        }
''')
    subprocess.run(['sh',d/'build.sh'],check=True)

def trace(exe,scene,mode,i,d):
    log=subprocess.check_output([exe,'--legacy-packet','--scene',scene/'scene.json','--out',d,'--start',str(i),'--count','1',
                                 '--save-frame',str(i),*run.MODES[mode].split()],text=True)
    rays=[tuple(map(int,l.split()[1:])) for l in log.splitlines() if l.startswith('ray ')]
    return run.rgb(d/f'{i:06}.png'),rays

# All captured coordinates, poses and directions are finite binary32.
# A common power-of-two scale turns them into exact Python integers.
S=1<<149
def fixed(v):return tuple(int(float(x)*S) for x in v)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def cross(a,b):
    return tuple(a[i]*b[j]-a[j]*b[i] for i,j in ((1,2),(2,0),(0,1)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))

class Geometry:
    def __init__(self,scene):
        self.s=run.load(scene/'scene.json')
        self.frames=run.load(scene/'frames.json')
        v=np.fromfile(scene/self.s['vertices'],'<f4').reshape(-1,8)[:,:3]
        ix=np.fromfile(scene/self.s['indices'],'<u4').reshape(-1,3)
        self.tri=v[ix]
        need(np.isfinite(self.tri).all(),'unsupported nonfinite geometry')
        self.lo=self.tri.min(1).astype('f8')
        self.hi=self.tri.max(1).astype('f8')
    def contacts(self,i,ray,far):
        o,w=map(fixed,np.array(ray,'u4').view('f4').reshape(2,3))
        near=Fraction(float(np.float32(.0002)))
        far=Fraction(float(far))
        hits=[]
        for draw in self.s['draws']:
            off=np.array(self.frames[i]['offsets'][draw['object']],'f4')
            p=sub(o,fixed(off))
            # Exact segment bounds in object space, rounded out once to double.
            ends=np.array([[float((x+t*y)/S) for x,y in zip(p,w)] for t in (near,far)])
            low=np.nextafter(ends.min(0),-np.inf)
            high=np.nextafter(ends.max(0),np.inf)
            j=draw['first']//3
            r=slice(j,j+draw['count']//3)
            active=np.all((self.hi[r]>=low)&(self.lo[r]<=high),axis=1)
            for k in np.flatnonzero(active)+j:
                a,b,c=map(fixed,self.tri[k])
                e,f,q=sub(b,a),sub(c,a),sub(p,a)
                n=cross(e,f)
                det=dot(n,w)
                if not det:
                    need(not any(n) or dot(n,q)!=0,'coplanar ray requires separate test')
                    continue
                u,v=dot(q,cross(f,w)),dot(q,cross(w,e))
                if det<0:u,v=-u,-v
                if min(u,v,abs(det)-u-v)<0:continue
                t=Fraction(-dot(q,n),det)
                if near<=t<=far:
                    need(self.s['materials'][draw['material']]['cutoff']<0,'mask requires independent coverage')
                    hits.append((t,int(k*3),min(u,v,abs(det)-u-v)/abs(det)))
        return sorted(hits)

def decide(geo,i,x,y,rays):
    groups=[]
    for rows in rays:
        grouped={}
        for a,b,j,t,*ray in rows:
            if (a,b)==(x,y):grouped.setdefault(tuple(ray),[]).append((j,t))
        groups.append(grouped)
    need(groups[0].keys()==groups[1].keys(),'different returning rays')
    shared=groups[0].keys()
    changes=[r for r in shared if sorted(groups[0][r])!=sorted(groups[1][r])]
    need(len(changes)==1,'need a single divergent shared ray')
    r=changes[0]
    (j,t),=groups[0][r]
    (k,u),=groups[1][r]
    far=float(np.array([t,u],'u4').view('f4').max())*1.01
    hits=geo.contacts(i,r,far)
    print(i,x,y,'ordered/local',j,k,'delta steps',u-t,'contacts',
          [(a,float(d),b) for d,a,b in hits[:4]],flush=True)
    need(hits and (len(hits)==1 or hits[0][0]<hits[1][0]) and hits[0][2]>0,'no unique interior winner')
    return {j:'ordered',k:'local'}.get(hits[0][1],'neither')

def check(root,room):
    scene=run.W/'assets'/room
    geo=Geometry(scene)
    modes=('ordered','local')
    ids=sorted({i for i,x,y in targets[room]})
    base=[run.invoke(root/'base/world',scene,m,max(ids)+1,0,root/(room+m),ids,paths_only=True) for m in modes]
    votes=Counter()
    for i in ids:
        plain=[run.rgb(out[i]) for out in base]
        measured=[trace(root/'trace/world',scene,m,i,root/(room+m+str(i))) for m in modes]
        for frame,x,y in targets[room]:
            if frame!=i:continue
            need(np.any(plain[0][y,x]!=plain[1][y,x]),'target no longer differs')
            for img,(traced,_) in zip(plain,measured):
                need(np.array_equal(img[y,x],traced[y,x]),'instrumented pixel changed')
            result=decide(geo,i,x,y,[rows for _,rows in measured])
            print(room,result,flush=True)
            votes[result]+=1
    print(room,dict(votes),flush=True)
    expected={'first':dict(local=3),'second':dict(local=3,ordered=7,neither=2)}
    need(votes==expected[room],'adjudication changed, review contacts')

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        run.build(root/'base')
        print('engine',selective.comparison.fingerprint(run.files(root/'base')),flush=True)
        instrument(root/'base',root/'trace')
        for room in targets:check(root,room)
