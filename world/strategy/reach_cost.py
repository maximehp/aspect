"""Dynamic group deletion and overflow composition probes for reach.py."""
from reach import *
# A failed region's first 10 entries can include unresolved launch planes,
# source contact, outlines, pre-ordered sides and ordinary convex faces.
def prefix(e):
    T='domain_tile.metal'
    mark='                    cell.n=13;return;'
    M.edit(e,T,mark,'''                    uint histogram=0;
                    for(uint a=0;a<11;a++){
                        uint4 rec=a==10?uint4(ptr,group,k,0):cell.edge[a];
                        uint bin=0;
                        if(rec.z&0x80000000u)bin=1;
                        else if(rec.z==1){
                            device const float4 *f=p+rec.x;
                            float3 norm=normalize(cross(f[1].xyz-f[0].xyz,f[2].xyz-f[0].xyz));
                            float3 p0=f[0].xyz+p[rec.y].xyz-o;
                            bool start=abs(dot(norm,p0))<=dot(abs(norm),B)+pad+.0002f;
                            bool end=abs(dot(norm,D-p0))<=r+pad+.0004f;
                            bin=start?2:end?3:4;
                        }
                        histogram+=1u<<(4*bin);
                    }
                    cell.reserved.x=histogram;
'''+mark)
    count(e)
    M.edit(e,T,'m.why=n==11?32:64;', 'm.why=n==11?32:128+cell.reserved.x;')
    mark='uint detail=group*256+gate*16+(m.why&15);'
    M.edit(e,'domain.metal',mark,mark+'''
    if(shape==0&&m.why>=128){
        uint h=m.why-128;
        for(uint i=0;i<5;i++){
            uint j=(h>>(4*i))&15;
            atomic_fetch_add_explicit(a.count+3*(3700+16*i+j)+1,1u,memory_order_relaxed);
        }
        detail=3600;
    }''')
def rotate(e):
    classify(e)
    M.edit(e,'domain.h','        auto d=(float4*)(n+end);','''
        // Two warmup poses, then paired interventions and their reverse.
        const int tags[]={0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17};
        static int call=0;
        int k=call++/2-1,j=k<0?0:k%36;
        n[0].lo.y=word(tags[j<18?j:35-j]);
        printf("skip=%d\\n",tags[j<18?j:35-j]);
        auto d=(float4*)(n+end);''')
    mark='uint detail=group*256+gate*16+(m.why&15);'
    M.edit(e,'domain.metal',mark,mark+'''
    uint skip=as_type<uint>(reinterpret_cast<device const float4 *>(g.atlas)[0].y);
    // Preserve every classification and the full setup. Replace requested
    // evaluations by black only to measure their marginal GPU demand.
    if(skip==17||skip==group||(group==4&&skip==(gate==0?14u:15u))||
       (skip==16&&group!=8))return 0;'''.replace('skip==group','(skip&&skip==group)'))
    # skip 1 or 2 takes effect at the ordinary analytic shortcut
    M.edit(e,'domain.metal','        if(projected>.002f){','        if(projected>.002f){if(skip==(shape==1?1u:2u))return 0;')
    M.cached_build(['sh',e/'build.sh'],check=True)
def cost(d,name):
    e=d/'engine'
    q=d/'prefix';shutil.copytree(e,q);prefix(q)
    for i,frame in zip([0,6],launch(d,q,'prefixOut').split('end_buckets')):
        for line in re.findall(r'^bucket (.*)$',frame,re.M):
            k,n,r,m=map(int,line.split())
            if k>=3600:log('prefix',name,i,k,n,r,m)
    rotate(e)
    f=run.load(d/'pair.json')
    run.put(d/'pair.json',f*73)
    out=launch(d,e,'drop',frames=146)
    skip=list(map(int,re.findall(r'^skip=(\d+)',out,re.M)))
    rows=run.read(d/'drop/frames.csv')
    need(len(skip)==len(rows)==146,'one bind per frame')
    for k in range(18):
        dt=[float(r['gpu_ms']) for tag,r in zip(skip[2:],rows[2:]) if tag==k]
        log('skip',name,k,round(np.mean(dt),5),*dt)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    cost(d,a.scene)
if __name__=='__main__':sys.exit(scratch.managed(main))
