"""Measure why actual primary receivers cannot use the prepared partial moment."""
import sys
sys.dont_write_bytecode=True
import moment as M, re, csv
from moment import np,Path,run,need,log,shutil,subprocess,scratch,argparse
classes='dark moment_full moment_partial clear complete inner outside visits records launch endpoint clauses numeric visits_incomplete residual retry'.split()
def classify(e):
    def edit(f,x,y):M.edit(e,f+'.metal',x,y)
    F='domain';T='domain_tile';C='contour'
    edit(F,'uint size,truth;','uint size,truth,why;')
    edit(F,'if(!(len>0))return 0;','if(!(len>0)){m.why|=8;return 0;}')
    edit(F,'if(abs(h)<=(.0002f+pad)*len||far<=(r+.0004f+pad)*len)return 0;', '''
    uint failure=uint(abs(h)<=(.0002f+pad)*len)+2*uint(far<=(r+.0004f+pad)*len)+4*uint(count>4);
    if(failure){m.why|=failure;return 0;}''')
    edit(T,'if(any(abs(o-X)>B))return 0;','if(any(abs(o-X)>B)){m.why=16;return 0;}')
    edit(T,'if(n==11||n==13)return 0;','if(n==11||n==13){m.why=n==11?32:64;return 0;}')
    edit(T,'if(m.size>=4){failed=true;continue;}','if(m.size>=4){m.why|=4;failed=true;continue;}')
    edit(C,'if(!(length_squared(w)>0))return 0;','if(!(length_squared(w)>0)){m.why|=8;return 0;}')
    edit(C,'if(out.size==4)return 0;','if(out.size==4){m.why|=4;return 0;}')
    mark='    // Instrumentation hook.'
    edit(F,mark,mark+'''
    uint gate=uint(dot(a.N,a.d)<=radius)+2*uint(sign(dot(a.plane,a.V))*dot(a.plane,a.d)<=radius*length(a.plane))
        +4*uint(a.nv<=.04f)+8*uint(!(a.cap<.11f*a.aa*max(.06f,1+dot(a.k,a.V))));
    uint group=shape==3?0:shape==1?3:shape==2?4:a.inside?5:m.why==16?6:m.why==32?7:m.why==64?8:
        (m.why&1)?9:(m.why&2)?10:(m.why&4)?11:(m.why&8)?12:13;
    uint detail=group*256+gate*16+(m.why&15);''')
def count(e,retry=False):
    M.prepare_variant(M.f.domain_counts,e)
    edit=lambda f,x,y:M.edit(e,f+'.metal',x,y)
    classify(e)
    # Classify the first unresolved face or walk limit *after* a
    # receiver-specific retry. Keep the original cell-level probe group.
    if retry:
        edit('domain_tile','m.why=n==11?32:64;', 'm.why=n==11?32:(m.why|64);')
        edit('domain','m.why==64?8:', '(m.why&64)?8:')
        edit('domain','uint detail=group*256+', 'uint detail=((m.why&64)?15u:group)*256+')
    edit('world','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+3*4096*((uint(h.clip.x)+3840*uint(h.clip.y))&511u)')
    M.edit(e,'world.mm','        printf("actual_queries=%llu\\n",total);','''
        for(int k=0;k<4096;k++){
            unsigned long long bins[3]={};
            for(int j=0;j<512;j++)for(int l=0;l<3;l++)bins[l]+=qc[(j*4096+k)*3+l];
            if(bins[1])printf("bucket %d %llu %llu %llu\\n",k,bins[1],bins[0],bins[2]);
        }
        puts("end_buckets");''')
    inc='atomic_fetch_add_explicit(a.count+1,1u,memory_order_relaxed);'
    edit('source','    float3 H=normalize(a.V+w);','    atomic_fetch_add_explicit(a.count+2,1u,memory_order_relaxed);float3 H=normalize(a.V+w);')
    for predict in ('true','false'):
        mark='if(m.size&&resEligible(a,radius,shape))return resResponse<false,'+predict+'>(scene,a,m,EMITTER_COUNT);'
        if mark in (e/'domain.metal').read_text():
            edit('domain',mark,mark.replace('return resResponse','{a.count+=3*3584;'+inc+'return resResponse')+'}')
    edit('domain','    if(shape==3)return 0;','    if(shape==3){a.count+=3*detail;'+inc+'return 0;}')
    edit('domain','        if(projected>.002f){','        if(projected>.002f){a.count+=3*((shape==1?256:512)+gate*16);'+inc)
    edit('domain','#if SOURCE_METHOD==32\n    if(!shape','    a.count+=3*detail;'+inc+'\n#if SOURCE_METHOD==32\n    if(!shape')
    edit('domain','inline bool bandClear(instance_acceleration_structure scene,','inline bool bandClear(instance_acceleration_structure scene,device atomic_uint *counter,')
    p=e/'domain.metal';p.write_text(p.read_text().replace('bandClear(scene,a.origin,','bandClear(scene,a.count,a.origin,'))
    edit('domain','    return pick.intersect(ray(origin,seg/len,','    atomic_fetch_add_explicit(counter,1u,memory_order_relaxed);return pick.intersect(ray(origin,seg/len,')
    M.cached_build(['sh',e/'build.sh'],check=True)
def launch(d,e,name,n=64,frames=2):
    flags=M.domain_law.options(36,n)+' --no-reflect --no-glass'
    result=subprocess.check_output([e/'world',*flags.split(),'--scene',d/'sphere/scene.json','--frames',d/'pair.json','--count',str(frames),'--out',d/name],text=True)
    need(all(marker in result for marker in ('native=3840x2160','reflection=0','glass=0','indirect=disabled','shadow_maps=0')),'unexpected optical path')
    return result
def census(d,name,out,poses=(0,6),retry=False):
    e=d/'counts';shutil.copytree(d/'engine',e)
    count(e,retry)
    rows=[]
    result=launch(d,e,'countsOut').split('end_buckets')
    need(len(result)==3,'count frames')
    for i,frame in zip(poses,result):
        for line in re.findall(r'^bucket (.*)$',frame,re.M):
            k,n,r,m=map(int,line.split())
            rows.append(dict(scene=name,pose=i,reason=classes[k//256],gate=k//16%16,overlap=k%16,requests=n,rays=r,material=m))
    for key in classes:
        q=[r for r in rows if r['reason']==key]
        v=lambda k:sum(r[k] for r in q)
        log(name,key,v('requests'),v('rays'),v('material'),sum(r['requests'] for r in q if not r['gate']))
    if out:
        with out.open('w',newline='') as h:
            w=csv.DictWriter(h,fieldnames=rows[0],lineterminator='\n')
            w.writeheader();w.writerows(rows)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'));p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],a.src)
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    census(d,a.scene,a.out)
if __name__=='__main__':sys.exit(scratch.managed(main))
