"""Emit actual signed supports from a disposable GPU reader. Exercise an unrelated CPU consumer."""
import sys
sys.dont_write_bytecode=True
import argparse,subprocess,shutil,time,os,re,hashlib
from pathlib import Path
import shared_walk,domain_counts,external_ray as x
from collective import run,comparison,need,np,log,scratch,M,options
here=Path(__file__).resolve().parent

def before(e,src,mode='stream'):
    e.mkdir();src=src or run.WORLD/'engine'
    for name in run.files(src):shutil.copy2(src/name,e/name)
    if not comparison.fingerprint(run.files(e)).startswith('5524589809c8f921'):
        import persistent
        persistent.prior_policy(e)
    need(comparison.fingerprint(run.files(e)).startswith('5524589809c8f921'),'shared source drift')
    if mode!='previous':shared_walk.patch(e,mode)

def export(e,previous):
    def edit(f,k,v):M.edit(e,f,k,v)
    # Reuse the existing instrumented packet host only for a shared buffer.
    # Remove the original instrumentation to avoid an atomic on every ray.
    M.prepare_variant(domain_counts,e)
    edit('world.mm','queryCounts=[dev newBufferWithLength:4ull*W*H','queryCounts=[dev newBufferWithLength:(16ull+128ull*65536)')
    for file,ref in [('domain.metal','a'),('source.metal','a'),('finite.metal','g')]:
        p=e/file;src=p.read_text()
        old=f'atomic_fetch_add_explicit({ref}.count,1u,memory_order_relaxed);'
        need(old in src,'audit anchor')
        p.write_text(src.replace(old,''))
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts')
    edit('beams.metal','struct BeamReader {','struct BeamReader { bool indirectReader;')
    edit('beams.metal','BeamReader g={nullptr,atlas,','BeamReader g={false,nullptr,atlas,')
    edit('world.metal','BeamReader beams={counts,atlas,','BeamReader beams={false,counts,atlas,')
    edit('world.metal','L+=sphereResponse(scene,beams,a.features.w','beams.indirectReader=onward;L+=sphereResponse(scene,beams,a.features.w')
    edit('domain.metal','    // Instrumentation hook.',r'''
    uint tag=sourceHash(as_type<uint>(a.origin.x)^sourceHash(as_type<uint>(a.origin.y))^
                        sourceHash(as_type<uint>(a.origin.z)+light));
    if((tag&(g.indirectReader?131071u:8191u))==17u&&!a.inside){
        uint j=atomic_fetch_add_explicit(a.count+1,1u,memory_order_relaxed);
        if(j<65536){
            device float4 *out=reinterpret_cast<device float4*>(a.count+4)+8*j;
            out[0]=float4(a.origin,radius);out[1]=float4(D,as_type<float>(shape));
            for(uint k=0;k<4;k++)out[2+k]=float4(m.edge[k],0);
            out[6]=as_type<float4>(uint4(m.size,m.truth,m.unknown,m.full));
            out[7]=as_type<float4>(uint4(m.overflow,uint(g.indirectReader),light,tag));
        }
    }''')
    # Method 36 has no exported overflow sector certificates.
    if previous:
        edit('domain.metal','m.unknown,m.full','0u,0u')
        edit('domain.metal','uint4(m.overflow,uint(g.indirectReader)','uint4(0u,uint(g.indirectReader)')
    edit('world.mm','        unsigned long long total=0;\n        for(int j=0;j<W*H;j++)total+=qc[j];','')
    edit('world.mm','        printf("actual_queries=%llu\\n",total);',r'''
        check(qc[1]>0&&qc[1]<=65536,@"invalid export count");
        double before_write=us();
        FILE* f=fopen(getenv("TRANSFER_OUT"),"wb");
        check(f&&fwrite(qc+4,128,qc[1],f)==qc[1]&&!fclose(f),@"export failure");
        printf("exported %u write_us %.3f\n",qc[1],us()-before_write);''')
    subprocess.run(['sh',e/'build.sh'],check=True)

def triangles(d,s,f):
    start=time.perf_counter()
    v=np.fromfile(d/'sphere'/s['vertices'],'<f4').reshape(-1,8)[:,:3]
    ix=np.fromfile(d/'sphere'/s['indices'],'<u4')
    with (d/'mesh').open('wb') as out:
        for b in s['draws']:
            need(s['materials'][b['material']]['cutoff']<0,'opacity unsupported')
            p=v[ix[b['first']:b['first']+b['count']]]
            (p+np.array(f['offsets'][b['object']],dtype='f4')).tofile(out)
    return 1000*(time.perf_counter()-start)

def power():
    text=run.power()
    return text.splitlines()[0].split("'")[1]+' '+re.search(r'(\d+)%',text)[0]

def read(d,scene,i,secondary,n,rows):
    f=run.load(d/'sphere/frames.json')[i]
    convert=triangles(d,run.load(d/'sphere/scene.json'),f)
    t=time.perf_counter();env={**os.environ,'TRANSFER_OUT':str(d/'laws')}
    opts=options('N4' if secondary else 'N64')
    if secondary:opts=opts.replace('--bypass','--surface-bounce 4 --donor-sky')
    out=d/'test'
    initial=power()
    log('start',scene,i,secondary,initial)
    txt=subprocess.check_output([d/'engine/world','--scene',d/'sphere/scene.json','--count','1',
                                 '--start',str(i),'--out',out,*opts.split()],text=True,env=env)
    wall=1000*(time.perf_counter()-t)
    need('native=3840x2160' in txt and 'exported' in txt,'export')
    run.verify_profile(opts.split(),txt,run.load(d/'sphere/scene.json'))
    frames=run.read(out/'frames.csv')[0];shutil.rmtree(out)
    data=np.fromfile(d/'laws','<f4').reshape(-1,32)
    need(np.isfinite(data[:,:7]).all(),'nonfinite region')
    lights=data[:,30].view('u4')
    # Atomic reservations may arrive in any order. Include multiplicity,
    # origin, offset to source, radius, call class, lamp and endpoint phase.
    signature=hashlib.sha256(b''.join(sorted(a.tobytes() for a in data[:,[0,1,2,3,4,5,6,29,30,31]]))).hexdigest()
    # Verify that each exported origin and relative displacement reproduce
    # its current physical source, even across animation.
    for j in np.unique(lights):
        a=data[lights==j];l=f['lights'][j]
        need(np.max(abs(a[:,:3]+a[:,4:7]-l['position']))<1e-4 and
             np.max(abs(a[:,3]-l['radius']))<1e-6,'source mismatch')
    result=subprocess.check_output([d/'consumer',d/'mesh',d/'laws',*map(str,f['eye']),str(n),'1'],text=True)
    log(result)
    write_us=float(re.search(r"write_us ([0-9.]+)",txt)[1])
    after=power()
    times=[[] for _ in range(5)]
    prefix=scene+str(i)+('hidden' if secondary else '')
    for line in result.splitlines():
        k,*q=line.split()
        if k=='time':times[int(q[0])].append(float(q[1]));continue
        if k=='input':inputs=dict(zip('read_ms bvh_ms triangles records tested sites'.split(),q));continue
        names='jobs behind_eye_blocker mixed thin overlaps queries unknown clear blocked falseOpen falseDark badOwner hiddenAnswered multiAnswered thinAnswered addedClear addedDark thinLit thinOpen secondaryPossible secondaryWrong peak rms'.split()
        need(len(q)==len(names),'bad stats layout')
        rows[prefix+'-'+k]=dict(zip(names,q))
    need(all(len(x)==2 for x in times),'missing times')
    rows[prefix]=dict(**inputs,packet=comparison.fingerprint(run.inputs(d/'sphere')),**dict(zip('full_ms binary_ms nearest_ms ordered_ms noSector_ms'.split(),np.round(np.mean(times,axis=1),6))),
                      conversion_ms=convert,export_process_ms=wall,export_gpu_ms=frames['gpu_ms'],write_us=write_us,metal_mb=float(frames['allocated_bytes'])/1e6,
                      before=initial,after=after,launch_set=signature)
    log(prefix,rows[prefix])

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scene',choices=('all','first','town','second','sponza'))
    p.add_argument('--packet',type=Path)
    p.add_argument('--src',type=Path)
    p.add_argument('--walk',choices=('previous','stream','hold','tight','pack','wide','prune','clip','shell'),default='tight')
    p.add_argument('--sites',type=int,default=128)
    p.add_argument('--hidden',action='store_true')
    p.add_argument('--table',type=Path)
    p.add_argument('--prepare-only',action='store_true')
    p.add_argument('--one',action='store_true')
    a=p.parse_args()
    before(d/'engine',a.src,a.walk)
    src=comparison.fingerprint(run.files(d/'engine'))
    log('exposed source',src)
    export(d/'engine',a.walk=='previous')
    subprocess.run(['c++','-O3','-std=c++17',here/'visibility_consumer.cpp','-o',d/'consumer'],check=True)
    if a.prepare_only:return
    rows={}
    for scene in (('first','town','second','sponza') if a.scene=='all' else (a.scene,)):
        x.packet(d,scene,False,a.packet)
        for i in range(1 if a.one else 2):read(d,scene,i,False,a.sites,rows)
        if a.hidden and (scene=='second' or a.scene!='all'):read(d,scene,0,True,a.sites,rows)
        for path in ('sphere','point'):shutil.rmtree(d/path)
        for r in rows.values():
            if 'packet' in r:r.update(walk=a.walk,source=src)
        if a.table:M.table(a.table,rows)
if __name__=='__main__':sys.exit(scratch.managed(main))
