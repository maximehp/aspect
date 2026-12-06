"""Sparse offline explanation of spill saturation. No timings."""
from shared_run import *
def install(e,fine=False):
    shared_walk.patch(e,'stream')
    if fine:shared_walk.precision(e)
    M.prepare_variant(M.f.domain_counts,e)
    def edit(file,a,b):M.edit(e,file,a,b)
    def t(a,b):edit(T,a,b)
    edit('world.metal','counts+uint(h.clip.x)+3840*uint(h.clip.y)','counts+3*64*((uint(h.clip.x)+3840*uint(h.clip.y))&8191u)')
    edit('world.mm','        printf("actual_queries=%llu\\n",total);',r'''
        for(unsigned k=1;k<64;k++){
            unsigned long long h[3]={};
            for(unsigned i=0;i<8192;i++)for(unsigned j=0;j<3;j++)h[j]+=qc[3*(64*i+k)+j];
            if(h[1])printf("cause %u %llu %llu %llu\n",k,h[0],h[1],h[2]);
        }''')
    t('uint4 edge[10];','uint4 edge[10];float4 direction;')
    edit('domain.h','32+192*lights','32+208*lights')
    t('                    spill=true;', '''                    if(!spill){
                        cell.h0=i;cell.h1=resume;cell.reserved.z=stop;cell.reserved.w=group;
                        cell.held=visited;cell.direction=float4(D,pad);
                    }
                    spill=true;''')
    s=(e/C).read_text()
    s=s[s.index('inline uint outlineCell'):s.index('    // Drop tests')].replace('outlineCell','causeOutline').replace(',device DomainCell &cell,thread uint &count','')+'    return 0;\n}\n'
    s+=(M.here/'shared_audit.metal').read_text().split('inline uint checkSegment')[0]
    s+=(M.here/'shared_cause.metal').read_text()
    mark='inline float3 domainResponse('
    edit(D,mark,s+'\n'+mark)
    edit(D,'    // Instrumentation hook.','    if(m.overflow)cause(scene,g,a,light,D,radius);')
    M.cached_build(['sh',e/'build.sh'],check=True)
def main(d):
    p=argparse.ArgumentParser()
    p.add_argument('scene',choices=('town','second'))
    p.add_argument('--src',type=Path,default=run.WORLD/'engine')
    p.add_argument('--fine',action='store_true')
    a=p.parse_args()
    M.setup(d,a.scene,['N64'],frozen(d,a.src))
    f=run.load(d/'track.json');run.put(d/'pair.json',[f[0],f[6]])
    run.MODES['stream']=flags(64,'stream')
    e=d/'engine';install(e,a.fine)
    raw=invoke(d,e,'stream',d/'result')
    totals=np.zeros((64,3),dtype='int64')
    for row in re.findall(r'^cause (.*)$',raw,re.M):
        k,*x=map(int,row.split());totals[k]+=x
    need(totals[51,1]>0,'no completed suffix')
    for i in np.nonzero(totals[:,1])[0]:log('cause',a.scene,i,*totals[i])
if __name__=='__main__':sys.exit(scratch.managed(main))
