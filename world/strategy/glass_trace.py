"""Reconstruct downstream events at a native chart regression, in a disposable audit build."""
import shutil, subprocess, sys
from pathlib import Path
from collective_glass import run, routes, glass, scratch

def trace(exe,d,t):
    src=t/'trace';shutil.copytree(exe.parent,src)
    def inject(name,old,new):
        p=src/name;s=p.read_text()
        if s.count(old)!=1:raise ValueError('trace hook changed')
        p.write_text(s.replace(old,new))
    inject('glass_family.h','newBufferWithLength:40','newBufferWithLength:4096')
    inject('world.mm','memset(c,0,40);','''for(int j=0;j<8;j++){
                auto f=(float*)(c+32+j*32);
                printf("event %d",j);for(int k=0;k<24;k++)printf(" %.10g",f[k]);puts("");
            }
            memset(c,0,4096);''')
    inject('world.metal','            if(!h.hit&&inside)break;', '''#ifdef FAMILY_AUDIT
            if(all(uint2(v.clip.xy)==uint2(1778,2067))){
                float x[]={float(linked),float(tir),float(inside),float(h.hit),h.transmission,float(h.chart),
                           p.x,p.y,p.z,w.x,w.y,w.z,h.p.x,h.p.y,h.p.z,h.n.x,h.n.y,h.n.z,
                           beta.x,beta.y,beta.z,L.x,L.y,L.z};
                for(int k=0;k<24;k++)
                    atomic_store_explicit(glassCount+32+step*32+k,as_type<uint>(x[k]),memory_order_relaxed);
            }
#endif
            if(!h.hit&&inside)break;''')
    subprocess.run(['sh',src/'build.sh'],check=True)
    for k in ('fallback','fan'):
        dest=t/('trace-'+k)
        log=subprocess.check_output([src/'world','--scene',d/'scene.json','--out',dest,'--start','31',
            '--count','1','--capture','--glass-count',*routes[k].split()],text=True)
        print(k,run.rgb(dest/'000031.png')[2067,1778])
        for line in log.splitlines():
            if line.startswith('event '):print(line)
def main(t):
    run.build(t/'build')
    trace(t/'build/world',glass(t),t)
if __name__=='__main__':sys.exit(scratch.managed(main))
