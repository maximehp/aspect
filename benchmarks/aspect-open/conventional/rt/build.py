"""Build the separate hardware arm without editing the frozen software code."""
from pathlib import Path
import subprocess,tempfile,sys

here=Path(__file__).resolve().parent
metal=here.parents[1]/'metal'
def sub(text,old,new,n=1):
    if text.count(old)!=n:raise RuntimeError('shared source changed at '+old)
    return text.replace(old,new)
shader=(here.parent/'compare.metal').read_text()
shader=sub(shader,'float3 walk(GEO,',(here/'intersect.metal').read_text()+'\nfloat3 walk(GEO,primitive_acceleration_structure accel,')
shader=sub(shader,'hit(G,p,d,prev,t,false)','hardwareHit(s,accel,p,d,prev,t,false)')
shader=sub(shader,'hit(G,p,v,j,end,true)','hardwareHit(s,accel,p,v,j,end,true)')
shader=sub(shader,'walk(G,s.cam','walk(G,accel,s.cam')
shader=sub(shader,'constant uint2 &batch','primitive_acceleration_structure accel [[buffer(9)]],constant uint2 &batch')
host=(here.parent/'host.inc').read_text()
host=sub(host,'#ifdef COMP_INIT','#ifdef COMP_INIT\n'+(here/'prepare.inc').read_text())
host=sub(host,'#ifdef COMP_ENCODE','''#ifdef COMP_ENCODE
    auto builder=[cb accelerationStructureCommandEncoder];
    [builder buildAccelerationStructure:geo.accel descriptor:geo.desc scratchBuffer:geo.scratch scratchBufferOffset:0];
    [builder endEncoding];''')
host=sub(host,'if(path){simd_uint2','[enc setFragmentAccelerationStructure:geo.accel atBufferIndex:9];\n        if(path){simd_uint2')
main=(metal/'main.mm').read_text()
main=sub(main,'#include "../conventional/host.inc"',host,2)
main=sub(main,'source(@"../conventional/compare.metal")','[NSString stringWithUTF8String:R"SHADER('+shader+')SHADER"]')
main=sub(main,'if(taps){iota(ids.begin(),ids.begin()+count,0);build((Node*)v.buf[2].contents,s.nodes,fs,ids.data(),count);}',(here/'vertices.inc').read_text())
with tempfile.TemporaryDirectory() as d:
    src=Path(d)/'rt.mm'
    src.write_text(main)
    subprocess.run(['clang++','-std=c++17','-O3','-fobjc-arc','-DCOMPETITOR','-I',metal,src,
                    '-framework','Metal','-framework','QuartzCore','-framework','Cocoa',
                    '-o',sys.argv[1]],check=True)
