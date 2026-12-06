"""Check the shared sign filter against exact unbounded integer arithmetic."""
import ctypes as c
import random,struct,subprocess,tempfile
from pathlib import Path

def determinant(a,b,d):
    return sum(a[i]*(b[(i+1)%3]*d[(i+2)%3]-d[(i+1)%3]*b[(i+2)%3]) for i in range(3))
def integer(u):
    e=(u>>23)&255
    return (1 if u<0x80000000 else -1)*(((u&8388607)+(8388608 if e else 0))<<max(0,e-1))
def word(x):return struct.unpack('=I',struct.pack('=f',x))[0]
def main():
    with tempfile.TemporaryDirectory() as tmp:
        out=Path(tmp)/'predicate.so'
        subprocess.run(['c++','-std=c++17','-O2','-shared','-fPIC','-x','c++','-','-o',out],
          cwd=Path(__file__).parent,check=True,text=True,input="""
using uint=unsigned;
#include "survivor_exact.h"
extern "C" int classify(SXWords *p){return sxExclude(*p,true);}
extern "C" int orient(SX3 *p){return sxDet(p[0],p[1],p[2]);}
""")
        dll=c.CDLL(str(out));rng=random.Random(32011)
        for _ in range(12000):
            m=[[rng.randrange(-1073741823,1073741824) for i in range(3)] for k in range(3)]
            v=determinant(*m)
            assert dll.orient((c.c_int*9)(*sum(m,[])))==(v>0)-(v<0)
        a,b,d=(0,0,0),(1,0,0),(0,1,0)
        fixed=[(a,b,d,a,(.25,.25,1),(0,0,-1),0),
               (a,b,d,a,(.5,.5,1),(0,0,-1),0),
               (a,b,d,a,(.5,.50000006,1),(0,0,-1),1),
               (a,b,d,a,(.25,.25,1),(0,0,1),2),
               (a,b,d,a,(.25,.25,1),(1e-20,0,1),0),
               (a,b,b,a,(.5,0,1),(0,0,-1),0)]
        for *m,expect in fixed:assert dll.classify((c.c_uint*18)(*map(word,sum(m,()))))==expect
        hist=[0,0,0]
        for i in range(12000):
            scale=[rng.randrange(-90,91) for _ in range(3)]
            u=[word(rng.uniform(-1,1)*2.**(scale[j%3]+rng.randrange(-2,3) if i%3 else rng.randrange(-100,101))) for j in range(18)]
            actual=dll.classify((c.c_uint*18)(*u));hist[actual]+=1
            if not actual:continue
            v=list(map(integer,u))
            a,b,d=[[v[3*k+j]+v[9+j]-v[12+j] for j in range(3)] for k in range(3)]
            w=v[15:];t=[determinant(x,y,w) for x,y in [(a,b),(b,d),(d,a)]]
            X=[x-y for x,y in zip(b,a)];Y=[x-y for x,y in zip(d,a)]
            if actual==1:assert min(t)<0<max(t)
            else:assert determinant(X,Y,a)*determinant(X,Y,w)<0
        assert min(hist)>0
        print('12000 signed determinants, six contacts and 12000 filters',hist)
if __name__=='__main__':main()
