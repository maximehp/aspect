"""Optical transfer using only a saved, directly evaluable projected-area program.

The continuous test density is uniform on a real wall subrectangle in the studio
chart. Its independent corner check is verification only. Run with mpmath.
"""
import json
from math import comb, factorial
import mpmath as mp

mp.mp.dps=115
D=mp.mpf
ONE={(0,0):D(1)}

def mul(a,b):
    result={}
    for (i,j),x in a.items():
        for (k,l),y in b.items():
            key=(i+k,j+l)
            result[key]=result.get(key,0)+x*y
    return result

def freeze(bounds):
    x0,x1,y0,y1=bounds
    pivot=(x0+x1)/2+1j*(y0+y1)/2
    corners=[x+1j*y-pivot for x,y in [(x0,y0),(x1,y0),(x1,y1),(x0,y1)]]
    area=(x1-x0)*(y1-y0)/2
    programs=[]
    for indices in ((0,1,2),(0,2,3)):
        denom=ONE
        for i in indices:
            z=corners[i]
            denom=mul(denom,{(0,0):1,(1,0):z,(0,1):z.conjugate()})
        programs.append((area,denom))
    return pivot,D(".09"),programs

def read(frozen,y,h,tolerance):
    pivot,support_radius,programs=frozen
    offset=pivot-y
    a=h*h+max(0,abs(offset)-support_radius)**2
    b=h*h+(abs(offset)+support_radius)**2
    c=(a+b)/2
    width=(b-a)/2
    delta=mp.sqrt(a*b)
    ratio=width/(c+delta)
    area=sum(weight for weight,_ in programs)
    def tail(n):
        return area*h*h/mp.pi*2*ratio**(n+1)*(c/delta**3/(1-ratio)
            +((n+1)/(1-ratio)+ratio/(1-ratio)**2)/delta**2)
    degree=0
    while tail(degree)>tolerance:
        degree+=1
    linear={(0,0):1,(1,0):offset,(0,1):offset.conjugate()}
    powers=[ONE]
    for i in range(3):
        powers.append(mul(powers[-1],linear))
    radial=[0]*(degree+1)
    for area_part,denom in programs:
        shifted={}
        for (i,j),v in denom.items():
            for (k,l),w in powers[3-i-j].items():
                key=(i+k,j+l)
                shifted[key]=shifted.get(key,0)+v*w
        constant=shifted.pop((0,0))
        coeff={}
        for i in range(degree+1):
            for j in range(degree+1):
                numerator=area_part if i==j==0 else 0
                coeff[i,j]=(numerator-sum(v*coeff[i-k,j-l] for (k,l),v in shifted.items()
                                          if k<=i and l<=j))/constant
            radial[i]+=mp.re(coeff[i,i])*2/((2*i+2)*(2*i+1)*comb(2*i,i))
    # Moment action on T_k((h^2+r^2-c)/width), using the Chebyshev recurrence.
    result=mp.mpf(0)
    previous=[]
    current=[mp.mpf(1)]
    for k in range(degree+1):
        moment=sum(v*radial[i] for i,v in enumerate(current))
        result+=(1 if k==0 else 2)*(-ratio)**k*(c/delta**3+k/delta**2)*moment
        scale=1 if k==0 else 2
        nxt=[mp.mpf(0)]*(len(current)+1)
        for i,v in enumerate(current):
            nxt[i]+=scale*(h*h-c)*v/width
            nxt[i+1]+=scale*v/width
        for i,v in enumerate(previous):
            nxt[i]-=v
        previous,current=current,nxt
    return result*h*h/mp.pi,degree,tail(degree)

def original(bounds,y,h):
    x0,x1,y0,y1=bounds
    total=0
    for lo,hi,near,far in ((x0-y.real,x1-y.real,y0-y.imag,y1-y.imag),
                           (y0-y.imag,y1-y.imag,x0-y.real,x1-y.real)):
        for s,sign in ((lo,-1),(hi,1)):
            width=mp.sqrt(h*h+s*s)
            total+=sign*s*(mp.atan(far/width)-mp.atan(near/width))/width
    return total/(2*mp.pi)

if __name__=="__main__":
    bounds=tuple(map(D,["-.81","-.75","2.07","2.23"]))
    h=D(".04")
    frozen=freeze(bounds)
    y=D("-.68")+1j*D("2.15")    # chosen after freezing the two camera programs
    direct=original(bounds,y,h)
    result={}
    for digits in [8,14]:
        v,n,tail=read(frozen,y,h,D(10)**-digits)
        assert abs(v-direct)<=tail+D("1e-70")
        result[digits]=dict(degree=n,transfer=float(v),corner_value=float(direct),
                            abs_error=float(abs(v-direct)),analytic_tail=float(tail))
    print(json.dumps(result,indent=2))
