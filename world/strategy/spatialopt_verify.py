"""Portable double checks of the receiver and angular inequalities. No GPU or assets."""
import math as m,random

def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def mul(s,a):return tuple(s*x for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def length(a):return m.sqrt(dot(a,a))
def unit(a):return mul(1/length(a),a)
def absolute(a):return tuple(map(abs,a))
def frame(k):
    x,y,z=k;s=m.copysign(1,z);t=-1/(s+z);b=x*y*t
    return (1+s*x*x*t,s*b,-s*x),(b,s+y*y*t,-y)
def vector(k,a):
    x,y=frame(k);return add(mul(m.cos(a),x),mul(m.sin(a),y))
def angles(u,v):
    c=1/(1+m.sqrt(1-v*v));q=v*v*c
    z=m.sqrt(max(0,(1-u)*(2-(1+u)*q)*c));s=m.sqrt(u*(2-u*q)*c)
    return m.atan2(s,z),m.atan2(s*v,1-u*q)
def nominal(D,r,x,phi):
    k=unit(D);a,b=angles(x,r/length(D))
    return add(D,mul(r,sub(mul(m.sin(a-b),vector(k,phi)),mul(m.cos(a-b),k))))
def actual(D,r,offset,x,phi):
    # Independent line/sphere quadratic at the true surface, prior to launch displacement.
    d=sub(D,offset);k=unit(d);c=m.sqrt(1-(r/length(d))**2);z=1-x*(1-c)
    w=add(mul(z,k),mul(m.sqrt((1-z)*(1+z)),vector(k,phi)))
    u=dot(d,w);t=u-m.sqrt(max(0,u*u-dot(d,d)+r*r))
    return add(offset,mul(t,w))
def error(D,r,w,x0,x1,half):
    d=length(D)
    a,b=angles((x0+x1)*.5,r/d)
    l,h=angles(x0,r/(d+w)),angles(x1,r/(d-w))
    lo=max(0,l[0]-h[1]);hi=min(m.pi/2,h[0]-l[1])
    return r*(1.415*2*w/(2*d-w)+max(a-b-lo,hi-a+b)+2*m.sin(hi)*m.sin(.5*half))
def main(count=10000):
    rng=random.Random(71392);u=rng.uniform
    triple=lambda:tuple(u(-1,1) for _ in range(3))
    checked=0
    for j in range(count):
        D=mul(10**u(-1,2),unit(triple()));d=length(D)
        B=mul(d*10**u(-5,-1),absolute(triple()))
        w=length(B)+.00031;r=u(.001,.89)*(d-w)
        if abs(D[2])<=w:continue
        n=rng.choice((4,8));i=rng.randrange(n)
        x0,x1=(i/n)**2,((i+1)/n)**2;half=m.pi/(4*(2*i+1));phi=u(-m.pi,m.pi)
        if j&1:x0=x1=.5*(x0+x1);half=0
        x=rng.choice((x0,x1,u(x0,x1)));angle=phi+rng.choice((-half,half,u(-half,half)))
        b=tuple(rng.choice((-v,v,u(-v,v))) for v in B)
        P=add(b,mul(.0003,unit(triple())))
        y=actual(D,r,P,x,angle);E=nominal(D,r,.5*(x0+x1),phi)
        h=error(D,r,w,x0,x1,half)+5e-7*(1+d)
        assert length(sub(E,y))<=h
        A=mul(d,triple());edge=triple();q=cross(A,edge)
        bound=dot(B,absolute(cross(sub(E,A),edge)))+h*(length(q)+length(B)*length(edge))
        assert abs(dot(cross(sub(A,b),edge),sub(y,b))-dot(q,E))<=bound+1e-12
        # Noncoplanar incident faces can share this exact directed edge.
        assert length(add(cross(sub(A,b),edge),cross(sub(add(A,edge),b),mul(-1,edge))))<1e-11
        checked+=1
    if checked<.8*count:raise RuntimeError('unexpected guard coverage')
    print(checked,'eligible receiver, endpoint and edge checks')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions must be enabled')
    main()
