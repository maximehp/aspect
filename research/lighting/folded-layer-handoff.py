"""Research fixture for the folded-layer handoff. The prepared polynomials are exact.
Float arrays below evaluate or independently check that object. Run from repo root:
uv run --with numpy --with scipy research/lighting/folded-layer-handoff.py
"""
from fractions import Fraction as Q
import json
from time import perf_counter

import numpy as np
from scipy import special
from numpy.polynomial.legendre import leggauss

a,b,t,c,d=map(Q,['.53','.33','.24','.41','.62'])
def prepare(matrix, source, return_port):
    # Coefficients of adj(I-zA) and det(I-zA) by Newton identities.
    size=len(matrix)
    eye=np.array([[Q(i==j) for j in range(size)] for i in range(size)],dtype=object)
    A=np.array([[Q(x) for x in row] for row in matrix],dtype=object)
    basis=[eye]
    den=[Q(1)]
    for j in range(1,size+1):
        product=A@basis[-1]
        den.append(-np.trace(product)/j)
        basis.append(product+den[-1]*eye)
    assert not np.any(basis.pop())  # Cayley-Hamilton
    def numerators(index):
        out=[]
        for i in range(size):
            row=[v[i,index] for v in basis]
            while len(row)>1 and not row[-1]:
                row.pop()
            out.append(list(map(str,row)))
        return out
    return dict(chart="even rectangular unfold",width="1",height="4/5",gap="23/100",
        side_layout="rows in order: bottom upward, middle downward, middle upward, top downward; heights 0,h,h,2h",
        side_walls="perfect mirrors; zero on trapped horizontal rays",source=dict(kind="unit open indicator on bottom",bounds=["13/100","13/25","17/100","23/50"]),
        basis="normalized complex Fourier series on twice the physical periods",
        variable="gap times wavenumber times Bessel K1 of that argument, limit 1 at zero",
        coefficients="ascending rational polynomial coefficients",
        driven_numerators=numerators(source),unit_port_numerators=numerators(return_port),
        port="additional incoming drive on top side D",denominator=list(map(str,den)))
begin=perf_counter()
encoded=json.dumps(prepare([[0,a,0,0],[b,0,0,t],[t,0,0,c],[0,0,d,0]],0,3),
                   sort_keys=True,separators=(',',':')).encode()
build_s=perf_counter()-begin
# Consumer side uses only the serialized record for Fourier and spatial data.
record=json.loads(encoded)
W,H,h=[float(Q(record[key])) for key in ('width','height','gap')]
patch=tuple(float(Q(v)) for v in record['source']['bounds'])
den=list(map(Q,record['denominator']))
rows=[list(map(Q,p)) for p in record['driven_numerators']]
assert den==[Q(1),Q(0),-a*b-c*d,Q(0),a*d*(b*c-t*t)]
# Exercise the second published column through an additional return at its
# exposed top-drive port. Five distinct points also check the degree-four
# polynomial residual of each column before the port is joined.
matrix=np.array([[0,a,0,0],[b,0,0,t],[t,0,0,c],[0,0,d,0]],dtype=object)
return_rows=[list(map(Q,p)) for p in record['unit_port_numerators']]
def evaluate(p,z):
    value=Q(0)
    for coeff in reversed(p):
        value=coeff+z*value
    return value
for v in map(Q,['0','1/4','1/2','3/4','1']):
    for col,ind in [(rows,0),(return_rows,3)]:
        u=np.array([evaluate(p,v) for p in col],dtype=object)
        ref=np.array([Q(j==ind)*evaluate(den,v) for j in range(4)])
        assert np.array_equal(u-v*(matrix@u),ref)
    drive=np.array([evaluate(p,v)/evaluate(den,v) for p in rows],dtype=object)
    response=np.array([evaluate(p,v)/evaluate(den,v) for p in return_rows],dtype=object)
    coupling=v*v/12
    u=drive+response*coupling*drive[3]/(1-response[3]*coupling)
    assert np.array_equal(u-v*(matrix@u),[Q(1),Q(0),Q(0),coupling*u[3]])

poly=np.array([[.08,.08],[.79,.16],[.62,.66],[.22,.58]]) # cyclic convex physical clip
eye_distance=.15
tilt=.12
depth0=eye_distance*np.sqrt(1-tilt**2)-.10*tilt  # eye x=.10, inside the upper gap
def depth(x):
    return depth0+tilt*x
def src(x,y):
    return ((x>patch[0])&(x<patch[1])&(y>patch[2])&(y<patch[3])).astype(float)
def cosmoment(n,length,lo,hi):
    width=hi-lo
    return width/length*np.cos(n*np.pi*(lo+hi)/(2*length))*np.sinc(n*width/(2*length))
def spectrum(N):
    n=np.arange(-N,N+1)
    k,l=np.meshgrid(n*np.pi/W,n*np.pi/H,indexing='ij')
    rad=h*np.hypot(k,l)
    z=np.ones_like(rad)
    ok=rad>0
    z[ok]=rad[ok]*special.k1(rad[ok])
    source=cosmoment(n,W,*patch[:2])[:,None]*cosmoment(n,H,*patch[2:])[None,:]
    D=np.polynomial.polynomial.polyval(z,np.array(den,float))
    # Subtract identity symbolically in the numerator to preserve tiny returns.
    corrections=[]
    for i,p in enumerate(rows):
        p=p.copy()
        if i==0:
            p+= [Q(0)]*(len(den)-len(p))
            p=[x-y for x,y in zip(p,den)]
        corrections.append(source*np.polynomial.polynomial.polyval(z,np.array(p,float))/D)
    return k,l,z,corrections
def point(spec,i,x,y):
    k,l,_,amps=spec
    return float((src(np.array(x),np.array(y)) if i==0 else 0)+np.sum(amps[i]*np.exp(1j*(k*x+l*y))).real)

# Evaluate the whole clipped triangle strips in depth coordinates. Use the
# endpoint primitive with a series for small phase to avoid cancellation.
def expint(d0,d1,g,order):
    g=np.asarray(g)
    u=1j*g
    small=np.abs(g)*d1<.65
    out=np.empty(g.shape,complex)
    v=u[small]
    val=np.zeros_like(v)
    term=np.ones_like(v)
    for j in range(20):
        e=j-order+1
        m=np.log(d1/d0) if e==0 else (d1**e-d0**e)/e
        val+=term*m
        term*=v/(j+1)
    out[small]=val
    v=u[~small]
    val=special.expi(v*d1)-special.expi(v*d0)
    for p in range(2,order+1):
        val=(v*val-(np.exp(v*d1)/d1**(p-1)-np.exp(v*d0)/d0**(p-1)))/(p-1)
    out[~small]=val
    return out
def camera_moment(k,l):
    result=np.zeros_like(k,complex)
    for left,right in zip(sorted(poly[:,0])[:-1],sorted(poly[:,0])[1:]):
        lines=[]
        for p,q in zip(poly,np.roll(poly,-1,axis=0)):
            if min(p[0],q[0])<(left+right)/2<max(p[0],q[0]):
                m=(q[1]-p[1])/(q[0]-p[0])
                lines.append((m/tilt,p[1]-m*p[0]-m*depth0/tilt))
        lines.sort(key=lambda line:line[0]*depth((left+right)/2)+line[1])
        dl,dr=depth(left),depth(right)
        off=l!=0
        for sign,(s,v) in zip((-1,1),lines):
            result[off]+=sign*np.exp(1j*l[off]*v)*expint(dl,dr,k[off]/tilt+l[off]*s,3)/(1j*l[off])
        (s0,v0),(s1,v1)=lines
        result[~off]+=(s1-s0)*expint(dl,dr,k[~off]/tilt,2)+(v1-v0)*expint(dl,dr,k[~off]/tilt,3)
    return result*np.exp(-1j*k*depth0/tilt)*eye_distance**3/tilt

def physical_reference(samples=180000):
    # Recursive physical receiver equation sampled by cosine directions. Follow
    # side reflections until the actual adjacent horizontal layer is hit.
    rng=np.random.default_rng(17381)
    state_points=[(0,.23,.31),(1,.71,.22),(2,.33,.44),(3,.38,.37),(3,0,0)]
    out=[]
    A=np.array([[0,a,0,0],[b,0,0,t],[t,0,0,c],[0,0,d,0]],float)
    def fold(v,L):
        return L-np.abs((v%(2*L))-L)
    for i,x0,y0 in state_points:
        region=(x0==y0==0)
        if region:
            tris=np.array([poly[[0,1,2]],poly[[0,2,3]]])
            area=np.array([abs((q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]))/2 for p,q,r in tris])
            triangle=tris[rng.choice(2,samples,p=area/area.sum())]
            u,v=rng.random((2,samples))
            u=np.sqrt(u)
            pos=(1-u[:,None])*triangle[:,0]+(u*(1-v))[:,None]*triangle[:,1]+(u*v)[:,None]*triangle[:,2]
            x,y=pos.T.copy()
            weight=area.sum()*(eye_distance/depth(x))**3
        else:
            x,y=np.full(samples,x0),np.full(samples,y0)
            weight=np.ones(samples)
        live=np.arange(samples)
        st=np.full(samples,i)
        v=np.zeros(samples)
        while len(live):
            v[live]+=weight[live]*(st==0)*src(x,y)
            u=rng.random(len(live))
            cumulative=np.cumsum(A[st],axis=1)
            nxt=np.sum(u[:,None]>=cumulative,axis=1)
            keep=nxt<4
            live,st=live[keep],nxt[keep]
            ang=rng.random(len(live))*2*np.pi
            s=rng.random(len(live))
            drift=h*np.sqrt(s/(1-s))
            x=fold(x[keep]+drift*np.cos(ang),W)
            y=fold(y[keep]+drift*np.sin(ang),H)
        out.append([float(np.mean(v)),float(np.std(v,ddof=1)/np.sqrt(samples))])
    return out

n=27
start=perf_counter()
sp=spectrum(n)
points=[point(sp,i,x,y) for i,(x,y) in enumerate([(.23,.31),(.71,.22),(.33,.44),(.38,.37)])]
query_s=perf_counter()-start
start=perf_counter()
k,l,z,amps=sp
cm=camera_moment(k,l)
region=float(np.sum(cm*amps[3]).real)
region_s=perf_counter()-start
# Physical coordinate high-order triangle check of the endpoint primitive.
g,w=leggauss(28)
u,v=np.meshgrid((g+1)/2,(g+1)/2,indexing='ij')
tri_error=0.
for ki,li in [(0,0),(2,0),(0,3),(2,-1),(-3,4)]:
    k0,l0=ki*np.pi/W,li*np.pi/H
    ref=0j
    for p,q,r in [poly[[0,1,2]],poly[[0,2,3]]]:
        pos=p+(q-p)*u[:,:,None]+(r-p)*((1-u)*v)[:,:,None]
        det=abs((q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0]))
        val=det*(1-u)*(eye_distance/depth(pos[:,:,0]))**3*np.exp(1j*(k0*pos[:,:,0]+l0*pos[:,:,1]))
        ref+=w@val@w/4
    tri_error=max(tri_error,abs(ref-cm[n+ki,n+li]))
# A compatible new receiver can request an individual high label directly.
def emitter_coefficient(i,j):
    return cosmoment(i,W,*patch[:2])*cosmoment(j,H,*patch[2:])
def top_coefficient(i,j):
    r=h*np.hypot(i*np.pi/W,j*np.pi/H)
    m=r*special.k1(r) if r else 1.
    return (np.polynomial.polynomial.polyval(m,np.array(rows[3],float))*emitter_coefficient(i,j)
            /np.polynomial.polynomial.polyval(m,np.array(den,float)))
remote_label=top_coefficient(83,47)
assert remote_label!=0
cut=emitter_coefficient(k*W/np.pi,l*H/np.pi)*float(a*b)*z**2/(1-float(a*b)*z**2)
cut_at_A=1+np.sum(cut*np.exp(1j*(k*.23+l*.31))).real
# Independent pointwise one-leg identity at the actual top, driven by C.
assert abs(points[3]-float(d)*np.sum(z*amps[2]*np.exp(1j*(k*.38+l*.37))).real)<1e-14
# Couple a reciprocal patterned moment back into the lower face. The exact
# added row reads only the zero and first cosine of the pre-existing function.
eps,eta=.5,.07
m1=h*np.pi/W*special.k1(h*np.pi/W)
def gain(i,z):
    return np.polynomial.polynomial.polyval(z,np.array(rows[i],float))/np.polynomial.polynomial.polyval(z,np.array(den,float))
M0=gain(0,1)*emitter_coefficient(0,0)+eps*gain(0,m1)*emitter_coefficient(1,0)
M1=gain(0,1)+eps**2*gain(0,m1)/2
port=eta*M0/(1-eta*M1)
top_delta=port*(gain(3,1)+eps*gain(3,m1)*np.cos(np.pi*.38/W))
# Independent direct optical equations for the zero and cosine amplitudes.
# Use real cosine coefficients (the first mode has norm squared 1/2).
A=np.array([[0,a,0,0],[b,0,0,t],[t,0,0,c],[0,0,d,0]],float)
matrix=np.zeros((8,8))
matrix[:4,:4]=A
matrix[4:,4:]=m1*A
uport=np.zeros(8)
uport[[0,4]]=[1,eps]
vport=uport.copy()
vport[4]/=2
drive=np.zeros(8)
drive[[0,4]]=[emitter_coefficient(0,0),2*emitter_coefficient(1,0)]
baseline=np.linalg.solve(np.eye(8)-matrix,drive)
coupled=np.linalg.solve(np.eye(8)-matrix-eta*np.outer(uport,vport),drive)
increment=coupled-baseline
assert abs(top_delta-increment[3]-increment[7]*np.cos(np.pi*.38/W))<1e-13
port_region=port*(gain(3,1)*cm[n,n].real+eps*gain(3,m1)*cm[n+1,n].real)
port_reference_region=increment[3]*cm[n,n].real+increment[7]*cm[n+1,n].real
assert abs(port_region-port_reference_region)<1e-13
ref=physical_reference()
vals=points+[region]
zscore=max(abs(v-m)/s for v,(m,s) in zip(vals,ref))
assert tri_error<2e-12 and zscore<5
print(json.dumps(dict(prepared_object=record,canonical_payload_bytes=len(encoded),exact_den=list(map(str,den)),exact_numerators=[list(map(str,p)) for p in rows],
    paper_sides_and_top=points,camera_region=region,physical_mean_se=ref,max_zscore=zscore,
    camera_primitive_abs_error=tri_error, high_label_83_47=remote_label, return_to_A=points[0]-cut_at_A,
    patterned_return=dict(M0=M0,M1=M1,amplitude=port,top_increment=top_delta,camera_increment=port_region),working_N=n,build_s=build_s,point_batch_s=query_s,region_s=region_s),indent=2))
