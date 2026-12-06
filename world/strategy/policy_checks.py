"""Independent double check of the inward-rounded angular support table."""
import numpy as np

def check(seed=312,sweeps=64):
    rng=np.random.default_rng(seed)
    x=(np.arange(64)+.5)/64
    az=2*np.pi*(np.arange(64)+.5)*.6180339887498948482
    disk=np.array([np.sqrt(x)*np.cos(az),np.sqrt(x)*np.sin(az)])
    certified=total=partial=0
    for _ in range(sweeps):
        n=4096
        # Work in the orthonormal source frame. Construct planes through
        # random sites and displace them in both directions, including ties.
        d=10**rng.uniform(-1,3,(n,1))
        r=d*10**rng.uniform(-4,-.004,(n,1))
        cap=(r/d)**2/(1+np.sqrt(1-(r/d)**2))
        q=x*cap;t=d*(1-q)-np.sqrt(np.maximum(0,r*r-d*d*q*(2-q)))
        normals=rng.normal(size=(n,3))
        normals/=np.linalg.norm(normals,axis=1)[:,None]
        axis=normals[:,2:]
        v=normals[:,:2]
        shift=rng.uniform(-.0003,.0003,(n,1))
        signed=t*((1-q)*axis+np.sqrt(cap*(2-q))*(v@disk))-shift
        h=signed[np.arange(n),rng.integers(0,64,n)][:,None]+rng.choice([-1e-6,0,1e-6],(n,1))*d
        u=h+shift
        g=np.maximum(u/((d-r)*(1-cap)),u/d)-axis
        z=np.maximum(g/np.sqrt(cap*(2-cap)),g*(1-cap)/np.sqrt(2*cap))
        magnitude=np.linalg.norm(v,axis=1)[:,None]
        span=np.abs(v).sum(1)[:,None]
        w=v/span
        m=np.floor(16*np.abs(w[:,0])+.5)/16
        p=np.copysign(np.array([m,1-m]).T,w)
        threshold=np.ceil(32*(z/span+np.linalg.norm(w-p,axis=1)[:,None]+.00002))/32
        keep=(z< -magnitude)|((z<magnitude)&((p@disk)>threshold+2e-6))
        assert not np.any(keep&(signed<=h))
        certified+=keep.sum();total+=(signed>h).sum()
        partial+=(keep.any(1)&~keep.all(1)).sum()
    print('signed half spaces',n*sweeps,'certified',certified,'admissible',total,'partial',partial)
def winding(seed=314):
    # Separate, double precision test of line coverage from a directed
    # triangular fan. Move the internal vertex freely, including folds,
    # and rotate the viewing line. Cancellation does not assume a planar
    # sheet. Compare to individual finite triangle intersection.
    rng=np.random.default_rng(seed)
    claims=reversed_count=folds=0
    for n in range(3,13):
        theta=2*np.pi*np.arange(n)/n
        for _ in range(50):
            radius=rng.uniform(.1,1,n)
            ring=np.stack([radius*np.cos(theta),radius*np.sin(theta),rng.uniform(.5,1.5,n)],1)
            if rng.random()<.5:ring=ring[::-1]
            pivot=rng.uniform([-1,-1,.3],[1,1,1.7])
            if np.linalg.norm(pivot[:2])>1:folds+=1
            end=rng.uniform([-2,-2,.7],[2,2,3],(4096,3))
            u=np.roll(ring,-1,axis=0)
            s=end@np.cross(ring,u).T
            axial=end[:,2]>max(pivot[2],ring[:,2].max())+.00041
            accepted=axial&((s.min(1)>1e-10)|(s.max(1)<-1e-10))
            v=end[accepted]
            hit=np.zeros(len(v),bool)
            for a,b in zip(ring,u):
                e=a-pivot;f=b-pivot
                h=np.cross(v,f);det=h@e
                good=np.abs(det)>1e-14
                inv=1/np.where(good,det,1)
                t=-pivot
                x=(h@t)*inv
                q=np.cross(t,e)
                y=(v@q)*inv
                z=np.dot(f,q)*inv
                length=np.linalg.norm(v,axis=1)
                hit|=good&(x>=0)&(y>=0)&(x+y<=1)&(z*length>.0002)&((1-z)*length>.0004)
            assert hit.all()
            claims+=len(v);reversed_count+=(s[accepted].max(1)<0).sum()
    assert claims>reversed_count>0 and folds
    print('line certificates',claims,'negative winding',reversed_count,'fans with outside pivot',folds)
if __name__=='__main__':
    check()
    winding()
