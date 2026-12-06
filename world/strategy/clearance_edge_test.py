"""Isolated double precision algebra checks, independent of Metal."""
import numpy as np

def test():
    rng=np.random.default_rng(7207)
    accepted=0
    dot=lambda x,y:(x*y).sum(axis=-1)
    norm=lambda x:np.linalg.norm(x,axis=-1)
    for _ in range(100):
        a,b=rng.normal(size=(2,3))
        v,e=rng.normal(size=(2,16,3))
        d=b-a
        # Choose the clear side of each primitive point, as a seed walk does.
        f=dot(np.cross(e,d),a-v)
        e[f<0]*=-1
        pad=1e-7
        margin=dot(np.cross(e,d),a-v)-pad*norm(d)
        assert (margin>0).all()
        x=np.cross(e,b-v)/margin[:,None]
        y=np.cross(a-v,e)/margin[:,None]
        z=e/margin[:,None]
        u,w=rng.normal(size=(2,64,3))*np.geomspace(1e-7,1,64)[:,None]
        shrink=norm(d+w-u)-norm(d)
        estimate=lambda k,r:dot(k[None],r[:,None])
        direct=(dot(np.cross(e[None],(d+w-u)[:,None]),a+u[:,None]-v[None])-pad*norm(d+w-u)[:,None])/margin[None]
        expanded=1+estimate(x,u)+estimate(y,w)+estimate(z,np.cross(w,u))-pad*shrink[:,None]/margin[None]
        np.testing.assert_allclose(direct,expanded,atol=1e-9,rtol=1e-10)
        def least(k,r):
            return np.minimum(np.minimum(k.min(0),0)*r,np.maximum(k.max(0),0)*r).sum(-1)
        bound=1+least(x,u)+least(y,w)+least(z,np.cross(w,u))-pad*np.maximum(0,shrink)/margin.min()
        assert (bound<=direct.min(-1)+1e-9).all()
        # Independent translations per excluded point within one envelope.
        t=rng.normal(size=(64,len(v),3))
        move=norm(t).max(1)*1e-5
        changed=(dot(np.cross(e[None],(d+w-u)[:,None]),a+u[:,None]-v[None]-1e-5*t)-pad*norm(d+w-u)[:,None])/margin[None]
        bound-=move*(norm(x+y).max()+norm(z).max()*norm(u-w))
        assert (bound<=changed.min(-1)+1e-9).all()
        accepted+=int(np.sum(bound>0))
    assert 0<accepted<6400
if __name__=='__main__':test()
