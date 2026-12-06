"""Coaxial solids in (height, radius). Compile Boolean profiles before revolving."""
from math import pi, ceil, sqrt, acos
import numpy as np


def profile(points):
    """Solid below a continuous piecewise affine outer radius, capped at both ends."""
    p=np.asarray(points,float)
    if (p.ndim!=2 or p.shape[0]<2 or p.shape[1]!=2 or not np.isfinite(p).all()
            or not (np.diff(p[:,0])>0).all() or (p[:,1]<0).any()):
        raise ValueError('expected increasing finite heights and nonnegative radii')
    return ('profile',p)


def cylinder(bottom,top,radius):
    return profile([(bottom,radius),(top,radius)])


def curve(f,start,end,curvature,error):
    """Sample nonnegative r(z) with caller-supplied upper bound on abs(r'')."""
    if curvature<0 or error<=0 or end<=start:raise ValueError('invalid error, curvature or interval')
    n=max(1,ceil((end-start)*sqrt(curvature/(8*error))))
    return profile([(z,f(z)) for z in np.linspace(start,end,n+1)])


def slabs(tree):
    """Split at knots and radial order changes, suppress internal boundaries."""
    leaves=[]
    def rule(node):
        op,*parts=node
        if op=='profile':
            i=len(leaves)
            leaves.append(parts[0])
            return lambda s:s[i]
        if len(parts)!=2 or op not in ('union','cut','meet'):raise ValueError('expected binary radial Boolean')
        a,b=map(rule,parts)
        if op=='union':return lambda s:a(s) or b(s)
        if op=='meet':return lambda s:a(s) and b(s)
        return lambda s:a(s) and not b(s)
    inside=rule(tree)
    knots=np.unique(np.concatenate([x[:,0] for x in leaves]))
    for lo,hi in zip(knots,knots[1:]):
        v=np.array([np.interp([lo,hi],p[:,0],p[:,1]) if lo>=p[0,0] and hi<=p[-1,0]
                    else [0.,0.] for p in leaves]+[[0.,0.]])
        cuts={0.,1.}
        for i,x in enumerate(v):
            for a,b in (v[:i]-x):
                if a*b<0:cuts.add(a/(a-b))
        cuts=sorted(cuts)
        for a,b in zip(cuts,cuts[1:]):
            def at(t):return (1-t)*v[:,0]+t*v[:,1]
            def height(t):return (1-t)*lo+t*hi
            left,right=at(a),at(b)
            # Both operands refer to one intersection ring. Ignore IEEE noise
            # below the compiler's documented modelling scale.
            left=np.round(left,12);right=np.round(right,12)
            mid=(left+right)*.5
            order=np.argsort(mid)
            spans=[]
            start=None
            for j,(k,h) in enumerate(zip(order,order[1:])):
                if mid[k]==mid[h]:continue
                if inside(mid[:-1]>(mid[k]+mid[h])*.5):
                    if start is None:start=k
                elif start is not None:
                    spans.append((start,k));start=None
            if start is not None:spans.append((start,order[-1]))
            yield height(a),height(b),[(left[i],left[j],right[i],right[j]) for i,j in spans]


def revolve(tree,p,u,v,error):
    """Revolve around unit u cross v. Vertices carry object-space smooth azimuth normals."""
    p,u,v=map(lambda a:np.asarray(a,float),(p,u,v))
    axis=np.cross(u,v)
    if not np.isfinite(p).all() or not np.allclose(np.array([u,v])@np.array([u,v]).T,np.eye(2),atol=1e-9,rtol=0) or error<=0:
        raise ValueError('expected orthonormal radial frame and positive tolerance')
    strips=list(slabs(tree))
    r=max((max(t) for _,_,s in strips for t in s),default=0)
    if r<=0:raise ValueError('empty solid')
    n=max(8,ceil(pi/acos(max(-1,1-error/r))))
    angle=np.arange(n)*2*pi/n
    radial=np.cos(angle)[:,None]*u+np.sin(angle)[:,None]*v
    verts=[];faces=[];idx=np.arange(n);nxt=np.roll(idx,-1)
    def band(z0,r0,z1,r1):
        # Tangent cross profile direction points outwards on a rising wall.
        dz,dr=z1-z0,r1-r0
        if (dz==0 and dr==0) or max(r0,r1)==0:return
        normal=(dz*radial-dr*axis)/np.hypot(dz,dr)
        offset=len(verts)*n
        for z,s in ((z0,r0),(z1,r1)):
            q=p+z*axis+s*radial
            uv=np.stack([np.cos(angle),np.sin(angle)],1)*(.5*s/r)+.5
            verts.append(np.hstack([q,normal,uv]))
        if r0:faces.append(offset+np.stack([idx,nxt,idx+n],1))
        if r1:faces.append(offset+np.stack([idx+n,nxt,nxt+n],1))
    for args in boundary(strips):band(*args)
    return np.concatenate(verts).astype('<f4'),np.concatenate(faces).astype('<u4')


def boundary(strips):
    """Exposed oriented spans (z0,r0,z1,r1), shared by exact and mesh backends."""
    prev=[]
    for lo,hi,s in strips+[(strips[-1][1],None,[])]:
        after=[t[:2] for t in s]
        knots=sorted(set(x for pair in prev+after for x in pair))
        for a,b in zip(knots,knots[1:]):
            before=any(x<=a and b<=y for x,y in prev)
            above=any(x<=a and b<=y for x,y in after)
            if before!=above:yield (lo,a if above else b,lo,b if above else a)
        for a,b,c,d in s:
            yield (lo,b,hi,d)
            yield (hi,c,lo,a)
        prev=[t[2:] for t in s]
