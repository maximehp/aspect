"""Research references for the normalized probe at zero and two finite material changes.

The 1 cm reference solves the original surface equations. The optional frozen file
is the existing, lower resolution numerical negative control, prepared separately.
Both are independent of the continuum disk-average construction in TRANSPORT.md.
"""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import resource
from time import perf_counter
import numpy as np
from scipy import fft, linalg
from scipy.integrate import dblquad

spec = importlib.util.spec_from_file_location("attachment", Path(__file__).with_name("attach-cavity-reference.py"))
attachment = importlib.util.module_from_spec(spec)
spec.loader.exec_module(attachment)
common = attachment.common
POINT = np.array([[-.609, 2.09]])
PATCHES = [[[-.81,-.75],[2.07,2.23]], [[-.71,-.65],[2.07,2.23]]]
S,T = .35,.70


def edge_supply(at, h):
    area = np.zeros(len(at))
    horizontal = area.copy()
    for normal_axis, (lo,hi), (start,end) in [(0,(-3.4,3.4),(0,3.7)),(1,(0,3.7),(-3.4,3.4))]:
        for fixed,normal in ((lo,-1),(hi,1)):
            offset = fixed-at[:,normal_axis]
            width = np.hypot(h,offset)
            axial = at[:,1-normal_axis]
            edge = (np.arctan((end-axial)/width)-np.arctan((start-axial)/width))/width
            area += normal*offset*edge/(2*np.pi)
            if normal_axis==0:
                horizontal -= h*h*normal*edge/(2*np.pi)
    return np.array([area, at[:,0]*area+horizontal])


def test_edges(h):
    x,y = POINT[0]
    exact = edge_supply(POINT,h).ravel()
    values = []
    for linear in (False,True):
        def integrand(v,u):
            return (u if linear else 1)*h*h/(np.pi*(h*h+(x-u)**2+(y-v)**2)**2)
        integral = sum(dblquad(integrand,a,b,c,d,epsabs=3e-13,epsrel=3e-13)[0]
                       for a,b in [(-3.4,x),(x,3.4)] for c,d in [(0,y),(y,3.7)])
        values.append(integral)
    assert np.max(np.abs(values-exact))<1e-12
    return dict(four_edges=exact.tolist(),original_area=values)


def vertical_line_drive(points,edge_x,h):
    """Wall illumination from unit line density on the physical paper edge."""
    width2=h*h+(points[:,0]-edge_x)**2
    width=np.sqrt(width2)
    def primitive(height):
        z=height-points[:,1]
        return h*h/(2*np.pi)*(z/(width2*(width2+z*z))+np.arctan(z/width)/(width2*width))
    return primitive(2.92)-primitive(.96)


def physical(step):
    start=perf_counter()
    strip=common.load_strip()
    scene=strip.studio(24)
    h,rp,rw=strip.h,strip.rp,strip.rw
    xx=-3.4+step*(np.arange(round(6.8/step))+.5)
    yy=step*(np.arange(round(3.7/step))+.5)
    x,y=np.meshgrid(xx,yy,indexing="ij")
    paper=(x>-.61)&(x<1.11)&(y>.96)&(y<2.92)
    masks=[(x>a)&(x<b)&(y>c)&(y<d) for ((a,b),(c,d)) in PATCHES]
    coords=np.stack((x.ravel(),y.ravel()),axis=1)
    shape=tuple(fft.next_fast_len(2*n) for n in x.shape)
    i,j=[step*np.minimum(np.arange(n),n-np.arange(n)) for n in shape]
    fk=fft.rfft2(step**2*h**2/(np.pi*(h*h+i[:,None]**2+j**2)**2))
    def leg(a):
        return fft.irfft2(fft.rfft2(a,s=shape)*fk,s=shape)[:len(xx),:len(yy)]
    rows=attachment.readouts(coords,coords[paper.ravel()],coords[(masks[0]|masks[1]).ravel()],
                             step**2,step**2,step**2,h,rp,rw)
    def observe(w):
        return np.array([rows[0][1]@w.ravel(),rows[4][1]@w.ravel()])
    def solve(f,albedo):
        w=f.copy()
        for k in range(240):
            update=f+rw*leg(albedo*leg(w))
            diff=np.max(abs(update-w))
            w=update
            if diff<2e-13:break
        assert diff<2e-13
        return w,k+1
    supplies={}
    obs=[]
    for name,f in (("unit",np.ones_like(x)),("horizontal",x)):
        w,iterations=solve(f,rp*paper)
        outgoing=observe(w)
        obs.append(outgoing)
        supplies[name]=dict(hidden_incidence=outgoing[0]/rp,hidden_outgoing=outgoing[0],
                            camera_outgoing=outgoing[1],direct_only_outgoing=observe(f).tolist(),
                            wall_updates=iterations)
    # Independent adjoint camera and point on the same physical surface grid.
    camera_checks={}
    line_shape=vertical_line_drive(coords,-.61,h).reshape(x.shape)
    line_wall,_=solve(line_shape,rp*paper)
    line_forward=observe(line_wall)/rp
    for n,row in enumerate((rows[0][1],rows[4][1])):
        importance,_=solve(row.reshape(x.shape)/step**2,rp*paper)
        for f_index,(name,f) in enumerate((("unit",np.ones_like(x)),("horizontal",x))):
            check=step**2*np.sum(importance*f)
            supplies[name][("adjoint_hidden","adjoint_camera")[n]]=check
            assert abs(check-obs[f_index][n])<2e-9
        # A real pinhole at depth .02 in the gap can see the whole wall. Keep
        # that physical clip as the camera tilts. A point (respectively the
        # entire clipped paper aperture) emits the reciprocal additional drive.
        depth,center_x=.02,-.73
        reciprocal_wall=rw/rp*importance
        def camera(tilt_per_m):
            angle=np.arctan(depth*tilt_per_m)
            axial=depth*np.cos(angle)+(x-center_x)*np.sin(angle)
            assert axial.min()>0
            jacobian=depth/axial**3
            return depth**2*np.cos(angle)**3/rw*step**2*np.sum(jacobian*reciprocal_wall)
        base=camera(0.)
        delta=1./512
        def centered(d):
            return (camera(d)-camera(-d))/(2*d)
        derivative=(4*centered(delta/2)-centered(delta))/3
        horizontal=center_x*base-derivative/3
        edge_mass=step**2*np.sum(importance*line_shape)/rp
        assert abs(edge_mass-line_forward[n])<2e-9
        camera_checks[("point","projected_paper_aperture")[n]]=dict(
            reciprocal_unit_outgoing=rp*base,reciprocal_horizontal_outgoing=rp*horizontal,
            difference_from_unit_forward=rp*base-obs[0][n],
            difference_from_horizontal_forward=rp*horizontal-obs[1][n],
            left_paper_edge_integral=edge_mass,from_independent_edge_drive=line_forward[n],
            imaginary_branch_coefficient=rp*rw*h*edge_mass/2)
        assert max(abs(rp*base-obs[0][n]),abs(rp*horizontal-obs[1][n]))<2e-9
    affine=obs[0]+obs[1]/3.4
    lamp=np.zeros_like(x)
    for u in (np.arange(4)+.5)/4-.5:
        for v in (np.arange(4)+.5)/4-.5:
            for k in range(0,len(xx),64):
                block=slice(k,k+64)
                lamp[block]+=common.lamp_at_wall(strip,x[block]+u*step,y[block]+v*step,scene)/16
    outputs={}
    for s,t in [(0,0),(S,0),(0,T),(S,T)]:
        w,_=solve(lamp,rp*paper+s*masks[0]+t*masks[1])
        outputs[(s,t)]=observe(w)
    mixed=outputs[S,T]-outputs[S,0]-outputs[0,T]+outputs[0,0]
    if step==.01:
        assert np.allclose(affine,[1.56397,.0257270],rtol=6e-6,atol=1e-10)
        assert np.allclose(mixed,[2.36845e-5,1.63755e-7],rtol=6e-6,atol=1e-12)
    return dict(step_m=step,probes=supplies,regular_reciprocal_camera=camera_checks,affine_outgoing=affine.tolist(),
                lamp_cases={str(k):v.tolist() for k,v in outputs.items()},
                lamp_mixed=mixed.tolist(),seconds=perf_counter()-start,
                peak_process_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def frozen(file):
    start=perf_counter()
    with file.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    with np.load(file) as f:
        p,w,pa,wa,A,G,w0,h,rp,rw=[f[k] for k in ("p","w","pa","wa","A","G","w0","h","rp","rw")]
    load=perf_counter()-start
    start=perf_counter()
    bounds=[common.chart(b,(6,16)) for b in PATCHES]
    j=np.vstack([b[0] for b in bounds])
    ja=bounds[0][1]
    C=common.kernel(w,j,h)*np.sqrt(wa*ja)
    Yp=G@(rp*rw*(A.T@C))
    Yw=rw*(C+A@Yp)
    D=C.T@Yw
    g=C.T@w0
    n=len(j)//2
    aa,bb=D[:n,:n],D[n:,n:]
    ab,ba=D[:n,n:],D[n:,:n]
    a=np.eye(n)-S*aa
    b=np.eye(n)-T*bb
    abgain=S*linalg.solve(a,ab,assume_a="pos")
    bagain=T*linalg.solve(b,ba,assume_a="pos")
    ja0=S*linalg.solve(a,g[:n],assume_a="pos")
    jb0=T*linalg.solve(b,g[n:],assume_a="pos")
    first=linalg.solve(np.eye(n)-abgain@bagain,ja0+abgain@jb0)
    second=jb0+bagain@first
    reverse=linalg.solve(np.eye(n)-bagain@abgain,jb0+bagain@ja0)
    both=np.r_[first,second]
    A_again=abgain@(bagain@first)
    order_error=max(np.max(abs(reverse-second)),np.max(abs(ja0+abgain@reverse-first)))
    gain=np.repeat([S,T],n)
    full=np.eye(2*n)-gain[:,None]*D
    direct=linalg.solve(full,gain*g)
    assert max(np.max(abs(direct-both)),order_error)<2e-15
    logdet=lambda m:np.linalg.slogdet(m)[1]
    logC=logdet(full)-logdet(a)-logdet(b)
    cross_logC=logdet(np.eye(n)-abgain@bagain)
    squared=np.sum(ab*ba.T)
    zszt=np.trace(aa)*np.trace(bb)
    zst=np.sum(np.diag(aa)[:,None]*np.diag(bb)[None,:]-ab*ba.T)
    assert abs(logC-cross_logC)<2e-13 and abs((zszt-zst)-squared)<2e-12
    join_time=perf_counter()-start
    start=perf_counter()
    rows=attachment.readouts(w,p,j,wa,pa,ja,h,rp,rw)
    observer=np.stack((rows[0][1],rows[4][1]))/np.sqrt(wa)
    observer_seconds=perf_counter()-start
    start=perf_counter()
    mixed=observer@(Yw@(both-np.r_[ja0,jb0]))
    mixed_observe_seconds=perf_counter()-start
    start=perf_counter()
    observations={}
    for key,wall_supply in (("unit",np.ones(len(w))),("horizontal",w[:,0])):
        f=np.sqrt(wa)*wall_supply
        dp=rp*(G@(A.T@f))
        wall=f+rw*A@dp
        observations[key]=(observer@wall).tolist()
    region_time=perf_counter()-start
    # Adjoint origin probes use the reciprocal wall kernel on the same fixed
    # grid. A complex step tests the normalized drive at a regular input.
    source_rows=(observer+rp*rw*((observer@A)@G)@A.T)*np.sqrt(wa)
    eps=1.e-7
    origin=source_rows@np.ones(len(w))
    complex_probe=(1-2j*eps*w[:,0]-eps**2*((w*w).sum(axis=1)+h*h))**-2
    derivative=(source_rows@complex_probe).imag/eps
    left_edge=source_rows@vertical_line_drive(w,-.61,h)/rp
    assert np.max(abs(origin-observations["unit"]))<5e-13
    assert np.max(abs(derivative-4*np.array(observations["horizontal"])))<2e-11
    return dict(sha256=digest,file_bytes=file.stat().st_size,
                read_fields="p,w,pa,wa,A,G,w0,h,rp,rw",patch_sizes=[n,n],seconds_load=load,
                seconds_join=join_time,point_and_camera_row_construction_seconds=observer_seconds,
                mixed_observe_seconds=mixed_observe_seconds,regular_probe_assembly_seconds=region_time,
                source_rows_at_zero=origin.tolist(),source_rows_horizontal_derivative=derivative.tolist(),
                left_edge_integrals=left_edge.tolist(),
                stored_return_bytes=D.nbytes,stored_hidden_recovery_bytes=Yp.nbytes+Yw.nbytes,
                normalized_connected_derivative_from_minors=zszt-zst,squared_return_norm=squared,
                log_connected_ratio=logC,log_return_cycle_determinant=cross_logC,
                swapped_order_max_error=order_error,mixed_hidden_and_camera=mixed.tolist(),
                returned_to_first_after_first_affected_second_mean=float(np.mean(A_again)/np.sqrt(ja)),
                hidden_and_region_due_to_that_first_patch_term=(observer@(Yw[:,:n]@A_again)).tolist(),
                regular_probes_hidden_and_camera=observations,
                peak_process_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--frozen",type=Path)
    ap.add_argument("--step",type=float,default=.01)
    opt=ap.parse_args()
    data=dict(channel="linear red",angle_degrees=24,point=POINT[0].tolist(),patches=PATCHES,
              output_order=["hidden paper radiance","common adjacent projected integral"],
              edges=test_edges(.04),original_equations=physical(opt.step))
    if opt.frozen:
        data["frozen_numerical_control"]=frozen(opt.frozen)
    print(json.dumps(data,indent=2))
