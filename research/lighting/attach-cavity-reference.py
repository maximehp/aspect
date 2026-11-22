"""Frozen numerical handoff and independent original-equation reference.
Run freeze-cavity-reference.py first, then use this file with 'frozen FILE'
or 'physical .005'. All grids and inverses in this fixture are verification only.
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
from numpy.polynomial.legendre import leggauss

spec=importlib.util.spec_from_file_location("preparation",Path(__file__).with_name("freeze-cavity-reference.py"))
common=importlib.util.module_from_spec(spec)
spec.loader.exec_module(common)
jb=[[-.81,-.65],[2.07,2.23]]
gains=(0.,.35,.70)
wall_probe=np.array([[-.73,2.15]])  # upper wall blocks its point lamp
paper_pts=np.array([[-.609,.961],[-.609,2.09],[.25,1.94]])
probe_j=np.array([[-.78,2.09],[-.68,2.21]])
names=["hidden_lower_corner","hidden_adjacent","hidden_center","wall","collector_A","collector_B",
       "old_projected_region","adjacent_projected_region","paper_front_near"]
def extra(w):
    return .015*(1+w[:,0]/8+w[:,1]/8)
def readouts(w,p,j,wa,pa,ja,h,rp,rw):
    rpaper=rp*wa*common.kernel(paper_pts,w,h)
    rwall=rw*pa*common.kernel(wall_probe,p,h)
    rwallj=rw*ja*common.kernel(wall_probe,j,h)
    rj=wa*common.kernel(probe_j,w,h)
    cams=[]
    a,gw=leggauss(10)
    for ymin in (.96,2.04):
        x=-.57+.04*a;y=ymin+.04+.04*a
        xx,yy=np.meshgrid(x,y,indexing='ij')
        verts=np.stack((xx.ravel(),yy.ravel()),axis=1)
        weight=.04**2*np.outer(gw,gw).ravel()*(.02/(.02*np.sqrt(1-.005**2)+.005*(verts[:,0]-.25)))**3
        # Streaming avoids a hundred rows of high-resolution wall temporary.
        cam=np.zeros(len(w))
        for v,s in zip(verts,weight):
            cam+=s*common.kernel(v[None,:],w,h)[0]
        cams.append(rp*wa*cam)
    return rpaper,rwall,rwallj,rj,np.array(cams)
def observe(rows,p,w,j,r,light,front):
    rp,rw,rwj,rj,cams=rows
    direct=float(extra(wall_probe)[0]) if light else 0.
    return np.r_[rp@w,(rw@p+rwj@j+direct),r*rj@w,cams@w,front]

def frozen(filename):
    file=Path(filename)
    checksum=hashlib.file_digest(file.open("rb"),"sha256").hexdigest()
    t=perf_counter()
    with np.load(file) as f:
        p,w,pa,wa,A,G,p0,w0,front,rp,rw,h=[f[k] for k in ("p","w","pa","wa","A","G","p0","w0","front","rp","rw","h")]
    load_s=perf_counter()-t
    # Only public charts/coordinates are used to build the new cross links.
    j,ja=common.chart(jb,(12,12))
    t=perf_counter()
    C=common.kernel(w,j,h)*np.sqrt(wa*ja)
    Yp=G@(rp*rw*(A.T@C))
    Yw=rw*(C+A@Yp)
    H=C.T@Yw
    v=C.T@w0
    connect_s=perf_counter()-t
    t=perf_counter()
    rows=readouts(w,p,j,wa,pa,ja,h,rp,rw)
    readout_s=perf_counter()-t
    idx=np.argmin(((p-[-.609,2.09])**2).sum(axis=1))
    cases={}
    lamp_weight=w0-rw*(A@p0)
    def run(r,pb,wb,light):
        t=perf_counter()
        jj=linalg.solve(np.eye(len(j))-r*H,r*(C.T@wb),assume_a="pos") if r else np.zeros(len(j))
        pp=pb+Yp@jj
        ww=wb+Yw@jj
        assemble=perf_counter()-t
        # Same-node substitution of the three uneliminated equations for a changed field.
        dpres=(pp-p0)-rp*(A.T@(ww-w0))
        extra_w=dw if light else 0.
        dwres=(ww-w0)-extra_w-rw*(A@(pp-p0)+C@jj)
        jres=jj-r*(C.T@ww)
        residual=max(float(np.max(np.abs(v))) for v in (dpres,dwres,jres))
        t=perf_counter()
        obs=observe(rows,pp/np.sqrt(pa),ww/np.sqrt(wa),jj/np.sqrt(ja),r,light,front[idx])
        observe_s=perf_counter()-t
        camera=float(lamp_weight@ww)/(30*rw)
        lamp_change=float(lamp_weight@(ww-w0))/(30*rw)
        dual_change=float(v@jj)/30 if not light else None
        if dual_change is not None:
            assert abs(dual_change-lamp_change)<2e-14
        return dict(values=obs.tolist(),join_s=assemble,observe_s=observe_s,
                    lit_wall_solid_angle_integral=camera,lit_wall_change=lamp_change,
                    reciprocal_lit_wall_change=dual_change,
                    interface_dimension=(len(j) if r else 0),interior_solves=0,
            original_weighted_residual=residual,collector_oneway=(r*rows[3]@(wb/np.sqrt(wa))).tolist(),
            collector_after_return=(r*rows[3]@((ww-wb)/np.sqrt(wa))).tolist())
    for r in gains:
        cases[str(r)]=run(r,p0,w0,False)
    t=perf_counter()
    dw=np.sqrt(wa)*extra(w)
    dp=G@(rp*(A.T@dw))
    wb=w0+dw+rw*(A@dp)
    change_s=perf_counter()-t
    cases["illumination_edit"]=run(0,p0+dp,wb,True)
    return dict(checksum=checksum,fields_read=["p,w,pa,wa,A,G,p0,w0,front,rp,rw,h"],
                front_lit_witness=float(front[np.argmin(((p-[-.55,1.02])**2).sum(axis=1))]),
                load_s=load_s,interface_build_s=connect_s,camera_and_point_rows_s=readout_s,
                changed_drive_apply_s=change_s,interface_matrix_bytes=H.nbytes,
                recovery_bytes=Yp.nbytes+Yw.nbytes,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                isolated_solve_count_after_load=0,rho_cases=cases,relative_reciprocity_defect=float(np.linalg.norm(H-H.T)/np.linalg.norm(H)),
                numerical_interface_eigenmax=float(linalg.eigvalsh(H,subset_by_index=[len(j)-1,len(j)-1])[0]))

def physical(step, check_profile=False, check_material=False, check_cut=False, check_mixture=False):
    t=perf_counter()
    strip=common.load_strip();scene=strip.studio(24)
    x=-3.4+step*(.5+np.arange(round(6.8/step)))
    y=step*(.5+np.arange(round(3.7/step)))
    X,Y=np.meshgrid(x,y,indexing='ij')
    def mask(a,b,c,d):
        return (X>a)&(X<b)&(Y>c)&(Y<d)
    P=mask(-.61,1.11,.96,2.92)
    J=mask(*jb[0],*jb[1])
    h,rp,rw=strip.h,strip.rp,strip.rw
    shape=tuple(fft.next_fast_len(2*n) for n in X.shape)
    ix,iy=[np.minimum(np.arange(n),n-np.arange(n))*step for n in shape]
    fk=fft.rfft2(step**2*h**2/(np.pi*(h*h+ix[:,None]**2+iy**2)**2))
    def leg(a):
        return fft.irfft2(fk*fft.rfft2(a,s=shape),s=shape)[:len(x),:len(y)]
    f=np.zeros_like(X)
    for c in (np.arange(4)+.5)/4-.5:
        for d0 in (np.arange(4)+.5)/4-.5:
            for i in range(0,len(x),64):
                s=slice(i,i+64)
                f[s]+=common.lamp_at_wall(strip,X[s]+c*step,Y[s]+d0*step,scene)/16
    w=np.stack((X.ravel(),Y.ravel()),axis=1);p=w[P.ravel()];j=w[J.ravel()]
    rows=readouts(w,p,j,step**2,step**2,step**2,h,rp,rw)
    front=float(common.front_drive(np.array([[-.609,2.09]]))[0])
    cases={}
    setup=perf_counter()-t
    profiles={}
    for r,light,key in [(v,False,str(v)) for v in gains]+[(0.,True,"illumination_edit")]:
        start=perf_counter()
        drive=f+(extra(w).reshape(X.shape) if light else 0.)
        albedo=rp*P+r*J
        uv=drive.copy()
        for i in range(240):
            # Original physical P<-W, J<-W and W<-P,J equations.
            pw=albedo*leg(uv)
            new=drive+rw*leg(pw)
            tail=np.max(np.abs(new-uv))
            uv=new
            if tail<2e-12: break
        assert tail<2e-12
        pw=albedo*leg(uv)
        ov=observe(rows,pw[P],uv.ravel(),pw[J],r,light,front)
        if key=="0.0":
            original_incident=rows[3]@uv.ravel()
            initial_wall=uv.copy()
            initial_patch_incident=leg(initial_wall)[J]
        camera=step**2*np.sum(f*uv)/(30*rw)
        lamp_change=step**2*np.sum(f*(uv-initial_wall))/(30*rw)
        dual_change=step**2*(initial_patch_incident@pw[J])/30 if not light else None
        if dual_change is not None:
            assert abs(dual_change-lamp_change)<2e-12
        if (check_profile or check_material or check_cut or check_mixture) and r:
            profiles[r]=(uv.copy(),pw[J].copy()/r)
        single=r*original_incident
        cases[key]=dict(values=ov.tolist(),lit_wall_solid_angle_integral=camera,
            lit_wall_change=lamp_change,reciprocal_lit_wall_change=dual_change,full_wall_updates=i+1,final_update=float(tail),seconds=perf_counter()-start,collector_oneway=single.tolist(),collector_after_return=(ov[4:6]-single).tolist())
    profile_check=None
    if check_profile:
        s,r=.35,.70
        ws,xs=profiles[s]
        wr,xr=profiles[r]
        forcing=np.zeros_like(X)
        forcing[J]=xs
        gain=rp*P+r*J
        dw=np.zeros_like(X)
        for i in range(240):
            dpj=forcing+gain*leg(dw)
            update=rw*leg(dpj)
            residual=np.max(abs(update-dw))
            dw=update
            if residual<2e-13: break
        assert residual<2e-13
        dpj=forcing+gain*leg(dw)
        by_diff=(wr-ws)/(r-s)
        dj=(r*xr-s*xs)/(r-s)
        point_diff=rows[0]@(dw-by_diff).ravel()
        cam_diff=rows[4]@(dw-by_diff).ravel()
        gram=30*(cases[str(r)]["lit_wall_solid_angle_integral"]-cases[str(s)]["lit_wall_solid_angle_integral"])/(r-s)
        direct_gram=step**2*(xr@xs)
        profile_check=dict(gains=[s,r],wall_max_abs_error=float(np.max(abs(dw-by_diff))),
                           patch_max_abs_error=float(np.max(abs(dpj[J]-dj))),
                           hidden_probe_errors=point_diff.tolist(),projected_region_errors=cam_diff.tolist(),
                           hidden_probe_changes=(rows[0]@dw.ravel()).tolist(),
                           projected_changes=(rows[4]@dw.ravel()).tolist(),
                           gram_from_lamp_camera=gram,gram_from_patch=direct_gram,
                           original_wall_updates=i+1)
        assert max(profile_check["wall_max_abs_error"],profile_check["patch_max_abs_error"])<2e-10
        assert abs(direct_gram-gram)<2e-12
    material_check = None
    cut_check = None
    if check_material or check_cut:
        # Differentiate the original three physical equations on their face grid.
        # The independent test contracts only the ordinary plate incidence.
        start = perf_counter()
        gain = rp*P + .70*J
        incident = np.zeros_like(X)
        incident[J] = profiles[.70][1]
        def wall_from_patch_drive(patch_drive):
            supply_wall = rw*leg(patch_drive)
            delta = supply_wall.copy()
            for iteration in range(240):
                new = supply_wall+rw*leg(gain*leg(delta))
                residual = np.max(abs(delta-new))
                delta = new
                if residual < 2e-15: break
            assert residual < 2e-15
            return delta,leg(delta)
    if check_material:
        left = J & (X < -.73)
        right = J & (X > -.73)
        wl,xl = wall_from_patch_drive(left*incident)
        wr,xr = wall_from_patch_drive(right*incident)
        wlr,_ = wall_from_patch_drive(left*xr+right*xl)
        direct = step**2/rw*np.array([np.sum(f*wl),np.sum(f*wr),np.sum(f*wlr)])
        via_patch = step**2*np.array([np.sum(incident[left]**2),np.sum(incident[right]**2),
                                      2*np.sum((incident*xr)[left])])
        reciprocal = 2*step**2*np.sum((incident*xl)[right])
        assert np.max(abs(direct-via_patch))<5e-15
        assert abs(reciprocal-direct[2])<5e-15 and direct[2]>0
        material_check = dict(background=.70,split_x=-.73,red_energy_first_left_first_right_mixed=direct.tolist(),
            from_separate_plate_products=via_patch.tolist(),mixed_reverse_pairing=float(reciprocal),
            max_abs_discrepancy=float(np.max(abs(direct-via_patch))),
            hidden_mixed_response=(rows[0]@wlr.ravel()).tolist(),
            image_integral_mixed_response=(rows[4]@wlr.ravel()).tolist(),additional_seconds=perf_counter()-start)
    if check_cut:
        start = perf_counter()
        left_bins, right_bins = [], []
        for iy in range(4):
            band = J & (Y > 2.07+.04*iy) & (Y < 2.07+.04*(iy+1))
            left_bins.append(band & (X < -.75))
            right_bins.append(band & (X > -.71))
        cross = np.zeros((4,4))
        left_weights = [1., -.5, .25, .7]
        right_weights = [-.4, .8, .6, -.25]
        left_variation = np.zeros_like(X)
        for j, marked in enumerate(left_bins):
            _, dx = wall_from_patch_drive(marked*incident)
            left_variation += left_weights[j]*dx
            cross[:,j] = [2*step**2*np.sum(dx[m]*incident[m]) for m in right_bins]
        left_drive = sum(v*m for v,m in zip(left_weights,left_bins))
        right_drive = sum(v*m for v,m in zip(right_weights,right_bins))
        _, right_variation = wall_from_patch_drive(right_drive*incident)
        mixed_wall, _ = wall_from_patch_drive(left_drive*right_variation+right_drive*left_variation)
        measured = step**2/rw*np.sum(f*mixed_wall)
        paired = right_weights @ cross @ left_weights
        sv = np.linalg.svd(cross,compute_uv=False)
        assert abs(measured-paired) < 5e-15 and sv[-1] > sv[0]*1e-6
        cut_check = dict(channel="red",step_m=step,gap_m=.04,plate_bounds=jb,background_gain=.70,
            left_x=[-.81,-.75],right_x=[-.71,-.65],y_edges=[2.07+.04*i for i in range(5)],
            energy_units="30 times the lit-wall angular integral",rows="right bins",columns="left bins",
            mixed_derivatives=cross.tolist(),singular_values=sv.tolist(),
            mixed_left=left_weights,mixed_right=right_weights,mixed_from_plate=float(paired),
            mixed_from_original_camera=float(measured),absolute_difference=float(abs(measured-paired)),
            mixed_on_hidden_paper=(rows[0]@mixed_wall.ravel()).tolist(),
            mixed_projected_regions=(rows[4]@mixed_wall.ravel()).tolist(),
            extra_seconds=perf_counter()-start)
    mixture_check = None
    if check_mixture:
        start = perf_counter()
        alpha,s,r = .4,.35,.70
        ws,xs = profiles[s]
        wr,xr = profiles[r]
        mixed_incidence = alpha*xs+(1-alpha)*xr
        local = (alpha*s*xs+(1-alpha)*r*xr)/mixed_incidence
        def solve_plate(plate_gain,wall_supply,patch_supply):
            gain = rp*P.astype(float)
            gain[J] = plate_gain
            wall = wall_supply.copy()
            for _ in range(240):
                patch = gain*(leg(wall)+patch_supply)
                update = wall_supply+rw*leg(patch)
                residual = np.max(abs(update-wall))
                wall = update
                if residual < 2e-14: break
            assert residual < 2e-14
            return wall,gain*(leg(wall)+patch_supply)
        zero = np.zeros_like(X)
        wlit,jlit = solve_plate(local,f,zero)
        expected_wall = alpha*ws+(1-alpha)*wr
        wall_defect = np.max(abs(wlit-expected_wall))
        expected_j = alpha*s*xs+(1-alpha)*r*xr
        material_defect = np.max(abs(jlit[J]-expected_j))
        # Same fixed ordinary material, one new independently specified positive
        # incident profile in addition to the lamp. By linearity solve its increment.
        drive = (J & (X<-.75)).astype(float)
        field_s,out_s = solve_plate(s,zero,drive)
        field_r,out_r = solve_plate(r,zero,drive)
        field_local,out_local = solve_plate(local,zero,drive)
        difference = out_local-alpha*out_s-(1-alpha)*out_r
        dwall = field_local-alpha*field_s-(1-alpha)*field_r
        energy = step**2*np.sum(drive*difference)
        averaged_incident = alpha*out_s[J]/s+(1-alpha)*out_r[J]/r
        mismatch = local*averaged_incident-alpha*out_s[J]-(1-alpha)*out_r[J]
        lower_bound = step**2*np.dot(averaged_incident,mismatch)
        assert max(wall_defect,material_defect)<2e-11 and energy>=lower_bound>1e-8
        mixture_check = dict(channel="red",step_m=step,weight_on_low_gain=alpha,gains=[s,r],
            local_gain_range=[float(local.min()),float(local.max())],lamp_wall_max_error=float(wall_defect),
            lamp_plate_max_error=float(material_defect),extra_drive="unit pre-albedo incidence on J where x < -.75",
            extra_drive_region_response_local=float(step**2*np.sum(drive*out_local)),
            extra_drive_region_response_weighted=float(step**2*np.sum(drive*(alpha*out_s+(1-alpha)*out_r))),
            excess_reciprocal_readout=float(energy),bound_from_uniform_fields_only=float(lower_bound),
            hidden_point_differences=(rows[0]@dwall.ravel()).tolist(),
            paper_camera_differences=(rows[4]@dwall.ravel()).tolist(),extra_seconds=perf_counter()-start)
    return dict(step=step,setup_s=setup,rho_cases=cases,injected_profile_check=profile_check,material_check=material_check,cut_check=cut_check,mixture_check=mixture_check,front_lit_witness=float(common.front_drive(np.array([[-.55,1.02]]))[0]),
                peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)

if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("mode",choices=["frozen","physical"]);ap.add_argument("arg")
    ap.add_argument("--check-profile",action="store_true",help="check the gain-family response against a separately forced joint solve")
    ap.add_argument("--check-material",action="store_true",help="differentiate the independent original equations in two native subpatch gains")
    ap.add_argument("--check-cut",action="store_true",help="test material sensitivity between separated stripes of the ordinary plate")
    ap.add_argument("--check-mixture",action="store_true",help="test a lamp-matched local material on a second independent drive")
    opt=ap.parse_args()
    out=frozen(opt.arg) if opt.mode=="frozen" else physical(float(opt.arg),opt.check_profile,opt.check_material,opt.check_cut,opt.check_mixture)
    for key,row in out["rho_cases"].items():
        row["delta_from_black"]=(np.array(row['values'])-out["rho_cases"]["0.0"]["values"]).tolist()
    out.update(observations=names,third_bounds=jb,channel="linear red")
    print(json.dumps(out,indent=2))
