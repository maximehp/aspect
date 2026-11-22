"""Independent checks of the specified reciprocal strip of external labels.
Research only. Run at the repository root with numpy, scipy and the frozen NPZ.
"""
from fractions import Fraction
import importlib.util
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import k1


def load_fixture(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def view(rect, xy, h=.04):
    """Geometric rectangle irradiance/pi from its four oriented corner terms."""
    result = np.zeros(len(xy))
    for i, x in enumerate(rect[0]):
        for j, y in enumerate(rect[1]):
            u, v = x - xy[:, 0], y - xy[:, 1]
            a, b = np.hypot(u, h), np.hypot(v, h)
            corner = u/a*np.arctan(v/a) + v/b*np.arctan(u/b)
            result += (-1)**(i+j)*corner/(2*np.pi)
    return result


def folded_control():
    record = json.loads(Path("benchmarks/folded-layer-handoff.json").read_text())["prepared_object"]
    def coeff(p):
        return np.array([float(Fraction(value)) for value in p])
    def eval_poly(p, z):
        return np.polynomial.polynomial.polyval(z, coeff(p))
    matrix = np.array([[0,.53,0,0],[.33,0,0,.24],[.24,0,0,.41],[0,0,.62,0]])
    drive = np.array([1.,0.,0.,0.])
    error = 0.
    # The direct check is per unit input coefficient. A remote label's original
    # source moment also has an analytic rule in the serialized record.
    for n,m in [(0,0),(2,3),(83,47)]:
        u = .23*np.hypot(n*np.pi,m*np.pi/.8)
        z = u*k1(u) if u else 1.
        denominator = eval_poly(record["denominator"],z)
        base = np.array([eval_poly(p,z)/denominator for p in record["driven_numerators"]])
        response = np.array([eval_poly(p,z)/denominator for p in record["unit_port_numerators"]])
        for gain in (0.,.35,.70):
            link = gain*z*z/12
            returned = base + response*link*base[3]/(1-link*response[3])
            joint = np.eye(4)-z*matrix
            joint[3,3] -= link
            error = max(error, float(np.max(abs(returned-np.linalg.solve(joint,drive)))))
    assert error < 5e-15
    return dict(canonical_bytes=len(json.dumps(record,sort_keys=True,separators=(',',':')).encode()),
                labels=[[0,0],[2,3],[83,47]], gains=[0,.35,.7], unit_input_max_abs_error=error)


def run(path):
    control = load_fixture("certified-channel-fixture")
    start = perf_counter()
    W = [[-3.4,3.4],[0,3.7]]
    P = [[-.61,1.11],[.96,2.92]]
    rp,rw,delta,gamma = .92,.82,.06,.02
    b = 30*control.native_lamp()[0]
    m = 6.8*3.7/rw + 1.72*1.96/rp - 2*control.exchange(W,P,.04)
    sigma = 2*delta**2*.5*1.8/rp
    prepare_seconds = perf_counter()-start
    # This is a separate finite physical reference. Build the ACTUAL geometric
    # cross kernels with rectangle endpoints on midpoint faces, independently
    # of any cancellation, rank decomposition or trigonometric solution.
    with np.load(path) as f:
        p,w,pa,wa,A,G,p0,w0 = [f[k] for k in ("p","w","pa","wa","A","G","p0","w0")]
    s = (np.arange(48)+.5)/48
    cp0 = 1-rp*view(W,p)
    cw0 = 1-rw*view(P,w)
    cp,cw = [],[]
    for t in s:
        x = .05+.5*t
        suffix = (abs(p[:,0])>=x)&(abs(p[:,0])<=.55)&(p[:,1]>=1)&(p[:,1]<=2.8)
        cp.append(cp0+delta*np.sign(p[:,0])*suffix)
        cw.append(cw0-delta*rw*(view([[x,.55],[1,2.8]],w)-view([[-.55,-x],[1,2.8]],w)))
    cp = np.sqrt(pa)*np.array(cp).T
    cw = np.sqrt(wa)*np.array(cw).T
    recover_p = G@(cp+rp*(A.T@cw))
    recover_w = cw+rw*(A@recover_p)
    coupled_gain = (cp.T@recover_p/rp+cw.T@recover_w/rw)/len(s)
    native_readout = cp.T@p0/rp+cw.T@w0/rw
    gq,wq = leggauss(20)
    cases = {}
    for r in (0.,.35,.70):
        start = perf_counter()
        beta,k = r*gamma**2*m,np.sqrt(r*gamma**2*sigma)
        sinc = lambda t: np.sinc(t/np.pi)
        amplitude = r*gamma*b/(np.cos(k)-beta*sinc(k))
        wall = gamma*amplitude*sinc(k)
        def profile(t):
            return amplitude*np.cos(k*t)
        def paper(t,sign):
            return wall + gamma*delta*sign*amplitude*t*sinc(k*t)
        # Camera is inside the gap facing the back. Unit constant Jacobian,
        # x in [.15,.45], y in [1.1,1.3]. Stable endpoint cosine difference.
        region = .06*wall + gamma*delta*amplitude*.1*.5*(.8**2-.2**2)*sinc(.5*k)*sinc(.3*k)
        output_s = perf_counter()-start
        joint = np.linalg.solve(np.eye(len(s))-r*gamma**2*coupled_gain,r*gamma*native_readout)
        dp = gamma*(recover_p@joint)/len(s)
        dw = gamma*(recover_w@joint)/len(s)
        probe = np.array([.30,1.20])
        ind = np.argmin(np.linalg.norm(p-probe,axis=1))
        # Check the uneliminated native equations on the reference mesh.
        errp = np.max(abs(dp-rp*A.T@dw-gamma*(cp@joint)/len(s)))/np.sqrt(pa)
        errw = np.max(abs(dw-rw*A@dp-gamma*(cw@joint)/len(s)))/np.sqrt(wa)
        errj = np.max(abs(joint-r*gamma*(cp.T@(p0+dp)/rp+cw.T@(w0+dw)/rw)))
        projected_ref = .03*(wq@paper(.5+.3*gq,1))
        continuous_defect = 0.
        for x in (.0,.31,.72,1.):
            moment = 0.
            for a,bnd in ((0.,x),(x,1.)):
                nodes = (a+bnd)/2 + (bnd-a)/2*gq
                moment += (bnd-a)/2 * (wq@((1-np.maximum(nodes,x))*profile(nodes)))
            rhs = r*gamma*b + beta*amplitude*sinc(k)+k*k*moment
            continuous_defect = max(continuous_defect,abs(profile(x)-rhs))
        assert max(float(errp),float(errw),float(errj),continuous_defect,abs(projected_ref-region))<5e-13
        cases[str(r)] = dict(label_0=profile(0.),label_1=profile(1.),wall_change=wall,
            paper_plus_stripe_mid=paper(.5,1),paper_minus_stripe_mid=paper(.5,-1),
            paper_front_change=0.,camera_integral_change=region,readouts_seconds=output_s,
            reduced_kernel_quadrature_residual=continuous_defect,region_quadrature_abs_error=abs(projected_ref-region),
            finite_three_equations_residual=max(errp,errw,errj),
            finite_label_max_difference=float(np.max(abs(joint-profile(s)))),
            finite_wall_mean_change=float(np.mean(dw)/np.sqrt(wa)),
            finite_paper_probe_change=float(dp[ind]/np.sqrt(pa)),finite_probe_xy=list(p[ind]))
    return dict(b=b, m=m, sigma=sigma, gamma=gamma,delta=delta,
                source_and_exchange_with_geometry_check_seconds=prepare_seconds,
                cases=cases,folded_control=folded_control())
if __name__=="__main__":
    print(json.dumps(run(sys.argv[1]),indent=2))
