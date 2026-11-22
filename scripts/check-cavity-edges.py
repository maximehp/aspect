"""Exact joint-edge multiplier identities for a finite aperture, and their physical limits."""

import json
import runpy
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.special import k0

freq = runpy.run_path(Path(__file__).with_name("check-cavity-frequencies.py"))


def interval_mode(k,length,index):
    a = index*np.pi/length
    plus = (1j)**index
    integral = length/(2j)*(plus*freq['sinc']((k-a)*length/2)-
                            plus.conjugate()*freq['sinc']((k+a)*length/2))
    left = -a*np.exp(1j*k*length/2)
    right = a*((-1)**index)*np.exp(-1j*k*length/2)
    return integral,left,right


def symbols(t,h,gain):
    m = freq['transfer'](h*np.sqrt(t))
    return [m, gain*m**2/(1-gain*m**2)]


def symbol_derivatives(t,h,gain):
    s = h*np.sqrt(t)
    m = freq['transfer'](s)
    diff = -h*h*k0(s)/2
    return [diff,2*gain*m*diff/(1-gain*m*m)**2]


def edge_checks(widths,h,q):
    result = []
    # Non-lattice wave numbers exercise the free plane; optical resonances are removable.
    for indices in [(1,1),(2,5),(11,3)]:
        ax,ay = np.pi*np.array(indices)/widths
        eigenvalue = ax*ax+ay*ay
        probes = [[.62*ax,-.71*ay],[0.,0.],[0.,np.sqrt(eigenvalue)],
                  [ax*(1+1e-9),ay],[1.7*ax,2.1*ay]]
        probes = np.array(probes)
        sides = [interval_mode(k,L,n) for k,L,n in zip(probes.T,widths,indices)]
        (X,xl,xr),(Y,yl,yr) = sides
        apert = X*Y
        currents = np.array([xl*Y,xr*Y,X*yl,X*yr])
        t = np.sum(probes**2,axis=1)
        vals = symbols(t,h,q)
        base = symbols(np.array(eigenvalue),h,q)
        deriv = symbol_derivatives(np.array(eigenvalue),h,q)
        check = {}
        for label,v,b,d in zip(("one_leg","settled_bulk_reflected"),vals,base,deriv):
            near = abs(t-eigenvalue)<1e-7*eigenvalue
            divided = np.divide(v-b,t-eigenvalue,out=np.full_like(t,d),where=~near)
            optical = (v-b)*apert
            edges = divided*np.sum(currents,axis=0)
            difference = float(max(abs(optical-edges)))
            assert difference<2e-12
            check[label] = dict(maximum_absolute_defect=difference,
                                first_query_side_amplitudes=[list(map(float,[z.real,z.imag]))
                                                          for z in currents[:,0]*divided[0]])
        result.append(dict(sine_indices=indices,queries=probes.tolist(),checks=check))
    return result


def loewner_check(gain):
    # A finite witness, at high precision, separate from the infinite-rank proof.
    with mp.workdps(70):
        output = {}
        for name in ('one_leg','settled_bulk_reflected'):
            def f(t):
                m=mp.sqrt(t)*mp.besselk(1,mp.sqrt(t))
                return m if name=='one_leg' else gain*m*m/(1-gain*m*m)
            x = [mp.mpf(n)**2/5 for n in (1,3,6,10,15,21)]
            y = [mp.mpf(n)**2/5 for n in (2,4,7,11,16,22)]
            a,b = list(map(f,x)),list(map(f,y))
            mat = mp.matrix([[(v-w)/(s-t) for w,t in zip(b,y)] for v,s in zip(a,x)])
            sig = mp.svd_r(mat,compute_uv=False)
            assert sig[5]>mp.mpf('1e-12')
            output[name] = dict(dimensionless_row_eigenvalues=list(map(float,x)),
                                dimensionless_column_eigenvalues=list(map(float,y)),
                                singular_values=list(map(float,sig)))
        return output


def main():
    p,w,h,rp,rw,lamp,power = freq["cavity"]["room"]()
    paper,wall = map(freq["cavity"]["bbox"],(p,w))
    pts=[[.25,1.94],[-.58,.99],[1.11,1.94],[1.11,2.92]]
    _,diagonal=freq["physical_check"](paper,wall,h,lamp,rp,rw,power,pts,[(7.2,7.2)],box_scale=1.)
    assert all(b[1]==0 for r in diagonal['solves'] for c in r['cases'][0]['channels']
               for b in c['total_and_factored_modes_per_parity'])
    output=dict(physical_edge_modes=edge_checks(2*freq["face"](paper)[1],h,rp[0]*rw[0]),
                divided_difference_rank=loewner_check(rp[0]*rw[0]),
                complete_paper_diagonal_comparisons=diagonal)
    print(json.dumps(output,indent=2,allow_nan=False))


if __name__=="__main__":
    main()
