"""Research-only finite-area material updates. Requires numpy, scipy and python-flint.

The exact leaf is a polynomial-generator initial-value law plus its tail rule.
Binary64 evaluations below check that law against the original chord equation.
"""
from dataclasses import dataclass
from functools import cached_property, lru_cache
from math import asin, comb, cos, log, ceil, pi, sin
from time import perf_counter
import json
from hashlib import sha256

import numpy as np
from scipy.special import roots_legendre


def poly(coef, x):
    return sum(a*x**j for j, a in enumerate(coef))


@dataclass(frozen=True)
class Material:
    geometry: str
    first: tuple
    opposite: tuple
    # A lower latitude band adds gain on a fraction n(x)/den of each meridian.
    band_gain: str = "0"
    width_numer: tuple = ()
    width_denom: int = 1

    def first_coefficients(self, convert):
        base = [convert(x) for x in self.first]
        base += [convert(0)]*max(0,len(self.width_numer)-len(base))
        for k,n in enumerate(self.width_numer):
            base[k] += convert(self.band_gain)*n/self.width_denom
        return base

    def entries(self, convert=float, circle=pi):
        # Last four columns multiply (E_1 constant, slope, E_2 constant, slope).
        if self.geometry == "screened sphere":
            for k, a in enumerate(self.opposite):
                yield k,0,1,convert(a)/2
            for k, a in enumerate(self.first_coefficients(convert)):
                yield k,1,0,-a/2
            for k in (0,1):
                yield k,0,4+k,convert(1)/2
                yield k,1,2+k,-convert(1)/2
        elif self.geometry == "clear cylinder":
            yield 0,0,1,circle
            yield 0,1,0,-circle
            for k,a in enumerate(self.first):
                yield k,1,0,circle*convert(a)
            for k in (0,1):
                yield k,1,2+k,circle
        else:
            raise ValueError(self.geometry)

    def generator(self):
        coefficients = np.zeros((3, 6, 6))
        for k,i,j,value in self.entries():
            coefficients[k,i,j] += value
        return coefficients


@dataclass(frozen=True)
class LeafLaw:
    material: Material
    a: float
    b: float

    @cached_property
    def series(self):
        # Normalize [a,b] to [0,1]. The expression uses all coefficients.
        span = self.b-self.a
        original = self.material.generator()
        B = [sum(comb(j,k)*self.a**(j-k)*original[j] for j in range(k,len(original)))
             *span**(k+1) for k in range(len(original))]
        log_bound = 2*sum(2**k*np.linalg.norm(c, np.inf) for k,c in enumerate(B))
        # Cauchy on the radius-two disk. This bounds series truncation only.
        degree = max(0, ceil(56 + log_bound/log(2)))
        terms = [np.eye(6)]
        for n in range(degree):
            terms.append(sum(B[k]@terms[n-k] for k in range(min(n,len(B)-1)+1))/(n+1))
        return np.array(terms)[:, :2]

    def at(self, x):
        u = (x-self.a)/(self.b-self.a)
        return np.polynomial.polynomial.polyval(u,self.series)


@dataclass(frozen=True)
class Node:
    a: float
    b: float
    matrix: np.ndarray
    left: object = None
    right: object = None
    law: LeafLaw = None
    source: tuple = ()


def bind(law, source):
    response = law.at(law.b)
    matrix = np.eye(3)
    matrix[:2,:2] = response[:,:2]
    matrix[:2,2] = response[:,2:]@source
    return Node(law.a, law.b, matrix, law=law, source=source)


def join(left, right):
    assert left.b == right.a
    return Node(left.a,right.b,right.matrix@left.matrix,left,right)


def edit(node, a, b, *, material=None, source=None):
    if b<=node.a or node.b<=a:
        return node
    if node.law:
        if a<=node.a and node.b<=b:
            law = LeafLaw(material, node.a, node.b) if material else node.law
            return bind(law, source if source is not None else node.source)
        seam = a if node.a<a<node.b else b
        parts = [bind(LeafLaw(node.law.material,x,y),node.source)
                 for x,y in [(node.a,seam),(seam,node.b)]]
        node = join(*parts)
    return join(edit(node.left,a,b,material=material,source=source),
                edit(node.right,a,b,material=material,source=source))


def leaves(node):
    return [node] if node.law else leaves(node.left)+leaves(node.right)


def prepare(geometry, count=8):
    assert count % 8 == 0
    parts = []
    for i in range(count):
        first = (0.,) if count//4<=i<3*count//8 else ((18+3*(i%3))/100,.07)
        material = Material(geometry,first,(.26,.14))
        source = ((55+i%4)/100,.11,(28+2*(i%3))/100,-.07)
        parts.append(bind(LeafLaw(material,i/count,(i+1)/count),source))
    while len(parts)>1:
        parts = [join(parts[i],parts[i+1]) for i in range(0,len(parts),2)]
    return parts[0]


def initial(root, geometry):
    M, v = root.matrix[:2,:2],root.matrix[:2,2]
    if geometry == "screened sphere":
        # H1(1)=H2(0); H2(1)=H2(0)-H1(0).
        right = np.array([[0.,1.],[-1.,1.]])
    else:
        right = np.eye(2)
    return np.linalg.solve(right-M,v)


def state(root, start, x):
    node = root
    boundary = np.r_[start,1.]
    while not node.law:
        if x<node.left.b:
            node = node.left
        else:
            boundary = node.left.matrix@boundary
            node = node.right
    v = node.law.at(x)@np.r_[boundary[:2],node.source]
    return node,v


def outgoing(root, start, x, side=0, height=None):
    node, v = state(root,start,x)
    mat, drive = node.law.material,node.source
    rho = poly(mat.first_coefficients(float) if side==0 else mat.opposite,x)
    if height is not None and side==0 and mat.width_numer:
        physical_fraction = poly(mat.width_numer,x)/mat.width_denom
        rho = poly(mat.first,x)+float(mat.band_gain)*(height < -1+2*physical_fraction)
    return drive[2*side]+x*drive[2*side+1]+rho*v[side]


def freeze(roots):
    rows, indices = [],{}
    def store(n):
        if id(n) not in indices:
            if n.law:
                mat = n.law.material
                row = dict(a=str(n.a),b=str(n.b),geometry=mat.geometry,
                           first=list(map(str,mat.first)),opposite=list(map(str,mat.opposite)),
                           source=list(map(str,n.source)))
                if mat.width_numer:
                    row["band"] = [mat.band_gain,list(mat.width_numer),mat.width_denom]
            else:
                row = dict(product=[store(n.left),store(n.right)])
            indices[id(n)] = len(rows)
            rows.append(row)
        return indices[id(n)]
    outputs = [store(root) for root in roots]
    return json.dumps(dict(version=1,roots=outputs,nodes=rows),sort_keys=True,
                      separators=(",",":")).encode()


def restore(record):
    obj = json.loads(record)
    assert obj["version"] == 1
    nodes = []
    for row in obj["nodes"]:
        if "product" in row:
            left,right = row["product"]
            n = join(nodes[left],nodes[right])
        else:
            # Preserve the exact decimals in the empirical replay fixture by
            # round-tripping each parameter. The Arb replay reads them directly.
            band_gain,numer,denom = row.get("band",["0",[],1])
            m = Material(row["geometry"],tuple(map(float,row["first"])),tuple(map(float,row["opposite"])),
                         band_gain,tuple(numer),denom)
            n = bind(LeafLaw(m,float(row["a"]),float(row["b"])),tuple(map(float,row["source"])))
        nodes.append(n)
    return [nodes[i] for i in obj["roots"]]


def cylinder_camera(root, start):
    # A parallel-ray camera starts in the vertical plane through the cylinder
    # axis. Its z range is inside the end mirrors. Use the visible near wall.
    lo, hi, center, height = .24,.36,.30,.4
    cuts = sorted({lo,hi,*[n.a for n in leaves(root) if lo<n.a<hi]})
    total = 0.
    Polynomial = np.polynomial.Polynomial
    for a,b in zip(cuts,cuts[1:]):
        mid, half = (a+b)/2,(b-a)/2
        leaf = state(root,start,mid)[0]
        initial_state = state(root,start,leaf.a)[1]
        H = Polynomial(leaf.law.series[:,0,:]@np.r_[initial_state,leaf.source])
        u = Polynomial([(mid-leaf.a)/(leaf.b-leaf.a),half/(leaf.b-leaf.a)])
        x = Polynomial([mid,half])
        light = Polynomial(leaf.source[:2])(x)+Polynomial(leaf.law.material.first)(x)*H(u)
        # Jacobian is an entire cosine in normalized t in [-1,1].
        q,phase = 2*pi*half,2*pi*(mid-center)
        coeff = [cos(phase),-q*sin(phase)]
        for k in range(2,40):
            coeff.append(-q*q*coeff[-2]/(k*(k-1)))
        integrand = light*Polynomial(coeff)
        total += height*q*sum(2*c/(n+1) for n,c in enumerate(integrand.coef) if n%2==0)
    # Independent integration on the actual image coordinate y.
    ref = 0.
    nodes,weights = roots_legendre(12)
    for a,b in zip(cuts,cuts[1:]):
        u,v = sin(2*pi*(a-center)),sin(2*pi*(b-center))
        for n,w in zip(nodes,weights):
            y = (u+v+(v-u)*n)/2
            ref += height*(v-u)/2*w*outgoing(root,start,center+asin(y)/(2*pi))
    assert abs(total-ref)<1e-13
    return total


def certified_probe(record, geometry, bits, x='.053'):
    from flint import arb, arb_mat, ctx
    ctx.prec = bits+65
    def val(x):
        return arb(str(x))
    def identity(n):
        return arb_mat([[int(i==j) for j in range(n)] for i in range(n)])
    @lru_cache(None)
    def transfer(m, a, b, end):
        origin,span = val(a),val(b)-val(a)
        B = [arb_mat(6,6) for _ in range(3)]
        for j,r,c,value in m.entries(val,arb.pi()):
            for k in range(j+1):
                B[k][r,c] += comb(j,k)*origin**(j-k)*span**(k+1)*value
        bound = (2*sum(2**k*sum(abs(t) for t in coeff.entries())
                       for k,coeff in enumerate(B))).exp()
        degree = bits+10
        while not bound*arb(2)**(-degree) < arb(2)**(-bits-10):
            degree += 1
        u = (val(end)-origin)/span
        terms = [identity(6)]
        total = identity(6)
        for n in range(degree):
            c = arb_mat(6,6)
            for k in range(min(2,n)+1):
                c += B[k]*terms[n-k]
            terms.append(c/(n+1))
            total += terms[-1]*u**(n+1)
        error = arb(0, bound*arb(2)**(-degree))
        return arb_mat([[total[i,j]+error for j in range(6)] for i in range(2)])
    spec = json.loads(record)
    assert spec["version"] == 1
    rows = spec["nodes"]
    def affine(n,end):
        band_gain,numer,denom = n.get("band",["0",[],1])
        m = Material(n["geometry"],tuple(n["first"]),tuple(n["opposite"]),band_gain,tuple(numer),denom)
        coefficients = transfer(m,n["a"],n["b"],end)
        return arb_mat([[coefficients[i,0],coefficients[i,1],
                         sum(coefficients[i,j+2]*val(s) for j,s in enumerate(n["source"]))]
                        for i in range(2)]+[[0,0,1]])
    @lru_cache(None)
    def product(index):
        n = rows[index]
        if "product" in n:
            left,right = n["product"]
            return product(right)*product(left)
        return affine(n,n["b"])
    @lru_cache(None)
    def end(index):
        n = rows[index]
        return end(n["product"][1]) if "product" in n else val(n["b"])
    def read(index):
        M = product(index)
        right = [[0,1],[-1,1]] if geometry=="screened sphere" else [[1,0],[0,1]]
        a,b,c,d = (right[i][j]-M[i,j] for i in range(2) for j in range(2))
        det = a*d-b*c
        assert not det.contains(0)
        state = arb_mat([[(d*M[0,2]-b*M[1,2])/det],
                         [(a*M[1,2]-c*M[0,2])/det],[1]])
        n = rows[index]
        while "product" in n:
            left,right = n["product"]
            if val(x)<end(left):
                n = rows[left]
            else:
                state = product(left)*state
                n = rows[right]
        field = (affine(n,x)*state)[0,0]
        y = val(x)
        band_gain,numer,denom = n.get("band",["0",[],1])
        m = Material(n["geometry"],tuple(n["first"]),tuple(n["opposite"]),band_gain,tuple(numer),denom)
        return val(n["source"][0])+y*val(n["source"][1])+poly(m.first_coefficients(val),y)*field
    values = [read(r) for r in spec["roots"]]
    joined, left, right, base = values[:4]
    assert all(joined.overlaps(q) for q in values[4:])
    mixed = joined-left-right+base
    assert mixed > 0 and mixed.rad() < arb(2)**(-bits+8)
    return dict(probe=joined.str(30),mixed=mixed.str(30),bits=bits), mixed


def check(geometry):
    t0 = perf_counter()
    old = prepare(geometry)
    built = perf_counter()-t0
    frozen = freeze([old])
    old, = restore(frozen)
    assert frozen == freeze([old])
    old_laws = set(id(n.law) for n in leaves(old))
    # This drive and patch are selected after publishing old.
    t0 = perf_counter()
    driven = edit(old,.625,.75,source=(.23,.31,.61,-.2))
    source_time = perf_counter()-t0
    assert old_laws == set(id(n.law) for n in leaves(driven))
    m = (Material(geometry,(0.,),(.26,.14),"0.72",(1,0,1),3) if geometry=="screened sphere"
         else Material(geometry,(.48,0.,.10),(.26,.14)))
    a, c, b = .25,.3125,.375
    t0 = perf_counter()
    whole = edit(driven,a,b,material=m)
    start = initial(whole,geometry)
    edit_time = perf_counter()-t0
    half_l = edit(driven,a,c,material=m)
    half_r = edit(driven,c,b,material=m)
    lr = edit(half_l,c,b,material=m)
    rl = edit(half_r,a,c,material=m)
    assert len(old_laws & {id(n.law) for n in leaves(whole)}) == 7
    probes = [.053,.279,.339,.512,.687,.951]
    t0 = perf_counter()
    field = [outgoing(whole,start,x) for x in probes]
    query_time = (perf_counter()-t0)/len(probes)
    base = initial(driven,geometry)
    mixed = (outgoing(whole,start,.053) - outgoing(half_l,initial(half_l,geometry),.053)
             -outgoing(half_r,initial(half_r,geometry),.053) + outgoing(driven,base,.053))
    assert mixed > 0
    split_error = max(abs(outgoing(obj,initial(obj,geometry),x)-f)
                      for obj in (lr,rl) for x,f in zip(probes,field))
    assert split_error < 1e-13
    # Substitute the complete field in the physical angular integral, with the
    # original screened-sphere visibility or clear-cylinder chord weight.
    nodes, weights = roots_legendre(8)
    def integrate(lo, hi, fun):
        cuts = sorted({lo,hi,*[p.a for p in leaves(whole) if lo<p.a<hi]})
        result = 0.
        for l,r in zip(cuts,cuts[1:]):
            result += (r-l)/2*sum(w*fun((l+r+(r-l)*n)/2) for n,w in zip(nodes,weights))
        return result
    errors = []
    for x in probes:
        _, v = state(whole,start,x)
        if geometry == "screened sphere":
            f = lambda y: outgoing(whole,start,y,0)
            g = lambda y: outgoing(whole,start,y,1)
            errors.extend([v[0]-(integrate(0,1,f)+integrate(0,x,g))/2,
                           v[1]-(integrate(x,1,f)+integrate(0,1,g))/2])
        else:
            f = lambda y: pi/2*abs(sin(pi*(x-y)))*outgoing(whole,start,y)
            errors.append(v[0]-integrate(0,x,f)-integrate(x,1,f))
    residual = max(abs(e) for e in errors)
    assert residual < 2e-13
    region = None
    height_values = None
    if geometry == "screened sphere":
        lo, hi = .21,.52
        region = 2*(state(whole,start,lo)[1][1]-state(whole,start,hi)[1][1])
        assert abs(region-integrate(lo,hi,lambda x: outgoing(whole,start,x))) < 1e-13
        height_values = [outgoing(whole,start,.279,height=z) for z in (-.8,.8)]
    left_map,right_map = lr.left.matrix[:2,:2],lr.right.matrix[:2,:2]
    material_product_difference = np.max(np.abs(left_map@right_map-right_map@left_map))
    assert material_product_difference>0
    cases = freeze([whole,half_l,half_r,driven,lr,rl])
    low, lm = certified_probe(cases,geometry,60)
    high, hm = certified_probe(cases,geometry,90)
    assert lm.overlaps(hm) and hm.rad() < lm.rad()
    assert freeze([old]) == frozen
    return dict(geometry=geometry, driven_field=field, mixed_remote=mixed, split_max=split_error,
                frozen_bytes=len(frozen), frozen_sha256=sha256(frozen).hexdigest(),
                joined_bytes=len(freeze([whole])), all_cases_sha256=sha256(cases).hexdigest(),
                certified=[low,high],
                cylinder_camera=cylinder_camera(whole,start) if geometry=='clear cylinder' else None,
                independent_chord_residual=residual, full_height_region=region, height_pair=height_values,
                homogeneous_commutator_max=float(material_product_difference),
                shared_old_laws_source=8, shared_old_laws_after_whole=7,
                series_degree=max(len(n.law.series)-1 for n in leaves(whole)),
                numeric_series_bytes=sum(n.law.series.nbytes for n in leaves(whole)),
                build_ms=1000*built, source_edit_ms=1000*source_time,
                patch_and_boundary_ms=1000*edit_time, mean_field_us=1e6*query_time)


if __name__ == "__main__":
    print(json.dumps([check("screened sphere"),check("clear cylinder")],indent=2))
