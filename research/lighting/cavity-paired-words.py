"""Rational displacement channels, endpoint words and a native corner check.

Requires mpmath. Quadratures below are independent verification only.
"""
from functools import lru_cache
from math import acos, atan, ceil, comb, cos, exp, factorial, log, pi, prod, sin, sqrt, tanh
from time import perf_counter

import mpmath as mp


def native_budget():
    h, rp, rw = .04, .92, .82
    low, high = h*h/2, h*h/2+4.51**2
    beta, guard = sqrt(2), 8
    last = ceil(log(high/low)/log(beta))
    groups = [[low*beta**(j+offset) for j in range(-guard,last+guard+1)]
              for offset in (0,1/3)]
    bound_factor = lambda j: tanh(log(beta)*j/2)
    eta = bound_factor(.5)*prod(bound_factor(j+.5)**2 for j in range(1,guard+1))
    delta = 2*eta**2+eta**4
    defect = 4*eta**2/(1+delta)
    g = sqrt(rp*rw)
    v = sqrt(1-g*g)
    gain_ratio = g/(1+v)
    b = 1/sqrt(rw)
    material_bound = 2*g*b*sqrt(25.16)/(h*sqrt(3*pi)*v*(1-gain_ratio))
    degree = ceil(log(5.e-7/material_bound)/log(gain_ratio))-1
    spatial_bound = defect*g*b/(1-g)**2
    print("shifts per group, rank, eta, relative defect, spatial and gain errors",
          len(groups[0]),sum(map(len,groups))-1,eta,defect,spatial_bound,
          material_bound*gain_ratio**(degree+1),"gain degree",degree)
    assert spatial_bound+material_bound*gain_ratio**(degree+1)<1.e-6

    def row(u, shifts):
        prior, values = 1., []
        for s in shifts:
            values.append(sqrt(2*s)*prior/(u+s))
            prior *= (u-s)/(u+s)
        return values, prior

    for u,vv in ((low,low),(low,high),(high,high),(.019,.041),(4.3,.65)):
        quotient = 1.
        for group in groups:
            ru,fu = row(u,group)
            rv,fv = row(vv,group)
            dot = sum(x*y for x,y in zip(ru,rv))
            assert abs(dot*(u+vv)-(1-fu*fv)) < 2.e-12
            quotient *= dot*(u+vv)
        assert abs(quotient-1) < delta


def integral_log(e,t,left,right):
    """Endpoint dilogarithms for log(s-e)/(t-s) on a real interval."""
    slope = 1/(e-t)
    def w(s):
        return (s-t)*slope
    splits = [left,right]
    if mp.im(slope):
        cross = left-mp.im(w(left))/mp.im(slope)
        if left<cross<right:
            splits.insert(1,cross)
    total = 0
    for a,b in zip(splits,splits[1:]):
        mid = (a+b)/2
        wm = w(mid)
        log_constant = mp.log(mid-e)-mp.log(1-wm)
        def at(s):
            z = w(s)
            if abs(mp.im(z))<mp.eps*200 and (mp.re(z)<0 or mp.re(z)>1):
                z = mp.mpc(mp.re(z),mp.sign(mp.im(wm))*mp.eps)
            return -log_constant*mp.log(z)+mp.polylog(2,z)
        total += at(b)-at(a)
    return total


def endpoint_words():
    paper = tuple(map(mp.mpf,('-.61','1.11')))
    wall = tuple(map(mp.mpf,('-3.4','3.4')))
    widths = list(map(mp.mpf,('.055','.19','.63')))
    eye = mp.mpf('-.73')
    def signs(b):
        for j in (1,-1):
            yield j*mp.j*b, j/(2*mp.j*b)

    def bare_word(outer,inner):
        result = 0
        for a, ca in signs(outer):
            for b, cb in signs(inner):
                for end,sign in zip(wall,(1,-1)):
                    result += ca*cb*sign*integral_log(end+b,eye-a,*paper)
        return result

    def word(i,j):
        a,b,c = widths[i],widths[j],widths[2]
        return bare_word(a,b)-bare_word(a,c)-bare_word(c,b)+bare_word(c,c)

    def reference(i,j):
        a,b,c = widths[i],widths[j],widths[2]
        def unit(s,v):
            return (mp.atan((wall[1]-s)/v)-mp.atan((wall[0]-s)/v))/v
        def f(s):
            t = (eye-s)**2
            return (1/(t+a*a)-1/(t+c*c))*(unit(s,b)-unit(s,c))
        return mp.quad(f,list(paper))
    values = [word(i,j) for i,j in ((0,1),(1,0))]
    errors = [abs(v-reference(i,j)) for v,(i,j) in zip(values,((0,1),(1,0)))]
    print("ordered one-coordinate returns",*[mp.nstr(v,16) for v in values],
          "endpoint vs direct maximum difference",mp.nstr(max(errors),5))
    assert max(errors)<mp.mpf('1e-31') and abs(values[0]-values[1])>1


def edge_unit(x,y,h,bounds):
    # Four physical edges. For complex x the exterior branch is continued
    # explicitly in corner_check instead of using a real arctangent shortcut.
    total=0
    for i,(l,r) in enumerate(bounds):
        oth = bounds[1-i]
        n,t = (x,y) if i==0 else (y,x)
        for edge,sign in ((l,-1),(r,1)):
            d=edge-n
            R=mp.sqrt(h*h+d*d)
            total += sign*d*(mp.atan((oth[1]-t)/R)-mp.atan((oth[0]-t)/R))/R
    return total/(2*mp.pi)


def corner_check():
    h,rp,rw = map(mp.mpf,('.04','.92','.82'))
    a,b,c,d = map(mp.mpf,('-3.4','3.4','0','3.7'))
    y = mp.mpf('1.2')
    B = mp.sqrt(h*h+(y-c)**2)
    paper = [tuple(map(mp.mpf,k)) for k in (('-.61','1.11'),('.96','2.92'))]
    mass = edge_unit(a,c,h,paper)
    lo,hi = 1,1+rw*rp/(1-rp*rw)*mass
    coef = rp*h*h/(4*mp.pi*mp.j*B*(c-y))

    # The edge view factor is analytic on Re x<a. Continue along this
    # exterior line. Off the cuts, use the elementary one-dimensional
    # log difference of the normal-edge primitive on its physical sheet.
    def direct_leg(eps):
        x = a-eps+mp.j*B
        total = 0
        for edge,sign in ((a,-1),(b,1)):
            n = edge-x
            R = mp.sqrt(h*h+n*n)
            diff = mp.atan((d-y)/R)-mp.atan((c-y)/R)
            total += sign*n*diff/R
        for edge,sign in ((c,-1),(d,1)):
            n = edge-y
            R = mp.sqrt(h*h+n*n)
            diff = mp.atan((b-x)/R)-mp.atan((a-x)/R)
            total += sign*n*diff/R
        return rp*total/(2*mp.pi)

    eps = mp.mpf('1e-22')
    slope = (direct_leg(eps/10)-direct_leg(eps))/(-mp.log(10))
    print("physical corner bare slope, endpoint slope, settled wall multiplier interval",
          mp.nstr(coef,16),mp.nstr(slope,16),mp.nstr(lo,5),mp.nstr(hi,16))
    assert abs(slope-coef)<mp.mpf('1e-18') and 1<hi<mp.mpf('1.0002')


def ordered_sector():
    """All orders in one physical displacement quadrant, unit drive on the real wall."""
    h, rp, rw = .04, .92, .82
    cx, cy = (-.61+3.4)/h, .96/h
    x, y = .1, .12  # Relative to the paper's southwest corner, in gap units.
    def primitive(a,b):
        sa,sb = mp.sqrt(1+a*a),mp.sqrt(1+b*b)
        return (a/sa*mp.atan(b/sa)+b/sb*mp.atan(a/sb))/(2*mp.pi)

    # Coefficients of the seed J(cx+x,cy+y). Its mixed derivative is k.
    degree = 32
    horizontal = mp.taylor(lambda z: primitive(cx+z,cy),0,degree)
    vertical = mp.taylor(lambda z: primitive(cx,cy+z),0,degree)
    base = {(0,0):1+cx**2+cy**2,(1,0):2*cx,(0,1):2*cy,(2,0):1,(0,2):1}
    square = {}
    for (a,b),v in base.items():
        for (c,d),w in base.items():
            key = a+c,b+d
            square[key] = square.get(key,0)+v*w
    scale = square.pop((0,0))
    shifted = {}
    for n in range(degree-1):
        for i in range(n+1):
            j = n-i
            shifted[i,j] = ((1/pi if n==0 else 0)
                - sum(v*shifted.get((i-a,j-b),0) for (a,b),v in square.items()))/scale

    # Factorial-normalized coefficients turn each two-variable convolution
    # into ordinary polynomial multiplication with one extra power per axis.
    letters = []
    for a in range(0,degree,2):
        for b in range(0,degree-a,2):
            k = (a+b)//2
            value = (-1)**k*(k+1)*comb(k,a//2)*factorial(a)*factorial(b)/pi
            letters.append((a+1,b+1,value))
    paper,wall = {},{}
    for n in range(degree+1):
        for i in range(n+1):
            j = n-i
            if j==0:
                seed = float(horizontal[i])
            elif i==0:
                seed = float(vertical[j])
            else:
                seed = shifted[i-1,j-1]/(i*j)
            pf = rp*seed*factorial(i)*factorial(j)
            wf = 0
            for a,b,k in letters:
                if a<=i and b<=j:
                    pf += rp*k*wall[i-a,j-b]
                    wf += rw*k*paper[i-a,j-b]
            paper[i,j],wall[i,j] = pf,wf
    value = sum(v*x**i*y**j/(factorial(i)*factorial(j)) for (i,j),v in paper.items())

    def drive(a,b):
        sa,sb = sqrt(1+a*a),sqrt(1+b*b)
        return rp*(a/sa*atan(b/sa)+b/sb*atan(a/sb))/(2*pi)
    def k(a,b):
        return 1/(pi*(1+a*a+b*b)**2)
    nodes,weights = mp.gauss_quadrature(6,'legendre')
    rule = [(float(t+1)/2,float(w)/2) for t,w in zip(nodes,weights)]
    direct = drive(cx+x,cy+y)
    first_return = 0
    for a,wa in rule:
        for b,wb in rule:
            for c,wc in rule:
                for d,wd in rule:
                    ax,by = x*a,y*b
                    px,py = ax*c,by*d
                    first_return += (rp*rw*wa*wb*wc*wd*x*y*ax*by*
                        k(x-ax,y-by)*k(ax-px,by-py)*drive(cx+px,cy+py))
    arg = x*y/pi
    return_tail = (rp/4)*(rp*rw)**2*arg**4/factorial(4)**2/(1-arg**2/900)
    deficit = rp*(rp*rw)*((.25**2/(.25**2+h*h))**3-1/16)
    radius = 4.5
    cap = 1/(pi*(1-radius**2*(x*x+y*y))**2)
    field_cap = rp*cap*(cx+radius*x)*(cy+radius*y)*exp(2*radius*sqrt(cap*x*y))
    taylor_tail = field_cap/radius**(degree+1)/(1-1/radius)
    disk_mass = .12**2/(.12**2+h*h)*acos(.12)/pi
    entropy = -.1*log(.1)-.9*log(.9)
    switch_ratio = exp(entropy+.1*log(3))/(4*disk_mass)
    print("ordered sector paper, seed, first return, higher-return bound, centre deficit",
          value,direct,first_return,return_tail,deficit)
    print("sector Taylor tail before roundoff, disk mass, switch suppression base",
          taylor_tail,disk_mass,switch_ratio)
    assert first_return>1.e-7 and abs(value-direct-first_return)<return_tail+2.e-15
    assert taylor_tail<2.e-17 and deficit>.599 and switch_ratio<.93


def wall_excursion():
    """Joint-kernel germ with an unrestricted wall hit at the native paper corner."""
    h,rp,rw = map(mp.mpf,('.04','.92','.82'))
    corner = tuple(map(mp.mpf,('-.61','.96')))
    wall = [tuple(map(mp.mpf,ends)) for ends in (('-3.4','3.4'),('0','3.7'))]
    box = [tuple((edge-x)/h for edge in ends) for x,ends in zip(corner,wall)]
    def edge_primitive(t,c,n):
        f = mp.atan(t/mp.sqrt(c))/mp.sqrt(c)
        for j in range(2,n+1):
            f = (t/(c+t*t)**(j-1)+(2*j-3)*f)/(2*(j-1)*c)
        return f
    moment = mp.mpf(0)
    for m in range(2,5):
        flux = mp.mpf(0)
        for axis,ends in enumerate(box):
            l,r = box[1-axis]
            for d,sign in zip(ends,(-1,1)):
                c = 1+d*d
                flux += sign*d*(edge_primitive(r,c,m-1)-edge_primitive(l,c,m-1))
        moment = (flux-(4-2*m)*moment)/(2*(m-1))
    diagonal = moment/mp.pi**2
    polar = mp.mpf(0)
    for a in map(abs,box[0]):
        for b in map(abs,box[1]):
            turn = mp.atan(b/a)
            def inside(extent,angle_factor):
                return (1-(angle_factor**2/(angle_factor**2+extent**2))**3)/6
            polar += mp.quad(lambda t:inside(a,mp.cos(t)),[0,turn])
            polar += mp.quad(lambda t:inside(b,mp.sin(t)),[turn,mp.pi/2])
    seed = rp*edge_unit(*corner,h,wall)
    mixed = rp*rw*diagonal*seed
    floor_five = rp*(rp*rw)**2*((mp.mpf('.16')**2/(mp.mpf('.16')**2+h*h))**5-mp.mpf('.25'))
    print("unrestricted wall return diagonal in gap units, sector mixed derivative, five-leg deficit",
          *[mp.nstr(v,16) for v in (diagonal,mixed,floor_five)])
    assert abs(diagonal-polar/mp.pi**2)<mp.mpf('1e-45') and floor_five>.25

    @lru_cache(None)
    def line(axis,normal,power,m):
        l,r = box[axis]
        c = 1+normal**2
        j = power//2
        total = 0
        for t in range(j+1):
            n = m-t
            if power%2==0:
                s = edge_primitive(r,c,n)-edge_primitive(l,c,n)
            else:
                s = (mp.log((c+r*r)/(c+l*l))/2 if n==1 else
                     ((c+r*r)**(1-n)-(c+l*l)**(1-n))/(2*(1-n)))
            total += comb(j,t)*(-c)**(j-t)*s
        return total

    @lru_cache(None)
    def area(a,b,m):
        if (a+b)%2==0:
            flux = sum(sign*d**(a+1)*line(1,d,b,m-1)
                       for d,sign in zip(box[0],(-1,1)))
            flux += sum(sign*d**(b+1)*line(0,d,a,m-1)
                        for d,sign in zip(box[1],(-1,1)))
            factor = a+b+4-2*m
            return (flux-(factor*area(a,b,m-1) if factor else 0))/(2*(m-1))
        axis,odd,power = (0,a,b) if a%2 else (1,b,a)
        j = odd//2
        total = 0
        for t in range(j+1):
            n = m-t-1
            for u in range(j-t+1):
                coeff = comb(j,t)*(-1)**(j-t)*comb(j-t,u)/(-2*n)
                for d,sign in zip(box[axis],(-1,1)):
                    total += coeff*sign*line(1-axis,d,power+2*u,n)
        return total

    # Joint germ of the ordinary two-crossing density. A Taylor term of each
    # single kernel is a monomial in the wall coordinates divided by D**m.
    started = perf_counter()
    degree = 10
    terms = {}
    for i in range(degree+1):
        for j in range(degree+1-i):
            row = []
            for x2 in range(i//2+1):
                for y2 in range(j//2+1):
                    a,b = i-2*x2,j-2*y2
                    n = a+b+x2+y2
                    coef = ((-1)**n*(n+1)*factorial(n)*(-2)**(a+b) //
                            (factorial(a)*factorial(b)*factorial(x2)*factorial(y2)))
                    row.append((a,b,n+2,coef))
            terms[i,j] = row
    @lru_cache(None)
    def joint(i,j,l,n):
        return sum(c*f*area(a+d,b+e,m+g) for a,b,m,c in terms[i,j]
                   for d,e,g,f in terms[l,n])/mp.pi**2

    p = {}
    x,y = mp.mpf('.02'),mp.mpf('.025')
    for total in range(degree+1):
        for i in range(total+1):
            j = total-i
            coeff = rp*sum(c*area(a,b,m) for a,b,m,c in terms[i,j])/mp.pi
            for k in range(i):
                for l in range(j):
                    for a in range(i-k):
                        for b in range(j-l):
                            coeff += (rp*rw*joint(k,l,a,b)*p[i-1-k-a,j-1-l-b]/
                                      ((i-k)*(j-l)))
            p[i,j] = coeff
    built = perf_counter()
    value = sum(c*x**i*y**j for (i,j),c in p.items())
    evaluated = perf_counter()
    direct = rp*edge_unit(corner[0]+h*x,corner[1]+h*y,h,wall)
    peak = 1/(3*mp.pi)
    cutoff_mass = peak/(1+mp.mpf('23.9')**2)**3
    least = peak/(1+(x*x+y*y)/4)**3-cutoff_mass
    def excess(k,b):
        return b*(mp.besseli(0,2*mp.sqrt(rp*rw*k*x*y))-1)
    lo,hi = direct+excess(least,seed),direct+excess(peak,direct)
    circle = 20
    clearance = 1-circle**2*(x*x+y*y)
    cap = rp/clearance*mp.exp(2*circle*mp.sqrt(x*y/(mp.pi*clearance**3)))
    tail = cap/circle**(degree+1)/(1-mp.mpf(1)/circle)
    print("paper-ordered field with unrestricted wall, direct value, independent interval, Taylor bound",
          *[mp.nstr(v,17) for v in (value,direct,lo,hi,tail)])
    print("local arithmetic paper/joint/area entries, build and point seconds",
          len(p),joint.cache_info().currsize,area.cache_info().currsize,
          round(built-started,6),round(evaluated-built,6))
    assert lo<value-tail and value+tail<hi and tail<mp.mpf('3e-14')

    # Grow only the paper. Every previous position is now integrated over
    # the entire paper, even when the two Cartesian directions reverse.
    lx,ly = mp.mpf('.04'),mp.mpf('.05')
    grades = []
    @lru_cache(None)
    def aperture(i,j):
        return lx**(i+1)*ly**(j+1)/((i+1)*(j+1))
    @lru_cache(None)
    def weighted(n,i,j):
        return sum(c*aperture(i+a,j+b) for (a,b),c in grades[n].items())
    wall_value = mp.mpf(1)
    for n in range(degree+1):
        row = {(i,n-i):rp*sum(c*area(a,b,m) for a,b,m,c in terms[i,n-i])/mp.pi
               for i in range(n+1)}
        for i in range(n-1):
            for j in range(n-1-i):
                for a in range(n-1-i-j):
                    for b in range(n-1-i-j-a):
                        prev = n-2-i-j-a-b
                        row[i,j] = row.get((i,j),0) + rp*rw*joint(i,j,a,b)*weighted(prev,a,b)
        grades.append(row)
        for a in range(0,n-1,2):
            for b in range(0,n-1-a,2):
                m = (a+b)//2
                kernel = (-1)**m*(m+1)*comb(m,a//2)/mp.pi
                wall_value += rw*kernel*weighted(n-2-a-b,a,b)
    point = sum(c*x**i*y**j for row in grades for (i,j),c in row.items())
    clip = 4*sum(weighted(n,0,0) for n in range(degree+1))

    # Independent finite-wall kernel from a Feynman parameter and polar area
    # about the interpolated endpoints. Wall dimensions stay fixed.
    def gauss01(n):
        points,weights = mp.gauss_quadrature(n,'legendre')
        return [(float(s+1)/2,float(w)/2) for s,w in zip(points,weights)]
    fine = gauss01(8)
    bounds = [tuple(map(float,ends)) for ends in box]
    def optical_pair(u,v):
        ds = sum((a-b)**2 for a,b in zip(u,v))
        result = 0
        for t,wt in fine:
            a,b = (t*i+(1-t)*j for i,j in zip(u,v))
            c = 1+t*(1-t)*ds
            missing = 0
            for left in bounds[0]:
                for bottom in bounds[1]:
                    ex,ey = abs(a-left),abs(b-bottom)
                    split = atan(ey/ex)
                    for node,weight in fine:
                        missing += weight*(split/(c+(ex/cos(node*split))**2)**3+
                            (pi/2-split)/(c+(ey/sin(split+node*(pi/2-split)))**2)**3)
            result += wt*t*(1-t)*(2*pi/c**3-missing)
        return result/pi**2
    coarse = gauss01(4)
    sites = [(float(lx)*a,float(ly)*b) for a,_ in coarse for b,_ in coarse]
    weights = [float(lx*ly)*a*b for _,a in coarse for _,b in coarse]
    def original_seed(site):
        return rp*edge_unit(corner[0]+h*site[0],corner[1]+h*site[1],h,wall)
    matrix = mp.eye(len(sites))
    for i,u in enumerate(sites):
        for j in range(i+1):
            v = optical_pair(u,sites[j])*rp*rw
            matrix[i,j] -= v*weights[j]
            if i!=j:
                matrix[j,i] -= v*weights[i]
    field = mp.lu_solve(matrix,mp.matrix(list(map(original_seed,sites))))
    reference_point = original_seed((x,y))+rp*rw*sum(
        optical_pair((float(x),float(y)),u)*v*f for u,v,f in zip(sites,weights,field))
    reference_wall = 1+rw*sum(v*f/(mp.pi*(1+u[0]**2+u[1]**2)**2)
                              for u,v,f in zip(sites,weights,field))
    reference_clip = 4*sum(v*f for v,f in zip(weights,field))
    dev = max(map(abs,(point-reference_point,wall_value-reference_wall,clip-reference_clip)))
    print("fully bidirectional small paper: point, wall, image integral, independent discrepancy",
          *[mp.nstr(v,17) for v in (point,wall_value,clip,dev)])
    assert dev<mp.mpf('1e-12')

    with mp.workdps(150):
        # Centring the native paper gives the largest displacement in gap units.
        dist = mp.sqrt((mp.mpf(43)/2)**2+(mp.mpf(49)/2)**2)
        s = mp.mpf('.25')/dist
        v = 1-mp.mpf('.25')**2
        gamma = rp*rw/v**2*(1+s*s*43*49/(mp.pi*v))
        cap = rp/v/(1-gamma)
        w = mp.tanh(mp.pi/(4*s))
        needed = mp.ceil(mp.log(mp.mpf('1e-6')*(1-w)/cap)/mp.log(w))-1
        print("native paper-only strip halfwidth, gain bound, certified degree",
              *[mp.nstr(z,12) for z in (s,gamma,needed)])


def native_split_budget():
    aperture = 43*49
    radius2 = mp.mpf('1062.5')
    nearest = 44
    outer = mp.mpf('1.25')
    nu = outer*mp.sqrt(radius2/(1+nearest**2))
    drive_cap = mp.mpf('.92')/((1+nearest**2)*(1-nu)**4)
    exterior_cap = aperture/(3*mp.pi*(1+nearest**2)**3*(1-nu)**8)
    def taylor_degree(cap,tolerance):
        return int(mp.ceil(mp.log(cap/(tolerance*(1-1/outer)))/mp.log(outer))-1)
    source_degree = taylor_degree(drive_cap,mp.mpf('1e-8'))
    exterior_degree = taylor_degree(exterior_cap,mp.mpf('5e-9'))
    a = 1+2/radius2
    def cheb_tail(n):
        def geometric(t):
            d = mp.sqrt(t*t-1)
            r = 1/(t+d)
            return r**(n+1)/(d*(1-r))
        return (2/radius2)**3*mp.diff(geometric,a,2)
    n = 1
    while aperture*cheb_tail(n)/(3*mp.pi)>=mp.mpf('5e-9'):
        n+=1
    # Independent evaluation of the uniform polynomial bound at both ends
    # and in the middle. q_j is the differentiated Poisson-kernel coefficient.
    def coefficient(j):
        def term(t):
            d = mp.sqrt(t*t-1)
            return (1/(t+d))**j/d
        return (2/radius2)**3*mp.diff(term,a,2)*(1 if j else mp.mpf('.5'))
    coeff = list(map(coefficient,range(n+1)))
    tail = cheb_tail(n)
    for c in (1,2,1+radius2/2,1+radius2):
        x = 1-2*(c-1)/radius2
        p,q = 1,x
        val = coeff[0]+coeff[1]*q
        for h in coeff[2:]:
            p,q = q,2*x*q-p
            val += h*q
        assert abs(val-1/c**3) <= tail+mp.mpf('1e-39')
    # Independently integrate the degree-n polynomial in the auxiliary
    # Feynman parameter using orthogonality, including at the paper diameter.
    float_coeff = list(map(float,coeff))
    up,down,same = [],[],[]
    for j in range(n+1):
        k = 2*j
        a0,b0 = (k+1)/(2*k+1),k/(2*k+1)
        up.append(a0*(k+2)/(2*k+3))
        down.append(b0*(k-1)/(2*k-1) if k else 0)
        same.append(a0*(k+1)/(2*k+3)+(b0*k/(2*k-1) if k else 0))
    def optical_bulk(distance2):
        factor = float(distance2/(2*radius2))
        prev,row = [],[1.]
        result = 0.
        for j,c in enumerate(float_coeff):
            result += c*(row[0]-(row[1]/5 if j else 0))
            if j==n:
                break
            v = [0.]*(len(row)+1)
            mul = 1 if j==0 else 2
            for k,entry in enumerate(row):
                v[k] += mul*entry*(1-factor+factor*same[k])
                v[k+1] += mul*entry*factor*up[k]
                if k:
                    v[k-1] += mul*entry*factor*down[k]
            for k,entry in enumerate(prev):
                v[k] -= entry
            prev,row = row,v
        return result/(3*pi)
    def bulk_primitive(s):
        b = s/4
        a = 1+b
        return (1+mp.atanh(mp.sqrt(b/a))/mp.sqrt(a*b))/(2*a)
    for distance2 in (mp.mpf(1),4*radius2):
        actual = -mp.diff(bulk_primitive,distance2)/mp.pi
        computed = optical_bulk(distance2)
        print("bulk at squared displacement in gap units, polynomial, exact, observed difference",
              mp.nstr(distance2,8),computed,mp.nstr(actual,17),mp.nstr(abs(computed-actual),5))
        assert abs(computed-actual)<tail/(3*mp.pi)+mp.mpf('5e-15')
    rp,rw = mp.mpf('.92'),mp.mpf('.82')
    eps = mp.mpf('1e-8')
    q = rp*rw
    row = q*(1+eps)
    perturbation = (eps+q*eps*rp/(1-q))/(1-row)
    rounds = int(mp.ceil(mp.log((mp.mpf('1e-6')-perturbation)*(1-row)/(rp+eps))/mp.log(row))-1)
    error = perturbation+(rp+eps)*row**(rounds+1)/(1-row)
    print("native split: bulk/exterior/drive degrees, round trips, uniform absolute bound, dense entries",
          n,exterior_degree,source_degree,rounds,mp.nstr(error,10),(n+1)**4)
    assert (n,exterior_degree,source_degree,rounds)==(479,108,102,54) and error<mp.mpf('1e-6')


if __name__=='__main__':
    mp.mp.dps = 50
    native_budget()
    endpoint_words()
    corner_check()
    ordered_sector()
    wall_excursion()
    native_split_budget()
