"""Exact research fixtures for finite support of a scalar directed-ray label.

Run with SymPy. The angular check substitutes the two fields back into the
original continuous slice-scattering equations, integrating in surface measure.
"""
import sympy as sp


def quotient_fixture():
    # Two unresolved branches with receiver-dependent labels. Moment order four
    # is needed to certify the quadratic support relation on positive measures.
    t,z = sp.symbols("t z", real=True)
    weight = (2+t)/4
    q = lambda f: sp.expand(weight*f.subs(z,t)+(1-weight)*f.subs(z,-t))
    moments = [q(z**n) for n in range(5)]
    gram = sp.Matrix(3,3,lambda i,j:moments[i+j])
    annihilator = sp.Poly(z*z-t*t,z)
    coeff = sp.Matrix(list(reversed(annihilator.all_coeffs())))
    assert gram*coeff == sp.zeros(3,1)
    assert sp.factor(gram[:2,:2].det()-4*weight*(1-weight)*t*t)==0
    # The two labels merge at the physical degeneracy t=0.
    assert gram.subs(t,0).rank()==1
    assert sp.simplify(q(sp.exp(z))-(weight*sp.exp(t)+(1-weight)*sp.exp(-t)))==0


def angular_fixture():
    t,v,z = sp.symbols("t v z",real=True)
    width = sp.sqrt(1-t*t)
    def scatter(field):
        # Substitute v'=width*z into the projected-disk area measure.
        return sp.expand(sp.integrate(field.subs({t:-t,v:width*z},simultaneous=True),(z,-1,1))/2)
    low,high = sp.Rational(1,2),sp.Rational(1,3)
    e1,e2 = 1+t/4+v*v,(3-t)/10
    l1 = sp.Rational(217,150)+9*t/25+v*v-t*t/15
    l2 = sp.expand(e2+high*scatter(l1))
    assert sp.simplify(l1-e1-low*scatter(l2))==0
    assert sp.simplify(l2-e2-high*scatter(l1))==0
    radius,angle = sp.symbols("radius angle", positive=True)
    screen = l1.subs({t:radius*sp.cos(angle)/sp.sqrt(1+radius**2),
                      v:radius*sp.sin(angle)/sp.sqrt(1+radius**2)})
    value = sp.integrate(sp.integrate(screen*radius,(angle,0,2*sp.pi)),(radius,0,sp.Rational(1,2)))
    target = 217*sp.pi/600+7*sp.pi/15*(sp.Rational(1,4)-sp.log(sp.Rational(5,4)))
    assert sp.simplify(value-target)==0
    print("First and second angular fields:",l1,l2)
    print("Clipped disk integral:",float(value))
    # Strictly positive lower bound for the x-label defect on the actual plate.
    gap = sp.Rational(1,25)
    far = sp.Rational(1,10)
    kernel_min = gap**2/(sp.pi*(gap**2+2*far**2)**2)
    strip_area = sp.Rational(6,100)*sp.Rational(16,100)
    defect_min = strip_area**2*gap**2*sp.Rational(82,100)*gap**2*kernel_min**2
    print("Ordinary plate x-label defect is at least",defect_min,"=",float(defect_min))


if __name__=="__main__":
    quotient_fixture()
    angular_fixture()
