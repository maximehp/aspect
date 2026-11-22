"""Verify spherical equivalent sources against the bare native optical column."""
import mpmath as mp

mp.mp.dps = 45
h = mp.mpf('.04')
radius = mp.log(2)
a, c = h*mp.sinh(radius), h*mp.cosh(radius)


def column(distance):
    return h*h/(mp.pi*(h*h+distance**2)**2)


def shell(distance):
    # Integrate azimuth in the original physical frame. The independent closed
    # calculation in TRANSPORT.md rotates the polar axis to the receiver.
    def section(t):
        b = c+a*t
        s = a*mp.sqrt(1-t*t)
        A = b*b+s*s+distance**2
        B = 2*s*distance
        return h*h*A/(2*mp.pi*((A-B)*(A+B))**mp.mpf('1.5'))
    return mp.quad(section,[-1,0,1])


for distance in (mp.mpf(0),mp.mpf('.041'),mp.sqrt(mp.mpf('2.79')**2+mp.mpf('1.09')**2)):
    value = shell(distance)
    print('distance, shell, relative error',*[mp.nstr(x,13) for x in
          (distance,value,abs(value/column(distance)-1))])
    assert abs(value/column(distance)-1)<mp.mpf('1e-39')

bplus = c+a
for offset in map(mp.mpf,('.001','.00001')):
    b = bplus-offset
    ring = mp.sqrt(a*a-(b-c)**2)
    print('endpoint height offset, normalized response on wave number 25',
          mp.nstr(offset,5),mp.nstr(mp.besselj(0,25*ring),13))
