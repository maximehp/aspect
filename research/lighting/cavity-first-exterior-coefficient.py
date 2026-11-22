"""Ball enclosure of the first R21 exterior coefficient at the actual studio size.

All integrations are of known scalar bulk symbols and the exact rectangle
covariogram. There are no surface illumination samples, unknowns or inverses.
Run with uv run --with python-flint research/lighting/cavity-first-exterior-coefficient.py.
"""

from flint import arb, ctx

ctx.prec = 96
pi = arb.pi()
q = arb(7544) / 10000
w, length = arb(43), arb(49)
radius = 40
order = 30
rule = [arb.legendre_p_root(order, j, weight=True) for j in range(order)]


def quadrature(left, right):
    return [
        ((left + right + (right - left) * z) / 2, (right - left) * weight / 2)
        for z, weight in rule
    ]


def gauss_error(span, maximum):
    # Uniform polynomial error on the Bernstein ellipse of parameter 2,
    # times twice the interval length (positive, polynomial-exact quadrature).
    return 4 * span * maximum / 2 ** (2 * order - 1)


def two_leg_density(r):
    squared = r * r
    a = 1 + squared / 4
    z = (squared / (4 * a)).sqrt()
    j1 = z.atanh() / (a * z)
    j2 = (1 + j1) / (2 * a)
    j3 = (1 + 3 * j2) / (4 * a)
    return 2 * (j2 - j3) / (pi * squared)


# Panels in the positive Fourier radius. Their Bernstein ellipses have
# |Im s| <= 3/16 and |arg s| <= .20, also at the smallest positive node.
start = arb(1) / 2**22
points, frequency_weights = [], []
left = start
while left < radius:
    width = min(left / 2, arb(1) / 2)
    right = min(arb(radius), left + width)
    for s, weight in quadrature(left, right):
        m = s * s.bessel_k(1)
        points.append(s)
        frequency_weights.append(weight * s * q * m**2 / ((1 - q * m**2) * 2 * pi))
    left = right

secant_squared = 1 / arb(".20").cos() ** 2
frequency_majorant = (
    (radius + 1)
    * q
    * secant_squared
    / (1 - q * secant_squared)
    * (arb(radius) * 3 / 16).exp()
    / (2 * pi)
)
bulk_error = (
    gauss_error(radius, frequency_majorant)
    + q / (1 - q) * start**2 / (4 * pi)
    + 4 * q / (1 - q) * (radius + 1) * (-arb(radius)).exp() / (2 * pi)
)


def bulk(r):
    return sum((r * s).bessel_j(0) * a for s, a in zip(points, frequency_weights))


integral, mass = arb(0), arb(0)
for j in range(radius):
    for r, weight in quadrature(arb(j), arb(j + 1)):
        angular_loss = 4 * (w + length) * r - 2 * r * r  # r < both side lengths
        amplitude = q * weight * r * angular_loss * two_leg_density(r)
        mass += amplitude
        integral += amplitude * bulk(r)

# Height |Im r| <= 1/2 controls both the Feynman and Fourier factors.
size = arb(radius + 1)
k_bound = 1 / (3 * pi * (1 - arb(1) / 16) ** 3)
r_bound = 4 * q / ((1 - q) * 2 * pi * (1 - arb(1) / 2) ** 2)
outer_bound = q * size * (4 * (w + length) * size + 2 * size**2) * k_bound * r_bound
remainder = gauss_error(radius, outer_bound) + mass * bulk_error
# The radial bulk regular response decreases: every full-plane term is a
# convolution of nonnegative radial decreasing kernels. A two-leg escape
# requires at least one of the legs to exceed half the specified radius.
outside_paper = (
    q * w * length * (bulk(arb(radius)) + bulk_error) * 2 / (1 + (arb(radius) / 2) ** 2)
)
clearance = arb(78) / 4  # gap units
wall = q * w * length / (3 * pi * (1 - q) * (1 + clearance**2) ** 3)
lower = integral - remainder
upper = integral + remainder + outside_paper + wall
print("first normalized optical coefficient within", lower.lower(), upper.upper())
print(
    "interior integral",
    integral,
    "scalar error",
    remainder,
    "outer radial allowance",
    outside_paper,
    "wall allowance",
    wall,
)
