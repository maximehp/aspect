"""Bound the native red exterior order. Run with uv run --with python-flint."""

from math import factorial

from flint import arb, ctx

ctx.prec = 96
q = arb(7544) / 10000
gap = arb(4) / 100
width = arb(172) / 100
height = arb(196) / 100
clearance = arb(78) / 100
pi = arb.pi()

# Bound each energy on [left, right] by integrating the polynomial weight
# exactly and taking the decreasing positive Bessel factors at the left end.
step = arb(1) / 256
cut = 16
log_bound = (2 / step).log() + (-arb(1)).exp()
derivative_integral = step**4 * (log_bound**2 + log_bound / 2 + arb(1) / 8)
response_integral = step**2 / 2 * (q / (1 - q)) ** 2
for i in range(1, cut * 256):
    left = i * step
    right = left + step
    multiplier = left * left.bessel_k(1)
    derivative_integral += (right**4 - left**4) * (multiplier * left.bessel_k(0)) ** 2
    response_integral += (
        (right**2 - left**2) / 2 * (q * multiplier**2 / (1 - q * multiplier**2)) ** 2
    )

# M(r) <= 2 exp(-r/2), K0(r) <= exp(-r) sqrt(pi/(2r)).
# Bound the two tails by integrating r^2 exp(-3r) and r exp(-2r).
end = arb(cut)
derivative_integral += (
    8 * pi * (-3 * end).exp() * (end**2 / 3 + 2 * end / 9 + arb(2) / 27)
)
response_integral += (4 * q / (1 - q)) ** 2 * (-2 * end).exp() * (end / 2 + arb(1) / 4)
energy = (derivative_integral / (4 * pi) * response_integral / (2 * pi)).sqrt()
wall = (
    q
    * width
    * height
    / ((1 - q) * 3 * pi * gap**2)
    * (gap**2 / (gap**2 + clearance**2)) ** 3
)
for name, length, target in [("strip", width, 19), ("whole plane", width + height, 27)]:
    trace = q * length / gap * energy + wall
    field_scale = (
        2 * arb(1326) / 1000 * q / ((1 - q) ** arb("1.5") * gap * (3 * pi).sqrt())
    )
    error = (
        field_scale
        * trace ** (target + 1)
        / factorial(target + 1)
        / (1 - trace / (target + 2))
    )
    print(
        f"{name}, trace upper bound {trace}, degree {target}, uniform paper order error below {error}"
    )

# Native displacement window. The singular core has the known Bessel spectrum.
# Only a smooth, far-field difference needs derivative estimates at the FFT seam.
p = 14
tx, ty = arb(12), arb(8)
widths = [arb(451) / 100, arb(292) / 100]
shoulder = min(arb(98) / 100 * T / 2 - a for T, a in zip((tx, ty), widths))
clear = min(widths)
constant = gap**2 / pi * (arb(16) / 7) ** 2
from math import comb

window_derivative = (
    constant
    / clear**4
    * sum(
        comb(p, j) * (2 * p / shoulder) ** j * factorial(p - j) * (4 / clear) ** (p - j)
        for j in range(p + 1)
    )
)
# zeta(p+3) < 2 is sufficient for the nonzero-image bound.
image_derivative = constant * factorial(p) * 4**p * 16 * (2 / min(tx, ty)) ** (p + 4)
derivative_scale = tx * ty * (window_derivative + image_derivative)
source_bound = (
    (arb(82) / 100) * 30 / (arb(56) / 10) ** 2 * (arb(68) / 10 * arb(37) / 10).sqrt()
)
for dimensionless_cut in (13, 17, 27, 35):
    z = arb(dimensionless_cut)
    cutoff = z / gap
    bessel_bound = z * (-z).exp() * (pi / (2 * (z - 1))).sqrt()
    optical_op = bessel_bound + derivative_scale / cutoff**p
    # The exact <=1 convolution survives restriction; the truncated torus
    # window also has modal norm <= the integral of the positive windowed K <=1.
    paper_l2 = (arb(92) / 100) * source_bound * (1 + q) * optical_op / (1 - q) ** 2
    budget = paper_l2 * (width * height).sqrt()
    print(
        "cut",
        dimensionless_cut,
        "discarded optical operator norm below",
        optical_op,
        "whole-paper integral error from discarded modes below",
        budget,
    )
