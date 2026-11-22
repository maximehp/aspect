"""Certify the horizontal centroid of the original shadowed lamp on the wall.

Run from the repository root with NumPy, SciPy, mpmath, SymPy and python-flint.
The radius of each Arb interval encloses the full integrand on a subarc.
"""

import runpy
from pathlib import Path

from flint import arb, ctx


def centroid_bounds(subintervals=512):
    lamp = runpy.run_path(str(Path(__file__).with_name("cavity-lamp-periods.py")))
    source = lamp["native_aperture"]()
    edges = lamp["CONIC"]["edges"]
    mass = arb(0)
    horizontal_moment = arb(0)
    arc_count = 0
    # Include the decimal fixtures and their binary64 scene coordinates.
    lamp_x = arb("-5.5")
    lamp_y = arb("3.95", "1e-13")
    height = arb("5.6", "1e-13")
    width = arb(2) / subintervals
    for triangle, bands in lamp["branches"](source):
        for x, y, w, _, orientation in edges(triangle, 2, bands):
            arc_count += 1
            dx = x.derivative() * w - x * w.derivative()
            dy = y.derivative() * w - y * w.derivative()
            for j in range(subintervals):
                left = -1 + j * width
                t = left.union(left + width)
                denominator = w(t)
                if not denominator > 0:
                    raise ArithmeticError("Unresolved homogeneous edge denominator")
                a = x(t) / denominator - lamp_x
                b = y(t) / denominator - lamp_y
                radius = (height**2 + a**2 + b**2).sqrt()
                tx = dx(t) / denominator**2
                ty = dy(t) / denominator**2
                mass += orientation * width * (a * ty - b * tx) / (
                    height * radius * (radius + height)
                )
                horizontal_moment -= orientation * width * ty / radius
    if not mass > 0:
        raise ArithmeticError("Unresolved total source mass")
    return lamp_x + horizontal_moment / mass, arc_count


if __name__ == "__main__":
    with ctx.workprec(256):
        centroid, arc_count = centroid_bounds()
        print("Oriented source arcs", arc_count)
        print("Horizontal centroid interval (m)", centroid.lower(), centroid.upper())
        assert centroid < arb("-1.08")
