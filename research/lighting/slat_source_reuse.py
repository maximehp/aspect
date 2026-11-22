"""Rotate the physical rounded slat while both matte faces and a spatially independent reflector stay fixed."""

from dataclasses import dataclass, replace
from fractions import Fraction as Fr

import numpy as np

from .clipped_lamp_moments import LampMoments
from .convex_lamp_moments import ConvexLamp
from .convex_shadow_port import Source
from .native_wall_outline import aperture, compact_edges, integer_point
from .ordinary_paper_angular_wall import Bulb
from .planar_native_umbra import arrangement
from .rectangle_lamp_program import rectangle
from .shadowed_matte_port import certify_slab
from .studio_lamp_certificate import rectangles, scene


@dataclass(frozen=True)
class Static:
    polygons: dict
    data: dict
    owner: int
    label: str

    @classmethod
    def freeze(cls, data):
        geom = arrangement["native_aperture"](planar_only=True)
        assert not geom["row"]["curvedCells"]
        solids = [
            (i, d["id"]) for i, d in enumerate(data["lampDomains"]) if "solid" in d
        ]
        if len(solids) != 1:
            raise ValueError(
                "Expected one moving rounded solid and fixed planar blockers"
            )
        return cls(geom["row"], data, *solids[0])

    def validate(self, data, native):
        first = self.data
        if (
            data["lamp"] != first["lamp"]
            or data["sheets"] != first["sheets"]
            or [d["id"] for d in data["lampDomains"]]
            != [d["id"] for d in first["lampDomains"]]
        ):
            raise ValueError(
                "These frozen planar domains need the original sheets and lamp"
            )
        c = native.region.pair.coatings[1]
        certify_slab(data, c.geom.W, c.bulb.wall_z, native.cert.h)
        for box in (native.cert.patch_box, native.black):
            if box and any(
                k != "north-wall" and v != "clear"
                for k, v in rectangles(data, box).items()
            ):
                raise ValueError(
                    "The ordinary paired patches or reserved reflector acquired another source visibility cut"
                )

    def source(self, data, native):
        self.validate(data, native)
        geom = {
            "row": self.polygons,
            "solids": [d.get("solid") for d in data["lampDomains"]],
        }
        tri = aperture(geom, target=(self.owner, integer_point(data["lamp"])))
        bulb = Bulb.compile(data, geom, tri[0])
        old = LampMoments.compile(compact_edges(prepared=tri), data)
        return Source(ConvexLamp.freeze(old), bulb, data)


def rebind(port, source, areas=None):
    f = port.old.rotation.frozen
    r = f.region
    alpha = f.alpha
    U, W = r.U, r.pair.coatings[1].geom.W
    if areas is None:
        areas = (
            source.chart.moments(rectangle(W))[0],
            source.moments(rectangle(U))[0],
            source.moments(port.old.mount.shadow)[0],
        )
    full, local, removed = map(float, areas)
    _, _, macro, black = f.source_areas
    drives = f.actions.copy()
    drives[0, 0] = f.rw * float(f.b) * (full - local - 2 * macro - black)
    drives[2, 0] = drives[2, 2] = f.rw * r.C * local
    pair = replace(
        r.pair, coatings=tuple(replace(c, bulb=source.bulb) for c in r.pair.coatings)
    )
    region = replace(r, pair=pair, clipped_lamp=source)

    def bind(native):
        return replace(
            native,
            region=region,
            actions=drives,
            baseline=(native.response / alpha) @ drives,
            source_areas=(full, local, macro, black),
        )

    rot = replace(port.old.rotation, base=bind(port.old.rotation.base), frozen=bind(f))
    mount = replace(port.old.mount, native=rot.frozen, omega=removed)
    active = drives.copy()
    active[2, [0, 2]] = f.rw * r.C * (local - removed)
    pubs = port.old.drives.copy()
    pubs[:, :3] = (port.old.response / alpha) @ active
    return replace(
        port, old=replace(port.old, rotation=rot, mount=mount, drives=pubs)
    ), (full, local, removed)


def verify():
    import resource

    import mpmath as mp
    from flint import ctx

    from .curved_shadow_sources import fixture_geometry
    from .independent_polynomial_reflector import Frozen
    from .native_angular_strength import timed
    from .radial_hidden_paper import box, mids
    from .rotational_paper_mixing import Rotation

    with mp.workdps(60), ctx.workprec(305):
        S, _, r, N = fixture_geometry()
        slot = box(("1.62", "1.87"), (".12", ".32"))
        rot = Rotation.compile(r, S, black=slot)
        old = Frozen.publish(rot, rot.frozen.install(N), 0.73)
        poly = tuple(
            tuple(l + (u - l) * Fr(x) for (l, u), x in zip(slot, p))
            for p in ((".09", ".12"), (".94", ".28"), (".36", ".92"))
        )
        modes = {(0, 0): Fr(1), (7, 3): Fr(3, 4)}
        port = old.attach(poly, modes)
        static, planar = timed(Static.freeze, S.data)
        clip = box(("1.665", "1.795"), (".156", ".246"))
        prepared = port.project(clip)
        q = mids(r.R)
        refpoint = tuple(sum(row) / len(N) for row in zip(*N))
        c = r.pair.coatings[1]
        w = tuple(x - c.d * v / 2 for x, v in zip(c.o, c.v))
        oc = mids(r.U)
        for angle in (23, 24, 25, -46):
            moved, load = timed(scene, angle_degrees=angle)
            source, geometry = timed(static.source, moved, rot.frozen)
            (bound, areas), update = timed(rebind, port, source)
            assert (
                bound.old.rotation.frozen.paper is old.rotation.frozen.paper
                and bound.old.response is old.response
                and bound.V is port.V
                and bound.old.mount.face is old.mount.face
                and bound.old.rotation.encoded is rot.encoded
            )

            # Independent full planar+rounded preparation and fresh native, matte and late-reflector solves.
            def fresh(angle=angle):
                SS, _, rr, nn = fixture_geometry(angle)
                a = Rotation.compile(rr, SS, black=slot)
                return Frozen.publish(a, a.frozen.install(nn), 0.73).attach(poly, modes)

            exact, baseline = timed(fresh)
            assert np.allclose(
                bound.old.drives, exact.old.drives, rtol=4e-14, atol=0
            ), (bound.old.drives, exact.old.drives)
            assert np.isclose(
                bound.old.mount.omega, exact.old.mount.omega, rtol=1e-14, atol=0
            )
            for rates, e, extra, gain in (
                ((30.0, 9.0, 0.0), 0.0, 11.0, 0.75),
                ((0.0, 0.0, 30.0), 0.01, 0.0, 0.45),
            ):
                state = bound.settle(rates, e, extra, gain)
                orig = exact.settle(rates, e, extra, gain)
                readings = lambda s: (
                    s.point(q),
                    s.point(refpoint),
                    s.wall(w, q),
                    s.wall(oc, q),
                    s.projected_new(prepared),
                    s.new_mass,
                )
                assert np.allclose(
                    readings(state), readings(orig), rtol=2e-13, atol=0
                ), (readings(state), readings(orig))
                if rates[0]:
                    print(
                        "slat, native/port/lost lamp sr; hidden paper, first matte, macro wall, port wall and new crop",
                        angle,
                        areas,
                        readings(state)[:5],
                        flush=True,
                    )
            print(
                "scene read, new contour, source actions and matrix products, fresh full scene ms",
                load,
                geometry,
                update,
                baseline,
                flush=True,
            )
        print(
            "one-time static planar geometry ms, RSS",
            planar,
            resource.getrusage(0).ru_maxrss,
        )


if __name__ == "__main__":
    verify()
