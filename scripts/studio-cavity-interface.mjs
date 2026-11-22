import { sceneHash } from './studio-response-file.mjs';
import { buildRoom } from '../src/room.js';
import { sceneGeometry } from '../src/cpu-geometry.js';
import { compileSurfaceLight } from '../research/lighting/compile-surface-light.js';
import { at, visibleAperture } from '../src/angular-aperture.js';
import { dot, sub } from '../src/cpu-geometry.js';
import { intersection } from '../research/lighting/aperture-partition.js';
import { addScaled } from '../research/lighting/radial-moment.js';
import { lampRadialTest } from '../research/lighting/source-moments.js';
const edits = JSON.parse(process.argv[2] ?? '{"slats":1}'),
  room = buildRoom(edits);
compileSurfaceLight(
  sceneGeometry(room),
  (field, r) => {
    if (process.argv.includes('--lamp-tests')) {
      const lamp = room.lightPosition,
        lit = field.pose.shapes.map((s, i) =>
          s.axes ? [] : visibleAperture(field.obstacles, lamp, i, -1, s, undefined, 'outer'),
        );
      const cases = [];
      for (const { source: e, target: t } of r.ports) {
        if ((e.side ? -1 : 1) * dot(e.n, sub(lamp, e.face.center)) <= 0) continue;
        const parallel = !!t.ratioHeight;
        const pole = parallel ? t.anchor : e.anchor,
          scale = parallel ? 0 : e.scale;
        const law = parallel ? { n: e.n, origin: addScaled(e.face.center, e.n, -1) } : e.law;
        for (const p of lit[e.owner]) {
          const poly = intersection(p, e.poly).map(([u, v]) => at(e.face, u, v));
          if (poly.length < 3) continue;
          cases.push({
            source: e.face.id,
            target: t.face.id,
            parallel,
            pole,
            scale,
            law,
            poly,
            n: e.n,
            lower: lampRadialTest(poly, e.n, lamp, pole, scale, law),
          });
        }
      }
      // When the two projected quadratics coincide the lower law is exact,
      // also for varying affine numerators on an actual clipped support.
      const witness = cases.find((c) => !c.parallel && c.lower > 1e-4);
      if (witness)
        cases.push({
          ...witness,
          equality: true,
          pole: lamp,
          scale: 0,
          lower: lampRadialTest(witness.poly, witness.n, lamp, lamp, 0, witness.law),
        });
      console.log(JSON.stringify({ edits, lamp, cases }));
      return;
    }
    console.log(
      JSON.stringify({
        sceneHash: sceneHash(room),
        edits,
        geometry: {
          paper: room.rectangles.find((r) => r.id === 'print-paper'),
          wall: room.rectangles.find((r) => r.id === 'north-wall'),
          lamp: room.lightPosition,
          intensity: room.lampRGB,
        },
        interface: r.study,
        exterior: r.ports.flatMap(({ source: e, target }, i) =>
          i !== r.study.pair &&
          i !== (r.study.pair ^ 1) &&
          (e.node === r.study.wallNode || e.node === r.study.paperNode)
            ? [
                {
                  i,
                  face: e.face.id,
                  target: target.face.id,
                  poly: e.poly,
                  law: e.law,
                  anchor: e.anchor,
                  factor: e.factor ?? 1,
                  scale: e.scale,
                  ratioHeight: e.ratioHeight ?? 0,
                },
              ]
            : [],
        ),
        inputs: r.inputs,
      }),
    );
  },
  { prepare: true },
);
