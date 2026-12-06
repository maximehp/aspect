// Lower incident edge polynomials and vertex azimuthal primitives to storage.
// The program contains the incident fields at zero and reference albedo.
import {contactBandWidth} from '../../planar-studio/contact-incident.mjs';
import { coordinateKey } from './coordinate-key.mjs';
export function incidentBank(law) {
  const rows = [];
  const put = (...v) => {
    const index = rows.length;
    rows.push([...v, 0, 0, 0, 0].slice(0, 4));
    return index;
  };
  put(law.owner, law.lines.length, law.vertices.length, 0);
  put(...law.base);
  const lines = put(),
    vertices = put();
  const list = (xs) => {
    const start = rows.length;
    for (const x of xs) put(x);
    return start;
  };
  const paired = (values) => {
    const start = rows.length;
    for (const v of values) {
      put(...v.slice(0, 3));
      put(...(v.length === 3 ? v : v.slice(3, 6)));
    }
    return start;
  };
  const cut = (e) => {
    const width = contactBandWidth(e);
    const lo = e.cut - width,
      hi = e.cut + width;
    const index = put(e.lateral, e.exterior, 0, e.vertical);
    put(...coordinateKey(e.cut));
    put(...coordinateKey(lo));
    put(...coordinateKey(hi));
    put(...coordinateKey(e.level));
    return index;
  };
  const pointers = law.lines.map(({ e, coefficients, wall }) => {
    const bound = cut(e),
      r = paired(coefficients),
      w = paired(wall);
    const lo = Math.min(e.start, e.end),
      hi = Math.max(e.start, e.end);
    const start = put(bound, r, w, e.axis);
    put(e.start, 2 / (e.end - e.start), e.up);
    put(...coordinateKey(lo));
    put(...coordinateKey(hi));
    return start;
  });
  rows[lines][0] = list(pointers);
  const corners = law.vertices.map((v) => {
    const cuts = v.edges.map((e) => cut(e)),
      walls = paired(v.walls),
      sectors = paired(v.sectors.flat());
    const start = rows.length;
    put(...cuts, walls, sectors);
    put(v.edges[0].up);
    return start;
  });
  rows[vertices][0] = list(corners);
  return Float32Array.from(rows.flat());
}
export function compactIncident(law, owner, base, reference = 0, black = 1) {
  const select = (v) => [...v.slice(3 * black, 3 * black + 3), ...v.slice(3 * reference, 3 * reference + 3)];
  return {
    owner,
    base,
    lines: law.lines.map(({ e, coefficients, wall }) => ({
      e,
      coefficients: coefficients.map(select),
      wall: wall.map(select),
    })),
    vertices: law.vertices.map(({ q, edges, walls, sectors }) => ({
      q,
      edges,
      walls: walls.map(select),
      sectors: sectors.map((a) => a.map(select)),
    })),
  };
}
