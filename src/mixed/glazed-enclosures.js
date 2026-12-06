// A finite emitter outside a closed glazed enclosure cannot supply the
// untransmitted path into its interior. The transmitted and folded paths
// have their own visibility operators. Use exact interval coverage of each
// supporting face. Any open strip, including one between two chart edges,
// invalidates the certificate.
function rectangles(shapes, packed) {
  return shapes.flatMap((s) => {
    if (!s.vertices || s.region || s.le?.some((v) => v !== 0)) return [];
    const vertices = packed ? s.vertices.map((v) => v.map(Math.fround)) : (s.enclosureVertices ?? s.vertices);
    const lo = vertices[0].map((_, k) => Math.min(...vertices.map((v) => v[k]))),
      hi = vertices[0].map((_, k) => Math.max(...vertices.map((v) => v[k])));
    const axis = lo.findIndex((x, k) => x === hi[k]);
    if (
      axis < 0 ||
      new Set(vertices.map((v) => v.join(','))).size !== 4 ||
      !vertices.every((p) => p.every((v, k) => v === lo[k] || v === hi[k]))
    )
      return [];
    return [{ lo, hi, axis, pane: s.m?.kind === 'thinGlass' }];
  });
}
function covers(face, lo, hi, axis) {
  const u = (axis + 1) % 3,
    v = (axis + 2) % 3;
  const cuts = [
    ...new Set([
      lo[u],
      hi[u],
      ...face.flatMap((r) => [r.lo[u], r.hi[u]]).filter((x) => lo[u] < x && x < hi[u]),
    ]),
  ].sort((a, b) => a - b);
  for (let i = 1; i < cuts.length; i++) {
    const band = face
      .filter((r) => r.lo[u] <= cuts[i - 1] && r.hi[u] >= cuts[i])
      .sort((a, b) => a.lo[v] - b.lo[v]);
    let end = lo[v];
    for (const r of band) {
      if (r.lo[v] > end) break;
      end = Math.max(end, r.hi[v]);
      if (end >= hi[v]) break;
    }
    if (end < hi[v]) return false;
  }
  return true;
}
function rectangularChambers(rects, mode) {
  const result = new Map();
  for (const r of rects)
    for (const s of rects) {
      const k = r.axis;
      if (s.axis !== k || r.lo[k] >= s.lo[k]) continue;
      // One complete cross section on a pair of opposite faces is sufficient
      // to propose a box. Coverage of all six rectangles proves it.
      const lo = r.lo,
        hi = r.hi.slice();
      hi[k] = s.lo[k];
      if (lo.some((x, j) => j !== k && (x < s.lo[j] || hi[j] > s.hi[j]))) continue;
      const key = [...lo, ...hi].join(',');
      if (result.has(key)) continue;
      let glazed = false,
        opening,
        eligible = true;
      for (let axis = 0; axis < 3 && eligible; axis++)
        for (const value of [lo[axis], hi[axis]]) {
          const side = rects.filter((q) => q.axis === axis && q.lo[axis] === value);
          if (!covers(side, lo, hi, axis)) {
            if (mode === 'opening' && !opening) {
              opening = { axis, value };
              continue;
            }
            eligible = false;
            break;
          }
          if (
            side.some((q) => q.pane) &&
            !covers(
              side.filter((q) => !q.pane),
              lo,
              hi,
              axis,
            )
          )
            glazed = true;
        }
      if (eligible && (mode === 'opening' ? opening : mode === 'closed' || glazed))
        result.set(key, opening ? { lo, hi, opening } : { lo, hi });
    }
  return [...result.values()];
}
export function closedBoxes(rects, requireGlazing = true) {
  return rectangularChambers(rects, requireGlazing ? 'glazed' : 'closed');
}
export function singleOpeningBoxes(rects) {
  return rectangularChambers(rects, 'opening');
}
export function glazedEnclosures(g) {
  if (!g.shapes.some((s) => s.m?.kind === 'thinGlass')) return [];
  const authored = closedBoxes(rectangles(g.shapes, false));
  if (!authored.length) return [];
  const packed = new Set(closedBoxes(rectangles(g.shapes, true)).map((b) => [...b.lo, ...b.hi].join(',')));
  return authored.filter((b) => packed.has([...b.lo, ...b.hi].map(Math.fround).join(',')));
}
// Packed projection intersects the stored plane and its inward side normals.
// Admit only rectangles for which those operands describe the same closed box
// face as the four vertices used in the coverage proof.
const packedBoxes = new WeakMap();
export function packedGlazedEnclosures(shapes) {
  if (packedBoxes.has(shapes)) return packedBoxes.get(shapes);
  const sheets = [];
  for (const s of shapes) {
    if (s.r || ![0, 2, 4].includes(s.kind) || !s.sides || !s.n) continue;
    const axis = s.n.findIndex((x) => Math.abs(x) === 1);
    if (axis < 0 || s.n.some((x, k) => k !== axis && x !== 0) || s.v.some((p) => p[axis] !== s.c[axis]))
      continue;
    if (
      !s.sides.every((n, i) => {
        const j = n.findIndex((x) => Math.abs(x) === 1);
        return (
          j >= 0 &&
          j !== axis &&
          n.every((x, k) => j === k || x === 0) &&
          s.v[i][j] === s.v[(i + 1) % 4][j] &&
          n[j] * (s.c[j] - s.v[i][j]) > 0
        );
      })
    )
      continue;
    sheets.push({ vertices: s.v, m: { kind: s.kind === 4 ? 'thinGlass' : 'surface' } });
  }
  const boxes = sheets.some((s) => s.m.kind === 'thinGlass') ? closedBoxes(rectangles(sheets, false)) : [];
  packedBoxes.set(shapes, boxes);
  return boxes;
}
export function exteriorDomains(boxes, lamp) {
  return boxes.flatMap((b) => {
    const lo = b.lo,
      hi = b.hi;
    let low = 0,
      high = 0,
      exterior = false;
    for (let k = 0; k < 3; k++) {
      const a = Math.min(...lamp.vertices.map((p) => p[k])),
        z = Math.max(...lamp.vertices.map((p) => p[k]));
      if (Math.fround(a) > Math.fround(hi[k]) || Math.fround(z) < Math.fround(lo[k])) exterior = true;
      if (Math.fround(a) > Math.fround(lo[k])) low |= 1 << k;
      if (Math.fround(z) < Math.fround(hi[k])) high |= 1 << k;
    }
    return exterior ? [{ lo, hi, low, high }] : [];
  });
}
// The physical leg from a strictly enclosed mirror to an exterior
// emitter must cross the bare-path shell, independently of the first leg.
export function enclosedReflector(domains, mirror) {
  return domains.some(({ lo, hi }) =>
    mirror.vertices.every((p) =>
      p.every((x, k) => Math.fround(x) > Math.fround(lo[k]) && Math.fround(x) < Math.fround(hi[k])),
    ),
  );
}
export function enclosedPoint(box, p, n, s) {
  for (let k = 0; k < 3; k++) {
    // Surface hits are chart positions. Recover the exact fixed coordinate
    // when the final multiply-add placed a hit just off its own plane.
    const x =
      s?.vertices && Math.abs(s.n[k]) === 1 && s.vertices.every((v) => v[k] === s.vertices[0][k])
        ? s.vertices[0][k]
        : p[k];
    if (x < box.lo[k] || x > box.hi[k]) return false;
    const axial = n && n[(k + 1) % 3] === 0 && n[(k + 2) % 3] === 0;
    if (x === box.lo[k] && !(box.low & (1 << k)) && !(axial && n[k] === 1)) return false;
    if (x === box.hi[k] && !(box.high & (1 << k)) && !(axial && n[k] === -1)) return false;
  }
  return true;
}
export function enclosureShader(paths) {
  const tests = paths.flatMap((path) =>
    (path.enclosures ?? []).map((b) => {
      const vec = (v) => 'vec3f(' + v.map(Math.fround).join(',') + ')';
      return (
        'if(lamp==' +
        path.owner +
        ' && enclosedPoint(p,n,owner,' +
        vec(b.lo) +
        ',' +
        vec(b.hi) +
        ',' +
        b.low +
        'u,' +
        b.high +
        'u)){return 0.;}'
      );
    }),
  );
  const folded = paths
    .filter((path) => path.sealedReflection)
    .map((path) => '(lamp==' + path.owner + ' && mirror==' + path.mirror.index + ')');
  const lastLeg = folded.length ? 'if(' + folded.join(' || ') + '){return 0.;}' : '';
  if (!tests.length) return { fn: '', test: '' };
  return {
    test: lastLeg + 'if(mirror<0 && gate<0){' + tests.join('\n') + '}',
    fn: `
    fn enclosedPoint(p:vec3f,n:vec3f,owner:i32,lo:vec3f,hi:vec3f,low:u32,high:u32)->bool{
      var q=p;
      if(owner>=0){
        let s=shapes[owner];
        if(s.center.w==0.){for(var k=0;k<3;k++){
          if(abs(s.normal[k])==1. && s.vertices[0][k]==s.vertices[1][k] &&
            s.vertices[0][k]==s.vertices[2][k] && s.vertices[0][k]==s.vertices[3][k]){q[k]=s.vertices[0][k];}
        }}
      }
      if(any(q<lo)||any(q>hi)){return false;}
      for(var k=0;k<3;k++){
        let bit=1u<<u32(k);let axial=n[(k+1)%3]==0. && n[(k+2)%3]==0.;
        if(q[k]==lo[k] && (low&bit)==0u && !(axial && n[k]==1.)){return false;}
        if(q[k]==hi[k] && (high&bit)==0u && !(axial && n[k]==-1.)){return false;}
      }
      return true;
    }`,
  };
}
