// Merge only full, coincident edges of convex planar quads in the device
// geometry. Exactly collinear outer edges give a single four-sided blocker.
import { cross, dot, sub } from '../../src/mixed/geometry.js';

const equal = (a, b) => a.every((v, k) => v === b[k]);
const zero = (v) => v.every((x) => x === 0);
function join(a, b) {
  const normal = cross(sub(a[1], a[0]), sub(a[3], a[0]));
  if (zero(normal) || [...a, ...b].some((p) => dot(normal, sub(p, a[0])) !== 0)) return;
  for (let i = 0; i < 4; i++)
    for (let j = 0; j < 4; j++) {
      const va = (k) => a[(i + k) % 4],
        vb = (k) => b[(j + k) % 4];
      if (!equal(va(0), vb(1)) || !equal(va(1), vb(0))) continue;
      const dx = sub(va(0), va(3)),
        ex = sub(vb(2), va(0));
      const dy = sub(vb(3), va(1)),
        ey = sub(va(1), va(2));
      if (!zero(cross(dx, ex)) || !zero(cross(dy, ey)) || dot(dx, ex) <= 0 || dot(dy, ey) <= 0) continue;
      // Both faces are planar, with interior on opposite sides of the shared
      // edge. The two line continuations certify the exterior quadrilateral.
      return [va(2), va(3), vb(2), vb(3)];
    }
}
export function coplanarCovers(g) {
  const groups = g.shapes
    .filter((s) => s.vertices?.length === 4 && !s.le?.some((x) => x > 0))
    .map((s) => ({ ids: [s.index], v: s.vertices.map((p) => p.map(Math.fround)) }));
  for (let i = 0; i < groups.length; i++) {
    let merged = false;
    for (let j = i + 1; j < groups.length; j++) {
      const a = groups[i],
        b = groups[j],
        v = join(a.v, b.v) ?? join(a.v, b.v.slice().reverse());
      if (!v) continue;
      groups[i] = { ids: [...a.ids, ...b.ids], v };
      groups.splice(j, 1);
      merged = true;
      break;
    }
    if (merged) i = -1;
  }
  return groups.filter((g) => g.ids.length > 1);
}
export function coverShader(g) {
  const groups = coplanarCovers(g);
  if (!groups.length) return { function: '', test: '' };
  const vec = (v) => 'vec3f(' + v.join(',') + ')';
  const calls = groups.map((group) => {
    const ids = group.ids.join(',');
    return '// members ' + ids + '\n    if (sheetCovers(l,p,' + group.v.map(vec).join(',') + ')){return 0.;}';
  });
  return {
    function: `fn sheetCovers(l:Light,p:vec3f,a:vec3f,b:vec3f,c:vec3f,d:vec3f)->bool{
    let n=cross(b-a,d-a);let h=dot(n,a-p);let tol=2e-6*length(n);
    if(abs(h)<=tol){return false;}
    let depth=line(l,n*sign(h),a);
    if(depth.z-abs(depth.x)-abs(depth.y)<=tol){return false;}
    let vertices=array<vec3f,4>(a,b,c,d);
    for(var i=0;i<4;i++){
      let v=vertices[i];let axis=cross(v-p,vertices[(i+1)%4]-v)*sign(h);
      let side=line(l,axis,p);
      if(side.z-abs(side.x)-abs(side.y)<=2e-6*length(axis)){return false;}
    }
    return true;
  }\n`,
    test: 'if(mirror<0' + (g.panes?.length ? ' && gate<0' : '') + '){\n    ' + calls.join('\n    ') + '\n  }',
  };
}
