// Compare two successive physical interactions over whole material domains.
// The normal classes record where a terminal may face the flight direction.
// Only certified upper bounds from this comparison enter the continuous field.
import { interval as I, add, mul, div } from '../elementary-interval.js';
import { divQ, exact, mulQ } from '../authored-scalar.js';

const one = I(1);
const sub = (a, b) => add(a, [-b[1], -b[0]]);
const upperProduct = (a, b) => (a && b ? mul(I(a), I(b))[1] : 0);
const upperSum = (a, b) => (a && b ? add(I(a), I(b))[1] : a || b);
function normalKey(side) {
  const n = side.geom.normal,
    first = n.find((q) => q.n);
  const scale = mulQ(first, exact(first.n > 0n ? side.side : -side.side));
  return n
    .map((q) => {
      const a = divQ(q, scale);
      return a.n + '/' + a.d;
    })
    .join(',');
}
function hemisphere(n, m) {
  const cosine = n.reduce((s, x, j) => add(s, mul(x, m[j])), I(0));
  return Math.min(1, Math.max(0, mul(I(0.5), sub(one, cosine))[1]));
}
export function prepareOrientedRoom(sides, mirror) {
  const groups = new Map();
  const index = sides.map((s) => {
    const key = normalKey(s);
    if (!groups.has(key)) groups.set(key, { i: groups.size, n: s.unit });
    return groups.get(key).i;
  });
  const normal = [...groups.values()];
  const image = mirror
    ? normal.map(({ n }) => {
        const cosine = n.reduce((v, x, j) => add(v, mul(x, mirror.unit[j])), I(0));
        return n.map((v, j) => sub(v, mul(I(2), mul(cosine, mirror.unit[j]))));
      })
    : [];
  // Real flights ending on parallel faces share one receptive hemisphere.
  // At most the finite mirror measure can lose that original orientation.
  const reach = sides.map((s, i) => {
    const scale = s.law?.top ?? 1;
    return {
      caps: normal.map((g) =>
        g.i === index[i] ? 0 : Math.min(1, upperProduct(scale, hemisphere(s.unit, g.n))),
      ),
      image: image.map((n) => Math.min(1, upperProduct(scale, hemisphere(s.unit, n)))),
      mirror: mirror ? Math.min(1, upperProduct(scale, s.last(s.geom.box).mirror)) : 0,
    };
  });
  const volume = { caps: normal.map(() => 0.5), image: image.map(() => 0.5), mirror: mirror ? 0.5 : 0 };
  const drive = (rho, q, M) =>
    Math.min(1, upperProduct(rho, upperSum(q, upperProduct(sub(one, I(q))[1], M))));
  function refine(rows, omega, wVolume, volumeAngle, c, initial, silver) {
    if (!initial) return { common: 0, air: 0, matte: 0, sides: rows.map(() => 0) };
    function afterTwo(M) {
      const top = normal.map(() => 0);
      for (const [i, row] of rows.entries())
        top[index[i]] = Math.max(top[index[i]], drive(row.color[c], row.p[c], M));
      const air = drive(omega, volumeAngle, M);
      const levels = [...top, air].map((v, i) => ({ v, i })).sort((a, b) => b.v - a.v);
      function at(rho, direct, flight, room) {
        if (!rho) return 0;
        const leftover = Math.max(0, sub(one, I(direct))[1]);
        let ceiling = direct,
          real = 0,
          virtual = 0;
        for (let l = 0; l < levels.length; l++) {
          const { v, i } = levels[l];
          if (!v) break;
          real = upperSum(real, i < top.length ? room.caps[i] : flight);
          if (i < top.length && room.mirror) virtual = upperSum(virtual, room.image[i]);
          const used = Math.min(
            leftover,
            upperSum(real, upperProduct(silver, Math.min(room.mirror, virtual))),
          );
          if (used === leftover) {
            ceiling = upperSum(ceiling, upperProduct(v, used));
            break;
          }
          const drop = Math.max(0, sub(I(v), I(levels[l + 1]?.v ?? 0))[1]);
          ceiling = upperSum(ceiling, upperProduct(drop, used));
        }
        return Math.min(rho, upperProduct(rho, ceiling));
      }
      return [
        ...rows.map(({ s, color, p }, i) => at(color[c], p[c], s.flight[c], reach[i])),
        at(omega, volumeAngle, wVolume, volume),
      ];
    }
    const A = afterTwo(0),
      B = afterTwo(initial);
    let common = 0;
    for (let i = 0; i < A.length; i++) {
      const den = add(sub(I(initial), I(Math.min(initial, B[i]))), I(A[i]));
      common = Math.max(common, den[0] > 0 ? div(mul(I(initial), I(A[i])), den)[1] : initial);
    }
    common = Math.min(initial, common);
    const at = afterTwo(common);
    const local = rows.map((row, i) => Math.min(common, at[i], drive(row.color[c], row.p[c], common)));
    return {
      common,
      sides: local,
      matte: Math.max(...local),
      air: Math.min(common, at.at(-1), drive(omega, volumeAngle, common)),
    };
  }
  return { classes: normal.length, refine };
}
