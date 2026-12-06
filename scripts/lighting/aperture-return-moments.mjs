// Diagonal second derivatives suffice for the mean of a smooth function on
// a product of symmetric intervals. Successive 1-D midpoint identities give
// |mean(f)-f(0)| <= sum sup|d_ii f| / 6 for variables in [-1,1].
export function returnMomentBound({
  lamp,
  gate,
  floor,
  receiverSideNormal,
  normal,
  gateCenter,
  half,
  axis,
  travel,
  receiverBox,
  footprint,
  air,
  area,
  unit,
  near,
}) {
  const N = 4,
    eps = Number.EPSILON;
  const enclosed = (a, b) => {
    const e = 32 * eps * Math.max(Math.abs(a), Math.abs(b)) + 1e-300;
    return [a - e, b + e];
  };
  const plus = (x, y) => enclosed(x[0] + y[0], x[1] + y[1]);
  const times = (x, y) => {
    const v = [x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1]];
    return enclosed(Math.min(...v), Math.max(...v));
  };
  const multiply = (x, k) => times(x, [k, k]);
  const mag = (x) => Math.max(Math.abs(x[0]), Math.abs(x[1]));
  const sq = (x) => enclosed(x[0] * x[1] <= 0 ? 0 : Math.min(x[0] ** 2, x[1] ** 2), mag(x) ** 2);
  const make = (v) => ({
    v,
    d: Array.from({ length: N }, () => [0, 0]),
    dd: Array.from({ length: N }, () => [0, 0]),
  });
  const C = (x) => make([x, x]);
  const U = (i) => {
    const z = make([-1, 1]);
    z.d[i] = [1, 1];
    return z;
  };
  function add(a, b) {
    const z = make(plus(a.v, b.v));
    for (let j = 0; j < N; j++) {
      z.d[j] = plus(a.d[j], b.d[j]);
      z.dd[j] = plus(a.dd[j], b.dd[j]);
    }
    return z;
  }
  function mul(a, b) {
    const z = make(a === b ? sq(a.v) : times(a.v, b.v));
    for (let j = 0; j < N; j++) {
      z.d[j] = plus(times(a.d[j], b.v), times(a.v, b.d[j]));
      z.dd[j] = plus(plus(times(a.dd[j], b.v), times(a.v, b.dd[j])), multiply(times(a.d[j], b.d[j]), 2));
    }
    return z;
  }
  function chain(a, v, d, dd) {
    const z = make(v);
    for (let i = 0; i < N; i++) {
      z.d[i] = times(d, a.d[i]);
      z.dd[i] = plus(times(dd, sq(a.d[i])), times(d, a.dd[i]));
    }
    return z;
  }
  function reciprocal(a) {
    if (a.v[0] * a.v[1] <= 0) throw RangeError('zero denominator');
    const u = enclosed(1 / a.v[1], 1 / a.v[0]),
      s = sq(u);
    return chain(a, u, multiply(s, -1), multiply(times(s, u), 2));
  }
  function root(a) {
    if (a.v[0] <= 0) throw RangeError('singular distance');
    const v = enclosed(Math.sqrt(a.v[0]), Math.sqrt(a.v[1])),
      d = enclosed(0.5 / v[1], 0.5 / v[0]);
    return chain(a, v, d, enclosed(-0.25 / v[0] ** 3, -0.25 / v[1] ** 3));
  }
  function exp(a) {
    const u = enclosed(Math.exp(a.v[0]), Math.exp(a.v[1]));
    return chain(a, u, u, u);
  }
  const div = (a, b) => mul(a, reciprocal(b)),
    neg = (a) => mul(C(-1), a),
    sub = (a, b) => add(a, neg(b));
  const dot = (a, n) => a.reduce((s, x, k) => add(s, mul(x, C(n[k]))), C(0));
  const norm = (v) => root(v.reduce((s, x) => add(s, mul(x, x)), C(0)));
  const sqr = (a) => mul(a, a);
  function transmission(c, ior) {
    let T = C(1);
    if (ior !== 1) {
      const ct = root(sub(C(1), div(sub(C(1), sqr(c)), C(ior * ior))));
      const reflection = (a, b) => sqr(div(sub(a, b), add(a, b)));
      const R = mul(C(0.5), add(reflection(c, mul(C(ior), ct)), reflection(mul(C(ior), c), ct)));
      T = div(sub(C(1), R), add(C(1), R));
    }
    return T;
  }
  try {
    const vars = [U(0), U(1), U(2), U(3)];
    const q = lamp.center.map((x, k) =>
      add(
        add(C(x), mul(make(travel), C(axis[k]))),
        add(
          mul(C(0.5 * (lamp.vertices[1][k] - lamp.vertices[0][k])), vars[0]),
          mul(C(0.5 * (lamp.vertices[3][k] - lamp.vertices[0][k])), vars[1]),
        ),
      ),
    );
    if (near) {
      // Dimension 2 is a directional derivative from the weighted mean
      // floor point and chord length to any member of the forward half disk.
      // Their first moments cancel even though they are correlated.
      const p = near.box.map((range, k) => {
        const z = make(range);
        z.d[2] = normal[k] === 0 ? [-2 * near.radius, 2 * near.radius] : [0, 0];
        return z;
      });
      const l = make([0, near.length]);
      l.d[2] = [-near.length, near.length];
      const d = q.map((v, k) => sub(v, p[k])),
        D = norm(d),
        face = dot(d, gate.n);
      const c = div(face.v[1] < 0 ? neg(face) : face, D);
      if (c.v[0] <= 0) return;
      const length = add(
        l,
        mul(
          D,
          div(
            dot(
              p.map((v, k) => sub(C(gate.center[k]), v)),
              gate.n,
            ),
            face,
          ),
        ),
      );
      const gain = div(
        [transmission(c, gate.m.ior), neg(dot(d, lamp.n)), dot(d, normal)].reduce(mul, C(area)),
        sqr(sqr(D)),
      );
      return unit.map((v, k) => {
        const z = mul(mul(C(v), gain), exp(mul(C(-air[k]), length)));
        const lampBias = plus(z.dd[0], z.dd[1]);
        return {
          center: (lampBias[0] + lampBias[1]) / 12,
          radius:
            ((lampBias[1] - lampBias[0]) / 12 + mag(z.dd[2]) / 2) * (1 + 1e-12) + 1e-12 * mag(z.v) + 1e-18,
        };
      });
    }
    const x = gateCenter.map((c, k) =>
      add(C(c), add(mul(C(half[0] * gate.u[k]), vars[2]), mul(C(half[1] * gate.v[k]), vars[3]))),
    );
    const d = x.map((v, k) => sub(v, q[k])),
      h = div(
        dot(
          x.map((v, k) => sub(C(floor.center[k]), v)),
          normal,
        ),
        dot(d, normal),
      );
    const p = x.map((v, k) => (Math.abs(normal[k]) === 1 ? C(floor.center[k]) : add(v, mul(d[k], h))));
    if (footprint)
      p.forEach((a, k) => {
        a.v = [Math.max(a.v[0], footprint[k][0]), Math.min(a.v[1], footprint[k][1])];
      });
    const u = p.map((v, k) => sub(make(receiverBox[k]), v)),
      a = norm(d),
      b = norm(u);
    let incidence = dot(d, gate.n);
    if (incidence.v[1] < 0) incidence = neg(incidence);
    if (incidence.v[0] <= 0) return;
    const T = transmission(div(incidence, a), gate.m.ior);
    const factors = [dot(d, lamp.n), dot(u, normal), neg(dot(u, receiverSideNormal))];
    // One Lambertian horizon may cross the footprint. The signed kernel
    // then has just one positive-part clamp. It is 1-Lipschitz and its
    // negative range bounds the difference of the two means.
    const horizons = factors.filter((a) => a.v[0] < 0).length;
    if (horizons > 1) return;
    const gain = div([T, incidence, ...factors].reduce(mul, C(area)), sqr(sqr(mul(a, b))));
    const length = add(mul(a, h), b);
    const midpoint = [],
      deviation = [],
      variation = [];
    unit.forEach((albedo, k) => {
      const value = mul(mul(C(albedo), gain), exp(mul(C(-air[k]), length)));
      variation.push(value.d.reduce((s, z) => s + mag(z), 0) * (1 + 1e-12) + 1e-12 * mag(value.v) + 1e-18);
      // Independent uniform coordinates. Replacing one coordinate by an
      // independent copy costs at most Lip_i² Var(U_i) in Efron–Stein.
      deviation.push(
        (Math.hypot(...value.d.map(mag)) / Math.sqrt(3)) * (1 + 1e-12) + 1e-12 * mag(value.v) + 1e-18,
      );
      midpoint.push(
        (value.dd.reduce((s, z) => s + mag(z), 0) / 6 + (horizons ? Math.max(0, -value.v[0]) : 0)) *
          (1 + 1e-12) +
          1e-12 * Math.max(...value.v.map(Math.abs)) +
          1e-18,
      );
    });
    return { midpoint, variation, deviation, horizons };
  } catch (e) {
    if (e instanceof RangeError) return;
    throw e;
  }
}
