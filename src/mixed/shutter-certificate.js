// Preserve separating covectors in world coordinates. For a moving
// row the extremal offset stays extremal. Receiver and source margin
// against its support are affine in time, so endpoint tests certify
// the entire interval, including arbitrary intervening positions in
// the receiver hull.
import { exact, addQ, subQ, mulQ, absQ, dotQ } from '../authored-scalar.js';
import { interval as I, add, mul, sqrt } from '../elementary-interval.js';
const zero = exact(0),
  one = exact(1);
const diff = (x, y) => x.map((q, j) => subQ(q, y[j]));
const dot = (x, y) => x.map((q, j) => mul(q, y[j])).reduce(add);
function pose(g, index) {
  const [offset, speed] = g.offsets[index];
  const shift = (v, k) => v.map((x, j) => addQ(x, mulQ(k, g.axis[j])));
  return { center: shift(g.center, offset), velocity: shift(g.motion, speed) };
}
function separator({ g, normal, index }, source) {
  const { center, velocity } = pose(g, index);
  const n = g.axes[0].map((_, j) =>
    dotQ(
      normal,
      g.axes.map((u) => u[j]),
    ),
  );
  const base = addQ(dotQ(n, center), dotQ(g.h, normal.map(absQ)));
  const radius2 = mulQ(mulQ(g.radius, g.radius), dotQ(normal, normal));
  const speed = dotQ(n, velocity);
  const sourceMargin = source.map((vertices) =>
    vertices.map((p) => dotQ(n, p)).reduce((a, b) => (subQ(a, b).n < 0n ? a : b)),
  );
  const direction = n.map(I),
    radius = sqrt(I(radius2)),
    origin = add(I(base), radius),
    rate = I(speed);
  const lamp = I(sourceMargin[0]),
    change = I(subQ(sourceMargin[1], sourceMargin[0]));
  function exactClear(p, t) {
    const time = exact(t);
    const value = p
      ? dotQ(n, p.map(exact))
      : addQ(sourceMargin[0], mulQ(time, subQ(sourceMargin[1], sourceMargin[0])));
    const gap = subQ(value, addQ(base, mulQ(speed, time)));
    return gap.n > 0n && subQ(mulQ(gap, gap), radius2).n > 0n;
  }
  return (points, t) => {
    const height = add(origin, mul(I(t), rate));
    const positive = (x, p) => x[0] > height[1] || (!(x[1] <= height[0]) && exactClear(p, t));
    return (
      positive(add(lamp, mul(I(t), change))) && points.every((p) => positive(dot(direction, p.map(I)), p))
    );
  };
}

// A single common blocker suffices. In its translating frame the
// complete endpoint hulls contain every intermediate connector.
// Test their extremal pairs against the same implicit rounded solid.
export function reuseSupport(state, certificate, corners, lineTest) {
  if (state === 'clear') {
    const source = [corners(zero), corners(one)];
    const planes = certificate.planes.map((p) => separator(p, source));
    return {
      terms: planes.length,
      covers: (points, l, h) => planes.every((test) => test(points, l) && (l === h || test(points, h))),
    };
  }
  if (state !== 'blocked') return;
  const { g, index } = certificate.blocker,
    { center, velocity } = pose(g, index);
  const hit = lineTest({
    ...g,
    center: [zero, zero, zero],
    motion: [zero, zero, zero],
    offsets: [[zero, zero]],
  });
  return {
    terms: 1,
    covers(points, l, h) {
      const times = (l === h ? [l] : [l, h]).map(exact);
      const relative = (p, t) =>
        diff(
          diff(p, center),
          velocity.map((x) => mulQ(t, x)),
        );
      const from = times.flatMap((t) => points.map((p) => relative(p.map(exact), t)));
      const to = times.flatMap((t) => corners(t).map((p) => relative(p, t)));
      return from.every((p) => to.every((q) => hit(p, diff(q, p), zero)));
    },
  };
}
