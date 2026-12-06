import { assertPublished, settledRadiance } from './settled-field.js';
import { planeDirectRange, planeTraceRange } from './parallel-feedback.js';
import { interval, add } from './elementary-interval.js';
import { exact } from './authored-scalar.js';
import { solidLampSpan } from './solid-lamp-span.js';
// For each half-code find the first binary64 radiance that rounds upward.
// Reinhard and the inverse sRGB power admit integer comparisons at each cut.
const bits = new DataView(new ArrayBuffer(8));
function next(x, step) {
  bits.setFloat64(0, x);
  bits.setBigUint64(0, bits.getBigUint64(0) + step);
  return bits.getFloat64(0);
}
const transitions = Array.from({ length: 255 }, (_, k) => {
  const a = BigInt(2 * k + 1),
    b = 510n,
    u = Number(a) / 510;
  const linear = a * 100n * 10n ** 7n <= b * 1292n * 31308n;
  const n = (1000n * a + 55n * b) ** 12n,
    d = (1055n * b) ** 12n;
  function above(x) {
    const q = exact(x),
      w = q.d + q.n;
    return linear ? 1292n * q.n * b >= 100n * w * a : q.n ** 5n * d >= w ** 5n * n;
  }
  const s = linear ? u / 12.92 : ((u + 0.055) / 1.055) ** 2.4;
  let x = s / (1 - s);
  while (!above(x)) x = next(x, 1n);
  while (above(next(x, -1n))) x = next(x, -1n);
  return x;
});
export function encode(value) {
  if (!Number.isFinite(value) || value < 0) throw RangeError('Invalid radiance during display');
  let lo = 0,
    hi = transitions.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (value >= transitions[mid]) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}
function writePlaneRun(field, frame, data, width, height, id, y, first, end) {
  function locate(x) {
    const quick = frame.planeBox?.(x,y,id);
    if(quick)return quick;
    const hit = frame.surfaceAt(x, y, id, true);
    return { ...hit, box: hit.p.map(interval) };
  }
  let knownVisibility;
  function paint(l, r, left, right) {
    const trace = field.sides[id][left.side];
    const box = left.box.map(([lo, hi], k) => [Math.min(lo, right.box[k][0]), Math.max(hi, right.box[k][1])]);
    const direct = planeDirectRange(trace, box, field.pose.lightPosition,knownVisibility);
    const code = ([lo, hi]) => {
      if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi < Math.max(0, lo)) return -1;
      const c = encode(Math.max(0, lo));
      return c === encode(hi) ? c : -1;
    };
    let color = direct?.map((v, k) => code(add(v, trace.planeDirect.indirect[k])));
    if (
      color?.includes(-1) &&
      (l === r ||
        trace.planeDirect.indirect.some(
          ([lo, hi], k) => color[k] < 0 && hi - lo > direct[k][1] - direct[k][0],
        ))
    ) {
      color = planeTraceRange(trace, box, direct)?.map(code);
    }
    if(l===r && direct && trace.panelGroups && (!color||color.includes(-1)))
      color=planeTraceRange(trace,box,direct,false)?.map(code);
    if (!color || color.includes(-1)) {
      if (l < r) {
        const mid = (l + r) >>> 1;
        paint(l, mid, left, mid === l ? left : locate(mid));
        paint(mid + 1, r, mid + 1 === r ? right : locate(mid + 1), right);
        return;
      }
      const hit=left.p?left:frame.surfaceAt(l,y,id,true);
      color = settledRadiance(field, id, hit.p, hit.n, hit.side, hit.extension, encode);
    }
    for (let k = 4 * ((height - 1 - y) * width + l), stop = k + 4 * (r - l + 1); k < stop; k += 4) {
      data[k] = color[0];
      data[k + 1] = color[1];
      data[k + 2] = color[2];
    }
  }
  const start=locate(first),masks=field.sides[id][start.side].planeDirect.masks;
  const spans=masks&&frame.shadowIntervals?.(id,masks,y,first,end);
  function run(l,r,visibility){
    if(l>=r)return;
    knownVisibility=visibility;
    const left=l===first?start:locate(l);
    paint(l,r-1,left,r===l+1?left:locate(r-1));
  }
  if(!spans)run(first,end);
  else{
    let x=first;
    for(const [l,r] of spans){
      run(x,l,'clear');
      run(Math.max(x,l),r,'blocked');
      x=Math.max(x,r);
    }
    run(x,end,'clear');
  }
}

function writeSolidRun(field, frame, data, width, height, id, y, l, r, bounds) {
  const rgb = bounds(l, r, y)?.map(([lo, hi]) => {
    if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi < Math.max(0, lo)) return -1;
    const code = encode(Math.max(0,lo));
    return code === encode(hi) ? code : -1;
  });
  let color = rgb;
  if (!color || color.includes(-1)) {
    if (l < r) {
      const mid = (l+r) >>> 1;
      writeSolidRun(field,frame,data,width,height,id,y,l,mid,bounds);
      writeSolidRun(field,frame,data,width,height,id,y,mid+1,r,bounds);
      return;
    }
    const hit = frame.surfaceAt(l,y,id,true);
    color = settledRadiance(field,id,hit.p,hit.n,hit.side,hit.extension,encode);
  }
  for (let k=4*((height-1-y)*width+l), stop=k+4*(r-l+1); k<stop; k+=4) {
    data[k]=color[0]; data[k+1]=color[1]; data[k+2]=color[2];
  }
}
export function rasterize(field, frame, width, height) {
  assertPublished(field);
  const data = new Uint8ClampedArray(width * height * 4);
  for (let a = 3; a < data.length; a += 4) data[a] = 255;
  let covered = 0;
  const { runs, surfaceAt } = frame;
  const solids = frame.eye ? field.sides.map((_,i) => solidLampSpan(field,i,frame)) : [];
  for (let j = 0; j < runs.length; j += 4) {
    const end = runs[j + 1],
      y = runs[j + 2],
      id = runs[j + 3];
    if (id < 0) continue;
    const traces = field.sides[id],
      constant = traces[0].constant;
    const uniform = constant && traces.every((t) => t.constant?.every((x, k) => x === constant[k]));
    if (traces.every((t) => t.planeDirect)) {
      writePlaneRun(field, frame, data, width, height, id, y, runs[j], end);
      covered += end - runs[j];
      continue;
    }
    if (solids[id]) {
      writeSolidRun(field,frame,data,width,height,id,y,runs[j],end-1,solids[id]);
      covered += end-runs[j];
      continue;
    }
    const uniformColor = uniform ? constant.map(encode) : null;
    for (let x = runs[j]; x < end; x++) {
      let color = uniformColor;
      if (!uniform) {
        const { p, n, side, extension } = surfaceAt(x, y, id, true);
        color = settledRadiance(field, id, p, n, side, extension, encode);
      }
      covered++;
      const offset = 4 * ((height - 1 - y) * width + x);
      for (let k = 0; k < 3; k++) data[offset + k] = color[k];
    }
  }
  return { data, covered, settled: covered };
}
