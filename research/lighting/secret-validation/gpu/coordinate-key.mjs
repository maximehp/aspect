// Four exact binary16-sized integer digits in monotone binary64 order.
// These digits travel as f32 without rounding away either neighbor of a cut.
const bytes = new DataView(new ArrayBuffer(8));
export function coordinateKey(x) {
  if (!Number.isFinite(x)) throw Error('Non-finite surface coordinate');
  bytes.setFloat64(0, x === 0 ? 0 : x);
  let high = bytes.getUint32(0),
    low = bytes.getUint32(4);
  if (high >>> 31) {
    high = ~high;
    low = ~low;
  } else high ^= 0x80000000;
  return [high >>> 16, high & 65535, low >>> 16, low & 65535];
}
export const siteRecord = (id, p, n) => [
  ...p,
  id,
  ...n,
  0,
  ...p.flatMap(coordinateKey),
  ...p.map((v) => v - Math.fround(v)),
  0,
];

// Compile the half-open set of representable coordinates accepted by the
// anchor's two strict longitudinal comparisons, including rounded subtraction.
export function cardinalInterval(origin, axis, length) {
  const k = axis.findIndex((v) => Math.abs(v) === 1);
  if (k < 0 || axis.some((v, i) => i !== k && v !== 0)) return null;
  const positive = axis[k] > 0;
  const first = (test) => firstMaterialKey((p) => test((p - origin[k]) * axis[k]));
  return {
    k,
    lo: first((t) => (positive ? t > 0 : t < length)),
    hi: first((t) => (positive ? t >= length : t <= 0)),
  };
}

function firstMaterialKey(test) {
  const mask = (1n << 64n) - 1n,
    sign = 1n << 63n;
  let low = 0x000fffffffffffffn,
    high = 0xfff0000000000000n;
  while (low < high) {
    const mid = (low + high) >> 1n;
    bytes.setBigUint64(0, mid & sign ? mid ^ sign : mid ^ mask);
    if (test(bytes.getFloat64(0))) high = mid;
    else low = mid + 1n;
  }
  return [48n, 32n, 16n, 0n].map((shift) => Number((low >> shift) & 65535n));
}

// Admission interval of Secret's rectangular material reader, with its original
// 1e-12 tolerance. Only validated exterior chart endpoints can use the clamp.
export function chartExtent(center, dual) {
  const active = [0, 1, 2].filter((k) => dual[k] !== 0);
  if (active.length !== 1) return null;
  const k = active[0],
    q = dual[k],
    f = (p) => (p - center[k]) * q,
    limit = 1 + 1e-12;
  return [
    firstMaterialKey((p) => (q > 0 ? f(p) >= -limit : f(p) <= limit)),
    firstMaterialKey((p) => (q > 0 ? f(p) > limit : f(p) < -limit)),
  ];
}

// Lower the modal reader's original oriented-edge comparisons for a
// rectangular dark footprint. Search the ordering of binary64 coordinates to
// retain the actual floating subtraction, multiplication and boundary tie.
export function darkRectangleKeys(face,poly) {
  if(poly.length!==4)return null;
  const steps=poly.map((a,j)=>poly[(j+1)%4].map((x,k)=>x-a[k]));
  if(steps.some(e=>e.filter(x=>x!==0).length!==1))return null;
  const cross=steps[0][0]*steps[1][1]-steps[0][1]*steps[1][0];
  if(!(Math.abs(cross)>2e-13))return null;
  const winding=Math.sign(cross),axes=[],cuts=[];
  for(const [j,[du,dv]] of steps.entries()){
    const k=du===0?0:1,slope=k===0?-dv:du,dual=k===0?face.dualU:face.dualV;
    const axis=dual.findIndex(x=>x!==0);
    if(axis<0||dual.some((x,h)=>h!==axis&&x!==0))return null;
    const rising=winding*slope*dual[axis]>0;
    const accepts=x=>winding*slope*((x-face.center[axis])*dual[axis]-poly[j][k])>=-1e-13;
    const s=2*k+Number(!rising);
    if(cuts[s])return null;
    axes[k]=axis;cuts[s]=firstMaterialKey(rising?accepts:x=>!accepts(x));
  }
  return cuts.length===4 && cuts.every(Boolean)?[axes,...cuts]:null;
}
