// A photon can make a first encounter with either enclosed dielectric
// only after crossing the actual glazed shell for the first time.
import { interval as I, add, mul, div, sqrt, pi } from '../elementary-interval.js';
import { exact, addQ, subQ } from '../authored-scalar.js';
import { bindFlightPower } from './window-first-flight.js';
import { finitePupilMeasure } from './finite-pupil-measure.js';
import { diffuseFirstAbsorption } from './closed-first-arrival.js';
import { exteriorFirstScatter } from './exterior-first-scatter.js';
import { ggxDirectionalMeasure } from './ggx-directional-measure.js';
const axes = [0, 1, 2],
  one = I(1),
  zero = I(0),
  neg = (q) => [-q[1], -q[0]],
  sub = (a, b) => add(a, neg(b));
const times = (a, b) => (a && b ? Math.max(0, mul(I(a), I(b))[1]) : 0);
const plus = (a, b) => (a && b ? Math.max(0, add(I(a), I(b))[1]) : a || b);
const clamp = (x) => Math.min(1, Math.max(0, x));
const far = (a, b) =>
  sqrt(
    a.reduce((s, q, i) => {
      const d = sub(q, b[i]),
        h = I(Math.max(-d[0], d[1]));
      return add(s, mul(h, h));
    }, zero),
  )[1];
function cap(g, p) {
  if (!g || !p) return 0;
  const n = mul(I(g), I(p)),
    den = add(sub(one, I(g)), n);
  return den[0] > 0 ? clamp(div(n, den)[1]) : 1;
}
export function firstRoomIngress(room, sheets, lamps, obstacles, shell, pane, alpha, exterior,firstFlightPlanes) {
  const gate = sheets[pane.id],
    axis = pane.axis,
    plane = gate.origin[axis],
    side = -pane.inward;
  const strictlyInside = (box) => box.every(([l, h], j) => l > I(shell[j][0])[1] && h < I(shell[j][1])[0]);
  const physical = [...room.rectangles, ...room.solids, ...room.roundedBoxes];
  if (physical.length !== obstacles.length) return;
  const ext = [],
    all = [];
  for (const [i, b] of obstacles.entries()) {
    const o = physical[i],
      m = o.material ?? { kind: 'diffuse', color: o.color };
    if (o.emission) continue;
    all.push(b);
    if (i === pane.id || strictlyInside(b)) continue;
    if (!['diffuse', 'glossy'].includes(m.kind)) return;
    const gloss = m.kind === 'glossy' ? ggxDirectionalMeasure(m.roughness) : undefined;
    if (m.kind === 'glossy' && !gloss) return;
    const color = m.kind === 'diffuse' ? m.color : m.reflectance;
    if (!color?.every((v) => v >= 0 && v <= 1 && Number.isFinite(v))) return;
    const normal = i < sheets.length ? sheets[i].unit : undefined;
    // Zero-area contact with the entrance plane cannot be a final exterior event.
    const reach = normal
      ? BigInt(side) * subQ(sheets[i].range[axis][side > 0 ? 1 : 0], gate.chart.center[axis]).n > 0n
      : mul(I(side), sub(b[axis], plane))[1] > 0;
    const rounded = exterior?.bodies.findIndex((body) => body.box === b) ?? -1;
    ext.push({
      box: b,
      normal,
      albedo: color,
      weight: gloss?.top ?? 1,
      facing: reach,
      rounded,
      sheet: normal && sheets[i],
      sheetArea: normal && sheets[i].area,
    });
  }
  const air = room.media[0],
    airBox = air.center.map((q, j) => [
      subQ(exact(q), exact(air.half[j])),
      addQ(exact(q), exact(air.half[j])),
    ]);
  const airOuter = airBox.some(([l, h], j) => subQ(l, shell[j][0]).n < 0n || subQ(h, shell[j][1]).n > 0n);
  const numericAir = airBox.map(([l, h]) => [I(l)[0], I(h)[1]]);
  all.push(numericAir);
  if (airOuter) {
    const near = airBox[axis][side > 0 ? 1 : 0];
    ext.push({
      box: numericAir,
      volume: true,
      albedo: alpha,
      weight: 1,
      facing: BigInt(side) * subQ(near, gate.chart.center[axis]).n > 0n,
    });
  }
  const hull = axes.map((j) => [Math.min(...all.map((b) => b[j][0])), Math.max(...all.map((b) => b[j][1]))]);
  const normal = axes.map((j) => I(j === axis ? side : 0)),
    measure = mul(pi, I(gate.area));
  const firstScatter = exteriorFirstScatter({ ext, exterior, gate, axis, side, shell, hull, normal });
  const widths = hull.map((q) => sub(I(q[1]), I(q[0])));
  function angleAt(material, lamp) {
    if (material.normal)
      return Math.max(
        finitePupilMeasure(lamp, material.box, material.normal),
        finitePupilMeasure(lamp, material.box, material.normal.map(neg)),
      );
    return clamp(times(material.volume ? 1 : 4, finitePupilMeasure(lamp, material.box)));
  }
  const perLamp = lamps.map((l, index) => {
    const source = sheets[l.id];
    const image = {
      ...source,
      unit: source.unit.map((v, j) => (j === axis ? neg(v) : v)),
      origin: source.origin.map((v, j) => (j === axis ? sub(mul(I(2), plane), v) : v)),
      box: source.box.map((v, j) => (j === axis ? sub(mul(I(2), plane), v) : v)),
    };
    const gap = sub(source.box[axis], plane),
      D = far(source.box, gate.box);
    const mu = D > 0 ? clamp(div(I(Math.max(0, gap[0], -gap[1])), I(D))[0]) : 0;
    const R = pane.law.range([mu, 1], true)[1];
    const inputs = ext.map((r) =>
      clamp(times(r.weight, plus(angleAt(r, source), times(R, angleAt(r, image))))),
    );
    const common = axes.map((c) => Math.max(0, ...ext.map((r, i) => cap(r.albedo[c], inputs[i]))));
    const eligible = ext.flatMap((r, i) => {
      if (!r.facing) return [];
      const peak = axes.map((c) =>
        times(r.albedo[c], clamp(add(I(inputs[i]), mul(sub(one, I(inputs[i])), I(common[c])))[1])),
      );
      return [{ r, peak }];
    });
    const terminal = axes.map((c) => Math.max(0, ...eligible.map((row) => row.peak[c])));
    // On a centrally symmetric Lambertian body, a constant radiance bath
    // emits pi*S/2 towards any fixed half space. The direct finite emitter
    // has its own joint incident and escaping normal moment.
    const finiteLast = axes.map((c) => {
      let power = 0;
      for (const { r, peak } of eligible) {
        let ceiling = times(measure[1], peak[c]);
        if (r.rounded >= 0) {
          const term = exterior.sources[index].terms[r.rounded],
            body = exterior.bodies[r.rounded];
          const half = mul(mul(I(0.5), pi), body.measure.area)[1];
          const remainder = clamp(add(I(term.reflected), mul(sub(one, I(term.reflected)), I(common[c])))[1]);
          ceiling = Math.min(
            ceiling,
            times(half, peak[c]),
            times(r.albedo[c], plus(term.primary.toward, times(half, remainder))),
          );
        } else if (r.sheetArea) {
          ceiling = Math.min(ceiling, times(pi[1], times(r.sheetArea, peak[c])));
        }
        power = plus(power, ceiling);
      }
      return power;
    });
    const tint = room.rectangles[pane.id].material.transmittance;
    const directPower = l.entry.map((q) => times(q, pi[1]));
    // On every admitted source line reflection and transmission use
    // the same opening. Bound the complete reflected bundle by their
    // ratio before any distribution among competing exterior bodies.
    const reflectedBudget = directPower.map((p, c) => {
      const transmitted = mul(I(tint[c]), sub(one, I(R)))[0];
      return transmitted > 0 ? div(mul(I(p), I(R)), I(transmitted))[1] : Infinity;
    });
    const first = firstScatter?.(
      source,
      index,
      common,
      image,
      R,
      l.peak.map((p) => p.previousCommon),
      reflectedBudget,
    );
    const direct = finitePupilMeasure(source, gate.box, normal);
    const diffusePower = terminal.map((v, c) =>
      times(tint[c], Math.min(times(measure[1], v), finiteLast[c], first?.power[c] ?? Infinity)),
    );
    const window = terminal.map((v, c) =>
      Math.min(
        plus(directPower[c], diffusePower[c]),
        mul(measure, I(times(tint[c], clamp(add(I(direct), mul(sub(one, I(direct)), I(v)))[1]))))[1],
      ),
    );
    // A second, independent energy ceiling admits all directions that
    // can ever meet the exterior hull. Sum its six physical faces.
    let incoming = 0;
    for (const j of axes)
      for (const sign of [-1, 1]) {
        const q = hull.map((r, k) => (j === k ? I(r[sign > 0 ? 1 : 0]) : r)),
          n = axes.map((k) => I(k === j ? sign : 0));
        const A = widths.filter((_, k) => k !== j).reduce(mul, one);
        incoming = plus(incoming, mul(pi, mul(A, I(finitePupilMeasure(source, q, n))))[1]);
      }
    const inside = source.box.every((q, j) => q[0] <= hull[j][1] && q[1] >= hull[j][0]);
    const hullPower = Math.min(times(pi[1], source.area), inside ? Infinity : incoming);
    return {
      emitter: l.id,
      common,
      terminal,
      finiteLast,
      firstScatter: first,
      directPower,
      diffusePower,
      window,
      hullPower,
      ceiling: window.map((v) => Math.min(v, hullPower)),
    };
  });
  let primaryLoss;
  function primaryAbsorption() {
    if(primaryLoss)return primaryLoss;
    primaryLoss=perLamp.map(l=>{
      const planes=firstFlightPlanes?.(l.emitter,pane.id);
      const absorbed=[0,0,0], first=[];
      if(planes)for(const [id,r] of room.rectangles.entries()) {
        const law=r.material??{kind:'diffuse',color:r.color};
        if(r.emission || law.kind!=='diffuse')continue;
        const arrival=planes.onSheet(id);
        if(!arrival)continue;
        // Each lower excludes every competing first boundary. Absorption
        // on these direct histories is disjoint from a later donor's loss.
        first.push({id,unit:arrival.unit,enclosed:arrival.enclosed??false});
        for(const c of axes){
          const incoming=arrival.unit[0][c];
          if(!incoming)continue;
          const loss=mul(I(incoming),sub(one,I(law.color[c])))[0];
          absorbed[c]=Math.max(0,add(I(absorbed[c]),I(loss))[0]);
        }
      }
      const collective=planes?.terminal?.(diffuseFirstAbsorption);
      // These photons entered glass directly from the pane and died
      // inside it. They cannot also pay for a first matte hit, subsequent
      // surface absorption or scattering in the room air.
      const glass=[0,0,0];
      for(const ball of room.roundedBoxes){
        const pupil=exterior?.unitPupil?.(ball,l.emitter);
        if(!pupil)continue;
        for(const c of axes)glass[c]=Math.max(0,add(I(glass[c]),I(pupil.bands[c].absorbed[0]))[0]);
      }
      return {glass,absorbed:absorbed.map((v,c)=>Math.max(v,collective?.unit[0][c]??0)),
        separate:absorbed,collective,first};
    });
    return primaryLoss;
  }
  return (weights) => {
    const weighted = (key) =>
      axes.map((c) => perLamp.reduce((s, l, i) => plus(s, times(weights[i][c], l[key][c])), 0));
    let available, boundLoss;
    return {
      get afterPrimaryAbsorption(){
        if(!available) {
          const loss=primaryAbsorption();
          available=axes.map(c=>perLamp.reduce((s,l,i)=>plus(s,times(weights[i][c],
            Math.max(0,sub(sub(I(l.ceiling[c]),I(loss[i].absorbed[c])),I(loss[i].glass[c]))[1]))),0));
        }
        return available;
      },
      get directMatteAbsorption() {
        return boundLoss ??= primaryAbsorption().map((loss, i) => ({
          ...loss, collective: bindFlightPower(loss.collective, weights[i]),
        }));
      },
      // Power of the first non-transmitting boundary, per unit source.
      // A previously scattered photon belongs to a different supply.
      firstBoundaryPower(emitter, score) {
        return firstFlightPlanes?.(emitter,pane.id)?.terminal?.(score);
      },
      perLamp,
      exteriorDomains: ext.length,
      exteriorLastDomains: ext.filter((r) => r.facing).length,
      exteriorAir: airOuter,
      direct: weighted('directPower'),
      redistributed: weighted('diffusePower'),
      upper: weighted('ceiling'),
    };
  };
}
