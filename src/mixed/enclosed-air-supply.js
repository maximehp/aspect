// Discover all straight external emitter entries into a closed axial room.
// Use exact chart endpoints for coverage, including sub-ulp open seams.
import { exact, addQ, subQ, absQ, crossQ, roundedNumber } from '../authored-scalar.js';
import { sheetChart } from '../sheet-geometry.js';
import { obstacleBoxes } from './clear-air-volume.js';
import { firstAirDielectric, prepareFirstAirDomains } from './first-air-dielectric.js';
import { airSheetResponse } from './air-sheet-response.js';
import { isotropicAirExit } from './isotropic-air-exit.js';
import { airFlightTransfer } from './air-flight-transfer.js';
import { closedBoxes } from './glazed-enclosures.js';
import { interval as I, add, mul, div, pi, beerEnclosure } from '../elementary-interval.js';

const axes = [0, 1, 2],
  cmp = (a, b) => Math.sign(Number(a.n * b.d - b.n * a.d));
const key = (q) => q.n + '/' + q.d;
function extents(chart) {
  return axes.map((j) => {
    const h = addQ(absQ(chart.axisU[j]), absQ(chart.axisV[j]));
    return [subQ(chart.center[j], h), addQ(chart.center[j], h)];
  });
}

// Every visit deposits at least (1-r) of the incident energy at this
// material. Call only after verifying passivity of the complete scene.
export function passiveMaterialCollection(m, power) {
  const r =
    m?.kind === 'diffuse' ? m.color : ['mirror', 'glossy'].includes(m?.kind) ? m.reflectance : undefined;
  if (!r) return;
  const incident = axes.map((i) => {
    const loss = add(I(1), I(-r[i]))[0];
    return !power[i] ? 0 : loss > 0 ? div(I(power[i]), I(loss))[1] : Infinity;
  });
  const areaRadiance =
    m.kind === 'diffuse'
      ? incident.map((v, i) =>
          !r[i] || !v ? 0 : Number.isFinite(v) ? div(mul(I(v), I(r[i])), pi)[1] : Infinity,
        )
      : undefined;
  return { incident, areaRadiance };
}

export function enclosedAirSupply(room, prepare, initialGeometry, initialFeedback, shared, domains) {
  if (shared?.bindShell) return shared.bindShell(room, initialGeometry, initialFeedback);
  if (room.media?.length !== 1 || room.lampRGB?.some((v) => v !== 0)) return;
  const faces = [],
    emitters = [],
    air = room.media[0];
  if (!room.rectangles || !air.half?.every((h) => h > 0)) return;
  for (const [index, r] of room.rectangles.entries()) {
    const chart = sheetChart(r),
      bounds = extents(chart),
      kind = r.material?.kind ?? 'diffuse';
    if (r.emission) {
      if (r.emission.length !== 1 || r.emission[0].powers?.some((v) => v !== 0)) return;
      emitters.push({ index, bounds });
      continue;
    }
    if (!['thinGlass', 'diffuse', 'glossy', 'mirror'].includes(kind)) continue;
    const [u, v] = [chart.axisU, chart.axisV].map((a) => a.map((x) => !!x.n));
    if (u.filter(Boolean).length !== 1 || v.filter(Boolean).length !== 1 || u.some((on, j) => on && v[j]))
      continue;
    faces.push({ index, bounds, axis: u.findIndex((on, j) => !on && !v[j]), pane: kind === 'thinGlass' });
  }
  // The existing coverage proof uses only order and equality. Ranks of
  // exact rationals preserve both without requiring packed scene geometry.
  const coords = axes.map((j) =>
    [...new Map(faces.flatMap((f) => f.bounds[j].map((x) => [key(x), x]))).values()].sort(cmp),
  );
  const ranks = coords.map((list) => new Map(list.map((v, i) => [key(v), i])));
  const ranked = faces.map((f) => ({
    ...f,
    lo: axes.map((j) => ranks[j].get(key(f.bounds[j][0]))),
    hi: axes.map((j) => ranks[j].get(key(f.bounds[j][1]))),
  }));
  const found = [];
  for (const shell of closedBoxes(ranked)) {
    const limits = axes.map((j) => [coords[j][shell.lo[j]], coords[j][shell.hi[j]]]);
    const center = air.center.map(exact);
    if (!axes.every((j) => cmp(center[j], limits[j][0]) > 0 && cmp(center[j], limits[j][1]) < 0)) continue;
    // Interior direct light may enter only on glazed faces. Co-planar
    // overlapping panes have an ambiguous product of transmission laws.
    const gates = ranked.filter(
      (f) =>
        f.pane &&
        [shell.lo[f.axis], shell.hi[f.axis]].includes(f.lo[f.axis]) &&
        axes.every((j) => j === f.axis || (f.lo[j] < shell.hi[j] && f.hi[j] > shell.lo[j])),
    );
    if (
      !gates.length ||
      gates.some((f, i) =>
        gates
          .slice(i + 1)
          .some(
            (h) =>
              f.axis === h.axis &&
              f.lo[f.axis] === h.lo[h.axis] &&
              axes.every((j) => j === f.axis || (f.lo[j] < h.hi[j] && h.lo[j] < f.hi[j])),
          ),
      )
    )
      continue;
    const entries = [];
    let eligible = true;
    for (const source of emitters) {
      const exterior = axes.some(
        (j) => cmp(source.bounds[j][1], limits[j][0]) < 0 || cmp(source.bounds[j][0], limits[j][1]) > 0,
      );
      if (!exterior) {
        eligible = false;
        break;
      }
      for (const f of gates) {
        const j = f.axis,
          lower = f.lo[j] === shell.lo[j],
          plane = limits[j][lower ? 0 : 1];
        const signs = source.bounds[j].map((v) => cmp(v, plane) * (lower ? -1 : 1));
        if (Math.max(...signs) <= 0) continue;
        if (Math.min(...signs) <= 0) {
          eligible = false;
          break;
        }
        const response = prepare({ emitter: source.index, aperture: f.index });
        if (!response) {
          eligible = false;
          break;
        }
        entries.push({ emitter: source.index, aperture: f.index, response });
      }
      if (!eligible) break;
    }
    if (eligible) found.push({ limits, entries });
  }
  // An interior divider can prove both the outer glazed enclosure and a
  // nested compartment. The outer shell accounts for each first entrance
  // once. Its bounds must cover the entire medium and all alternatives.
  let enclosure;
  if (found.length === 1) {
    enclosure = found[0];
  } else if (found.length > 1) {
    const medium = axes.map((j) => [
      subQ(exact(air.center[j]), exact(air.half[j])),
      addQ(exact(air.center[j]), exact(air.half[j])),
    ]);
    const contains = (outer, inner) =>
      axes.every((j) => cmp(outer[j][0], inner[j][0]) <= 0 && cmp(outer[j][1], inner[j][1]) >= 0);
    enclosure = found.find(({ limits }) =>
      contains(limits, medium) && found.every((other) => contains(limits, other.limits)),
    );
  }
  if (!enclosure) return;
  const { limits, entries } = enclosure;
  const airExit = isotropicAirExit(air);
  // A physical side and plane share the same all-order air return across
  // all finite receivers there and across subsequent spectrum edits.
  const slabs = new Map();
  const airSheetCache = new Map();
  const numeric = limits.map((row) => row.map(roundedNumber));
  function within(x, j, side, inclusive) {
    const edge = numeric[j][side];
    const sign = x === edge ? cmp(exact(x), limits[j][side]) : Math.sign(x - edge);
    return (side ? -sign : sign) >= (inclusive ? 0 : 1);
  }
  function inside(p) {
    return (
      p?.length === 3 &&
      p.every((x, j) => Number.isFinite(x) && within(x, j, 0, false) && within(x, j, 1, false))
    );
  }
  let obstacles, units, firstDomains, unitAir;
  const physicalObstacles = () => obstacles ??= domains?.() ?? obstacleBoxes(room);
  const unitSources = () => (units ??= entries.map((e) => e.response.withPower([1, 1, 1])));
  function firstField(inputs) {
    firstDomains ??= prepareFirstAirDomains(unitSources());
    return firstAirDielectric(inputs,physicalObstacles(),air,firstDomains);
  }
  const mirrorCache = new Map();
  function mirrorRows(index) {
    if (room.rectangles[index]?.material?.kind !== 'mirror') return;
    if (!mirrorCache.has(index))
      mirrorCache.set(
        index,
        unitSources().map((r) => r.mirrorReturns(index)),
      );
    const rows = mirrorCache.get(index);
    if (rows.length && rows.every(Boolean)) return rows;
  }
  const weighted = (s, p, i, edge) => (s[i] && p[i] ? Math.max(0, mul(I(s[i]), I(p[i]))[edge]) : 0);
  function mix(spectra, powers, edge) {
    return axes.map((i) =>
      spectra.reduce((sum, s, j) => {
        const v = weighted(s, powers[j], i, edge);
        return v ? Math.max(0, add(I(sum), I(v))[edge]) : sum;
      }, 0),
    );
  }
  function assemble(parts, geometry = initialGeometry, passiveFeedback = initialFeedback) {
    const powers = parts.map((e) => e.response.power.slice());
    let firstAir;
    // Nonfluorescent transport is linear in each authored source spectrum.
    // Keep the geometry result, including black sources, through power edits.
    function bind(make) {
      function revision(weights) {
        return {
          ...make(weights, mix),
          withPowers(changes) {
            return revision(
              parts.map((e, i) => {
                if (!changes.has(e.emitter)) return weights[i];
                const p = changes.get(e.emitter);
                if (p?.length !== 3 || !p.every((v) => Number.isFinite(v) && v >= 0))
                  throw TypeError('Expected a nonnegative finite RGB emitter spectrum');
                return p.slice();
              }),
            );
          },
        };
      }
      return revision(powers);
    }
    const firstPower = [0, 1].map((edge) =>
      axes.map((i) =>
        parts.reduce((sum, e) => {
          const power = e.response.firstCollisionPower[edge][i];
          return power ? Math.max(0, add(I(sum), I(power))[edge]) : sum;
        }, 0),
      ),
    );
    const entryPower = axes.map((c) =>
      parts.reduce((sum, e) => {
        const p = e.response.entryPowerUpper[c];
        return p && sum ? add(I(sum), I(p))[1] : p || sum;
      }, 0),
    );
    function receivedPower(index, power) {
      if (!passiveFeedback()) return;
      const m = geometry().shapes[index]?.m;
      return passiveMaterialCollection(m, power);
    }
    return {
      firstFlightPlanes: (emitter,aperture) => parts.find(e=>e.emitter===emitter && e.aperture===aperture)?.response.planesInClosedRoom(limits),
      sourceShutter: (emitter,aperture) => parts.find(e=>e.emitter===emitter && e.aperture===aperture)?.response.sourceShutter,
      entries: parts.map(({ emitter, aperture }) => ({ emitter, aperture })),
      bounds: numeric.map((r) => r.slice()),
      shellLimits: limits.map((r) => r.slice()),
      firstCollisionPower: firstPower.map((r) => r.slice()),
      firstScatteredAir() {return firstAir??=firstField(parts.map(e=>e.response));},
      scatteredAtSheet(index,side=1) {
        if(!Number.isInteger(index)||!room.rectangles[index]||![1,-1].includes(side))return;
        const key=index+','+side;
        if(!airSheetCache.has(key)){
          const collection=airSheetResponse(air,room.rectangles[index],side,physicalObstacles(),index);
          let unit;
          if(collection){
            unit=unitSources().map(r=>collection.receive(r));
            if(unit.some(r=>r[1].some(x=>x>0))){
              unitAir??=firstField(unitSources());
              const joint=unitAir.forOwner(index).atSheet(room.rectangles[index],side);
              if(joint)for(const [i,v] of unit.entries())
                v[0]=v[0].map((x,c)=>Math.max(x,joint.bySource[i][c]));
            }
          }
          airSheetCache.set(key,collection && {collection,unit});
        }
        const data=airSheetCache.get(key);
        if(!data)return;
        return bind(weights=>({...data.collection,
          incident:[0,1].map(edge=>mix(data.unit.map(r=>r[edge]),weights,edge))}));
      },
      scatteredExit(axis,cutoff=0) {
        const cone=airExit?.cone(axis,cutoff);
        if(!cone)return;
        const bindExit=r=>r.map((row,e)=>row.map((v,c)=>weighted(row,firstPower[e],c,e)));
        return {fraction:cone, power:bindExit(cone.one), pairedPower:bindExit(cone.pair),
          totalPower:bindExit(airExit.escape)};
      },
      // Every visit of these photons to the same receiving material
      // deposits at least (1-r) of the incident power there. The loss
      // applies after every subsequent room reflection or volume return.
      receivedPower: (index) => receivedPower(index, firstPower[1]),
      entryPowerUpper: entryPower.slice(),
      receivedEntryPower: (index) => receivedPower(index, entryPower),
      belongsTo: (scene) => scene === geometry(),
      collectMatte(index, patch, side = 1, mirrorIndex) {
        const face = faces.find((f) => f.index === index),
          rec = room.rectangles[index];
        const material = rec?.material ?? { kind: 'diffuse', color: rec?.color };
        if (!face || material.kind !== 'diffuse' || ![1, -1].includes(side)) return;
        const full = patch === undefined;
        if (
          !full &&
          (patch?.length !== 3 ||
            !patch.every((r) => r?.length === 2 && r.every(Number.isFinite) && r[0] <= r[1]))
        )
          return;
        const extent = full ? face.bounds : patch.map((r) => r.map(exact));
        if (
          !extent.every(
            ([lo, hi], j) =>
              cmp(lo, face.bounds[j][0]) >= 0 &&
              cmp(hi, face.bounds[j][1]) <= 0 &&
              cmp(lo, limits[j][0]) >= 0 &&
              cmp(hi, limits[j][1]) <= 0,
          )
        )
          return;
        // The shell and the scattering volume have distinct exact boundaries.
        // Enclose the whole sheet for the volume integral, including any rim.
        // Use the exact authored domain to admit points in the resulting field.
        if (full)
          patch = extent.map((r) =>
            r.map((q, e) => {
              const x = roundedNumber(q);
              return cmp(exact(x), q) === 0 ? x : I(q)[e];
            }),
          );
        const chart = sheetChart(rec),
          j = face.axis,
          n = side * Number(crossQ(chart.axisU, chart.axisV)[j].n > 0n ? 1 : -1);
        const planeKey=[j,n,key(face.bounds[j][0])].join(',');
        let terminal=slabs.get(planeKey);
        if(!terminal && airExit){
          const plane=I(face.bounds[j][0]), slab=airExit.slab(j,n,plane);
          const upper=unitSources().map(r=>slab.capture(r.firstCollisionPower[1],r.firstInSlab(j,n,plane,slab.height)));
          terminal={slab,upper};slabs.set(planeKey,terminal);
        }
        const area=axes.filter(a=>a!==j).reduce((q,a)=>mul(q,I(subQ(extent[a][1],extent[a][0]))),I(1))[1];
        const rows = unitSources().map((r) => r.matteUnit(index, patch, j, n));
        const coating = material.color.slice();
        const combine = (rows, weights) =>
          [0, 1].map((edge) =>
            mix(
              rows.map((r) => r[edge]),
              weights,
              edge,
            ).map((v, i) => (v && coating[i] ? Math.max(0, mul(I(v), I(coating[i]))[edge]) : 0)),
          );
        const mirrors = mirrorIndex === undefined ? [] : mirrorRows(mirrorIndex);
        if (!mirrors) return;
        const returning = mirrors.map((r) => r.collectMatte(patch, j, n, index));
        if (returning.some((r) => !r)) return;
        const firstExternal = mirrors.map((m) => m.firstReflectedPower);
        const unit = rows.map((r, j) =>
          !returning.length
            ? r
            : r.map((row, edge) =>
                row.map((v, i) => {
                  const extra = returning[j][edge][i];
                  return extra ? Math.max(0, add(I(v), I(extra))[edge]) : v;
                }),
              ),
        );
        const dark = [
          [0, 0, 0],
          [0, 0, 0],
        ];
        const domain = patch.map((r) => r.slice());
        const interior = extent.map((r) =>
          r.map((q, e) => {
            const x = roundedNumber(q);
            return cmp(exact(x), q) === 0 ? x : I(q)[1 - e];
          }),
        );
        function member(x, j) {
          if (!Number.isFinite(x) || x < domain[j][0] || x > domain[j][1]) return false;
          if (x >= interior[j][0] && x <= interior[j][1]) return true;
          const q = exact(x);
          return cmp(q, extent[j][0]) >= 0 && cmp(q, extent[j][1]) <= 0;
        }
        return bind((weights) => {
          const interval = combine(unit, weights);
          return {
            interval,
            entryPowerUpper: mix(
              unitSources().map((r) => r.entryPowerUpper),
              weights,
              1,
            ),
            ...(returning.length
              ? {}
              : {
                  airTerminal:terminal?.slab,
                  areaUpper: mix(
                    terminal?.upper??unitSources().map(r=>r.firstCollisionPower[1]),weights,1
                  ).map((v,c)=>v && coating[c]?Math.min(div(mul(I(v),I(coating[c])),pi)[1],
                    mul(I(area),I(interval[1][c]))[1]):0),
                }),
            ...(returning.length
              ? {
                  mirrorInterval: combine(returning, weights),
                  firstExternalMirrorPower: mix(firstExternal, weights, 1),
                }
              : {}),
            read(p, wo) {
              if (p?.length !== 3 || !p.every(member) || wo?.length !== 3 || !wo.every(Number.isFinite))
                return;
              return n * wo[j] > 0 ? interval : dark;
            },
          };
        });
      },
      mirrorReturns(index) {
        const rows = mirrorRows(index);
        if (!rows) return;
        return {
          returnGain: rows[0].returnGain.slice(),
          area: rows[0].area,
          matteAccess: rows[0].matteAccess,
          collectVolume: rows[0].collectVolume,
          lower(p) {
            if (!inside(p)) return;
            return mix(
              rows.map((r) => r.lower(p)),
              powers,
              0,
            );
          },
          at(p) {
            if (!inside(p)) return;
            const spectra = rows.map((r) => r.at(p));
            if (spectra.some((v) => !v)) return;
            return mix(spectra, powers, 1);
          },
        };
      },
      mirrorExternalDrive(index) {
        const mirrors = mirrorRows(index);
        if (!mirrors) return;
        const rows = mirrors.map((m) => m.externalDrive);
        if (!rows.every(Boolean)) return;
        return {
          emitters: parts.map((p, j) => ({
            emitter: p.emitter,
            aperture: p.aperture,
            geometricZero: rows[j].geometricZero,
            peak: axes.map((i) => weighted(rows[j].peak, powers[j], i, 1)),
            later: axes.map((i) => weighted(rows[j].later, powers[j], i, 1)),
          })),
          at(p, firstOnly = false) {
            if (
              !inside(p) ||
              p.some((v, j) => {
                const off = add(I(v), I(-air.center[j]));
                return Math.max(-off[0], off[1]) >= air.half[j];
              })
            )
              return;
            const spectra = rows.map((r) => r.hull([p], undefined, firstOnly));
            return [0, 1].map((edge) =>
              mix(
                spectra.map((r) => r[edge]),
                powers,
                edge,
              ),
            );
          },
        };
      },
      // Include both disjoint external drives when one mirror is admitted.
      // Other boundary sources remain unresolved.
      flightTransfer(start, end, mirrorIndex) {
        const mirrors = mirrorIndex === undefined ? [] : mirrorRows(mirrorIndex);
        if (!mirrors) return;
        const boundary = mirrors.map((m) => m.externalDrive);
        if (!boundary.every(Boolean)) return;
        return airFlightTransfer(
          start,
          end,
          air,
          inside,
          physicalObstacles(),
          unitSources(),
          mirrors,
          boundary,
          bind,
        );
      },
      floorExit(box, ball, mirrorIndex) {
        if (!(ball?.radius > 0) || !geometry().shapes.includes(ball)) return;
        const ballBox = ball.center.map((x) => [add(I(x), I(-ball.radius))[0], add(I(x), I(ball.radius))[1]]);
        if (
          ![box, ballBox].every(
            (v) =>
              v?.length === 3 &&
              v.every(
                (r, j) =>
                  r?.length === 2 &&
                  r.every(Number.isFinite) &&
                  within(r[0], j, 0, true) &&
                  within(r[1], j, 1, true) &&
                  r[0] <= r[1],
              ),
          )
        )
          return;
        const rows = parts.map((e) => e.response.pencil(box, ballBox, false));
        if (rows.some((r) => !r)) return;
        const mirrors = mirrorIndex === undefined ? [] : mirrorRows(mirrorIndex);
        if (!mirrors || mirrors.some((m) => !m.externalDrive)) return;
        const bounds = axes.map((j) => [
          Math.min(box[j][0], ballBox[j][0]),
          Math.max(box[j][1], ballBox[j][1]),
        ]);
        const ends = [box, ballBox].flatMap((b) =>
          Array.from({ length: 8 }, (_, i) => b.map((r, k) => r[(i >> k) & 1])),
        );
        const returning = mirrors.map((m) => {
          const a = m.pencilUpper(bounds, ends),
            b = m.externalDrive.hull(ends)[1];
          return axes.map((i) => (a[i] && b[i] ? add(I(a[i]), I(b[i]))[1] : a[i] || b[i]));
        });
        const upper = axes.map((i) => {
          const sigma = add(I(air.absorption[i]), I(air.scattering[i]));
          return rows.reduce((s, r, j) => {
            const mirrorSource = returning.length ? weighted(returning[j], powers[j], i, 1) : 0;
            if (!r.direct[i] && !r.later[i] && !mirrorSource) return s;
            // The sphere collector's donor measure already includes Beer
            // loss on this leg. Convert to an equivalent donor radiance.
            const transmitted = beerEnclosure(mul(sigma, I(r.length[1]))[1])[0];
            const loss = add(I(1), I(-transmitted))[1];
            let source = add(I(r.direct[i]), I(r.later[i]));
            if (mirrorSource) source = add(source, mul(I(mirrorSource), I(loss)));
            return transmitted > 0 && Number.isFinite(s)
              ? add(I(s), div(source, I(transmitted)))[1]
              : Infinity;
          }, 0);
        });
        return {
          upper,
          components: parts.length,
          ...(mirrors.length ? { mirrorIndex } : {}),
          source: 'external-apertures-through-final-air-collision',
        };
      },
      withPowers(powers) {
        // Keys address authored emitters; every supplied power applies to
        // all apertures seeing that emitter without geometry preparation.
        return assemble(
          parts.map((e) => ({
            ...e,
            response: powers.has(e.emitter) ? e.response.withPower(powers.get(e.emitter)) : e.response,
          })),
          geometry,
          passiveFeedback,
        );
      },
      bound(a, b) {
        if (!inside(a) || (b && !inside(b))) return;
        const rows = parts.map((e) => e.response.bound(a, b));
        const total = (name, i, edge) =>
          rows.reduce((s, row) => (!row[name][i] ? s : Math.max(0, add(I(s), I(row[name][i]))[edge])), 0);
        return {
          direct: axes.map((i) => total('direct', i, 1)),
          directLower: axes.map((i) => total('directLower', i, 0)),
          later: axes.map((i) => total('later', i, 1)),
          laterLower: axes.map((i) => total('laterLower', i, 0)),
        };
      },
    };
  }
  if (shared)
    shared.bindShell = (next, geometry, feedback) =>
      assemble(
        entries.map((e) => ({
          ...e,
          response: e.response.withPower(next.rectangles[e.emitter].emission[0].rgb),
        })),
        geometry,
        feedback,
      );
  return assemble(entries);
}
