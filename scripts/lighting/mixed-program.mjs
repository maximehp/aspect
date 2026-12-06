// One packed vertex/plane record per optical primitive. Each basis offset
// addresses a camera-independent coefficient or geometrical expression.
import './aperture-cells.mjs';
import { readFileSync } from 'node:fs';
import {opaqueEnclosures,closedSide,closedEquation,bindClosedReads} from '../../src/mixed/opaque-domains.js';
import { closedDomainShader } from '../../src/mixed/opaque-domain-shader.js';
import { enclosureShader } from '../../src/mixed/glazed-enclosures.js';
import { coverShader } from './coplanar-cover.mjs';
import { sub } from '../../src/mixed/geometry.js';
import { disjointOnSheet,hasRoundedGate } from '../../src/mixed/aperture.js';
import { independentSheetSupply,sheetSupplyClass } from '../../src/mixed/independent-sheet-supply.js';
import { mixedSystem, registerRow, settleMixed } from '../../src/mixed/transport.js';
import {registrationSourceBuffers,registrationSourceRecorder} from '../../src/mixed/registration-source-reuse.js';
import {captureExteriorRegistration} from './exterior-edit.mjs';
import { certifiedRegistration } from './donor-witness.mjs';
import { Worker } from 'node:worker_threads';
import { availableParallelism } from 'node:os';
import { tables } from './ltc.mjs';
const shaderBody = readFileSync(new URL('../../src/mixed/project.wgsl', import.meta.url), 'utf8');
export function mixedDevice(field) {
  const { g, values } = field,
    bank = [],
    geo = [];
  function push(...v) {
    const n = bank.length / 4;
    bank.push(...[0, 1, 2, 3].map((k) => v[k] ?? 0));
    return n;
  }
  for (let i = 0; i < values.length; i += 3) push(values[i], values[i + 1], values[i + 2]);
  for (const s of g.shapes) {
    const modes = ['diffuse', 'mirror', 'glossy', 'dielectric', 'thinGlass'];
    const verts = s.vertices ?? Array(4).fill([0, 0, 0]);
    const axis = (u) => {
      const n = bank.length / 4;
      for (const t of u ?? []) push(t);
      return n;
    };
    const knots = [0, 1].map((side) => {
      const ku = s.ku?.[side],
        kv = s.kv?.[side];
      return [axis(ku), ku?.length ?? 0, axis(kv), kv?.length ?? 0];
    });
    const profile = bank.length / 4;
    for (const t of s.profile ?? []) {
      push(...t.slice(0, 4));
      push(t[4]);
    }
    const le = push(...(s.le ?? [0, 0, 0]));
    const mod = push(...(s.rho ?? s.m.reflectance ?? s.m.transmittance ?? [0, 0, 0]), s.m.ior ?? 1);
    const meta = push(s.base?.[0] ?? -1, s.base?.[1] ?? -1, s.nd ?? 0, profile);
    const uv = push(...knots[0]);
    push(...knots[1]);
    const side = bank.length / 4;
    for (const n of s.sides ?? []) push(...n);
    const contact = bank.length / 4;
    for (const link of s.contacts ?? []) {
      push(...link.point, link.other.index);
      push(...link.dir);
    }
    let shadowTable = 0;
    if (s.fillet) {
      const stored = new Map();
      const put = (hull) => {
        if (!hull) return -1;
        if (stored.has(hull)) return stored.get(hull);
        const faces = bank.length / 4;
        for (const f of hull.faces) push(...f.n, f.h);
        const edges = bank.length / 4;
        for (const e of hull.edges) {
          push(...e.a, e.left);
          push(...e.b, e.right);
        }
        const id = push(faces, hull.faces.length, edges, hull.edges.length);
        stored.set(hull, id);
        return id;
      };
      const base = put(s.shadow.full);
      const folds = g.shapes.map((m) => (s.shadow.folds[m.index] ?? [null, null]).map(put));
      shadowTable = push(base);
      for (const row of folds) push(...row);
    }
    let paneExclusions = 0;
    if (s.m.kind === 'thinGlass') {
      paneExclusions = bank.length / 4;
      for (const b of g.shapes) push(Number(disjointOnSheet(s, b)));
    }
    geo.push(
      ...s.center,
      s.fillet ? -s.fillet : (s.radius ?? 0),
      ...(s.n ?? [0, 0, 0]),
      modes.indexOf(s.m.kind),
      ...(s.fillet
        ? [...s.axes.flatMap((a, i) => [...a, s.halfSize[i]]), 0, 0, 0, 0]
        : verts.flatMap((v) => [...v, 0])),
      ...(s.u ?? [0, 0, 0]),
      le,
      ...(s.v ?? [0, 0, 0]),
      mod,
      meta,
      uv,
      side,
      s.region?.index ?? -1,
      contact,
      s.contacts?.length ?? 0,
      paneExclusions,
      0,
      shadowTable,
      0,
      0,
      0,
    );
  }
  const regions = [];
  for (const r of g.regions) {
    const faces = bank.length / 4;
    for (const f of r.facets ?? []) push(f.index);
    const tet = bank.length / 4;
    for (const t of r.tetra ?? []) {
      t.device = bank.length / 4;
      push(...t.center, t.direct ? 1 : 0);
      for (let i = 0; i < 4; i++) push(...t.slopes[i], t.indices[i]);
      if (t.direct) for (const rgb of [...t.direct, ...t.curve]) push(...rgb);
    }
    const tree = bank.length / 4;
    for (const node of r.tree ?? []) {
      push(...node.low, node.end);
      push(...node.high, node.tet?.device ?? -1);
    }
    regions.push(bank.length / 4);
    push(...r.center, r.ball?.index ?? -1);
    push(...r.half, faces);
    push(...r.sigma, r.facets?.length ?? 0);
    push(...r.albedo, tet);
    push(r.tree?.length ?? 0, tree);
  }
  const regionBase = bank.length / 4;
  for (const id of regions) push(id);
  const pathBase = bank.length / 4;
  for (const path of field.paths)
    push(path.owner, path.mirror?.index ?? -1, path.pane ? path.pane.index + 1 : 0);
  const maxMask = g.shapes.length * (g.mirrors.length ? 2 : 1);
  const indices = [1, ...g.shapes.filter((s) => s.m.ior).map((s) => s.m.ior)];
  const cap = 2 + Math.ceil(Math.log2((Math.max(...indices) / Math.min(...indices)) ** 2 / 1e-5));
  const freeAir = g.regions.filter((r) => r.displacedBy);
  const chordFunction = freeAir.length
    ? `fn occupiedLength(j:i32,p:vec3f,d:vec3f,sp:vec2f)->f32{
    var len=max(0.,sp.y-sp.x);
    ${freeAir
      .map(
        (r) =>
          `if(j==${r.index}){ ${r.displacedBy
            .map(
              (s) => `{
      let cut=regionSpan(${regions[s.index]},p,d,sp.y);
      len-=max(0.,cut.y-max(sp.x,cut.x));}`,
            )
            .join('')} }`,
      )
      .join('')}
    return max(0.,len);
  }
  fn nextMediumInterval(j:i32,p:vec3f,d:vec3f,bounds:vec2f)->vec2f{
    var a=bounds.x;
    loop {
      var b=bounds.y;var resume=a;
      ${freeAir
        .map(
          (r) =>
            `if(j==${r.index}){${r.displacedBy
              .map(
                (s) => `{
        let cut=regionSpan(${regions[s.index]},p,d,bounds.y);
        if(cut.y>cut.x && cut.y>a){
          if(cut.x<=a){resume=max(resume,cut.y);}else{b=min(b,cut.x);}
        }}`,
              )
              .join('')}}`,
        )
        .join('')}
      if(resume<=a){return vec2f(a,b);}a=resume;
      if(a>=bounds.y){return vec2f(bounds.y);}
    }
    return vec2f(bounds.y);
  }
`
    : '';
  // Large private polygon arrays exhaust Metal shader scratch space. Cache
  // the first few polygons and reclip any overflow by its primitive and leg.
  // A prepared circular aperture uses the installed material directory,
  // including in a small scene with a finite lamp and rounded blockers.
  const streamMasks = maxMask > 32 || hasRoundedGate(g);
  const panes = Boolean(g.panes?.length);
  const rounded = g.shapes.some((s) => s.fillet);
  const primary = rounded
    ? readFileSync(
        new URL('../../research/lighting/secret-validation/gpu/primary.wgsl', import.meta.url),
        'utf8',
      )
    : '';
  const fillet = primary
    .slice(primary.indexOf('fn onFlat('), primary.indexOf('fn renorm('))
    .replaceAll('INF', 'inf');
  const cover = coverShader(g), enclosure=enclosureShader(field.paths);
  const shader = shaderBody
    .replace('COPLANAR_COVER_FUNCTION',enclosure.fn+cover.function)
    .replace('COPLANAR_COVER_TEST',enclosure.test+cover.test)
    .replace(/^#if ROUNDED_BODY\n([\s\S]*?)^#endif\n/gm, (_, body) => (rounded ? body : ''))
    .replace('FILLET_FUNCTION', fillet)
    .replace(
      'ROUNDED_SHADOW_FUNCTION',
      rounded ? readFileSync(new URL('../../src/mixed/rounded-mask.wgsl', import.meta.url), 'utf8') : '',
    )
    .replace('ROUNDED_NORMAL_VAR', rounded ? 'var' : 'let')
    .replace('ROUNDED_PLANAR_DECL', rounded ? '' : 'let nd=i32(basis.z);')
    .replace('ROUNDED_INDIRECT_DECL', rounded ? '' : 'var indirect=vec3f(0);')
    .replace(/^#if THIN_GLASS\n([\s\S]*?)^#endif\n/gm, (_, body) => (panes ? body : ''))
    .replace('PANE_PARAMETER', panes ? ',gate:i32' : '')
    .replaceAll('PANE_ARGUMENT', panes ? ',gate' : '')
    .replaceAll('PANE_PRIMARY', panes ? ',-1' : '')
    .replace(/^#if STREAM_MASKS\n([\s\S]*?)^#else\n([\s\S]*?)^#endif\n/gm, (_, stream, full) =>
      streamMasks ? stream : full,
    )
    .replace('MEDIUM_LENGTH_FUNCTION', chordFunction)
    .replace('ACTIVE_MEDIUM', freeAir.length ? 'let occ=occupiedLength(j,p,d,sp);if(occ<=0.){continue;}' : '')
    .replace(
      'AIR_INTERVAL_START',
      freeAir.length
        ? `let bounds=sp;var cursor=bounds.x;
      loop {var sp=vec2f(cursor,bounds.y);
        if(occ<bounds.y-bounds.x){sp=nextMediumInterval(j,p,d,sp);}
        if(sp.y<=sp.x){break;}cursor=sp.y;`
        : '',
    )
    .replace('AIR_INTERVAL_END', freeAir.length ? 'if(cursor>=bounds.y){break;}}' : '')
    .replace('SKIP_CURRENT_MEDIUM', freeAir.length ? '' : 'if(l==j){continue;}')
    .replace('MEDIUM_DISTANCE', freeAir.length ? 'occ' : '(sp.y-sp.x)')
    .replace(
      'UPSTREAM_DISTANCE',
      freeAir.length ? 'occupiedLength(l,p,d,before)' : 'max(0.,before.y-before.x)',
    )
    .replaceAll('BRANCH_CAP', String(cap))
    .replaceAll('N_SHAPES', String(g.shapes.length))
    .replaceAll('N_MEDIA', String(regions.length))
    .replaceAll('REG_BASE', String(regionBase))
    .replaceAll('N_PATHS', String(field.paths.length))
    .replaceAll('PATH_BASE', String(pathBase))
    .replaceAll('N_MASKS', String(Math.max(1, maxMask)))
    .replaceAll(
      'N_VERTS',
      String(rounded ? 64 : (g.mirrors.length ? 12 : 6) + (g.shapes.some((s) => s.radius) ? 25 : 6)),
    );
  let camera = '';
  if (streamMasks) {
    camera = readFileSync(new URL('../../src/mixed/camera-compute.wgsl', import.meta.url), 'utf8');
    // A glazed, narrow emitter casts thin shadows even inside one primary face.
    // Retain the full pixel footprint when a source is small on the current view.
    if (panes) {
      const small = g.lamps
        .map((lamp) => {
          const halfWidth =
            0.5 *
            Math.min(
              ...lamp.vertices.map((p, i) =>
                Math.hypot(...sub(p, lamp.vertices[(i + 1) % lamp.vertices.length])),
              ),
            );
          return `distance(view.eye.xyz,shapes[${lamp.index}].center.xyz)*pixelAngle>=${halfWidth}`;
        })
        .join(' || ');
      camera = camera
        .replace(
          'let count=select',
          `let pixelAngle=2.*max(length(view.right.xyz),length(view.up.xyz));
  let fineLight=${small || 'false'};let count=select`,
        )
        .replace('uniformOwner && (primary<0', '!fineLight && uniformOwner && (primary<0');
    }
  }
  return {
    geo: Float32Array.from(geo),
    bank: Float32Array.from(bank),
    shader: closedDomainShader(shader + camera,field.closedDomains),
    method: 'coupled directional surface and volume field',
    stats: { ...field.stats, mixedProjection: true },
  };
}
let previousPlanes;
const retainedRegistration = {};
// Each row has its own deterministic direction sequence. Workers register rows
// independently. The parent then solves the original, ordered system once.
export async function prepareMixedScene(room, { samples = 1024, seed = 1949, previousPlanes, workers, registration, onProgress, motionRoom } = {}) {
  const field = mixedSystem(room, tables, previousPlanes,true,Boolean(motionRoom));
  if(independentSheetSupply(room)){
    // mixedSystem already prepared all direct and mirror-image apertures.
    // Every registered indirect coefficient is identically zero.
    Object.assign(field.stats,{collectiveSolves:0,terms:0,residual:0,iterations:0,
      independentSheetSupply:true,coefficientBytes:field.values.byteLength,preparationMs:performance.now()-field.start});
    return field;
  }
  // Amortize worker startup over enough registered directions, including for
  // scenes with a modest surface count and expensive in-medium paths.
  const count = workers ?? Math.min(4, availableParallelism(), Math.max(1, Math.floor(field.rows.length * samples / 500_000)));
  const equations = new Array(field.rows.length);
  const proofStart=performance.now(),boxes=opaqueEnclosures(field.g);
  bindClosedReads(field,boxes);
  const closed=Uint8Array.from(field.rows,r=>Number(closedSide(boxes,r.p,r.n,r.s)>=0));
  const closedCount=closed.reduce((sum,inside)=>sum+inside,0);
  Object.assign(field.stats,{closedRows:closedCount,closedDomainMs:performance.now()-proofStart});
  const previous = registration?.equations;
  const sourceBuffers=registration && registrationSourceBuffers(room,field,samples,registration.sources);
  const certificates = previous?.map(({certificate,checkpoints,ownerKeys}) => certificate && {certificate,checkpoints,ownerKeys});
  let reused = 0, reduced = 0, streamed=0, completed=0;
  onProgress?.('registration',0,field.rows.length);
  function accept(i, row) {
    if (row.reused) {
      reused++;
      row.indices = previous[i].indices;
      row.weights = previous[i].weights;
    }
    if (row.reduced) reduced++;
    if(row.streamed)streamed++;
    equations[i] = row;
    if(onProgress && (++completed%16===0 || completed===equations.length))onProgress('registration',completed,equations.length,row);
  }
  function finish() {
    onProgress?.('solve',0,equations.length);
    const result = settleMixed(field, equations, samples);
    result.stats.oneLegIntegrations=(equations.length-closedCount)*samples;
    onProgress?.('solve',equations.length,equations.length);
    if (registration) {
      Object.assign(result.stats, {
        reusedDonorRows: reused,
        rebuiltDonorRows: equations.length - reused - closedCount,
        donorOnlyReplays: 0,
        donorInputReductions: reduced,
        donorStreamingReductions:streamed,
        donorCheckpointBytes:equations.reduce((n,r)=>n+(r.checkpoints?.byteLength??0)+(r.ownerKeys?.byteLength??0),0),
        retainedDonorBytes: equations.reduce((n, r) => n + r.indices.byteLength + r.weights.byteLength, 0),
        donorCertificateBytes: (equations.length - closedCount) * 32,
      });
      if(sourceBuffers){
        registration.sources=sourceBuffers.output;
        result.stats.retainedSourceBytes=['keys','dependencies','sites','values'].reduce((n,key)=>n+registration.sources[key].byteLength,0);
        result.stats.reusedSurfaceDrives=sourceBuffers.counts.reduce((a,b)=>a+b,0);
      }else delete registration.sources;
      registration.equations = equations;
    }
    return result;
  }
  if (count <= 1) {
    const motion=motionRoom && captureExteriorRegistration(motionRoom,field,samples,seed);

    field.sourceRecorder=registrationSourceRecorder(field,sourceBuffers);
    for (let i = 0; i < field.rows.length; i++){
      if(closed[i]){accept(i,closedEquation());continue;}
      const record=motion?.record(i),supply=record?.supply;
      accept(i, registration ? certifiedRegistration(field, i, samples, seed, certificates?.[i],supply)
                             : registerRow(field, i, samples, seed,{supply}));
      record?.done();
    }
    const result=finish();
    if(motion){motion.commission(equations,result.stats);result.exteriorSession=motion;}
    return result;
  }
  const discardedByBatch = [];
  const cursor = new SharedArrayBuffer(4);
  const pool = [];
  try {
    await Promise.all(
      Array.from(
        { length: count },
        () =>
          new Promise((resolve, reject) => {
            const worker = new Worker(new URL('./mixed-register.mjs', import.meta.url), {
              workerData: { closed:closedCount?closed:undefined, geometry: field.g, rows: field.rows, paths: field.paths, samples, seed, cursor, sourceBuffers, certify: !!registration, certificates },
              execArgv: [],
            });
            pool.push(worker);
            worker.on('message', ({ start, batch, discarded }) => {
              for (let j = 0; j < batch.length; j++) accept(start + j, batch[j]);
              discardedByBatch[start] = discarded;
            });
            worker.once('error', reject);
            worker.once('exit', (code) =>
              code ? reject(Error('Material registration worker exited with ' + code)) : resolve(),
            );
          }),
      ),
    );
  } finally {
    await Promise.all(pool.map((w) => w.terminate()));
  }
  // Replay the cutoff diagnostic in serial row and encounter order as well.
  for (const terms of discardedByBatch) {
    if (terms) for (const term of terms) field.stats.discardedBranchWeight += term;
  }
  return finish();
}
// In a non-scattering sheet scene, registration directions and donor weights
// depend on geometry and materials. Each finite emitter drives a different RHS
// of that same matrix. Black emitters still own geometry and a unit response.
async function coupledSheetProgram(room,options){
  const ids=room.rectangles.flatMap((s,i)=>s.emission?[i]:[]);
  const prepared={...room,rectangles:room.rectangles.map((s,i)=>{
    if(!s.emission)return s;
    const e=s.emission;
    if(e.length!==1 || !Array.isArray(e[0].rgb) || e[0].rgb.length!==3 ||
       !e[0].rgb.every(x=>Number.isFinite(x) && x>=0))throw Error('Invalid finite source emission.');
    return {...s,emission:[{...e[0],rgb:Array(3).fill(Number(i===ids[0]))}]};
  })};
  const registration=options.registration??{};
  const field=await prepareMixedScene(prepared,{...options,registration,motionRoom:options.onExteriorSession && room});
  const {samples=1024,seed=1949}=options,columns=[],diagnostics=[];
  let registrationMs=field.stats.registrationMs,solveMs=0,iterations=0,residual=0;
  for(const [column,id] of ids.entries()){
    if(column){
      for(const lamp of field.g.lamps)lamp.le.fill(Number(lamp.index===id));
      const start=performance.now();
      const equations=registration.equations.map(({indices,weights,closed},i)=>({
        indices,weights,source:closed?[0,0,0]:registerRow(field,i,samples,seed,{sourceOnly:true}).source
      }));
      registrationMs+=performance.now()-start;field.values.fill(0);
      settleMixed(field,equations,samples);
    }
    const rgb=room.rectangles[id].emission[0].rgb;
    columns.push(field.values.slice());
    diagnostics.push({id,residual:field.stats.residual,iterations:field.stats.iterations});
    solveMs+=field.stats.solveMs;iterations+=field.stats.iterations;
    residual+=field.stats.residual*Math.max(...rgb);
  }
  field.values.fill(0);
  for(const [i,lamp] of field.g.lamps.entries()){
    const rgb=room.rectangles[lamp.index].emission[0].rgb;
    for(let k=0;k<3;k++)lamp.le[k]=rgb[k];
    for(let j=0;j<field.values.length;j++)field.values[j]+=rgb[j%3]*Math.fround(columns[i][j]);
  }
  Object.assign(field.stats,{registrationMs,solveMs,iterations,residual,collectiveSolves:ids.length,
    newGeometryFactors:0,oneLegIntegrations:ids.length*(field.rows.length-(field.stats.closedRows??0))*samples,
    sourceResponseColumns:diagnostics,preparationMs:performance.now()-field.start});
  const packed=mixedDevice(field),count=field.rows.length,at=packed.bank.length;
  const bank=new Float32Array(at+4*count*ids.length);
  bank.set(packed.bank);
  for(const [j,column] of columns.entries())for(let i=0;i<count;i++)
    for(let k=0;k<3;k++)bank[at+4*(j*count+i)+k]=column[3*i+k];
  packed.bank=bank;packed.stats.sourceBasis={ids,at,count};
  packed.stats.sourceBasisBytes=16*count*ids.length;
  if(field.exteriorSession){
    // The ordinary packet retains the RGB columns. The service retains the
    // geometric response to a translation separately from its wire format.
    options.onExteriorSession(field.exteriorSession);
    field.sourceRecorder=undefined;
    packed.stats.newGeometryFactors+=3;
  }
  previousPlanes=field.g.planes;
  return packed;
}

export async function mixedProgram(room,options){
  const setup={registration:retainedRegistration,...options,previousPlanes};
  if(room.rectangles.some(s=>s.emission) && sheetSupplyClass(room)==='coupled')
    return coupledSheetProgram(room,setup);
  const field=await prepareMixedScene(room,{...setup,motionRoom:options?.onExteriorSession && room});
  if(field.exteriorSession)options.onExteriorSession(field.exteriorSession);
  previousPlanes=field.g.planes;
  return mixedDevice(field);
}
