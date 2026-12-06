import { diffuseDomainExchange } from './diffuse-domain-exchange.js';
import { directApertureMatte, externalMatteSupply } from './direct-aperture-matte.js';
import { finiteSunAir } from './finite-sun-air.js';
import { movingApertureSupport } from './moving-aperture-support.js';
// Scene-side constructor. The published field and registered lighting
// service are deliberately outside the dependency graph of these operands.
import { roundedShadowDomain } from './rounded-shadow-domain.js';
import { physicalTransportGeometry } from './physical-transport-geometry.js';
import { compileFloorLight } from './continuous-floor-light.js';
import { prepareContinuousBall } from './continuous-sphere-transfer.js';
import { sphereMomentResponse } from './sphere-moment-response.js';
import { collisionFeedback } from './collision-feedback.js';
import { ggxDirectionalMeasure } from './ggx-directional-measure.js';
import { interval as I, add, mul } from '../elementary-interval.js';
import { roomMatteResponse } from './room-matte-response.js';
import { convexVolumeReturn } from './convex-volume-return.js';
import { sphereMaterialResponse } from './sphere-material-response.js';
import { withFirstDielectricSource, jointDielectricSource } from './first-dielectric-source.js';
import { convexRoomReturn, sphereRoomSides } from './convex-room-return.js';
import { enclosedAirSupply, passiveMaterialCollection } from './enclosed-air-supply.js';
import { flightDomains } from './gate-plane-collection.js';
import { prepareExteriorLayers } from './exterior-source-layers.js';
import { prepareExteriorMotion } from './exterior-motion.js';
import { roomAirFlight } from './room-air-flight.js';
import { airCompartments } from './air-compartment.js';
import { prepareWindowFlight } from './window-first-flight.js';
import { paneReturnSupply } from './pane-return-supply.js';
import { scatteredAperture } from './scattered-aperture.js';
// Snapshot comparison for the ordinary player. All non-spectral properties,
// including geometry of other emitters that can obscure the sky, participate.
export function onlySourcePowersChanged(previous, next, equal) {
  if (!previous || previous.rectangles?.length !== next.rectangles?.length) return false;
  const { rectangles: old, ...oldRoom } = previous,
    { rectangles: current, ...newRoom } = next;
  if (!old || !equal(oldRoom, newRoom)) return false;
  return current.every((r, i) => {
    if (equal(old[i], r)) return true;
    const a = old[i].emission,
      b = r.emission;
    if (
      a?.length !== 1 ||
      b?.length !== 1 ||
      ![a[0]?.rgb, b[0]?.rgb].every((p) => p?.length === 3 && p.every((v) => Number.isFinite(v) && v >= 0))
    )
      return false;
    return equal(old[i], { ...r, emission: [{ ...b[0], rgb: a[0].rgb }] });
  });
}
export function continuousTransfer(room, savedKernel = {}, airGeometry, exchanges = (savedKernel.exchanges ??= {})) {
  let geometry, feedback, airSupply, matteRoom, donorTrial, glossyRoom;
  const apertures = new Map(), entries=new Map(), windowFlights=new Map();
  const specularPairs=new Map();
  let coreCache, sheetGeometry, compartments;
  const stripMeasures = airGeometry?.stripMeasures ?? new Map();
  function airCoverage(){
    if(airGeometry?.compartments)return airGeometry.compartments;
    compartments??=airCompartments(room,savedKernel.airCompartments??={});
    if(airGeometry)airGeometry.compartments=compartments;
    return compartments;
  }
  function sheetRelationships() {
    if (!sheetGeometry) {
      const freshUnits = () => ({
        footprints: new Map(), operations: new Map(),
        priorSky: savedKernel.skyDepthMoments, sky: new Map(),
      });
      const units = airGeometry ? (airGeometry.sheetUnits ??= freshUnits()) : freshUnits();
      sheetGeometry = {
        stripMeasures,
        airCoverage,
        exchanges,
        wallGeometry: savedKernel.wallGeometry ??= {},
        gapLaws: { previous: savedKernel.gapLaws, current: new Map() },
        previous: savedKernel.sheetRelationships, current: new Map(), ...units,
        redistributionGeometry: savedKernel.redistributionGeometry ??= {},
        previousSolidPupils: savedKernel.solidPupils, solidPupils: new Map(),
      };
      savedKernel.solidPupils = sheetGeometry.solidPupils;
      savedKernel.gapLaws = sheetGeometry.gapLaws.current;
      savedKernel.skyDepthMoments=sheetGeometry.sky;
      savedKernel.sheetRelationships = sheetGeometry.current;
    }
    return sheetGeometry;
  }
  function windowGeometry() {
    if (coreCache) return coreCache;
    const previous = savedKernel.windowGeometry;
    const resident = { current: new Map(), planeRows: new Map(), chambers: previous?.chambers };
    coreCache = {
      resident,
      current: resident.current,
      previous: previous?.current,
      planeRows: resident.planeRows,
      previousPlanes: previous?.planeRows,
      built: 0,
      reused: 0,
      planeBuild: 0,
      planeReuse: 0,
      chamberBuild: 0,
      chamberReuse: 0,
    };
    // Only detached primitives survive into the next geometry.
    savedKernel.windowGeometry = resident;
    return coreCache;
  }
  function windowEntry(emitter,aperture){
    const key=emitter+','+aperture;
    const shared=airGeometry && (airGeometry.windowEntries??=new Map());
    if(shared?.has(key))return shared.get(key);
    if(!entries.has(key)){
      const entry=prepareWindowFlight(room,emitter,aperture,windowGeometry());
      entries.set(key,entry);
      shared?.set(key,entry);
    }
    return entries.get(key);
  }
  const interior = airGeometry?.commonInterior ?? airGeometry;
  const solidResponses = interior ? (interior.solidResponses ??= new Map()) : new Map();
  const solidRooms = new Map();
  const jointRooms = new Map();
  const roomExchanges = interior ? (interior.roomExchanges ??= new WeakMap()) : new WeakMap();
  const matteGeometry = airGeometry ? (airGeometry.matteGeometry ??= {}) : {};
  // One immutable preparation and its exterior unit drives share the same
  // nonemitting geometry. An altered scene starts a fresh directory.
  const pupils = airGeometry?.unitPupils ?? new WeakMap();
  const pupilScope = {
    pupils, originalLamp: airGeometry?.originalLamp,
    apertureGeometry: savedKernel.apertureGeometry ??= {},
  };
  Object.assign(matteGeometry, pupilScope);
  matteGeometry.windowRadiance = (emitter,aperture)=>windowEntry(emitter,aperture)?.planesFor([1,1,1])?.radiance;
  if (!matteGeometry.profileClasses) {
    matteGeometry.previousClasses = savedKernel.shutterClasses;
    savedKernel.shutterClasses = matteGeometry.profileClasses = new Map();
    matteGeometry.work = { built: 0, reused: 0, placements: 0 };
  }
  function nativeObstacles() {
    return matteGeometry.obstacles ??= flightDomains(room,windowGeometry())?.obstacles;
  }
  function materialDomains(){
    const commonInterior=airGeometry?.commonInterior;
    const physicalObstacles=nativeObstacles();
    if(commonInterior && physicalObstacles){
      // The unit branch appends its one exterior emitter after the fixed
      // sheets. The source-free exchange uses the original owner order.
      const n=commonInterior.room.rectangles.length;
      commonInterior.obstacles ??= physicalObstacles.filter((_,i)=>i!==n);
    }
    return {commonInterior,physicalObstacles};
  }
  const materialWork = {constructions:0,spectrumBindings:0};
  function roomMaterial(key, prepare) {
    const cache=airGeometry && (airGeometry.matteResponses ??= new Map());
    const base=cache?.get(key);
    if(base){
      materialWork.spectrumBindings++;
      const powers = new Map(base.lamps.map(l=>[l.id,room.rectangles[l.id].emission[0].rgb]));
      return base.withPowers(powers);
    }
    materialWork.constructions++;
    const field=prepare();
    if(field)cache?.set(key,field);
    return field;
  }
  function airEntry({ emitter, aperture }) {
    if (!Number.isInteger(emitter) || !Number.isInteger(aperture)) return;
    const key = emitter + ',' + aperture;
    if (!apertures.has(key)) {
      const shared = airGeometry && (airGeometry.apertures ??= new Map());
      if (shared?.has(key)) {
        apertures.set(key, shared.get(key)?.withPower(room.rectangles[emitter].emission[0].rgb));
      } else {
        const entry=windowEntry(emitter,aperture);
        const physical = entry && scatteredAperture(room, emitter, aperture,entry,airCoverage,nativeObstacles());
        apertures.set(key, physical);
        shared?.set(key, physical);
      }
    }
    return apertures.get(key);
  }
  function primitives() {
    return (geometry ??= physicalTransportGeometry(room, savedKernel));
  }
  function passiveFeedback() {
    return (feedback ??= collisionFeedback(room, primitives()));
  }
  function enclosedAir() {
    return (airSupply ??= enclosedAirSupply(room, airEntry, primitives, passiveFeedback, airGeometry,nativeObstacles));
  }
  let exteriorMotion, layers, flights, response;
  function materialSides(roomField, bind) {
    const surfaces = roomField.surfaces.map(s => bind(s, s.id, s.side));
    const bySide = new Map(surfaces.map(s => [s.id + ',' + s.side, s]));
    return {roomField, surfaces, surface: (id, side) => bySide.get(id + ',' + side)};
  }
  function bindRoom(index,body,roomField,field,firstMatte){
    const response=convexRoomReturn(room,index,body,field,roomField.exteriorMattes,room.media[0],roomExchanges,
      airGeometry?.commonInterior?.room,airGeometry?.commonInterior?.obstacles ?? nativeObstacles());
    if(!response)return;
    // Every material side consumes the same absorption comparison. Bind it
    // while the scene owns the inputs, before any observation can request it.
    roomField.settledAbsorption?.();
    return {...materialSides(roomField,response.onRoomSurface),wax:field,response,...(firstMatte?{firstMatte}:{})};
  }
  const transfer = {
    get exteriorMotion() {
      if (exteriorMotion === undefined) exteriorMotion = prepareExteriorMotion(room, primitives, passiveFeedback, airGeometry && (airGeometry.exteriorMotion ??= {})) ?? null;
      return exteriorMotion;
    },
    exteriorLayers() {
      if (layers !== undefined) return layers;
      const pair=transfer.exteriorMotion?.nestedTerminals;
      const cache=airGeometry?.exteriorMotion;
      const compile = (scene, kernel, geometry) =>
        continuousTransfer(scene, kernel, { ...geometry, stripMeasures }, exchanges);
      const kernels = (savedKernel.exteriorKernels ??= { front: {}, back: {} });
      layers=prepareExteriorLayers(room,pair,cache ?? {},compile,transfer.exteriorMotion,pupils,kernels) ?? null;
      return layers;
    },
    firstScatteredAir() { return enclosedAir()?.firstScatteredAir(); },
    // Reuse the stationary interior for the whole exterior translation.
    // The signed rate controls variation on every subinterval, including
    // light which returns after redistributions or arbitrary redirects.
    exteriorSweep(id, from, to) {
      const change = transfer.exteriorMotion?.between(id, from, to);
      if (!change?.sweep.rate) return;
      const collect = transfer.roomResponse()?.roomField.settledAbsorption?.()?.exteriorVariation;
      if (!collect) return;
      const { rate, peak } = change.sweep;
      return {
        ...change.sweep,
        box: change.box,
        variation(a = 0, b = 1) {
          if (!(a >= 0 && b >= a && b <= 1 && Number.isFinite(a) && Number.isFinite(b))) return;
          const width = a === b ? 0 : add(I(b), I(-a))[1];
          const apply = row => collect(row.map(x => width && x ? mul(I(x), I(width))[1] : 0), peak);
          return { gained: apply(rate.gained), lost: apply(rate.lost) };
        },
      };
    },
    roomResponse() {
      if (room.solids?.length === 0) {
        if (response) return response;
        if (room.roundedBoxes.some(b => b.material?.kind === 'dielectric'))
          return response = transfer.jointRoom();
        const roomField = transfer.glossyRoomFeedback()?.withPaneReflection()?.withExteriorMattes();
        if (!roomField?.settledAbsorption?.()) return;
        return response = { roomField, surfaces:roomField.surfaces, surface:roomField.surface };
      }
      if (room.solids?.length !== 1) return;
      return (response ??= transfer.jointRoom(0) ?? transfer.scatteringRoom(0));
    },
    roomFlights() {
      if (flights !== undefined) return flights;
      const field = transfer.roomResponse();
      if (!field) return flights = null;
      return flights = roomAirFlight(room, nativeObstacles(),
        field, transfer.firstScatteredAir(), room.solids.length ? transfer.scatteringSolid(0)?.faces : undefined) ?? null;
    },
    // The enclosure includes histories through either interior dielectric.
    enclosedMaterialBounds(id, side) {
      return transfer.roomResponse()?.surface(id, side);
    },
    jointRoom(index) {
      if(jointRooms.has(index))return jointRooms.get(index);
      const body=room.solids.length ? transfer.scatteringSolid(index) : undefined;
      if(room.solids.length && !body)return;
      const roomField=transfer.glossyRoomFeedback()?.withPaneReflection()?.withExteriorMattes();
      const outdoor=roomField?.exteriorMattes;
      if(!outdoor)return;
      const balls=room.roundedBoxes.filter(b=>b.material?.kind==='dielectric');
      if(balls.length>1 || (!body && !balls.length))return;
      const [glass]=balls;
      const external=outdoor.window.withDirectEmitters();
      if(!external)return;
      const input=jointDielectricSource(room,index,body,external,{
        matte:outdoor.matteIngress(),air:transfer.firstScatteredAir(),
        laterMattes:outdoor.laterMatteIngress(false),laterAir:outdoor.laterAirIngress(false)
      });
      if(!input)return;
      if(!body && !roomField.settledAbsorption?.())return;
      const field=body ? bindRoom(index,body,roomField,input.wax)
        : materialSides(roomField,sphereRoomSides(room,nativeObstacles()));
      if(!field)return;
      if(glass){
        field.glass=sphereMaterialResponse(glass,input.source,input.drives);
        if(!field.glass)return;
      }
      jointRooms.set(index,field);
      return field;
    },
    scatteringRoom(index) {
      if(solidRooms.has(index))return solidRooms.get(index);
      const body=transfer.scatteringSolid(index);
      if(!body)return;
      const roomField=transfer.glossyRoomFeedback()?.withPaneReflection()?.withExteriorMattes();
      const outdoor=roomField?.exteriorMattes;
      const external=outdoor?.window.withDirectEmitters(),wax=external&&body.withWindow(external);
      const bind=(field,firstMatte)=>bindRoom(index,body,roomField,field,firstMatte);
      const tagged=wax&&bind(wax);
      if(tagged){
        let withMattes;
        tagged.withMatteIngress=()=>{
          if(withMattes)return withMattes;
          const first=withFirstDielectricSource(room,index,body,wax,external,outdoor.matteIngress());
          if(!first)return;
          withMattes=bind(first.combined,{...first,fromMatte:first.component});
          if(!withMattes)return;
          let withAir;
          withMattes.withFirstAir=()=>{
            if(withAir)return withAir;
            const air=transfer.firstScatteredAir();
            if(!air)return;
            const added=withFirstDielectricSource(room,index,body,first.combined,first.source,air);
            if(!added)return;
            const settled=bind(added.combined,withMattes.firstMatte);
            if(settled){
              const glass=room.roundedBoxes.find(b=>b.material?.kind==='dielectric'&&b.halfSize.every(x=>x===b.radius));
              const sphere=sphereMaterialResponse(glass,added.source,{matte:first.sphere,air:added.sphere});
              const laterFields=new Map();
              withAir={...settled,firstAir:added,glass:sphere,withLaterMattes({jointFlights=false,resolvedBoundaries=false}={}){
                const key=Number(!!jointFlights)+2*Number(!!resolvedBoundaries);
                if(laterFields.has(key))return laterFields.get(key);
                const service=outdoor.laterMatteIngress(jointFlights,resolvedBoundaries);
                const later=service&&withFirstDielectricSource(room,index,body,added.combined,added.source,service);
                if(!later)return;
                const extended=bind(later.combined,withMattes.firstMatte);
                if(extended){
                  const drives={matte:first.sphere,air:added.sphere,laterMattes:later.sphere};
                  const afterAir=new Map();
                  laterFields.set(key,{...extended,firstAir:added,laterMattes:later,
                    glass:sphereMaterialResponse(glass,later.source,drives),withLaterAir({oblique=false}={}){
                      if(afterAir.has(oblique))return afterAir.get(oblique);
                      const service=outdoor.laterAirIngress(oblique);
                      const volume=service&&withFirstDielectricSource(room,index,body,later.combined,later.source,service);
                      if(!volume)return;
                      const next=bind(volume.combined,withMattes.firstMatte);
                      if(next)afterAir.set(oblique,{...next,firstAir:added,laterMattes:later,laterAir:volume,
                        glass:sphereMaterialResponse(glass,volume.source,{...drives,laterAir:volume.sphere})});
                      return afterAir.get(oblique);
                    }});
                }
                return laterFields.get(key);
              }};
            }
            return withAir;
          };
          return withMattes;
        };
        solidRooms.set(index,tagged);
      }
      return solidRooms.get(index);
    },
    scatteringSolid(index) {
      if(!Number.isInteger(index)||!room.solids?.[index])return;
      if(!solidResponses.has(index)){
        const slots=(savedKernel.convexSolids??=[]);
        slots.length=room.solids.length;
        solidResponses.set(index,convexVolumeReturn(room.solids[index],slots[index]??={}));
      }
      return solidResponses.get(index);
    },
    get geometry() {
      return primitives();
    },
    get collisionFeedback() {
      return passiveFeedback();
    },
    scatteredAperture: airEntry,
    paneMirrorReturn({emitter,aperture,reflector}) {
      if(![emitter,aperture,reflector].every(Number.isInteger))return;
      const key=[emitter,aperture,reflector].join(',');
      if(!specularPairs.has(key)){
        const shared=airGeometry && (airGeometry.panePairs??=new Map());
        const prior=shared?.get(key);
        const op=prior?prior.withPower(room.rectangles[emitter].emission[0].rgb):
          paneReturnSupply(room,emitter,aperture,reflector,()=>windowEntry(emitter,aperture));
        if(!prior && op)shared?.set(key,op);
        specularPairs.set(key,op);
      }
      return specularPairs.get(key);
    },
    paneReturnAtMaterial(relation, index) {
      const response = transfer.paneMirrorReturn(relation);
      if (!response || !passiveFeedback()) return;
      return passiveMaterialCollection(primitives().shapes[index]?.m, response.firstReflectionUpper);
    },
    firstFlight({emitter,aperture}) {
      if(!Number.isInteger(emitter) || !Number.isInteger(aperture))return;
      const key=emitter+','+aperture;
      if(!windowFlights.has(key)){
        const e=windowEntry(emitter,aperture);
        windowFlights.set(key,e?.bind(room.rectangles[emitter].emission[0].rgb));
      }
      return windowFlights.get(key);
    },
    get firstFlightWork(){
      const c=coreCache;
      return {nativeBuilt:c?.built??0,nativeReused:c?.reused??0,boundsBuilt:c?.planeBuild??0,
        boundsReused:c?.planeReuse??0,chambersBuilt:c?.chamberBuild??0,chambersReused:c?.chamberReuse??0};
    },
    get materialResponseWork() {return {...materialWork};},
    get matteProfileWork() {
      return { ...matteGeometry.work };
    },
    directApertureMatte: (relation) => directApertureMatte(room, relation, matteGeometry),
    externalMatteSupply: (receiver, box, side = 1) =>
      externalMatteSupply(room, receiver, box, side, enclosedAir(), matteGeometry),
    diffuseDomainExchange: (first, second) => diffuseDomainExchange(room, first, second),
    externalDiffuseExchange(first, second) {
      const groups = [first, second].map(
        ({ receiver, box, side = 1 }) =>
          externalMatteSupply(room, receiver, box, side, enclosedAir(), matteGeometry)?.fields,
      );
      if (!groups.every(Boolean)) return;
      return diffuseDomainExchange(room, ...groups)?.withAirFeedback();
    },
    diffuseRoomFeedback({ collectiveDonation = false } = {}) {
      const solidBody = (index) => transfer.scatteringSolid(index);
      const direct = (r) => directApertureMatte(room, r, matteGeometry);
      const prepare=()=>roomMatteResponse(room,enclosedAir(),direct,
        {collectiveDonation,solidBody,...materialDomains(),sheetGeometry:sheetRelationships()});
      if(collectiveDonation)return donorTrial??=roomMaterial('collective diffuse',prepare);
      return matteRoom??=roomMaterial('diffuse',prepare);
    },
    glossyRoomFeedback() {
      if(glossyRoom)return glossyRoom;
      if(!room.rectangles.some(s=>s.material?.kind==='glossy'))return transfer.diffuseRoomFeedback();
      return glossyRoom??=roomMaterial('glossy',()=>{
        const laws = new Map();
        for (const [i, sheet] of room.rectangles.entries()) {
          if (sheet.material?.kind !== 'glossy') continue;
          const law = ggxDirectionalMeasure(sheet.material.roughness),
            r = sheet.material.reflectance;
          if (!law || !r || r.length !== 3 || r.some((v) => !Number.isFinite(v) || v < 0 || v > 1)) return;
          laws.set(i, { ...law, coating: r.map((v) => (v ? Math.max(0, mul(I(v), I(law.base))[0]) : 0)) });
        }
        const comparison = {
          ...room,
          rectangles: room.rectangles.map((s, i) =>
            laws.has(i) ? { ...s, material: { kind: 'diffuse', color: laws.get(i).coating } } : s,
          ),
        };
        const domains=materialDomains(), shared={obstacles:domains.physicalObstacles,...pupilScope};
        return roomMatteResponse(
          room,
          enclosedAir(),
          (r) => directApertureMatte(comparison, r, shared),
          { laws,...domains,sheetGeometry:sheetRelationships(),solidBody:index=>transfer.scatteringSolid(index) },
        );
      });
    },
    get enclosedAirSupply() {
      return enclosedAir();
    },
    shadowDomain({ receiver, aperture, emitter, blocker, axis, travel }) {
      const g = primitives();
      return roundedShadowDomain(g, {
        floor: g.shapes[receiver],
        gate: g.shapes[aperture],
        lamp: g.shapes[emitter],
        blocker: g.shapes[blocker],
        axis,
        travel,
      });
    },
    apertureSupport({ receiver, aperture, emitter, axis, travel }) {
      const { shapes } = primitives();
      return movingApertureSupport(shapes[receiver], shapes[aperture], shapes[emitter], axis, travel);
    },
    solarAir({ receiver, aperture, emitter, axis, travel }) {
      const g = primitives();
      return finiteSunAir(g, g.shapes[receiver], g.shapes[aperture], g.shapes[emitter], axis, travel);
    },
    planarSupply({ receiver, aperture, emitter, ...domain }, work = {}) {
      const g = primitives();
      return compileFloorLight(
        g,
        { floor: g.shapes[receiver], gate: g.shapes[aperture], lamp: g.shapes[emitter], ...domain },
        work,
        savedKernel,
      );
    },
    sphere(index, incoming, domain) {
      const g = primitives();
      return prepareContinuousBall(g, g.shapes[index], incoming, domain);
    },
    sphereMomentResponse(index, incoming) {
      return sphereMomentResponse(primitives().shapes[index], incoming);
    },
  };
  return transfer;
}
