import {interfaceEnvelope,interfaceFlights} from './interface-envelope.js';
// Pull back an incident field on an exterior region to the whole sphere.
// The impact parameter, internal chord length and Fresnel coefficient are
// invariant on every return of the homogeneous ball. No inverse image roots.
import {along,cross,dot,minus,reflect,times,unit} from './region-geometry.js';
import {solidChordField} from './solid-chord-field.js';
import {angularReturn} from './angular-return.js';
import {prepareSphereOrbit} from './sphere-orbit-field.js';
import {bindSolidRoom,chordPreparation,prepareSolidReturn,registeredRadianceBound} from './solid-return-field.js';
import {convexInteriorFields,opposedInteriorPairs} from './convex-interior-field.js';
import {sphereRoomApertures} from './sphere-room-apertures.js';
import {encloseSphereReturns} from './sphere-return-family.js';
import {sourceSpherePorts,recolorSpherePorts} from './source-sphere-port.js';
import {sphereAirChord} from './sphere-air-chord.js';
import {sphereOutgoingField} from './sphere-outgoing-field.js';
import {pairScene} from './sphere-pair.js';
import {sphereMeridian} from './sphere-meridian.js';
import {sphereTerminalCones} from './sphere-terminal-cones.js';
import {packedGlazedEnclosures} from './glazed-enclosures.js';
import {sharedExteriorSpan} from './sphere-exterior-span.js';
import {planeHit,prepareExteriorSources,support} from './exterior-source-field.js';

const count=(w,k)=>{if(w)w[k]=(w[k]??0)+1;};
const zero=()=>[0,0,0];
const product=(a,b)=>a.map((v,k)=>v*b[k]);
export function fresnel(eta,c,ct){
  if(eta===1)return 0;
  return .5*(((eta*c-ct)/(eta*c+ct))**2+((c-eta*ct)/(c+eta*ct))**2);
}
export function sphereMaterial(s,sigma){
  const ior=s.mat[3],eta=1/ior;
  return {id:s.i,center:s.c,radius:s.r,ior,sigma,
    angularReturn:cosine=>angularReturn(s.r,ior,sigma,cosine),
    incidence(point,d,work,normal=unit(minus(point,s.c)),absorption=true){
      count(work,'sphereIncidences');
      const c=Math.min(1,Math.max(0,-dot(normal,d)));
      const ct2=1-eta*eta*(1-c*c),reflected=reflect(d,normal);
      if(ct2<=0)return {point,reflected,R:1};
      const ct=Math.sqrt(ct2),R=fresnel(eta,c,ct);
      const inside=along(times(d,eta),normal,eta*c-ct);
      const length=2*s.r*ct,loss=absorption?sigma.map(v=>Math.exp(-v*length)):undefined;
      return {point,normal,reflected,R,ct,c,inside,length,loss};
    },
    exit(incident,point,inside,work){
      count(work,'sphereChordMaps');
      const q=along(point,inside,incident.length),n=unit(minus(q,s.c));
      // Every chord stays in this meridian. Recompose from its conserved
      // impact parameter so roundoff in a long grazing orbit cannot grow.
      if(!incident.orbit){
        count(work,'sphereOrbitFrames');
        const k=cross(incident.normal,incident.inside);
        incident.orbit={axis:unit(k),sine:Math.hypot(...k)};
      }
      const {axis,sine}=incident.orbit,tangent=cross(axis,n);
      return {point:along(s.c,n,s.r),d:along(times(n,incident.c),tangent,sine*ior),
        internal:along(times(n,-incident.ct),tangent,sine)};
    }};
}
function mediumParameters(bank,layout){
  const media=[];
  for(let j=0;j<layout.mediumCount;j++){
    const base=bank[4*(layout.mediumBase+j)],at=4*base;
    media.push({base,owner:bank[at+3],faces:bank[at+11],scatter:bank[at+16]>0,
      c:Array.from(bank.subarray(at,at+3)),half:Array.from(bank.subarray(at+4,at+7)),
      sigma:Array.from(bank.subarray(at+8,at+11))});
  }
  return media;
}
// A signed separating plane need only enclose this ball and the finite gate.
// For uncertain planes the two actual endpoints are tested on each read.
function approach(s,region,shapes){
  const gate=region.gate;
  if(support(s,region.n,gate.c)[1]>=-1e-5)return;
  const lo=s.c.map((v,k)=>Math.min(v-s.r,gate.lo[k])),hi=s.c.map((v,k)=>Math.max(v+s.r,gate.hi[k]));
  const possible=[];
  for(const b of shapes){
    if(s===b || b===gate || support(b,region.n,gate.c)[0]>1e-5)continue;
    if(b.lo.some((v,k)=>v>hi[k]+1e-5 || b.hi[k]<lo[k]-1e-5))continue;
    if(!b.r && b.v.every(p=>dot(region.n,minus(p,gate.c))===0) &&
        gate.sides.some((side,i)=>b.v.every(p=>dot(side,minus(p,gate.v[i]))<=0)))continue;
    if(!b.r){
      const [a,z]=support(s,b.n,b.c),[g,h]=support(gate,b.n,b.c);
      if(Math.min(a,g)>1e-5 || Math.max(z,h)<-1e-5)continue;
    }
    possible.push(b);
  }
  return {possible,at(p,d,work,known){
    if(!known)count(work,'gateSupportTests');
    if(dot(region.n,d)<=0)return;
    const h=known??planeHit(gate,p,d);
    if(!h)return;
    const end=along(p,d,h.t);
    if(!region.accepts(end,d))return;
    for(const b of possible){
      count(work,'approachTests');
      if(p.some((v,k)=>Math.min(v,end[k])>b.hi[k]+1e-5 || Math.max(v,end[k])<b.lo[k]-1e-5))continue;
      if(!b.r){
        const a=dot(b.n,minus(p,b.c)),z=dot(b.n,minus(end,b.c));
        if(Math.min(a,z)>1e-6 || Math.max(a,z)<-1e-6)continue;
      }
      count(work,'uncertainGateSegments');return;
    }
    return h;
  }};
}
function externalExtinction(s,region,media,shapes,displaced){
  const gate=region.gate,absorber=media[s.mediumIndex],sigma=zero();
  for(const [j,m] of media.entries()){
    if(m===absorber)continue;
    if(m.owner>=0 || m.faces){
      const bodies=m.owner>=0?[shapes[m.owner]]:shapes.filter(b=>b.mediumIndex===j);
      if(!bodies.length || bodies.some(b=>support(b,region.n,gate.c)[1]>0))return;
      // The approach proof excludes their boundaries. Verify that the
      // emitting ball starts outside the other volume.
      if(!s.c.some((v,k)=>v+s.r<m.c[k]-m.half[k] || v-s.r>m.c[k]+m.half[k]))return;
      continue;
    }
    const low=m.c.map((v,k)=>v-m.half[k]),high=m.c.map((v,k)=>v+m.half[k]);
    const outer=support({r:0,v:Array.from({length:8},(_,i)=>low.map((v,k)=>i&(1<<k)?high[k]:v))},region.n,gate.c);
    if(outer[0]>0 || outer[1]>0)return;
    if(s.c.some((v,k)=>v-s.r<low[k] || v+s.r>high[k]) ||
        gate.v.some(p=>p.some((v,k)=>v<low[k] || v>high[k])) || !displaced?.get(j)?.includes(absorber.base))return;
    m.sigma.forEach((v,k)=>sigma[k]+=v);
  }
  return sigma;
}
function bindRegion(glass,region,entry,sigma,chord){
  const gate=region.gate,maxSource=Math.max(...region.lights.flatMap(s=>s.rgb.map((v,k)=>v*Math.max(1,gate.mat[k]))));
  function incoming(p,d,work){
    count(work,'gateSupportTests');
    const aperture=planeHit(gate,p,d);
    if(!aperture || dot(region.n,d)<=0)return zero();
    const h=entry.at(p,d,work,aperture);
    if(!h || !sigma)return; // uncertain transport is never reported as darkness
    const q=along(p,d,h.t),source=region.read(q,d,work,true);
    const c=Math.min(1,Math.abs(dot(gate.n,d))),eta=1/gate.mat[3];
    const R=fresnel(eta,c,Math.sqrt(Math.max(0,1-eta*eta*(1-c*c))));
    count(work,'paneIncidences');
    const T=(1-R)/(1+R);
    return source.map((v,k)=>v*gate.mat[k]*T*Math.exp(-h.t*sigma[k]));
  }
  return {...applySphereField(glass,incoming,maxSource,chord),quantity:'window-transmitted emission',
    region,approach:entry,externalSigma:sigma};
}
export function applySphereField(glass,incoming,maxSource,chord){
  return {glass,incoming,
    evaluate(point,view,{tolerance=1e-8,work}={}){
      if(!(tolerance>0 && Number.isFinite(tolerance)))throw RangeError('Positive radiance tolerance required');
      const n=unit(minus(point,glass.center)),wo=unit(view);
      if(!view.some(v=>v!==0) || dot(wo,n)<0 || Math.abs(Math.hypot(...minus(point,glass.center))-glass.radius)>1e-6)return;
      const curve=glass.incidence(point,times(wo,-1),work);
      const r=incoming(point,curve.reflected,work);
      if(!r)return;
      const reflected=times(r,curve.R),radiance=reflected.slice();
      let transmitted=zero(),terms=0,tail=0;
      if(curve.R<1){
        let p=point,d=curve.inside,w=times(curve.loss,(1-curve.R)**2);
        const ratio=times(curve.loss,curve.R);
        for(;;){
          tail=maxSource*Math.max(...w.map((v,k)=>v/(1-ratio[k])));
          if(tail<=tolerance)break;
          if(chord && !chord(p,d,work))return;
          const e=glass.exit(curve,p,d,work),l=incoming(e.point,e.d,work);
          if(!l)return;
          const contribution=product(w,l);
          if(terms===0)transmitted=contribution;
          for(let k=0;k<3;k++)radiance[k]+=contribution[k];
          p=e.point;d=e.internal;w=product(w,ratio);terms++;
        }
      }
      return {radiance,reflected,transmitted,terms,tail};
    }};
}
// This is the same preparation entry used at field installation and by a
// non-camera consumer. The last field is optional and only immutable laws
// with identical operands may survive an authored edit.
export function prepareRegionTransport(shapes,bank,layout,displaced,work={},prior,facetField,sphereApertures){
  const exterior=prepareExteriorSources(shapes,work,prior),media=mediumParameters(bank,layout);
  for(const alternatives of exterior.regions.values())for(const region of alternatives){
    region.vacuum=media.every(m=>{
      if(m.owner>=0)return support(shapes[m.owner],region.n,region.gate.c)[1]<=0;
      if(m.faces){
        const faces=shapes.filter(b=>b.mediumIndex===media.indexOf(m));
        return faces.length && faces.every(b=>support(b,region.n,region.gate.c)[1]<=0);
      }
      return dot(region.n,minus(m.c,region.gate.c))+m.half.reduce((v,h,k)=>v+h*Math.abs(region.n[k]),0)<=0;
    });
  }
  const spheres=new Map(),responses=new Map(),chords=new Map(),meridians=new Map(),terminals=new Map();
  let boxes,solids,roomBound,roomInterfaces,ceilings;
  const forwardSpheres=new Map(),ambientSource=media.find(m=>m.owner<0 && !m.faces);
  let flights;
  function preparedFlights(){
    return flights??=interfaceFlights(shapes,media,(from,gate,to,reflected)=>{
      // A plane reflection unfolds to a straight segment in either direction.
      // Apply the same finite-aperture mask to light entering or leaving glass.
      if(from.r>0 && forwardSpheres.get(from.i)?.roomApertures().excludes(gate,to,reflected))return true;
      return to.r>0 && forwardSpheres.get(to.i)?.roomApertures().excludes(gate,from,reflected);
    });
  }
  function sharedInterfaces(bound,windows){
    if(roomInterfaces===undefined){
      ceilings??=windows?.receiverCeilings(shapes,bank);
      roomInterfaces=interfaceEnvelope(shapes,media,[0,1,0],Math.PI/2,bound,displaced,preparedFlights())??null;
      if(roomInterfaces){
        work.feedbackStates=(work.feedbackStates??0)+roomInterfaces.work.states;
        work.feedbackConnections=(work.feedbackConnections??0)+roomInterfaces.work.connections;
        work.feedbackRelaxations=(work.feedbackRelaxations??0)+roomInterfaces.work.relaxations;
      }
    }
    return roomInterfaces;
  }
  for(const s of shapes){
    const m=media[s.mediumIndex];
    if(s.r<=0 || s.kind!==3 || !m || m.owner!==s.i || m.scatter)continue;
    const key=JSON.stringify([s.i,s.c,s.r,s.mat[3],m.sigma]);
    let glass=prior?.spheres.get(s.i);
    if(glass?.key!==key){
      glass=sphereMaterial(s,m.sigma);glass.key=key;count(work,'glassLawsBuilt');
    }
    spheres.set(s.i,glass);
    const neighbors=shapes.filter(b=>{
      if(b===s || s.c.some((x,k)=>x+s.r<b.lo[k]-1e-5 || x-s.r>b.hi[k]+1e-5))return false;
      return b.r || Math.abs(dot(b.n,minus(s.c,b.c)))<=s.r*Math.hypot(...b.n)+1e-5;
    });
    meridians.set(s.i,(incident,work)=>sphereMeridian(s,neighbors,incident,work));
    boxes??=packedGlazedEnclosures(shapes);
    terminals.set(s.i,sphereTerminalCones(s,shapes,boxes,prior?.terminals?.get(s.i),work));
    chords.set(s.i,(p,d,work)=>{
      const off=minus(p,s.c),t=-2*dot(off,d);
      if(t<2e-6 || Math.abs(Math.hypot(...off)-s.r)>1e-8){
        count(work,'uncertainInteriorDepartures');return;
      }
      if(s.contactLinks.some(link=>Math.hypot(...minus(p,link.q))<4e-7)){
        count(work,'contactInteriorDepartures');return;
      }
      const q=along(p,d,t);
      if(s.contactLinks.some(link=>Math.hypot(...minus(q,link.q))<4e-7)){
        count(work,'contactInteriorArrivals');return;
      }
      for(const b of neighbors){
        if(!b.r){
          const a=dot(b.n,minus(p,b.c)),z=dot(b.n,minus(q,b.c));
          if(Math.min(a,z)>1e-6 || Math.max(a,z)<-1e-6)continue;
        }
        if(p.some((x,k)=>Math.min(x,q[k])>b.hi[k]+1e-5 || Math.max(x,q[k])<b.lo[k]-1e-5))continue;
        if(!b.r){
          count(work,'interiorPlaneDepthTests');
          const h=planeHit(b,p,d);
          if(!h || h.t>t+1e-9)continue;
        }
        count(work,'uncertainNeighborChords');return;
      }
      count(work,'analyticInteriorHits');
      return {id:s.i,t,face:-4,n:unit(along(off,d,t)),side:1};
    });
    const fields=[];
    for(const alternatives of exterior.regions.values())for(const region of alternatives){
      const entry=approach(s,region,shapes);
      if(!entry)continue;
      const field=bindRegion(glass,region,entry,externalExtinction(s,region,media,shapes,displaced),chords.get(s.i));
      field.spans=new Map();
      if(region.vacuum && region.separate)for(const {ids} of region.groups)for(const id of ids){
        count(work,'sphereCoverageSpanTests');
        const span=sharedExteriorSpan(s,shapes[id],region,shapes);
        if(span)field.spans.set(id,span);
      }
      fields.push(field);
    }
    if(fields.length)responses.set(s.i,fields);
    const outgoing=sphereOutgoingField(s,shapes,boxes,glass,fields,chords.get(s.i),work,prior?.forwardSpheres?.get(s.i),media);
    if(outgoing){
      if(sphereApertures)outgoing.donorAperture=(receiver,box)=>sphereApertures.donor(s.i,receiver,box);
      outgoing.opposedPairs=opposedInteriorPairs(outgoing.solidReflections,shapes,media);
      let interiors;
      const sphereInteriors=new Map();
      outgoing.prepareAngularReturn=(normal,tangent,cosine,options={})=>{
        if(cosine===0 && glass.ior>1){
          // The exact tangent has zero entry transmission in both Fresnel
          // polarisations. The front reflection remains a separate port.
          const component={kind:'zero transmitted return',rgb:zero(),error:zero(),read:zero};
          return {complete:true,quantity:'internal exits',component,stats:{},evaluate:()=>({rgb:zero(),error:zero()})};
        }
        const supplyBound=roomBound??=registeredRadianceBound(shapes,media,bank,layout,work);
        return prepareSphereOrbit(shapes,bank,media,s,normal,tangent,cosine,{...options,supplyBound,displaced,layout,boxes,material:glass});
      };
      outgoing.prepareInteriorResponse=(domain,options)=>{
        if(!interiors){
          interiors=new Map();
          for(const group of new Set(outgoing.solidReflections.values())){
            const faces=group.ids.map(id=>shapes[id]),m=media[faces[0].mediumIndex];
            if(faces.some(f=>f.mat[3]!==faces[0].mat[3]) || shapes.some(s=>!group.ids.includes(s.i) && !m.c.some((v,k)=>
              s.lo[k]>v+m.half[k]+1e-6 || s.hi[k]<v-m.half[k]-1e-6)))continue;
            for(const id of group.ids)interiors.set(id,faces);
          }
        }
        const supplyBound=roomBound??=registeredRadianceBound(shapes,media,bank,layout,work);
        if(!supplyBound)return {reason:'unbounded registered supply'};
        const incident=domain.surface===s.i,faces=interiors.get(domain.surface);
        if(!faces && !incident)return;
        const chords=options.bindRoom || incident?chordPreparation():undefined;
        const response=incident?{ball:s,legs:[],stats:{},tolerance:options.tolerance,remainder:0}:
          prepareSolidReturn(faces,media[faces[0].mediumIndex],bank,domain,{...options,supplyBound,chords});
        response.supplyBound=supplyBound;
        response.exteriorPortBound=(from,targets)=>{
          const operator=sharedInterfaces(supplyBound,outgoing.preparedMaterials?.windows);
          if(!operator || !from.length)return supplyBound;
          let ceiling=Math.max(...ambientSource.chordSourceMax);
          for(const target of targets){
            for(const previous of from)ceiling=Math.max(ceiling,...operator.bound(previous,target,false));
          }
          return Math.min(supplyBound,ceiling*(1+1e-8)+1e-10);
        };
        response.boundSphereTail=(target,normal,tilt,cosines,skip)=>{
          if(target!==s)return;
          return outgoing.encloseReturnFamily(normal,tilt,cosines,skip,true);
        };
        return options.bindRoom || incident?bindSolidRoom(response,faces??[],shapes,media,displaced,bank,domain,interiors,boxes,chords,sphereInteriors):response;
      };
      let sourcePorts, relayApertures;
      // One physical relation per sphere and finite planar relay. Camera
      // pose, Fresnel order and incident spectrum are absent from its domain.
      outgoing.roomApertures=()=>relayApertures??=sphereRoomApertures(s,shapes,sphereApertures);
      outgoing.prepareSourcePorts=(base,gain)=>sourcePorts??=base?recolorSpherePorts(base,s,shapes,gain):sourceSpherePorts(outgoing,shapes,media,bank);
      outgoing.encloseReturnFamily=(normal,tilt,cosines,skip,allPlanes=false)=>{
        if(!outgoing.prepareAmbient() || media[s.mediumIndex].scatter)return;
        const bound=roomBound??=registeredRadianceBound(shapes,media,bank,layout,work);
        if(!bound)return;
        ceilings??=outgoing.preparedMaterials?.windows?.receiverCeilings(shapes,bank);
        // All incident ray families can share the unrestricted directed
        // interface operator. A requested meridian band can tighten it.
        const envelope=allPlanes?sharedInterfaces(bound,outgoing.preparedMaterials?.windows):
          interfaceEnvelope(shapes,media,unit(normal),tilt,bound,displaced,preparedFlights());
        const result=encloseSphereReturns(s,shapes,media[s.mediumIndex],ambientSource,normal,tilt,cosines,skip,bound,envelope,!allPlanes,outgoing.roomApertures());
        if(result && ceilings)result.materialCeilings=ceilings;
        return result;
      };
      outgoing.prepareSolidSources=()=>solids??=convexInteriorFields(shapes,media,bank);
      let ambient,solidChords;
      outgoing.prepareSolidChords=()=>solidChords??=solidChordField(outgoing.solidReflections,shapes,media,bank);
      outgoing.prepareAmbient=(counts={})=>{
        if(ambient===undefined)ambient=sphereAirChord(s,shapes,media,displaced,bank,counts)??null;
        return ambient;
      };
      outgoing.hasScattering=media.some(m=>m.scatter);
      outgoing.complete=layout.mediumCount===1 && spheres.size===1 && !s.emissive && !s.contactLinks.length &&
        outgoing.interiorClear && shapes.every(b=>b===s || !b.r && b.kind===0 && b.emissionOnly);
      if(outgoing.complete){
        // A caller of the settled field needs only a position and view.
        // The certificate above binds every terminal to its emission or zero.
        outgoing.radiance=(p,view,w)=>outgoing.surface(p,view,leg=>
          leg.hit.id<0 || leg.hit.side?[0,0,0]:shapes[leg.hit.id].emission,undefined,w);
      }
      forwardSpheres.set(s.i,outgoing);
    }
  }
  const pair=pairScene(shapes,{spheres,sources:exterior.sources},layout);if(pair)count(work,'pairFieldsBuilt');
  return {...exterior,sphereApertures,spheres,responses,meridians,terminals,forwardSpheres,pair,facetField,hit(p,d,owner,work){
    const exit=facetField?.charts.get(owner)?.hit(p,d);
    if(exit){count(work,'worldChordHits');return exit;}
    for(const region of exterior.regions.get(owner)??[]){
      if(region.accepts(p,d)){
        count(work,'exteriorRegionHits');
        return region.read(p,d,work);
      }
    }
    if(spheres.has(owner)){
      const s=shapes[owner],off=minus(p,s.c);
      if(dot(off,d)<0)return chords.get(owner)(p,d,work);
      if(Math.abs(Math.hypot(...off)-s.r)>1e-7 ||
          s.contactLinks.some(link=>Math.hypot(...minus(p,link.q))<4e-7))return;
      const terminal=terminals.get(owner).read(p,d,work);
      if(terminal)return terminal;
      for(const response of responses.get(owner)??[]){
        const h=response.approach.at(p,d,work);
        if(h){count(work,'sphereGateHits');return h;}
      }
    }
  }};
}
