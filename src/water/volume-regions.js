// Select affine trial spaces from occupied geometry and the incoming field.
// A footprint edge adds freedom on either side. It supplies no velocity,
// impulse, or prescribed direction of escape.
import { contains, cross, dot, length, normalise, plus, scale, signedDistance, sub } from './geometry.js';
import { incomingRemainder, reprojectRemainder } from './volume-shear.js';
import { profileKnots } from './volume-profile.js';
import { axes } from './volume-moments.js';
import { motionCoordinates, ownerFromShapes, shapeOrder, contactRows, volumeOwner, volumeTopology } from './volume-domain.js';
import { canonicalSupports, cutGroup, wholeSources } from './volume-support.js';
import { exact, mulQ, subQ } from '../authored-scalar.js';

function gradientOf(input) {
  return input.gradient ?? axes.map((_,i)=>axes.map(e=>cross(input.angularVelocity ?? [0,0,0],e)[i]));
}

function at(field,p) {
  const r=sub(p,field.center);
  return plus(field.velocity,field.gradient.map(row=>dot(row,r)));
}

export function sameField(a,b) {
  if(a===b) return true;
  if(!a.gradient.every((row,i)=>row.every((v,j)=>v===b.gradient[i][j]))) return false;
  if(a.center.every((v,i)=>v===b.center[i]) || a.gradient.every(row=>row.every(v=>v===0)))
    return a.velocity.every((v,i)=>v===b.velocity[i]);
  // Compare affine intercepts as the exact dyadics represented by the
  // inputs. A rounded evaluation at a far-away center can erase a slip.
  function intercept(f) {
    return f.intercept ??= f.gradient.map((row,i)=>row.reduce((v,g,k)=>
      g ? subQ(v,mulQ(exact(g),exact(f.center[k]))) : v,exact(f.velocity[i])));
  }
  const l=intercept(a),r=intercept(b);
  return l.every((v,i)=>v.n===r[i].n && v.d===r[i].d);
}

function components(parts,linked) {
  const seen=new Set(), groups=[];
  for(const part of parts) {
    if(seen.has(part)) continue;
    const group=[part]; seen.add(part);
    for(const p of group) for(const q of p.adjacent) if(!seen.has(q) && linked(p,q)) {
      seen.add(q); group.push(q);
    }
    groups.push(group);
  }
  return groups;
}

function footprintPlanes(patches) {
  const sheets=[];
  for(const {polygon,face,normal,other,tolerance} of patches) {
    let sheet=sheets.find(s=>s.other===other && dot(s.normal,normal)>0 &&
      polygon.every(p=>Math.abs(dot(s.normal,sub(p,s.origin)))<=s.tolerance+tolerance));
    if(!sheet) {
      sheet={other,normal,origin:polygon[0],polygons:[],faces:new Set(),tolerance}; sheets.push(sheet);
    }
    sheet.polygons.push(polygon); sheet.faces.add(face);
  }
  const planes=[];
  for(const {normal,polygons,faces,tolerance} of sheets) {
    // A transverse cut needs the supporting line of a perimeter edge,
    // even if that line contains several disjoint boundary segments.
    // Cancel oppositely directed interior spans, including T junctions.
    const lines=[];
    for(const ring of polygons) {
      let signedArea=0;
      for(let i=1;i+1<ring.length;i++)
        signedArea+=dot(normal,cross(sub(ring[i],ring[0]),sub(ring[i+1],ring[0])));
      if(!signedArea) continue;
      for(const [i,p] of ring.entries()) {
        const q=ring[(i+1)%ring.length], edge=sub(q,p), span=length(edge);
        if(span<=tolerance) continue;
        let line=lines.find(l=>Math.abs(dot(l.normal,sub(p,l.origin)))<=tolerance &&
          Math.abs(dot(l.normal,sub(q,l.origin)))<=tolerance);
        if(!line) {
          const tangent=scale(edge,1/span);
          line={origin:p,tangent,normal:normalise(cross(tangent,normal)),events:[]};
          lines.push(line);
        }
        const lo=dot(line.tangent,sub(p,line.origin)),hi=dot(line.tangent,sub(q,line.origin));
        const sign=Math.sign(signedArea)*Math.sign(hi-lo);
        line.events.push([Math.min(lo,hi),sign],[Math.max(lo,hi),-sign]);
      }
    }
    for(const line of lines) {
      const events=line.events.sort((a,b)=>a[0]-b[0]);
      let depth=0;
      for(let i=0;i<events.length;) {
        const t=events[i][0];
        do { depth+=events[i++][1]; } while(i<events.length && events[i][0]-t<=tolerance);
        if(depth && i<events.length) {
          const plane={points:[line.origin],normal:line.normal};
          if([...faces].some(f=>f.points.some(p=>signedDistance(plane,p)<-tolerance) &&
              f.points.some(p=>signedDistance(plane,p)>tolerance))) planes.push(plane);
          break;
        }
      }
    }
  }
  return planes;
}

function traceSlip(a,b,polygon,normal) {
  if(sameField(a,b)) return 0;
  const delta=sub(a.velocity,b.velocity),origin=sub(a.center,b.center);
  const atOrigin=delta.map((v,i)=>v-dot(b.gradient[i],origin));
  const gradient=a.gradient.map((row,i)=>sub(row,b.gradient[i]));
  return Math.max(...polygon.map(p=>{
    const r=sub(p,a.center),jump=atOrigin.map((v,i)=>v+dot(gradient[i],r));
    const slip=length(cross(normal,jump));
    return slip>64*Number.EPSILON*length(jump) ? slip : 0;
  }));
}

// A pair segment crossing a patch has both endpoints within R of its
// plane and all its supporting edge half-spaces. These planes select
// possible additional coordinates without assigning a velocity or a load.
function rangeBands(patches,radius,field) {
  if(!radius) return [];
  const bands=[];
  for(const {polygon,normal,other,tolerance} of patches) {
    // A normal contact constraint can arrest closure. A tangential jump
    // remains a source of pair work even after the normal traces agree.
    const slip=traceSlip(field,other.field,polygon,normal);
    if(!slip) continue;
    let band=bands.find(b=>dot(b.surface.normal,normal)>0 && polygon.every(x=>
      Math.abs(signedDistance(b.surface,x))<=tolerance));
    if(!band) { band={surface:{points:[polygon[0]],normal},footprints:[]}; bands.push(band); }
    const sides=[];
    for(const [i,p] of polygon.entries()) {
      const edge=sub(polygon[(i+1)%polygon.length],p);
      if(length(edge)<=tolerance) continue;
      let side=normalise(cross(edge,normal));
      if(polygon.some(x=>dot(side,sub(x,p))>tolerance)) side=scale(side,-1);
      sides.push({points:[plus(p,side,radius)],normal:side});
    }
    band.footprints.push({sides,tolerance,slip});
  }
  return bands;
}

function bandSpan(group,{surface,footprints},radius) {
  const vertices=group.flatMap(s=>s.vertices),eps=Math.max(...group.map(s=>s.tolerance));
  const depth=vertices.map(p=>-signedDistance(surface,p));
  const lo=Math.max(0,Math.min(...depth)),far=Math.max(...depth),hi=Math.min(radius,far);
  if(hi-lo<=eps || !footprints.some(({sides,tolerance})=>
    sides.every(side=>vertices.some(p=>signedDistance(side,p)<=tolerance)))) return null;
  return {span:[lo/radius,hi/radius],hasBulk:far-radius>eps};
}

function depthPlane(surface,depth) {
  return {points:[plus(surface.points[0],surface.normal,-depth)],normal:surface.normal};
}

function indexOwners(owners,withRows=true) {
  const first=o=>o.shapes.reduce((a,b)=>shapeOrder(a,b)<=0 ? a : b);
  const key=new Map(owners.map(o=>[o,first(o)]));
  owners.sort((a,b)=>Number(b.water)-Number(a.water) || shapeOrder(key.get(a),key.get(b)));
  let size=0;
  owners.forEach((o,i)=>{o.id=i; o.offset=size; size+=o.modes.length;});
  return {owners,size,topology:volumeTopology(owners,size,withRows)};
}

function restricted(source,shapes) {
  if(source.shapes.length===shapes.length && shapes.every(s=>source.shapes.includes(s))) return source;
  const field=source.field;
  const owner=ownerFromShapes({id:source.id,free:source.free},source.water,source.density,0,shapes);
  const motion=source.water ? {gradient:field.gradient} : {angularVelocity:scale(source.incoming.slice(3,6),1/source.length)};
  owner.incoming=motionCoordinates(owner,{velocity:at(field,owner.center),...motion});
  owner.field=field; owner.material=source.material;
  if(source.remainder) {
    const part=reprojectRemainder(owner,source.remainder);
    owner.field={center:owner.center,velocity:plus(at(field,owner.center),part.dv),gradient:field.gradient.map((row,i)=>plus(row,part.dg[i]))};
    owner.incoming=motionCoordinates(owner,owner.field);
    owner.remainder=part.remainder;
  }
  return owner;
}

export function motionDomains(water,solids,density,regionLimit,enrich=true,motions,radius=0,profile) {
  if(!Number.isSafeInteger(regionLimit) || regionLimit<1) throw RangeError('Expected a positive region limit.');
  const groups=new Map(), amounts=new Map(), seeds=[];
  for(const [inputs,fluid] of [[water,true],[solids,false]]) for(const input of inputs) {
    if(groups.has(input.id)) throw RangeError('Duplicate material owner.');
    groups.set(input.id,[]);
    const records=fluid && input.regions!==undefined ? input.regions : [input];
    if(!Array.isArray(records) || !records.length || (input.regions!==undefined && input.parts!==undefined))
      throw RangeError('Water needs occupied parts or retained motion regions.');
    for(const region of records) {
      const source=region===input ? input : {...region,id:input.id,density:input.density,center:input.center,axes:input.axes};
      const o=volumeOwner(source,fluid,density,0);
      amounts.set(input.id,(amounts.get(input.id) ?? 0)+o.volume);
      o.material=input.id;
      for(const shape of o.shapes) shape.material=input.id;
      const origin=source.velocityOrigin ?? o.center;
      if(!Array.isArray(origin) || origin.length!==3 || !origin.every(Number.isFinite))
        throw RangeError('Expected a finite velocity origin.');
      o.field={center:origin,velocity:o.incoming.slice(0,3),gradient:gradientOf(source)};
      if(source.velocityOrigin!==undefined)
        o.incoming=motionCoordinates(o,{...source,velocity:at(o.field,o.center)});
      if(!motions?.has(input.id)) o.remainder=region[incomingRemainder];
      seeds.push(o);
    }
    if(motions?.has(input.id)) {
      const members=seeds.slice(-records.length), override=motions.get(input.id);
      const field={center:groupCenter(members),gradient:gradientOf(override),velocity:override.velocity ?? [0,0,0]};
      for(const o of members) {
        motionCoordinates(o,override);
        o.incoming=motionCoordinates(o,{...override,velocity:at(field,o.center)});
        o.field=field;
      }
    }
  }
  let data=indexOwners(seeds,false);
  const wet=data.topology.parts.filter(p=>p.owner.water);
  const islands=components(wet,(p,q)=>q.owner.water && p.owner.density===q.owner.density && p.owner.remainder===q.owner.remainder && sameField(p.owner.field,q.owner.field));
  function supportOwner(source,shapes) {
    return restricted(source,canonicalSupports(shapes));
  }
  const bodies=islands.map(g=>supportOwner(g[0].owner,g.map(p=>p.shape)));
  bodies.push(...seeds.filter(o=>!o.water).map(o=>supportOwner(o,o.shapes)));
  data=indexOwners(bodies,false);
  const footprints=new Map(data.topology.parts.map(p=>[p.shape,[]]));
  for(const {left,right,polygon,normal,leftFace,rightFace} of data.topology.patches) {
    for(const [p,q,n,face] of [[left,right,normal,leftFace],[right,left,scale(normal,-1),rightFace]]) if(p.owner.water)
      footprints.get(p.shape).push({polygon,face,normal:n,other:q.owner,tolerance:p.shape.tolerance+q.shape.tolerance});
  }
  const owners=[],refinable=new Set(),limitedNormals=new Map();
  let capProfileIndicator=0,limitedProfiles=0;
  for(const source of bodies.filter(o=>o.water)) {
    // A reflex face of the wet exterior already supplies a subdivision
    // through a bend or around a solid. A contact perimeter adds finer
    // freedom only where it crosses the interior of a face on that support.
    const cells=new Map();
    for(const shape of source.shapes) {
      const key=shape.unresolvedPartition ?? shape;
      if(!cells.has(key)) cells.set(key,[]);
      cells.get(key).push(shape);
    }
    let canDivide=cells.size>1,count=0;
    for(const cell of cells.values()) {
      const patches=cell.flatMap(shape=>footprints.get(shape));
      const planes=footprintPlanes(patches), bands=rangeBands(patches,radius,source.field);
      canDivide ||= planes.length>0 || bands.some(b=>bandSpan(cell,b,radius));
      if(!enrich) continue;
      let groups=[cell];
      for(const plane of planes) {
        groups=groups.flatMap(g=>cutGroup(g,plane));
        if(count+groups.length>regionLimit) throw RangeError('Contact geometry exceeds the motion region limit.');
      }
      for(const band of bands) {
        const before=groups,spans=before.map(g=>bandSpan(g,band,radius));
        let reserved=before.length+spans.filter(s=>s?.hasBulk).length;
        groups=[];
        for(const [i,g] of before.entries()) {
          const extent=spans[i];
          reserved-=extent?.hasBulk ? 2 : 1;
          if(!extent) { groups.push(g); continue; }
          const cut=extent.hasBulk ? cutGroup(g,depthPlane(band.surface,radius)) : [g];
          const near=cut.at(-1),rest=cut.slice(0,-1);
          if(!profile) { groups.push(...cut); continue; }
          const eligible=profile.probes.filter(p=>near.some(s=>contains(s,p.point)) && band.footprints.some(f=>
            f.sides.every(side=>signedDistance(side,p.point)<=f.tolerance)));
          const observations=eligible.map(p=>({depth:-signedDistance(band.surface,p.point)/radius,tolerance:p.tolerance}));
          const scale=profile.seconds*profile.rate*density/source.density*Math.max(...band.footprints.map(f=>f.slip));
          const available=regionLimit-count-groups.length-reserved-rest.length;
          const plan=profileKnots(scale,profile.tolerance,observations,available+1,extent.span);
          capProfileIndicator=Math.max(capProfileIndicator,plan.indicator);
          limitedProfiles+=Number(plan.limited);
          let layers=[near];
          for(const u of plan.knots)
            layers=layers.flatMap(layer=>cutGroup(layer,depthPlane(band.surface,u*radius)));
          if(plan.limited) for(const layer of layers) for(const shape of layer) limitedNormals.set(shape,band.surface.normal);
          groups.push(...rest,...layers);
        }
        if(count+groups.length>regionLimit) throw RangeError('Interaction geometry exceeds the motion region limit.');
      }
      count+=groups.length;
      if(count>regionLimit) throw RangeError('Contact geometry exceeds the motion region limit.');
      owners.push(...groups.map(g=>restricted(source,g)));
    }
    if(!enrich) {
      owners.push(source);
      if(canDivide) refinable.add(source);
    }
  }
  owners.push(...bodies.filter(o=>!o.water));
  if(owners.length!==bodies.length || owners.some((o,i)=>o!==bodies[i])) {
    data=indexOwners(owners);
    // A plane can cut the connection between two lobes of a nonconvex amount.
    const connected=components(data.topology.parts.filter(p=>p.owner.water),(p,q)=>q.owner===p.owner);
    if(connected.length>owners.filter(o=>o.water).length)
      data=indexOwners([...connected.map(g=>restricted(g[0].owner,g.map(p=>p.shape))),...owners.filter(o=>!o.water)]);
  } else contactRows(data.topology,data.size);
  for(const o of data.owners) {
    if(o.water && o.shapes.length===1) o.profileNormal=limitedNormals.get(o.shapes[0]);
    const byMaterial=new Map();
    o.portions=wholeSources(o.shapes.flatMap(s=>s.sources ?? [s]));
    for(const [i,shape] of o.portions.entries()) {
      if(!byMaterial.has(shape.material)) byMaterial.set(shape.material,[]);
      byMaterial.get(shape.material).push(i);
    }
    o.shares=new Map();
    for(const [id,indices] of byMaterial) {
      const share=byMaterial.size===1 ? o : ownerFromShapes({id:o.id},true,o.density,0,indices.map(i=>o.portions[i]));
      share.carrier=o; share.material=id; share.indices=indices;
      o.shares.set(id,share); groups.get(id).push(share);
    }
    if(byMaterial.size>1) delete o.material;
  }
  for(const [id,g] of groups) {
    const amount=amounts.get(id);
    const retained=g.reduce((s,o)=>s+o.volume,0);
    if(Math.abs(retained-amount)>4096*Number.EPSILON*amount)
      throw RangeError('Motion region geometry changed the occupied volume.');
  }
  return {...data,groups,refinable,capProfileIndicator,limitedProfiles};
}

export function groupCenter(owners) {
  const origin=owners[0].center, mass=owners.reduce((s,o)=>s+o.mass,0);
  return plus(origin,owners.reduce((s,o)=>plus(s,sub(o.center,origin),o.mass),[0,0,0]),1/mass);
}

export function materialResponse(owners,responses) {
  if(owners.length===1) return responses.get(owners[0]);
  const center=groupCenter(owners), regions=owners.map(o=>responses.get(o));
  const mass=owners.reduce((s,o)=>s+o.mass,0), volume=owners.reduce((s,o)=>s+o.volume,0);
  const total=(key,linear)=>regions.reduce((s,r)=>{
    if(!r[key]) return s;
    const value=linear ? plus(r[key],cross(sub(r.center,center),r[linear])) : r[key];
    return plus(s,value);
  },[0,0,0]);
  return {center,volume,mass,regions,velocity:regions.reduce((s,r)=>plus(s,r.velocity,r.mass/mass),[0,0,0]),
    velocityAt(point) {
      const i=owners.findIndex(o=>o.shapes.some(s=>contains(s,point)));
      return i<0 ? null : regions[i].velocityAt(point);
    },
    ...(regions.some(r=>r.fieldImpulse) ? {fieldImpulse:total('fieldImpulse'),fieldAngularImpulse:total('fieldAngularImpulse','fieldImpulse')} : {}),
    pairImpulseErrorBound:regions.reduce((s,r)=>s+(r.pairImpulseErrorBound ?? 0),0),
    pairAngularImpulseErrorBound:regions.reduce((s,r)=>s+(r.pairAngularImpulseErrorBound ?? 0)+length(sub(r.center,center))*(r.pairImpulseErrorBound ?? 0),0),
    normalImpulse:total('normalImpulse'),pairImpulse:total('pairImpulse'),
    normalAngularImpulse:total('normalAngularImpulse','normalImpulse'),pairAngularImpulse:total('pairAngularImpulse','pairImpulse')};
}
