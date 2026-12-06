// Follow the finite faces of an authored solid in the refracted view. At
// a change of exit face, pull its material edge back to the continuous film
// along the already chosen Snell pencil. Internal reflections use the same
// entry pencil, unfolded against their known planes.
import {spherePatchBundle} from './sphere-pencil-bounds.js';
import {reflectedSheetRegions} from './reflected-sheet-regions.js';
import {paneContinuationEdges,receiverLabel,continuationBoundary} from './pane-continuation-edges.js';
import {dustViewChart,interiorDustChart,exitDustChart} from './dust-view-chart.js';
import {along,cross,dot,minus,plus,reflect,times,unit,nearestSurface} from './region-geometry.js';

const center=poly=>times(poly.reduce(plus,[0,0]),1/poly.length);
function split(poly,a,b){
  const left=[],right=[],x=a[1]-b[1],y=b[0]-a[0];
  const value=p=>x*(p[0]-a[0])+y*(p[1]-a[1]);
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length],u=value(p),v=value(q);
    if(u<=0)left.push(p);if(u>=0)right.push(p);
    if(u*v<0){const m=along(p,minus(q,p),u/(u-v));left.push(m);right.push(m);}
  }
  return [left,right];
}
function crossing(poly,s,rayAt){
  function point(uv){
    const r=rayAt(uv);if(!r)return null;
    const t=dot(s.n,minus(s.c,r.p))/dot(s.n,r.d);
    return t>=-2e-6 && Number.isFinite(t)?along(r.p,r.d,t):null;
  }
  const points=poly.map(point);if(points.some(p=>!p))return;
  const m=center(poly),mid=point(m);if(!mid)return;
  const tol=2e-6;
  let best,deficit=tol;
  for(let i=0;i<s.v.length;i++){
    const height=p=>dot(s.sides[i],minus(p,s.v[i]))+2e-7;
    const vals=points.map(height),lo=Math.min(...vals);
    if(-lo<=deficit || Math.max(...vals,height(mid))<=tol)continue;
    const cuts=[];
    for(let k=0;k<poly.length;k++){
      const j=(k+1)%poly.length;if(vals[k]*vals[j]>=0)continue;
      let a=poly[k],b=poly[j],ha=vals[k],hb=vals[j],q;
      for(let step=0;step<10;step++){
        q=along(a,minus(b,a),Math.max(.01,Math.min(.99,ha/(ha-hb))));
        const world=point(q);if(!world){q=null;break;}
        const h=height(world);if(Math.abs(h)<1e-8)break;
        if(h*ha>0){a=q;ha=h;}else{b=q;hb=h;}
      }
      if(q)cuts.push(q);
    }
    if(cuts.length===2){best=cuts;deficit=-lo;}
  }
  if(!best)return;
  const result=split(poly,...best);
  return result.every(p=>p.length>=3)?result:undefined;
}
// Pull a varying incident pencil through a known finite dielectric plane.
// Its next receiver can switch at an edge of the solid even when every
// incident ray hits the same entry face.
function transmittedPlane(incoming,s,side,work){
  const eta=side?s.mat[3]:1/s.mat[3],n=times(s.n,side?-1:1),samples=new WeakMap();
  return site=>{
    if(samples.has(site))return samples.get(site);
    const ray=incoming(site);let result;
    if(ray){
      work.glassPathReconstructions++;
      const den=dot(s.n,ray.d),t=dot(s.n,minus(s.c,ray.p))/den,c=-dot(n,ray.d);
      const square=1-eta*eta*(1-c*c);
      if(c>0 && square>0 && t>0 && Number.isFinite(t))
        result={p:along(ray.p,ray.d,t),d:along(times(ray.d,eta),n,eta*c-Math.sqrt(square))};
    }
    samples.set(site,result);return result;
  };
}
function sheetPencil(incoming,s,reflection,work){
  const rays=new WeakMap();
  return site=>{
    if(rays.has(site))return rays.get(site);
    const r=incoming(site);let result;
    if(r){
      const t=dot(s.n,minus(s.c,r.p))/dot(s.n,r.d);
      if(t>0 && Number.isFinite(t)){
        work.glassPathReconstructions++;
        result={p:along(r.p,r.d,t),d:reflection?reflect(r.d,s.n):r.d};
      }
    }
    rays.set(site,result);return result;
  };
}
// A sphere in a refracted view has a different incident ray over every
// point of the film. Build its principal reflection and every contributing
// transmitted pencil from that incident map. All internal chords in a
// homogeneous sphere have the same incidence angle and Fresnel factor.
function sphericalPencils(incoming,s,work){
  const entries=new WeakMap();
  function entryAt(uv){
    const ray=incoming(uv);if(!ray)return;
    const {p,d}=ray,off=minus(p,s.c),perp=cross(off,d),disc=s.r*s.r-dot(perp,perp);
    if(disc<=0)return;
    const t=-dot(off,d)-Math.sqrt(disc);if(t<=2e-6)return;
    work.glassPathReconstructions++;
    const q=along(p,d,t),n=unit(minus(q,s.c)),c=-dot(d,n),eta=1/s.mat[3],k=1-eta*eta*(1-c*c);
    if(k<=0)return {reflected:{p:q,d:reflect(d,n)},R:1};
    const ct=Math.sqrt(k),R=.5*(((eta*c-ct)/(eta*c+ct))**2+((c-eta*ct)/(c+eta*ct))**2);
    return {reflected:{p:q,d:reflect(d,n)},inside:{p:q,d:along(times(d,eta),n,eta*c-ct)},R};
  }
  // All edge and pane tests of this polygon start with the same incident
  // map. Reuse a constructed chord and exit for the same continuous site.
  function enter(uv){
    if(!entries.has(uv))entries.set(uv,entryAt(uv));
    return entries.get(uv);
  }
  const reflection=uv=>enter(uv)?.reflected;
  function transmission(uv,order){
    const entry=enter(uv);if(!entry?.inside)return;
    const crossings=entry.crossings??=[];
    while(crossings.length<=order){
      const r=crossings.length?crossings.at(-1).reflected:entry.inside;
      work.glassPathReconstructions++;
      const q=along(r.p,r.d,-2*dot(minus(r.p,s.c),r.d)),n=unit(minus(s.c,q));
      crossings.push({q,n,r,reflected:{p:q,d:reflect(r.d,n)}});
    }
    const step=crossings[order];
    if(!('exit' in step)){
      const {q,n,r}=step,c=-dot(r.d,n),eta=s.mat[3],k=1-eta*eta*(1-c*c);
      step.exit=k<=0?undefined:{p:q,d:along(times(r.d,eta),n,eta*c-Math.sqrt(k))};
    }
    return step.exit;
  }
  return {enter,reflection,transmission};
}
export function refractedInterfaceRegions(rows,shapes,basis,work,extinction=new Map(),exterior){
  if(!shapes.some(s=>s.kind===3))return rows;
  const gates=shapes.filter(s=>s.kind===4 && !s.r);
  const out=[],firsts=new Map(),reflections=new Map(),foldedEyes=new Map(),pencils=new Map(),outside=new Map(),bounds=new WeakMap();
  // In unfolded space all internal reflections form one straight segment.
  // Every entrance lies in the image of the finite entry face, every exit
  // in the finite target. Both the plane separation and the box separation
  // bound that segment's length from below over the whole pencil.
  function minimumTravel(chart,entry,target){
    if(!bounds.has(chart))bounds.set(chart,new Map());
    const cache=bounds.get(chart);if(cache.has(target))return cache.get(target);
    const ends=chart.imageOfEntry?entry.v.map(chart.imageOfEntry):entry.v;
    const hs=ends.map(p=>dot(target.n,minus(p,target.c)));
    const plane=Math.max(0,Math.min(...hs),-Math.max(...hs))/Math.hypot(...target.n);
    const box=[0,1,2].map(k=>Math.max(0,Math.min(...ends.map(p=>p[k]))-target.hi[k],
      target.lo[k]-Math.max(...ends.map(p=>p[k]))));
    const length=Math.max(0,Math.max(plane,Math.hypot(...box))-1e-5*(1+Math.hypot(...box)));
    cache.set(target,length);return length;
  }
  function shoot(uv){return unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1])));}
  function section(row,entry,first,mirrors,weight,seen,level){
    const poly=row.poly,uv=center(poly),key=first.incidence+'/'+entry.i+'/'+mirrors.map(s=>s.i).join('/'),owner=mirrors.at(-1)??entry;
    if(!pencils.has(key))pencils.set(key,interiorDustChart(first,mirrors,entry,work));
    const chart=pencils.get(key),r=chart.ray(uv);if(!r){out.push(row);return;}
    const h=nearestSurface(shapes,r.p,r.d,owner.i,work),s=shapes[h.id];
    if(!s || s.r || s.kind!==3 || s.mediumIndex!==entry.mediumIndex){out.push(row);return;}
    const cosine=Math.abs(dot(r.d,s.n)),eta=h.side?s.mat[3]:1/s.mat[3],ct=1-eta*eta*(1-cosine*cosine);
    const R=ct<=0?1:.5*(((eta*cosine-Math.sqrt(ct))/(eta*cosine+Math.sqrt(ct)))**2+
      ((cosine-eta*Math.sqrt(ct))/(cosine+eta*Math.sqrt(ct)))**2);
    function divide(parts){
      if(!parts)return false;
      if(level>=14){work.unresolvedRefractedEdges=(work.unresolvedRefractedEdges??0)+1;return false;}
      work.glassRegionEdgeSplits=(work.glassRegionEdgeSplits??0)+1;
      for(const p of parts)section({...row,poly:p},entry,first,mirrors,weight,seen,level+1);
      return true;
    }
    // Every ray inside a convex solid leaves on its selected finite face.
    if(divide(crossing(poly,s,chart.ray)))return;
    const sigma=extinction.get(entry.mediumIndex);
    if(sigma>0 && Math.max(1,eta*eta)*Math.exp(-sigma*minimumTravel(chart,entry,s))<1e-5){
      work.extinguishedInterfacePencils=(work.extinguishedInterfacePencils??0)+1;
      out.push(row);return;
    }
    const transmitted=weight*(1-R)*eta*eta;
    if(ct>0 && transmitted>=1e-5){
      const path=key+'>'+s.i;
      if(!outside.has(path))outside.set(path,exitDustChart(first,s,{...r,uv},mirrors,work));
      const pencil=outside.get(path),ray=pencil.ray(uv);
      if(ray){
        const t=nearestSurface(shapes,ray.p,ray.d,s.i,work),target=shapes[t.id];
        if(target && !target.r && divide(crossing(poly,target,pencil.ray)))return;
        if(target?.r>0 && target.kind===3){
          const ball=sphericalPencils(pencil.ray,target,work),entryRay=ball.enter(uv);
          function receivingEdge(rayAt){
            const r=rayAt(uv);if(!r)return false;
            const h=nearestSurface(shapes,r.p,r.d,target.i,work),receiver=shapes[h.id];
            if(!receiver || receiver.r)return false;
            if(receiver.kind===4){
              const line=paneContinuationEdges(poly,uv,receiver,rayAt,shapes,work);
              if(line && divide(split(poly,...line))){
                work.nestedPaneSections=(work.nestedPaneSections??0)+1;return true;
              }
            }
            const parts=crossing(poly,receiver,rayAt);
            if(!parts)return false;
            work.nestedSphereReceiverEdges=(work.nestedSphereReceiverEdges??0)+1;
            return divide(parts);
          }
          if(entryRay){
            const F=entryRay.R;
            if(transmitted*F>=1e-5 && receivingEdge(ball.reflection))return;
            let power=transmitted*(1-F)**2;
            for(let order=0;power>=1e-5;power*=F,order++)
              if(receivingEdge(site=>ball.transmission(site,order)))return;
          }
        }
      }
    }
    if(weight*R<1e-5){out.push(row);return;}
    const q=along(r.p,r.d,h.t),state=s.i+'/'+[...q,...r.d].map(v=>Math.round(v*1e8)).join('/');
    if(seen.has(state)){work.recurrentRefractedPencils=(work.recurrentRefractedPencils??0)+1;out.push(row);return;}
    const visited=new Set(seen);visited.add(state);
    section(row,entry,first,[...mirrors,s],weight*R,visited,level);
  }
  function primarySphere(row,makePencil,owner,level,view) {
    const ball=makePencil(),poly=row.poly,uv=center(poly),entry=ball.enter(uv);
    const inner=poly.map(p=>along(p,minus(uv,p),1e-5));
    if(!entry){out.push(row);return;}
    function divide(rayAt,power,order) {
      function cut(parts,counter,limit=7){
        if(!parts || parts.some(p=>p.length<3))return false;
        if(level>=limit){work.unresolvedPrimaryPaneSections=(work.unresolvedPrimaryPaneSections??0)+1;return false;}
        work[counter]=(work[counter]??0)+1;
        for(const p of parts)primarySphere({...row,poly:p},makePencil,owner,level+1,view);
        return true;
      }
      // Opaque receivers can occlude a pane or each other after the ray
      // exits the sphere. Their own finite edges belong to this pencil.
      const chosen=new WeakMap();
      function receiverAt(site){
        if(!chosen.has(site)){
          const ray=rayAt(site);
          const stack=ray && exterior?.stacks?.get(owner.i)?.find(s=>s.coversRay(ray.p,ray.d,work));
          chosen.set(site,stack?{id:stack.back.i,side:stack.sides.at(-1),face:-1}:
            ray?nearestSurface(shapes,ray.p,ray.d,owner.i,work):null);
        }
        return chosen.get(site);
      }
      const hit=rayAt(uv);
      if(hit){
        const first=receiverAt(uv);
        const receiver=shapes[first.id];
        if(receiver && !receiver.r && cut(crossing(poly,receiver,rayAt),'sphereReceiverSections'))return true;
        const boundary=continuationBoundary(poly,uv,inner,p=>{
          const h=receiverAt(p);return h?receiverLabel(h,shapes):-2;
        });
        if(boundary && cut(split(poly,...boundary),'sphereSupportSections'))return true;
        if(receiver && !receiver.r && (receiver.kind===1 || receiver.kind===4)){
          for(const reflection of receiver.kind===1?[true]:[true,false]){
            const post=sheetPencil(rayAt,receiver,reflection,work),outgoing=post(uv);
            if(!outgoing)continue;
            const landing=nearestSurface(shapes,outgoing.p,outgoing.d,receiver.i,work),solid=shapes[landing.id];
            if(!solid || solid.r || solid.kind!==3 || landing.side)continue;
            let incoming=transmittedPlane(post,solid,landing.side,work),owner=solid,w=power;
            const seen=new Set();
            // A reflection in the sheet can expose the back of a solid.
            // Follow its internal face changes until extinction, escape
            // or a recurrent pencil makes further divisions unnecessary.
            while(w>=1e-5){
              const r=incoming(uv);if(!r)break;
              const exit=nearestSurface(shapes,r.p,r.d,owner.i,work),face=shapes[exit.id];
              if(!face || face.r || face.kind!==3 || face.mediumIndex!==solid.mediumIndex)break;
              if(cut(crossing(poly,face,incoming),'sheetSolidExitSections',14))return true;
              w*=Math.exp(-(extinction.get(solid.mediumIndex)??0)*exit.t);
              const cos=Math.abs(dot(face.n,r.d)),eta=exit.side?face.mat[3]:1/face.mat[3],square=1-eta*eta*(1-cos*cos);
              let R=1;
              if(square>0){
                const t=Math.sqrt(square);
                R=.5*(((eta*cos-t)/(eta*cos+t))**2+((cos-eta*t)/(cos+eta*t))**2);
                if(w*(1-R)*eta*eta>=1e-5){
                  const after=transmittedPlane(incoming,face,exit.side,work),air=after(uv);
                  if(air){
                    const h=nearestSurface(shapes,air.p,air.d,face.i,work),next=shapes[h.id];
                    if(next && !next.r && cut(crossing(poly,next,after),'sheetSolidExteriorSections',14))return true;
                  }
                }
              }
              const state=face.i+'/'+[...r.p,...r.d].map(v=>Math.round(v*1e8)).join('/');
              if(seen.has(state))break;
              seen.add(state);w*=R;incoming=sheetPencil(incoming,face,true,work);owner=face;
            }
          }
        }
        if(receiver?.kind===3 && !receiver.r && !first.side){
          const inside=transmittedPlane(rayAt,receiver,first.side,work),ray=inside(uv);
          if(ray){
            const exit=nearestSurface(shapes,ray.p,ray.d,receiver.i,work),face=shapes[exit.id];
            if(face && !face.r && face.kind===3 && face.mediumIndex===receiver.mediumIndex){
              if(cut(crossing(poly,face,inside),'sphereToSolidExitSections',14))return true;
              const exterior=transmittedPlane(inside,face,exit.side,work),emergent=exterior(uv);
              if(emergent){
                const next=nearestSurface(shapes,emergent.p,emergent.d,face.i,work),target=shapes[next.id];
                if(target && !target.r && cut(crossing(poly,target,exterior),'sphereToSolidReceiverSections',14))return true;
              }
            }
          }
        }
      }
      let bundle;
      for(const gate of gates){
        const certify=!view || !exterior?.programs.size?undefined:()=>{
          const t=performance.now();
          bundle??=spherePatchBundle(view,poly,owner,order);
          const valid=exterior.covers(gate,bundle);
          work.spherePatchTests=(work.spherePatchTests??0)+1;
          work.spherePatchTestMs=(work.spherePatchTestMs??0)+performance.now()-t;
          if(valid)work.sharedPanePatches=(work.sharedPanePatches??0)+1;
          return valid;
        };
        const edge=paneContinuationEdges(poly,uv,gate,rayAt,shapes,work,certify);
        if(edge && cut(split(poly,...edge),'primaryPaneSections'))return true;
      }
      return false;
    }
    if(entry.R>=.005 && divide(ball.reflection,entry.R,-1))return;
    let power=(1-entry.R)**2;
    for(let order=0;power>=.005;power*=entry.R,order++)
      if(divide(p=>ball.transmission(p,order),power,order))return;
    out.push(row);
  }
  const direct={view:basis,ray:uv=>({p:basis.p,d:shoot(uv)}),incidence:'eye'};
  function after(row,eye,hit){
    const entry=shapes[hit.id];
    if(!entry || entry.kind!==3 || hit.side){out.push(row);return;}
    const key=eye.incidence+'/'+entry.i;
    if(entry.r>0){
      if(!firsts.has(key))firsts.set(key,()=>sphericalPencils(eye.ray,entry,work));
      primarySphere(row,firsts.get(key),entry,0,eye===direct?basis:undefined);return;
    }
    if(entry.r){out.push(row);return;}
    if(!firsts.has(key)){
      const first=dustViewChart(eye.view,entry,2,work);first.incidence=eye.incidence;firsts.set(key,first);
      reflections.set(key,reflectedSheetRegions(entry,shapes,eye.view,work));
    }
    for(const poly of reflections.get(key)(row.poly))
      section({...row,poly},entry,firsts.get(key),[],1/(entry.mat[3]**2),new Set(),0);
  }
  for(const row of rows){
    if(!row.curved){out.push(row);continue;}
    const middle=center(row.poly),h=nearestSurface(shapes,basis.p,shoot(middle),-1,work),s=shapes[h.id];
    if(!s || (s.kind!==1 && s.kind!==4)){after(row,direct,h);continue;}
    // Mirror rays originate on the physical sheet. The virtual eye
    // supplies the equivalent angular chart for the following dielectric.
    let pieces=[row];
    for(const mode of (s.kind===4?[1,2]:[1])){
      const key=s.i+'/'+mode;
      if(!foldedEyes.has(key)){
        const eye=dustViewChart(basis,s,mode,work);eye.incidence=key;foldedEyes.set(key,eye);
      }
      const eye=foldedEyes.get(key),start=out.length;
      for(const part of pieces){
        const r=eye.ray(center(part.poly)),hit=nearestSurface(shapes,r.p,r.d,s.i,work);
        if(shapes[hit.id]?.kind===3)work.foldedDielectricRegions=(work.foldedDielectricRegions??0)+1;
        after(part,eye,hit);
      }
      pieces=out.splice(start);
    }
    for(const part of pieces)out.push(part);
  }
  work.interfacePencils=pencils.size;work.exteriorInterfacePencils=outside.size;
  return out;
}
