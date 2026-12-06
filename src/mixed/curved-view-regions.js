import {fresnel} from './sphere-region-field.js';
import {filmBounds,segmentLookup} from './film-segments.js';
import {sphericalSourceImages,sphericalBoundaryEvents} from './spherical-source-images.js';
// Form the limb in the tangent plane of the viewing cone. On either side of
// a dielectric limb the region has a different sequence of optical supports.
// Bound the polygonal limb by its relative sagitta in object coordinates.
import {plus,minus,times,dot,cross,along,unit,reflect,nearestSurface} from './region-geometry.js';
const center=poly=>times(poly.reduce(plus,[0,0]),1/poly.length);
const side=(l,p)=>l[0]*p[0]+l[1]*p[1]+l[2];
function through(a,b){
  return [a[1]-b[1],b[0]-a[0],a[0]*b[1]-a[1]*b[0]];
}
function split(poly,l){
  const pos=[],neg=[];
  for(let j=0;j<poly.length;j++){
    const a=poly[j],b=poly[(j+1)%poly.length],u=side(l,a),v=side(l,b);
    if(u>=0)pos.push(a);if(u<=0)neg.push(a);
    if(u*v<0){const p=along(a,minus(b,a),u/(u-v));pos.push(p);neg.push(p);}
  }
  return [pos,neg];
}
function silhouette(s,basis){
  let ring=s.v;
  if(s.r>0){
    const delta=minus(s.c,basis.p),d2=dot(delta,delta),frac=1-s.r*s.r/d2;
    if(frac<=0)return [];
    const axis=unit(delta),u=unit(cross(Math.abs(axis[1])<.8?[0,1,0]:[1,0,0],axis)),v=cross(axis,u);
    const c=along(basis.p,delta,frac),radius=s.r*Math.sqrt(frac);
    const tolerance=2**-25*Math.max(s.r,Math.sqrt(d2),...s.c.map(Math.abs));
    const n=Math.ceil(Math.PI/Math.acos(1-Math.min(.0005,Math.max(2e-8,tolerance/radius))));
    ring=Array.from({length:n},(_,i)=>{
      const t=2*Math.PI*i/n;return plus(along(c,u,radius*Math.cos(t)),times(v,radius*Math.sin(t)));
    });
  }
  const points=[];
  for(const q of ring){
    const dir=minus(q,basis.p),depth=dot(dir,basis.d);
    if(depth<=1e-6)return [];
    points.push([dot(basis.r,dir)/dot(basis.r,basis.r)/depth,dot(basis.v,dir)/dot(basis.v,basis.v)/depth]);
  }
  return points;
}
function hull(points){
  const p=points.slice().sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  function half(list){const h=[];for(const q of list){
    while(h.length>1 && side(through(h.at(-2),h.at(-1)),q)<=1e-15)h.pop();h.push(q);
  }return h.slice(0,-1);}
  return half(p).concat(half(p.reverse()));
}
function roundedPatches(s,view){
  const r=-s.r,axes=s.v.slice(0,3),core=s.half.map(v=>v-r),caps=[];
  for(let bits=0;bits<8;bits++){
    const c=axes.reduce((p,n,j)=>along(p,n,(bits&(1<<j)?1:-1)*core[j]),s.c);
    caps.push(...silhouette({r,c},view));
    // Each ruled limb joins two corner spheres along their common tangent
    // generator. Its supporting plane contains the eye and the edge axis.
    // Sampling the two spherical limbs alone displaces this *straight* edge
    // along its entire length even when both circular arcs are well resolved.
    for(let j=0;j<3;j++)if(!(bits&(1<<j))){
      const axis=axes[j],offset=minus(view.p,c);
      const normalOffset=along(offset,axis,-dot(offset,axis)/dot(axis,axis));
      const square=dot(normalOffset,normalOffset);
      if(square<=r*r)continue;
      const transverse=unit(cross(axis,normalOffset)),tangent=Math.sqrt(1-r*r/square);
      for(const sign of [-1,1]){
        const normal=along(times(normalOffset,r/square),transverse,sign*tangent);
        const a=along(c,normal,r),b=along(a,axis,2*core[j]);
        caps.push(...silhouette({r:0,v:[a,b]},view));
      }
    }
  }
  const h=hull(caps),pieces=h.length>=3?[{poly:h,key:'limb'}]:[];
  for(let k=0;k<3;k++)for(const sign of [-1,1]){
    const n=times(axes[k],sign),c=along(s.c,n,s.half[k]);
    if(dot(n,minus(view.p,c))<=0)continue;
    const i=(k+1)%3,j=(k+2)%3;
    const v=[[-1,-1],[1,-1],[1,1],[-1,1]].map(([x,y])=>along(along(c,axes[i],x*core[i]),axes[j],y*core[j]));
    const poly=silhouette({r:0,v},view);if(poly.length>=3)pieces.push({poly,key:'face'+k+':'+sign});
  }
  return pieces;
}
function overlay(cell,points,emit){
  const inside=center(points),lines=points.map((a,j)=>{
    const l=through(a,points[(j+1)%points.length]);return side(l,inside)>=0?l:times(l,-1);
  });
  // Reject first, before cutting the outside of an unrelated silhouette.
  if(lines.some(l=>cell.poly.every(p=>side(l,p)<=0))){emit(cell,false);return;}
  let poly=cell.poly;
  for(const l of lines){
    if(poly.every(p=>side(l,p)>=0))continue;
    const [a,b]=split(poly,l);if(b.length>=3)emit({...cell,poly:b},false);
    poly=a;if(poly.length<3)return;
  }
  emit({...cell,poly},true);
}
function viewInMirror(b,s){
  const normal=unit(s.n);
  return {p:plus(s.c,reflect(minus(b.p,s.c),normal)),d:reflect(b.d,normal),r:reflect(b.r,normal),v:reflect(b.v,normal)};
}
export function curvedViewRegions(rows,shapes,basis,work,extinction=new Map(),transport,exterior){
  const media=shapes.filter(s=>s.kind===3),mirrors=shapes.filter(s=>s.kind===1||s.kind===4);
  work.continuationWitnesses=0;work.continuationSplits=0;work.unresolvedContinuationCells=0;
  let regions=rows;
  Object.assign(work,{sphericalImageRoots:0,specularRootSolves:0,unresolvedSubfloatImages:0,projectedSourceImages:0,roundedViewPatches:0});
  function add(ring,gate,tag,field,target){
    if(ring.length<3)return;
    const mask=gate?silhouette(gate,basis):null;
    const lo=[0,1].map(k=>Math.min(...ring.map(p=>p[k]))),hi=[0,1].map(k=>Math.max(...ring.map(p=>p[k])));
    if(hi.some(v=>v<-1)||lo.some(v=>v>1)||mask?.length===0)return;
    const next=[];let visible=false;
    for(const cell of regions){
      if(cell.fixedOwner>=0){
        const primary=shapes[cell.fixedOwner];
        if(gate?primary!==gate:primary!==target && primary.kind!==4){next.push(cell);continue;}
      }
      if([0,1].some(k=>cell.poly.every(p=>p[k]<lo[k])||cell.poly.every(p=>p[k]>hi[k]))){next.push(cell);continue;}
      const stamp=(r,inside)=>{if(inside)visible=true;next.push(inside?{...r,[field]:(r[field]??'')+'/'+tag}:r);};
      if(mask)overlay(cell,mask,(r,inside)=>{if(inside)overlay(r,ring,stamp);else next.push(r);});
      else overlay(cell,ring,stamp);
    }
    regions=next;return visible;
  }
  const imageEdges=new Map();
  const eyes=[[basis,null],...mirrors.map(m=>[viewInMirror(basis,m),m])];
  for(const [eye,gate] of eyes){
    for(const s of media){
      const tag=s.i+':'+(gate?.i??-1);
      if(!add(silhouette(s,eye),gate,tag,'curved',s))continue;
      if(s.r>0){
        const beforeGlass=work.glassPathReconstructions,beforeRoots=work.specularRootSolves;
        const events=sphericalBoundaryEvents(s,eye,shapes,work,exterior?.spans(s),exterior?.stacks?.get(s.i));
        (work.sphereBoundaryPasses??=[]).push({sphere:s.i,gate:gate?.i??-1,segments:events.length,
          glass:work.glassPathReconstructions-beforeGlass,roots:work.specularRootSolves-beforeRoots});
        work.sphericalBoundaryEdges=(work.sphericalBoundaryEdges??0)+events.length;
        imageEdges.set(tag,segmentLookup(events));
        for(const image of sphericalSourceImages(s,eye,shapes.filter(l=>l.emissive),work)){
          work.projectedSourceImages++;
          add(hull(image.poly),gate,tag+'/source/'+image.key,'feature',s);
        }
      }
    }
    for(const s of shapes)if(s.r<0){
      for(const patch of roundedPatches(s,eye)){
        work.roundedViewPatches++;
        add(patch.poly,gate,s.i+':'+(gate?.i??-1)+'/'+patch.key,'feature',s);
      }
    }
  }
  const memo=new Map(),tags=new Map(),sequences=[],result=[];
  function witness(uv,source,compare){
    const token=Number(source)+':'+uv.join('/');if(memo.has(token))return memo.get(token);
    work.continuationWitnesses++;
    const threshold=source?1e-5:.035;
    const first=unit(plus(along(basis.d,basis.r,uv[0]),times(basis.v,uv[1])));
    const list=[],pending=[[basis.p,first,-1,1]];
    const expected=sequences[compare];
    function differs(id){
      if(!expected || expected[list.length]===id)return false;
      work.continuationPrefixRejections=(work.continuationPrefixRejections??0)+1;
      return true;
    }
    while(pending.length){
      const [p,d,owner,w,incidence,orbit]=pending.pop();
      if(orbit){
        const body=shapes[owner],eta2=body.mat[3]**2,R=incidence.R;
        const through=(w*(1-R))*eta2;
        if(differs(owner))return -1;
        list.push(owner);
        if(w*orbit.survival<1e-5)continue;
        if(through<threshold){
          // The exiting weight is monotone. Remaining visits contribute
          // only repeated owner labels. Preserve them for exact comparison.
          let weight=w*R;
          while(weight>=threshold){
            if(differs(owner))return -1;
            list.push(owner);work.sphereMeridianTailLabels=(work.sphereMeridianTailLabels??0)+1;
            if(weight*orbit.survival<1e-5)break;
            weight*=R;
          }
          continue;
        }
        orbit.advance();
        if(w*R>=threshold)pending.push([null,null,owner,w*R,incidence,orbit]);
        const [q,ray]=orbit.exit();pending.push([q,ray,owner,through]);
        continue;
      }
      const shared=exterior?.stacks?.get(owner)?.find(s=>s.coversRay(p,d,work));
      if(shared){
        if(differs(shared.back.i))return -1;
        list.push(shared.back.i);continue;
      }
      const terminal=exterior?.terminal(owner,p,d);
      if(terminal!==undefined){
        if(differs(terminal))return -1;
        list.push(terminal);work.sharedExteriorWitnesses=(work.sharedExteriorWitnesses??0)+1;continue;
      }
      const h=transport?.hit(p,d,owner,work)??nearestSurface(shapes,p,d,owner,work),s=shapes[h.id];
      if(differs(h.id))return -1;
      list.push(h.id);if(!s || ![1,3,4].includes(s.kind))continue;
      const sigma=h.side && s.kind===3 && shapes[owner]?.mediumIndex===s.mediumIndex?extinction.get(s.mediumIndex):0;
      if(sigma && w*Math.max(1,s.mat[3]**2)*Math.exp(-sigma*h.t)<1e-5)continue;
      work.glassPathReconstructions++;
      // Packed planar normals need not have unit length. Reflection in an
      // unnormalised plane can move the next computed hit off the sphere.
      const outward=s.r?h.n:unit(h.n),q=along(p,d,h.t),r=reflect(d,outward),n=times(outward,1-2*h.side),c=Math.max(0,Math.min(1,-dot(n,d)));
      if(s.kind===1){const weight=w*Math.max(...s.mat.slice(0,3));if(weight>=threshold)pending.push([q,r,s.i,weight]);continue;}
      const eta=(s.kind===4 || !h.side)?1/s.mat[3]:s.mat[3],st=eta*eta*(1-c*c);
      if(st>=1){
        // For a homogeneous sphere the incidence angle of every internal
        // reflection is the same. No outgoing witness branch exists.
        if(!h.side || s.r<=0)pending.push([q,r,s.i,w]);continue;
      }
      const glass=transport?.spheres?.get(s.i)??transport?.responses.get(s.i)?.[0].glass;
      const entry=glass && !h.side?glass.incidence(q,d,work,h.n,false):undefined;
      const retained=h.face===-4 && incidence?.c>.04?incidence:undefined;
      if(retained)work.sharedSphereExitLaws=(work.sharedSphereExitLaws??0)+1;
      const ct=entry?.ct??retained?.c??Math.sqrt(1-st);
      let R=entry?.R??retained?.R??fresnel(eta,c,ct);if(s.kind===4)R=2*R/(1+R);
      if(w*R>=threshold)pending.push([q,r,s.i,w*R,retained]);
      const trans=w*(1-R)*(s.kind===4?Math.max(...s.mat.slice(0,3)):eta*eta);
      if(trans>=threshold){
        const orbit=entry && transport?.meridians?.get(s.i)?.(entry,work);
        if(orbit){
          const sigma=extinction.get(s.mediumIndex);
          orbit.survival=sigma?Math.max(1,s.mat[3]**2)*Math.exp(-sigma*entry.length):1;
        }
        pending.push([q,entry?.inside??(s.kind===4?d:along(times(d,eta),n,eta*c-ct)),s.i,trans,entry,orbit]);
      }
    }
    const key=list.join(',');
    if(!tags.has(key)){tags.set(key,tags.size);sequences.push(list);}
    const id=tags.get(key);memo.set(token,id);return id;
  }
  function refine(row,depth){
    const poly=row.poly,c=center(poly),source=row.feature?.includes('/source/')??false;
    // Descendants cut by silhouettes or continuation events still belong
    // to this portion of the lens pencil. Share its donor expressions.
    if(depth<=2)row={...row,donorDomain:poly};
    const span=[0,1].map(k=>Math.max(...poly.map(p=>p[k]))-Math.min(...poly.map(p=>p[k])));
    // Both outcomes retained this same polygon at the historic limit. Its
    // drawing uses the material and centroid, never this diagnostic label.
    // Count these leaves as unclassified instead of guessing uniformity.
    if(depth>=(source?12:5)||Math.max(...span)<(source?3e-7:.00045)){
      work.unclassifiedContinuationLeaves=(work.unclassifiedContinuationLeaves??0)+1;
      result.push(row);return;
    }
    const inner=poly.map(p=>along(p,minus(c,p),.003));
    const labels=inner.map(p=>witness(p,source));
    if(labels.every(v=>v===labels[0]) && witness(c,source,labels[0])===labels[0]){result.push(row);return;}
    const transitions=[];
    for(let i=0;i<inner.length;i++){
      const j=(i+1)%inner.length;if(labels[i]===labels[j])continue;
      let a=inner[i],b=inner[j];
      for(let k=0;k<6;k++){
        const m=times(plus(a,b),.5);if(witness(m,source,labels[i])===labels[i])a=m;else b=m;
      }
      transitions.push(times(plus(a,b),.5));
    }
    let line;
    if(transitions.length>=2)line=through(transitions[0],transitions[1]);
    if(!line || Math.hypot(line[0],line[1])<1e-6){
      const k=Number(span[1]>span[0]);line=[1-k,k,-c[k]];
    }
    const pieces=split(poly,line).filter(p=>p.length>=3);
    if(pieces.length<2){work.unresolvedContinuationCells++;result.push(row);return;}
    work.continuationSplits++;for(const p of pieces)refine({...row,poly:p},depth+1);
  }
  function cutImage(row,list,level){
    const poly=row.poly,lo=[0,1].map(k=>Math.min(...poly.map(p=>p[k]))),hi=[0,1].map(k=>Math.max(...poly.map(p=>p[k])));
    const active=[];let best,score=0;
    for(const e of list){
      if(!e.primary && level>=3)continue;
      if(e.lo.some((v,k)=>v>hi[k])||e.hi.some((v,k)=>v<lo[k]))continue;
      const ds=poly.map(p=>side(e.line,p)),w=Math.min(Math.max(...ds),-Math.min(...ds));
      if(w<(e.primary?2e-7:2e-6))continue;
      let intersects=true;
      for(let i=0;i<poly.length;i++){
        const l=through(poly[i],poly[(i+1)%poly.length]);
        if(side(l,e.a)<-1e-12 && side(l,e.b)<-1e-12){intersects=false;break;}
      }
      if(!intersects)continue;active.push(e);if(w>score){score=w;best=e;}
    }
    if(!best){final.push(row);return;}
    work.imageSegmentSplits=(work.imageSegmentSplits??0)+1;work.continuationSplits++;
    for(const p of split(poly,best.line))if(p.length>=3)cutImage({...row,poly:p},active,level+1);
  }
  for(const row of regions){if(row.curved)refine(row,0);else result.push(row);}
  const final=[];
  for(const row of result){
    if(!row.curved){final.push(row);continue;}
    const bounds=filmBounds(row.poly);
    const list=row.curved.split('@')[0].split('/').flatMap(tag=>imageEdges.get(tag)?.(bounds)??[]);
    cutImage(row,list,0);
  }
  return final;
}
