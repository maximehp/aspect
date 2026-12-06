// Near normal incidence from a finite planar emitter, its angular extent
// defines a physical pencil independently of any eye or film. Prepare a
// complete response only if the room compiler binds every outgoing leg.
import {along,dot,minus,poseBasis,times,unit} from './region-geometry.js';
import {sphereBeamHit} from './solid-sphere-return.js';
import {terminalBeam} from './terminal-beam.js';
import {preparePolynomialChord} from './solid-return-field.js';
const norm=v=>Math.hypot(...v);
export function sourceSpherePorts(f,shapes,media,bank){
  const ball=f.ball,ports=[],attempts=[],begin=performance.now();
  const ambient=media.filter(m=>m.owner<0 && !m.faces);
  if(ambient.length===1)for(const light of shapes){
    if(!light.emissive || light.r || light.vertices.length!==4)continue;
    const axis=minus(light.c,ball.c),D=norm(axis),n=unit(axis),r=Math.max(...light.vertices.map(p=>norm(minus(p,light.c))));
    if(D<=r+ball.r || dot(light.n,axis)>=0){
      attempts.push({lamp:light.i,reason:D<=r+ball.r?'source subtends a hemisphere bound':'source faces away'});continue;
    }
    const dr=2*Math.sin(.5*Math.asin((r+ball.r)/D)),pr=ball.r*dr;
    const point=along(ball.c,n,ball.r),domain={point,direction:times(n,-1),pointRadius:pr,directionRadius:dr,surface:ball.i};
    const field=f.prepareInteriorResponse(domain,{bindRoom:true,tolerance:1e-6});
    const attempt={lamp:light.i,domain,reason:field?.reason,work:field?.stats};attempts.push(attempt);
    if(!field?.evaluate)continue;
    const gas=ambient[0],work={cellBoxTests:0,cellTerms:0};
    // Stop before any possible medium change or other material. All
    // distances below bound the open approach from any point in the cap.
    let reach=Math.min(...gas.half.map((h,k)=>h-Math.abs(gas.c[k]-point[k])))-pr;
    for(const m of media)if(m!==gas && m!==media[ball.mediumIndex])
      reach=Math.min(reach,norm(m.c.map((v,k)=>Math.max(0,Math.abs(v-point[k])-m.half[k])))-pr);
    for(const link of ball.contactLinks)
      reach=Math.min(reach,Math.abs(dot(link.direction,minus(point,link.q)))-pr);
    if(reach>0){
      const beam=terminalBeam(shapes,point,n,pr,dr,[ball],reach,work);
      reach=Math.min(reach,...beam.list.map(t=>t.it.lo))-1e-9;
    }
    const primary=reach>0?preparePolynomialChord(bank,gas,point,n,reach,pr,dr,work):null;
    ports.push({lamp:light.i,ball,domain,field,primary,reach,sigma:gas.sigma});
    Object.assign(attempt,{approach:work,reach,remainder:field.remainder});
  }
  return {ports,attempts,setupMs:performance.now()-begin};
}

// Geometry and extinction are fixed. The original material-independent
// term weights still feed the current GPU materials. The accumulated air
// and interior scattering are linear in the common channel gains.
export function recolorSpherePorts(base,ball,shapes,gain){
  const start=performance.now();
  const scale=rgb=>rgb.map((v,k)=>v*gain[k]);
  const ports=base.ports.map(port=>{
    const original=port.field,roomLegs=original.roomLegs.map(l=>({...l,target:shapes[l.target.i]}));
    const field={...original,roomLegs,evaluate(p,d,material){
      const v=original.evaluate(p,d);if(!v)return;
      v.rgb=scale(v.rgb);
      if(material){
        for(const t of v.terms){
          const L=material(t.surface,t.point,t.direction);if(!L)return;
          v.rgb=v.rgb.map((x,k)=>x+t.weight[k]*L[k]);
        }
        v.terms=[];
      }
      return v;
    }};
    const primary=port.primary && {...port.primary,evaluate(...args){
      const v=port.primary.evaluate(...args);return {...v,rgb:scale(v.rgb)};
    }};
    return {...port,ball,field,primary};
  });
  return {ports,attempts:[],reused:ports.length,setupMs:performance.now()-start};
}

// Prove primary visibility for the entire frustum before projection.
// Only relationships already present in the frozen room can be selected.
export function selectSourcePort(ports,camera,aspect){
  const basis=poseBasis(camera,aspect);
  const dr=2*Math.sin(.5*Math.atan(Math.hypot(...basis.r,...basis.v)))+3e-12;
  for(const port of ports){
    const {ball,domain,reach,primary}=port;
    if(!primary || norm(minus(basis.d,domain.direction))+dr>domain.directionRadius)continue;
    const hit=sphereBeamHit(ball,basis.p,basis.d,0,dr);
    if(!hit || hit.len+hit.te>=reach)continue;
    const q=along(basis.p,basis.d,hit.len);
    if(norm(minus(q,domain.point))+hit.te+hit.len*dr+3e-12<=domain.pointRadius)return {basis,port};
  }
}

export async function drawSourcePort({basis,port},device,texture,width,height){
  const region=await port.binding(),side=height<=180?4:2,perPixel=side*side;
  const work={samples:0,materialReads:0,emissionReads:0,primaryCells:0,primaryIntervals:0,uploadBytes:0,batches:0,
    fallbackSearches:0,scratchBytes:0,cpuOperandsMs:0};
  const eye=basis.p,delta=minus(port.ball.c,eye),capacity=Math.floor(256/perPixel);
  await region.prepareFilm();
  for(let base=0;base<width*height;base+=capacity){
    const count=Math.min(width*height-base,capacity),start=performance.now();
    const jobs=[],pixels=[];
    for(let i=0;i<count;i++){
      const x=(base+i)%width,y=Math.floor((base+i)/width),color=[0,0,0],first=jobs.length/12;
      for(let j=0;j<perPixel;j++){
        const u=2*(x+(j%side+.5)/side)/width-1,v=2*(y+(Math.floor(j/side)+.5)/side)/height-1;
        const d=unit(along(along(basis.d,basis.r,u),basis.v,v)),b=dot(delta,d);
        const len=b-Math.sqrt(port.ball.r**2-dot(delta,delta)+b*b);
        const point=along(eye,d,len),value=region.operands({point,view:times(d,-1)});
        const air=port.primary.evaluate(eye,d,len,undefined,true),T=port.sigma.map(s=>Math.exp(-s*len)/perPixel);
        work.samples++;work.primaryCells+=port.primary.pieces;work.primaryIntervals+=air.active;
        for(const [key,n] of Object.entries(value.work))work[key]=(work[key]??0)+n;
        for(let k=0;k<3;k++)color[k]+=air.rgb[k]/perPixel+T[k]*value.rgb[k];
        for(const term of value.terms){
          const {target,side}=value.field.roomLegs[term.slot],weight=term.weight.map((v,k)=>v*T[k]);
          if(side===0 && target.emissive){
            for(let k=0;k<3;k++)color[k]+=weight[k]*target.emission[k];
            work.emissionReads++;
          }
          if(target.emissionOnly)continue;
          jobs.push(...term.point,target.i+1,...term.direction,0,...weight,0);work.materialReads++;
        }
      }
      pixels.push(...color,first);
    }
    pixels.push(0,0,base,jobs.length/12);
    work.cpuOperandsMs+=performance.now()-start;
    const batch=region.encodeFilm(texture,pixels,jobs);
    work.closedMaterialTests=(work.closedMaterialTests??0)+batch.closedMaterialTests;
    work.scratchBytes=Math.max(work.scratchBytes,batch.bytes);work.uploadBytes+=batch.upload;work.batches++;
    // Combine the final material, film and display passes in one submission.
    // Bound transient storage on large projections before issuing more work.
    if(base+count===width*height)return {work,...batch};
    try{device.queue.submit([batch.encoder.finish()]);await device.queue.onSubmittedWorkDone();}finally{batch.release();}
  }
}
