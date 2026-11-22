// Normal part of the candidate inertial projection, where the wet geometry
// and motion are invariant along the extrusion. Density is constant. A
// pressure impulse potential phi corrects velocity by -grad(phi). Its trace
// also supplies the impulse on every solid that bounds the same wet region.
import { cross2, dot2, plus2, sectionBoundary, sectionContains, sub2, wetChord } from './section-boundary.js';

import { solve } from './section-linear.js';
import { joinedPotential } from './section-harmonic.js';
import { affinePressure } from './section-affine.js';
import { translateUntilContact } from './section-sweep.js';

const tau = 2*Math.PI;
const zero = () => [0,0];
const scale = (v,s) => [v[0]*s,v[1]*s];
const gauss = [[-Math.sqrt(.6),5/18],[0,4/9],[Math.sqrt(.6),5/18]];

// Exact integrals of the planar logarithmic Green function, its outward
// normal derivative and their receiver gradients over one straight panel.
function layer(panel,p,reference,self=false) {
  const h=panel.length/2, rel=sub2(p,panel.center);
  const s=self ? 0 : dot2(rel,panel.tangent), t=self ? 0 : dot2(rel,panel.normal);
  const a=-h-s, b=h-s, at=Math.abs(t);
  const ra=Math.hypot(a,t), rb=Math.hypot(b,t);
  if (!ra || !rb) throw RangeError('Pressure gradient at a panel endpoint is undefined.');
  const angleW=Math.atan2(b,at)-Math.atan2(a,at);
  const G=(a*Math.log(ra/reference)-b*Math.log(rb/reference)+(b-a)-at*angleW)/tau;
  const H=Math.sign(t)*angleW/tau;
  const gt=Math.log(rb/ra)/tau;
  const ht=t*(1/(ra*ra)-1/(rb*rb))/tau, hn=(a/(ra*ra)-b/(rb*rb))/tau;
  return { G,H,gradG:plus2(scale(panel.tangent,gt),panel.normal,-H),
    gradH:plus2(scale(panel.tangent,ht),panel.normal,hn) };
}

// A quadratic preferred velocity has affine divergence. A cubic particular
// potential removes it analytically. Only its harmonic remainder uses panels.
function prediction({origin,coefficients,solenoidal,acceleration,seconds}) {
  const [c,lx,ly,xx,xy,yy]=coefficients;
  const gravity=scale(acceleration,seconds);
  const d0=lx[0]+ly[1], dx=2*xx[0]+xy[1], dy=xy[0]+2*yy[1];
  function velocity(p) {
    const [x,y]=sub2(p,origin);
    return plus2(plus2(plus2(plus2(plus2(plus2(plus2(c,gravity),lx,x),ly,y),xx,x*x),xy,x*y),yy,y*y),solenoidal(p));
  }
  function potential(p) {
    const r=sub2(p,origin), [x,y]=r;
    return dot2(gravity,r)+d0*(x*x+y*y)/4+(dx*x*x*x+dy*y*y*y)/6;
  }
  function gradient(p) {
    const [x,y]=sub2(p,origin);
    return [gravity[0]+(d0*x+dx*x*x)/2,gravity[1]+(d0*y+dy*y*y)/2];
  }
  return {velocity,potential,gradient};
}

function bodyRow(panel,body) {
  return [...panel.normal,cross2(sub2(panel.center,body.center),panel.normal)];
}
const dot3=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
function bodyMotion(input) {
  if (input.id===undefined) throw RangeError('A solid needs an identity for its impulse.');
  const center=input.center ?? zero(), velocity=input.velocity ?? zero(), omega=input.angularVelocity ?? 0;
  if (![...center,...velocity,omega].every(Number.isFinite) || center.length!==2 || velocity.length!==2)
    throw RangeError('Invalid planar body pose or velocity.');
  const free=input.mass!==undefined;
  if(free && ![input.mass,input.inertia].every(x=>Number.isFinite(x)&&x>0)) throw RangeError('A released planar body needs mass and inertia.');
  return {...input,center:[...center],preferred:[...velocity,omega],free};
}

export function sectionBodies(solids) {
  const bodies=solids.map(bodyMotion);
  if(new Set(bodies.map(b=>b.id)).size!==bodies.length) throw RangeError('Duplicate planar body identity.');
  return bodies;
}

export function compileWaterSection({water,solids=[],span,density=1000,panelLength}) {
  if(![span,density].every(x=>Number.isFinite(x)&&x>0)) throw RangeError('Expected positive span and density.');
  const bodies=sectionBodies(solids);
  const {components,area,tolerance}=sectionBoundary(water,bodies,panelLength);
  const panels=[];
  for(const cell of components) {
    cell.start=panels.length;
    cell.reference=2*cell.panels.reduce((s,p)=>s+p.length,0);
    // Only panels in the same connected wet component exchange pressure.
    for(const panel of cell.panels) { panel.index=panels.length; panel.domain=cell; panels.push(panel); }
  }
  const n=panels.length, dynamic=bodies.filter(b=>b.free && panels.some(p=>p.body===b));
  const bodyIndex=new Map(dynamic.map((b,i)=>[b,n+3*i]));
  const size=n+3*dynamic.length;
  function project({coefficients=Array.from({length:6},zero),solenoidal=zero,origin=panels[0].center,
    acceleration=[0,0],seconds,motions=new Map()}={}) {
    if(!(Number.isFinite(seconds)&&seconds>0) || coefficients.length!==6 ||
       ![origin,acceleration,...coefficients].every(v=>v.length===2 && v.every(Number.isFinite)))
      throw RangeError('Expected a positive interval and finite planar polynomial coefficients.');
    const preferred=prediction({origin,coefficients,solenoidal,acceleration,seconds});
    const speeds=new Map(bodies.map(b=>[b,[...(motions.get(b.id)?.velocity ?? b.preferred.slice(0,2)),
      motions.get(b.id)?.angularVelocity ?? b.preferred[2]]]));
    if([...speeds.values()].some(v=>v.length!==3 || !v.every(Number.isFinite))) throw RangeError('Invalid preferred body motion.');
    const [,lx,ly,xx,xy,yy]=coefficients;
    const affine=!xx.some(Boolean) && !xy.some(Boolean) && !yy.some(Boolean);
    // Zero correction is the minimizer whenever the preferred field is
    // already admissible. A quadratic restricted to a straight edge has at
    // most one interior maximum. Do not infer this for a user-supplied field.
    const freeMotion=solenoidal===zero && lx[0]+ly[1]===0 && 2*xx[0]+xy[1]===0 && xy[0]+2*yy[1]===0 &&
      panels.every(p=>{
        if(p.twin) return dot2(sub2(p.drift,p.twin.drift),p.normal)<=0;
        if(!p.body) return true;
        const rigid=speeds.get(p.body);
        const relative=t=>{
          const point=plus2(p.center,p.tangent,t*p.length/2);
          return dot2(plus2(preferred.velocity(point),p.drift),p.normal) - dot2(rigid,p.normal) -
            rigid[2]*cross2(sub2(point,p.body.center),p.normal);
        };
        const a=relative(-1), b=relative(0), c=relative(1);
        if(Math.max(a,b,c)>0) return false;
        const linear=(c-a)/2, quad=(a+c)/2-b;
        if(quad>=0 || Math.abs(linear)>=-2*quad) return true;
        return b-linear*linear/(4*quad)<=0;
      });
    const uniform=affine && !lx.some(Boolean) && !ly.some(Boolean) && solenoidal===zero;
    const compact=!freeMotion && uniform ? affinePressure(components,bodies,speeds,
      components.map(c=>plus2(plus2(coefficients[0],c.drift),acceleration,seconds)),density*span) : null;
    const data=freeMotion ? [] : panels.map(p=>{
      let base=0, baseTorque=0, normalFlux=0;
      for(const [node,w] of gauss) {
        const pt=plus2(p.center,p.tangent,node*p.length/2), psi=preferred.potential(pt);
        base+=w*psi;
        if(p.body) baseTorque+=w*psi*cross2(sub2(pt,p.body.center),p.normal);
        normalFlux+=w*dot2(sub2(preferred.velocity(pt),preferred.gradient(pt)),p.normal);
      }
      const rigid=p.body ? bodyRow(p,p.body) : [0,0,0];
      normalFlux+=dot2(p.drift,p.normal);
      const q=normalFlux-(p.body ? dot3(rigid,speeds.get(p.body)) : 0);
      return {base,baseTorque,q,rigid,phi:-preferred.potential(p.center)};
    });
    function withContacts(active) {
      const rows=Array.from({length:size},()=>new Float64Array(size)), rhs=new Float64Array(size);
      const gauges=[];
      for(const domain of components) {
        const offset=domain.start;
        domain.matrix ??= domain.panels.map(target=>domain.panels.map(source=>
          layer(source,target.center,domain.reference,target===source)));
        domain.matrix.forEach((line,i)=>line.forEach(({G,H},j)=>{
          const row=offset+i, col=offset+j, p=panels[col], d=data[col], D=H+(i===j ? .5 : 0);
          if(active[col] && p.twin) {
            // One pressure and one normal speed belong to both wet traces.
            // The opposing normals determine the sign of the speed.
            const other=p.twin.index, pressure=Math.min(col,other), speed=Math.max(col,other);
            rows[row][pressure]+=D;
            rows[row][speed]+=G*(pressure===col ? 1 : -1);
            rhs[row]+=G*d.q-D*d.phi;
          } else if(active[col]) {
            rows[row][col]+=D;
            rhs[row]+=G*d.q;
            const k=bodyIndex.get(p.body);
            if(k!==undefined) for(let axis=0;axis<3;axis++) rows[row][k+axis]+=G*d.rigid[axis];
          } else {
            rows[row][col]-=G;
            rhs[row]-=D*d.phi;
          }
        }));
      }
      const visited=new Set();
      for(const start of components) {
        if(visited.has(start)) continue;
        const cluster=[start];
        visited.add(start);
        for(const cell of cluster) for(const p of cell.panels) {
          const next=p.twin?.domain;
          if(next && active[p.index] && !visited.has(next)) { visited.add(next); cluster.push(next); }
        }
        const closed=cluster.every(cell=>cell.panels.every(p=>active[p.index]));
        // Local conservation closes each completely constrained subdomain.
        // A shared speed cancels in the cluster's summed volume equation.
        const netMobility=new Map();
        let netImposed=0, fluxScale=0;
        for(const cell of cluster) {
          if(!cell.panels.every(p=>active[p.index])) continue;
          const row=cell.start;
          rows[row].fill(0); rhs[row]=0;
          for(const p of cell.panels) {
            const d=data[p.index], l=p.length;
            if(p.twin) {
              const v=Math.max(p.index,p.twin.index);
              rows[row][v]+=l*(p.index<v ? 1 : -1);
              continue;
            }
            const imposed=dot3(d.rigid,speeds.get(p.body))*l, k=bodyIndex.get(p.body);
            rhs[row]-=imposed; netImposed+=imposed; fluxScale+=Math.abs(imposed);
            if(k!==undefined) for(let axis=0;axis<3;axis++) {
              const c=l*d.rigid[axis];
              rows[row][k+axis]+=c;
              netMobility.set(k+axis,(netMobility.get(k+axis) ?? 0)+c);
            }
          }
        }
        if(!closed || [...netMobility.values()].some(x=>Math.abs(x)>tolerance*start.reference)) continue;
        if(Math.abs(netImposed)>128*Number.EPSILON*Math.max(1,fluxScale))
          throw RangeError('Prescribed motion changes the volume of a completely filled closed component.');
        const row=start.start, columns=new Map();
        rows[row].fill(0); rhs[row]=0;
        for(const cell of cluster) for(const p of cell.panels) {
          const k=p.index, col=p.twin ? Math.min(k,p.twin.index) : k;
          columns.set(col,p.twin ? 0 : data[k].base);
          rows[row][col]+=p.length;
          if(!p.twin) rhs[row]-=p.length*data[k].base;
        }
        gauges.push(columns);
      }
      for(const b of dynamic) {
        const k=bodyIndex.get(b);
        [b.mass,b.mass,b.inertia].forEach((m,a)=>{ rows[k+a][k+a]=m; });
        panels.forEach((p,j)=>{
          if(p.body!==b || !active[j]) return;
          const d=data[j], massFactor=density*span*p.length;
          for(let a=0;a<3;a++) {
            rows[k+a][j]-=massFactor*d.rigid[a];
            rhs[k+a]+=massFactor*(a===2 ? d.baseTorque : d.base*p.normal[a]);
          }
        });
      }
      const values=rhs.every(x=>x===0) ? new Float64Array(size) : solve(rows,rhs);
      // In a completely sealed component the absolute pressure is undetermined
      // if a constant changes no free-body impulse. Choose zero minimum trace.
      for(const columns of gauges) {
        const minimum=Math.min(...Array.from(columns,([i,base])=>base+values[i]));
        for(const i of columns.keys()) values[i]-=minimum;
      }
      return values;
    }

    // Dual feasibility gives the contact set. A releasing face gets the same
    // zero pressure as a free boundary. Restore contact if it would penetrate.
    const active=panels.map(p=>compact ? Boolean(compact.activeAt.get(p)) : !freeMotion && Boolean(p.body || p.twin));
    const seen=new Set();
    let values=new Float64Array(size), iterations=0;
    if(compact) {
      iterations=compact.iterations;
      for(const [j,p] of panels.entries()) {
        const grad=compact.gradient(p.domain), correction=sub2(grad,preferred.gradient(p.center));
        if(!active[j]) values[j]=dot2(correction,p.normal);
        else if(!p.twin) values[j]=compact.potential(p.domain,p.center)-data[j].base;
        else if(j<p.twin.index) {
          values[j]=compact.potential(p.domain,p.center);
          values[p.twin.index]=dot2(sub2(plus2(preferred.velocity(p.center),p.drift),grad),p.normal);
        }
      }
      for(const b of dynamic) {
        const v=compact.bodySpeeds.get(b), initial=speeds.get(b), k=bodyIndex.get(b);
        for(let a=0;a<3;a++) values[k+a]=v[a]-initial[a];
      }
    }
    while(!freeMotion && !compact) {
      const signature=active.map(x=>x?'1':'0').join('');
      if(seen.has(signature) || iterations>4*n+4) throw RangeError('Section pressure contact set did not converge.');
      seen.add(signature); iterations++;
      values=withContacts(active);
      let release=-1, approach=-1, tension=0, penetration=0;
      for(let j=0;j<n;j++) {
        const p=panels[j], d=data[j];
        if((!p.body && !p.twin) || (p.twin && p.twin.index<j)) continue;
        if(active[j]) {
          const pressure=p.twin ? values[j] : d.base+values[j];
          const eps=256*Number.EPSILON*Math.max(1,Math.abs(d.base),Math.abs(values[j]));
          if(pressure < -eps && pressure < tension) { tension=pressure; release=j; }
        } else {
          const k=bodyIndex.get(p.body);
          const correction=k===undefined ? 0 : dot3(d.rigid,values.subarray(k,k+3));
          const relative=d.q-values[j]-correction+(p.twin ? data[p.twin.index].q-values[p.twin.index] : 0);
          const eps=256*Number.EPSILON*Math.max(1,Math.abs(d.q),Math.abs(values[j]),Math.abs(correction));
          if(relative>eps && relative>penetration) { penetration=relative; approach=j; }
        }
      }
      if(release<0 && approach<0) break;
      const j=release>=0 ? release : approach;
      active[j]=release<0;
      if(panels[j].twin) active[panels[j].twin.index]=active[j];
    }
    const loads=new Map(bodies.map(b=>[b.id,{impulse:zero(),angularImpulse:0,
      velocity:speeds.get(b).slice(0,2),angularVelocity:speeds.get(b)[2]}]));
    const traces=freeMotion ? [] : panels.map((p,j)=>{
      const d=data[j];
      if(!active[j]) return {phi:d.phi,q:values[j]};
      if(p.twin) {
        const k=p.twin.index, speed=values[Math.max(j,k)];
        return {phi:values[Math.min(j,k)]+d.phi,q:d.q-(j<k ? speed : -speed)};
      }
      const load=loads.get(p.body.id), factor=density*span*p.length, k=bodyIndex.get(p.body);
      load.impulse=plus2(load.impulse,p.normal,factor*(d.base+values[j]));
      load.angularImpulse+=factor*(compact ? compact.potential(p.domain,p.center)*d.rigid[2]+
        dot2(compact.gradient(p.domain),p.tangent)*cross2(p.tangent,p.normal)*p.length**2/12 :
        d.baseTorque+values[j]*d.rigid[2]);
      const dv=k===undefined ? [0,0,0] : values.subarray(k,k+3);
      return {phi:values[j],q:d.q-dot3(d.rigid,dv)};
    });
    for(const b of dynamic) {
      const load=loads.get(b.id), k=bodyIndex.get(b);
      load.velocity=plus2(load.velocity,values.subarray(k,k+2));
      load.angularVelocity+=values[k+2];
    }
    function sample(point) {
      const cell=components.find(c=>sectionContains(c,point,tolerance));
      if(!cell) return null;
      if(freeMotion) return {velocity:plus2(preferred.velocity(point),cell.drift),pressureImpulse:0};
      if(compact) return {velocity:[...compact.velocity[components.indexOf(cell)]],
        pressureImpulse:density*compact.potential(cell,point)};
      let potential=preferred.potential(point), gradient=preferred.gradient(point);
      for(let i=0;i<cell.panels.length;i++) {
        const p=cell.panels[i], d=traces[cell.start+i], rel=sub2(point,p.center);
        if(Math.abs(dot2(rel,p.normal))<=tolerance && Math.abs(dot2(rel,p.tangent))<=p.length/2+tolerance)
          throw RangeError('Use the boundary trace on a wet edge.');
        const v=layer(p,point,cell.reference);
        potential+=v.G*d.q-v.H*d.phi;
        gradient=plus2(plus2(gradient,v.gradG,d.q),v.gradH,-d.phi);
      }
      return {velocity:plus2(sub2(preferred.velocity(point),gradient),cell.drift),pressureImpulse:density*potential};
    }
    // One implicit midpoint map acts on all material positions. In a smooth
    // planar divergence-free field its Jacobian determinant is one wherever
    // the implicit solution is regular. Reversing the duration gives its
    // local inverse. Keep the same step partition when applying the inverse.
    function carry(point,{duration=seconds,steps=1,positionTolerance=1e-10}={}) {
      if(!Number.isFinite(duration) || !Number.isSafeInteger(steps) || steps<1 ||
          !(Number.isFinite(positionTolerance) && positionTolerance>0))
        throw RangeError('Expected finite duration, positive step count and position tolerance.');
      const cell=components.find(c=>sectionContains(c,point,tolerance));
      if(!cell) return {status:'unresolved',reason:'outside current wet support'};
      const h=duration/steps;
      let current=[...point], evaluations=0;
      for(let step=0;step<steps;step++) {
        let mid=current, converged=false;
        if(compact) {
          mid=plus2(current,compact.velocity[components.indexOf(cell)],h/2);
          evaluations++;
          converged=true;
        } else if(freeMotion && affine) {
          // Solve the two midpoint equations directly. This still uses the
          // same motion map as a nonlinear field, including for its inverse.
          const a=1-h*lx[0]/2,b=-h*ly[0]/2,c=-h*lx[1]/2,d=1-h*ly[1]/2;
          const det=a*d-b*c;
          if(Math.abs(det)<=32*Number.EPSILON*(Math.abs(a*d)+Math.abs(b*c))) return {status:'unresolved',reason:'singular midpoint map'};
          const v=plus2(preferred.velocity(current),cell.drift);
          mid=plus2(current,[(d*v[0]-b*v[1])/det,(a*v[1]-c*v[0])/det],h/2);
          evaluations++;
          converged=true;
        }
        for(let iter=0;!converged && iter<48;iter++) {
          if(!sectionContains(cell,mid,tolerance)) return {status:'unresolved',reason:'midpoint leaves current support'};
          const atBoundary=cell.panels.some(p=>{
            const rel=sub2(mid,p.center);
            return Math.abs(dot2(rel,p.normal))<=tolerance && Math.abs(dot2(rel,p.tangent))<=p.length/2+tolerance;
          });
          if(atBoundary) return {status:'unresolved',reason:'moving boundary trace required'};
          const next=plus2(current,sample(mid).velocity,h/2);
          evaluations++;
          if(Math.hypot(...sub2(next,mid))<=positionTolerance/2) { converged=true; break; }
          mid=next;
        }
        if(!converged) return {status:'unresolved',reason:'implicit motion failed to converge'};
        const end=plus2(mid,sub2(mid,current));
        if(!wetChord(cell,current,end,tolerance)) return {status:'unresolved',reason:'swept path leaves current support'};
        current=end;
      }
      return {status:'mapped',point:current,evaluations};
    }

    // This pushforward can leave the initial support. All positions receive
    // the same displacement and the same amount survives changes of observer.
    function advanceSupport() {
      if(compact && !acceleration.some(Boolean))
        return translateUntilContact(components,bodies,compact.bodySpeeds,i=>compact.velocity[i],[0,0],seconds,tolerance);
      if(!freeMotion || !uniform)
        return {status:'unresolved',reason:'deforming occupied support'};
      return translateUntilContact(components,bodies,speeds,coefficients[0],acceleration,seconds,tolerance);
    }

    function freeSurface() {
      if(!uniform || freeMotion || components.length<2) return null;
      return joinedPotential(components,c=>plus2(coefficients[0],c.drift),active,panelLength);
    }

    return {sample,carry,advanceSupport,freeSurface,loads,boundary:panels.map((p,i)=>({center:[...p.center],normal:[...p.normal],length:p.length,
      body:p.body?.id ?? null,neighbor:p.twin?.index ?? null,contact:active[i],
      pressureImpulse:active[i] ? density*(p.twin ? values[Math.min(i,p.twin.index)] : data[i].base+traces[i].phi) : 0})),
      volume:area*span,pressureUnknowns:freeMotion ? 0 : compact ? 3*components.length : n,rigidUnknowns:freeMotion ? 0 : size-n,contactIterations:iterations};
  }
  function amounts() {
    return components.flatMap(c=>c.patches.map(polygon=>({
      polygon:polygon.map(p=>p.slice(0,2)),velocity:[...c.drift]
    })));
  }
  function velocityAt(point) {
    const cell=components.find(c=>sectionContains(c,point,tolerance));
    return cell ? [...cell.drift] : null;
  }
  return {project,amounts,velocityAt,volume:area*span,components:components.length,pressureUnknowns:n};
}
