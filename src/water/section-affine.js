// Try the original pressure conditions directly in the affine potential
// family. A feasible field has constant projected velocity in each region.
// Inconsistent equations leave the boundary integral solver its full domain.
import { cross2, dot2, plus2, sub2 } from './section-boundary.js';

const inner = (a,b) => a.reduce((s,v,i) => s+v*b[i],0);

function consistentSolution(equations,size) {
  // Power-of-two row scaling preserves exact binary coefficients. In a
  // simple aligned contact this avoids turning equal velocities into a new
  // zero-time collision merely by normalizing a constraint by its norm.
  const a=equations.map(({row,right})=>{
    const maximum=row.reduce((v,x)=>Math.max(v,Math.abs(x)),0);
    const factor=maximum ? 2**Math.floor(Math.log2(maximum)) : 1;
    return Float64Array.from([...row,right],v=>v/factor);
  });
  const pivots=[], x=new Float64Array(size);
  for(let col=0;col<size && pivots.length<a.length;col++) {
    const i=pivots.length;
    let best=i;
    for(let k=i+1;k<a.length;k++) if(Math.abs(a[k][col])>Math.abs(a[best][col])) best=k;
    if(Math.abs(a[best][col])<=64*size*Number.EPSILON) continue;
    [a[i],a[best]]=[a[best],a[i]];
    for(let k=i+1;k<a.length;k++) {
      const factor=a[k][col]/a[i][col];
      if(!factor) continue;
      for(let j=col+1;j<=size;j++) a[k][j]-=factor*a[i][j];
      a[k][col]=0;
    }
    pivots.push(col);
  }
  for(let i=pivots.length-1;i>=0;i--) {
    const col=pivots[i];
    let value=a[i][size];
    for(let j=col+1;j<size;j++) value-=a[i][j]*x[j];
    x[col]=value/a[i][col];
  }
  // Check every original equation, including all dependent rows.
  for (const {row,right} of equations) {
    const magnitude=row.reduce((sum,v,i)=>sum+Math.abs(v*x[i]),Math.abs(right));
    if(!Number.isFinite(magnitude) ||
       Math.abs(inner(row,x)-right)>512*size*Number.EPSILON*Math.max(1,magnitude)) return null;
  }
  return x;
}

export function affinePressure(components,bodies,incomingSolids,incomingWater,densitySpan) {
  const index=new Map(components.map((c,i)=>[c.id,i]));
  const mobile=bodies.filter(b=>b.free), mobileIndex=new Map(mobile.map((b,i)=>[b,3*(components.length+i)]));
  const size=3*(components.length+mobile.length);
  const origin=components.map(c=>c.outline[0].a);
  const scale=Math.max(...components.map((c,i)=>Math.max(...c.outline.map(e=>Math.hypot(...sub2(e.b,origin[i]))))));
  // Pressure depends on relative motion. Give the feasibility check the same
  // equations when a common translation is added or all speeds are rescaled.
  const incoming=[...incomingWater,...incomingSolids.values()];
  const frame=[0,1].map(axis=>incoming.reduce((lowest,v)=>Math.min(lowest,v[axis]),Infinity));
  const relativeWater=incomingWater.map(v=>sub2(v,frame));
  const relativeSolids=bodies.map(b=>{
    const v=incomingSolids.get(b);
    return [...sub2(v,frame),v[2]];
  });
  const maximum=Math.max(...relativeWater.flat().map(Math.abs),
    ...relativeSolids.flatMap(([x,y,w])=>[Math.abs(x),Math.abs(y),Math.abs(w)*scale]));
  if(!Number.isFinite(maximum)) return null;
  const speedUnit=maximum ? 2**Math.min(1023,Math.floor(Math.log2(maximum))) : 1;
  const preferred=relativeWater.map(v=>v.map(x=>x/speedUnit));
  const speeds=new Map(bodies.map((b,i)=>[b,relativeSolids[i].map(x=>x/speedUnit)]));
  const faces=[];
  components.forEach((c,i)=>{
    for(const edge of c.outline) {
      const j=index.get(edge.neighbor);
      if(j!==undefined && j<i) continue;
      faces.push({...edge,i,j,active:Boolean(edge.body || j!==undefined)});
    }
  });

  const tolerance=512*Number.EPSILON*size*Math.max(1,...preferred.flat().map(Math.abs),...Array.from(speeds.values()).flat().map(Math.abs));
  function addGradient(eq,i,d,weight) {
    eq.row[3*i]-=weight*d[0];
    eq.row[3*i+1]-=weight*d[1];
    eq.right-=weight*dot2(preferred[i],d);
  }
  function addPressure(eq,i,point,weight) {
    addGradient(eq,i,sub2(point,origin[i]),weight/scale);
    eq.row[3*i+2]+=weight;
  }
  const gradient=(x,i)=>sub2(preferred[i],x.subarray(3*i,3*i+2));
  const pressure=(x,i,p)=>dot2(gradient(x,i),sub2(p,origin[i]))/scale+x[3*i+2];

  function constraints() {
    const equations=[];
    const equation=right=>{
      const eq={row:new Float64Array(size),right};
      equations.push(eq);
      return eq;
    };
    const momentRows=new Map();
    for(const b of mobile) {
      const k=mobileIndex.get(b);
      const rows=[0,1,2].map(a=>{ const eq=equation(0); eq.row[k+a]=1; return eq; });
      momentRows.set(b,rows);
    }
    for(const e of faces) {
      const {i,j,body,normal:n}=e;
      if(!e.active) {
        for(const point of [e.a,e.b]) {
          addPressure(equation(0),i,point,1);
          if(j!==undefined) addPressure(equation(0),j,point,1);
        }
        continue;
      }
      if(j!==undefined) {
        for(const point of [e.a,e.b]) {
          const row=equation(0);
          addPressure(row,i,point,1); addPressure(row,j,point,-1);
        }
        const {row}=equation(0);
        row[3*i]=n[0]; row[3*i+1]=n[1]; row[3*j]=-n[0]; row[3*j+1]=-n[1];
      } else {
        const k=mobileIndex.get(body), b=speeds.get(body);
        for(const point of [e.a,e.b]) {
          const arm=cross2(sub2(point,body.center),n);
          const {row}=equation(dot2(b,n)+arm*b[2]);
          row[3*i]=n[0]; row[3*i+1]=n[1];
          if(k!==undefined) { row[k]=-n[0]; row[k+1]=-n[1]; row[k+2]=-arm/scale; }
        }
        if(k===undefined) continue;
        const direction=sub2(e.b,e.a), mid=plus2(e.a,direction,.5);
        const massFactor=densitySpan*Math.hypot(...direction)*scale;
        const rows=momentRows.get(body);
        addPressure(rows[0],i,mid,-massFactor*n[0]/body.mass);
        addPressure(rows[1],i,mid,-massFactor*n[1]/body.mass);
        // Integrate two linear factors about the midpoint. The odd terms
        // vanish identically, including torque from a centered uniform load.
        addPressure(rows[2],i,mid,-massFactor*scale*cross2(sub2(mid,body.center),n)/body.inertia);
        addGradient(rows[2],i,direction,-massFactor*cross2(direction,n)/(12*body.inertia));
      }
    }
    return consistentSolution(equations,size);
  }

  const seen=new Set();
  for(let iteration=0;iteration<=2*faces.length;iteration++) {
    const signature=faces.map(e=>Number(e.active)).join('');
    if(seen.has(signature)) return null;
    seen.add(signature);
    const x=constraints();
    if(!x) return null;
    const velocity=preferred.map((_,i)=>[x[3*i],x[3*i+1]]);
    const bodySpeeds=new Map(bodies.map(b=>{
      const v=speeds.get(b), k=mobileIndex.get(b);
      return [b,k===undefined ? [...v] : [v[0]+x[k],v[1]+x[k+1],v[2]+x[k+2]/scale]];
    }));
    let changed=false;
    for(const e of faces) {
      if(!e.body && e.j===undefined) continue;
      const pa=pressure(x,e.i,e.a), pb=pressure(x,e.i,e.b);
      if(e.active && Math.min(pa,pb)<-tolerance) {
        if(Math.max(pa,pb)>tolerance) return null;
        e.active=false; changed=true; break;
      }
      if(!e.active) {
        const other=e.body ? bodySpeeds.get(e.body) : velocity[e.j];
        const speed=dot2(sub2(velocity[e.i],other),e.normal);
        const approach=p=>speed-(e.body ? other[2]*cross2(sub2(p,e.body.center),e.normal) : 0);
        if(Math.max(approach(e.a),approach(e.b))>tolerance) { e.active=true; changed=true; break; }
      }
    }
    if(changed) continue;
    const activeAt=new Map();
    for(const c of components) for(const p of c.panels) {
      if(!p.body && !p.twin) continue;
      const i=index.get(c.id);
      activeAt.set(p,faces.some(e=>{
        if(!e.active || (e.i!==i && e.j!==i) || (p.body ? p.body!==e.body : e.j===undefined)) return false;
        const d=sub2(e.b,e.a), r=sub2(p.center,e.a), q=dot2(r,d);
        return Math.abs(cross2(r,d))<=64*Number.EPSILON*scale*Math.hypot(...d) && q>=0 && q<=dot2(d,d);
      }));
    }
    const toWorld=v=>plus2(frame,v,speedUnit);
    const outgoingSolids=new Map(bodies.map(b=>{
      if(!b.free) return [b,[...incomingSolids.get(b)]];
      const v=bodySpeeds.get(b);
      return [b,[...toWorld(v),v[2]*speedUnit]];
    }));
    return {velocity:velocity.map(toWorld),bodySpeeds:outgoingSolids,activeAt,unknowns:size,iterations:iteration+1,
      potential:(c,p)=>speedUnit*scale*pressure(x,index.get(c.id),p),
      gradient:c=>gradient(x,index.get(c.id)).map(v=>v*speedUnit)};
  }
  return null;
}
