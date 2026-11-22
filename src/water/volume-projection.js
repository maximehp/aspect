// The dual multiplier is a compressive impulse. Pair resistance is already
// in the metric used to find it, so pressure and shear see the same motion.
import { factorSystem, solve } from './section-linear.js';

export const inner=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);

export function projectVolume(owners,contacts,metric,incoming,amount,curveLoad) {
  const columns=owners.filter(o=>o.free).flatMap(o=>o.modes.map((_,i)=>o.offset+i));
  const index=new Map(columns.map((j,i)=>[j,i]));
  const h=columns.map(i=>amount ? Float64Array.from(columns,j=>amount*metric[i][j]) : new Float64Array(columns.length));
  for(const o of owners) if(o.free) {
    const k=index.get(o.offset);
    for(let i=0;i<o.modes.length;i++) for(let j=0;j<o.modes.length;j++) h[k+i][k+j]+=o.inertia[i][j];
  }
  const apply=factorSystem(h);
  const free=Float64Array.from(incoming);
  if(amount) {
    const change=apply(columns.map(i=>-amount*(inner(metric[i],incoming)+(curveLoad?.[i] ?? 0))));
    columns.forEach((k,i)=>{free[k]+=change[i];});
  }
  const normals=contacts.map(c=>{
    const row=[];
    c.row.forEach((v,k)=>{if(v) row.push([k,v,index.get(k)]);});
    return row;
  });
  const evaluate=(i,q)=>normals[i].reduce((s,[k,v])=>s+v*q[k],0);
  const initial=contacts.map((c,i)=>evaluate(i,free)-c.limit);
  const directions=new Map(),dualColumns=new Map(),lambda=new Float64Array(contacts.length);
  const magnitude=Float64Array.from(free,Math.abs);
  let active=[], result=Float64Array.from(free);
  const roundoff=128*Number.EPSILON;
  const maxIterations=8*(contacts.length+1)**2;
  for(let iteration=0;iteration<maxIterations;iteration++) {
    let add=-1, violation=0, normalVelocityResidual=0;
    for(let i=0;i<contacts.length;i++) {
      const {limit}=contacts[i], v=evaluate(i,result)-limit;
      normalVelocityResidual=Math.max(normalVelocityResidual,v);
      const scale=normals[i].reduce((s,[k,x])=>s+Math.abs(x)*Math.max(magnitude[k],Math.abs(incoming[k])),Math.abs(limit));
      if(v>violation && v>roundoff*scale) { add=i; violation=v; }
    }
    if(add<0) return {result,lambda,iterations:iteration+1,normalVelocityResidual};
    if(active.includes(add)) throw RangeError('Normal velocity residual exceeds the precision of the volume solve.');
    active.push(add);
    if(!directions.has(add)) {
      const d=apply(columns.map(k=>contacts[add].row[k] ?? 0));
      directions.set(add,d);
      dualColumns.set(add,Float64Array.from(normals,row=>row.reduce((s,[,v,k])=>k===undefined ? s : s+v*d[k],0)));
    }
    while(active.length) {
      const gram=active.map(i=>active.map(j=>dualColumns.get(j)[i]));
      let target;
      try { target=solve(gram,active.map(i=>initial[i])); }
      catch(error) {
        if(!(error instanceof RangeError) || active.length<2) throw error;
        // The new normal can be in the span of an already active face.
        // Moving the multipliers along that dependence preserves the
        // primal velocity and releases a redundant row at zero pressure.
        const last=active.length-1, prev=gram.slice(0,last);
        const beta=solve(prev.map(row=>row.slice(0,last)),prev.map(row=>row[last]));
        let remove=-1,distance=Infinity;
        for(let k=0;k<last;k++) if(beta[k]>0) {
          const t=lambda[active[k]]/beta[k];
          if(t<distance) { remove=k; distance=t; }
        }
        if(remove<0) throw RangeError('Incompatible dependent normal constraints.');
        for(let k=0;k<last;k++) lambda[active[k]]=Math.max(0,lambda[active[k]]-distance*beta[k]);
        lambda[active[last]]+=distance;
        lambda[active[remove]]=0; active.splice(remove,1);
        continue;
      }
      let fraction=1,drop=-1;
      active.forEach((j,k)=>{
        if(target[k]<=0 && target[k]<lambda[j]) {
          const t=lambda[j]/(lambda[j]-target[k]);
          if(t<fraction || (drop<0 && t===fraction)) { fraction=t; drop=j; }
        }
      });
      active.forEach((j,k)=>{lambda[j]+=fraction*(target[k]-lambda[j]);});
      if(drop<0) break;
      lambda[drop]=0; active=active.filter(j=>j!==drop);
    }
    result=Float64Array.from(free);
    // Near a balanced contact the sum can be much smaller than its terms.
    // Use the actual arithmetic magnitude for its roundoff check.
    for(let k=0;k<free.length;k++) magnitude[k]=Math.abs(free[k]);
    for(const i of active) columns.forEach((k,j)=>{
      const correction=lambda[i]*directions.get(i)[j];
      result[k]-=correction; magnitude[k]+=Math.abs(correction);
    });
  }
  throw RangeError('Volume pressure constraints failed to converge.');
}
