// Orthogonal cubic remainders add one generalized velocity each. The
// mobile amplitudes, all affine fields and compressive impulses minimize
// one quadratic. Curves with unresolved integrals or normal traces keep
// their current amplitude for this interval.
import { length, scale } from './geometry.js';
import { normalRemainderUpper, remainderMass } from './volume-shear.js';
import { projectVolume } from './volume-projection.js';

export function curveSystem(owners,size) {
  const curved=owners.filter(o=>o.remainder),index=new Map(curved.map((o,i)=>[o,i]));
  const rows=curved.map(()=>new Float64Array(size)),gram=curved.map(()=>new Float64Array(curved.length));
  function add(block,local) {
    local.owners.forEach((o,i)=>{
      const row=index.get(o);
      local.rows[i].forEach((v,k)=>{rows[row][block.forms[k].column]+=v;});
      local.owners.forEach((b,j)=>{gram[row][index.get(b)]+=local.gram[i][j];});
    });
  }
  function tangent(o,contacts) {
    const eps=512*Number.EPSILON*Math.max(o.remainder.bound,...o.remainder.s.velocity.map(length));
    return contacts.every(c=>{
      if(c.left!==o.id && c.right!==o.id) return true;
      return Math.max(normalRemainderUpper(o,c.point,c.normal),normalRemainderUpper(o,c.point,scale(c.normal,-1)))<=eps;
    });
  }
  function solve(contacts,metric,preferred,amount,complete) {
    const mobile=curved.filter((o,i)=>complete && gram[i][i]>0 && tangent(o,contacts) && remainderMass(o)>0);
    const active=new Set(mobile),amplitudes=new Map(curved.map(o=>[o,1]));
    // Scale each additional basis to unit RMS speed on its carrier.
    const rms=mobile.map(o=>Math.sqrt(remainderMass(o)/o.mass));
    const fixed=curved.filter(o=>!active.has(o)),total=size+mobile.length;
    const load=new Float64Array(total);
    for(const o of fixed) rows[index.get(o)].forEach((v,k)=>{load[k]+=v;});
    let h=metric,domains=owners,q=preferred;
    if(mobile.length) {
      h=Array.from({length:total},()=>new Float64Array(total));
      metric.forEach((row,i)=>h[i].set(row));
      domains=[...owners]; q=new Float64Array(total); q.set(preferred);
      mobile.forEach((o,i)=>{
        const row=index.get(o),k=size+i;
        rows[row].forEach((v,j)=>{h[k][j]=h[j][k]=v/rms[i];});
        mobile.forEach((p,j)=>{h[k][size+j]=gram[row][index.get(p)]/(rms[i]*rms[j]);});
        for(const p of fixed) load[k]+=gram[row][index.get(p)]/rms[i];
        domains.push({free:true,offset:k,modes:[0],inertia:[[o.mass]]});
        q[k]=rms[i];
      });
    }
    const solved=projectVolume(domains,contacts,h,q,amount,load);
    mobile.forEach((o,i)=>amplitudes.set(o,solved.result[size+i]/rms[i]));
    const curveLoad=new Float64Array(size);
    for(const [o,a] of amplitudes) rows[index.get(o)].forEach((v,j)=>{curveLoad[j]+=a*v;});
    return {...solved,result:solved.result.subarray(0,size),amplitudes,curveLoad,solvedCurveModes:mobile.length};
  }
  return {add,solve};
}
