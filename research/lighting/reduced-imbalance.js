// A whole-boundary error certificate after exact simultaneous elimination.
// Positive angular weights are used only to test physical residuals. They
// carry no illumination values and do not enter the renderer.
import { exact, addQ, subQ, mulQ, divQ } from '../../src/authored-scalar.js';
import { adjoint } from './adjoint-loss.js';
const zero=exact(0),one=exact(1);
const max=a=>a.reduce((x,y)=>subQ(x,y).n>0n?x:y,zero);
const weighted=(a,b)=>a.reduce((s,x,i)=>addQ(s,mulQ(x,b[i])),zero);
const up=(v)=>{const x=100000000n;return Number((v.n*x+v.d-1n)/v.d)/Number(x);};

export function reducedImbalance(geometry,eliminated,rho,base,mass,weight){
  const retained=eliminated.map(z=>!z);
  // The underlying zero-interaction certificate comes from oriented
  // hemisphere and connectivity tests. Suppress any looser angular cap
  // between members of the eliminated group in this proof as well.
  const geom={...geometry,caps:geometry.caps.map((v,i)=>v.map((c,j)=>eliminated[i]&&eliminated[j]?zero:c))};
  for(const [i,row] of geom.required.entries())for(const [j,m] of row)
    if(eliminated[i]&&eliminated[j]&&m.n)throw Error('Elimination conflicts with mandatory capture');
  const apply=w=>adjoint(geom,w.map((v,i)=>mulQ(v,rho[i])));
  function test(w){
    const first=apply(w.map((v,i)=>retained[i]?v:zero));
    const continuation=w.map((v,i)=>retained[i]?v:first[i]),reduced=apply(continuation);
    const q=max(w.map((v,i)=>retained[i]?divQ(reduced[i],v):zero));
    if(subQ(one,q).n<=0n)throw Error('Reduced contraction was not established');
    const cost=apply(continuation.map((v,i)=>retained[i]?v:addQ(one,v)));
    let bound=weighted(base,first.map((v,i)=>retained[i]?reduced[i]:v));
    for(const [i,v] of mass.entries())if(retained[i])
      bound=addQ(bound,mulQ(v,subQ(reduced[i],w[i])));
    return {cost,q,bound};
  }
  const residual=test(weight.map(()=>one)),error=test(weight);
  for(const [i,w] of weight.entries())if(retained[i]&&subQ(w,addQ(one,error.cost[i])).n<0n)
    throw Error('Lifetime certificate does not cover restoration on hidden surfaces');
  return {reducedContractionUpper:up(error.q),unweightedReducedContractionUpper:up(residual.q),
    fullRestoredResidualL1Upper:up(residual.bound),fullRestoredErrorL1Upper:up(error.bound)};
}
