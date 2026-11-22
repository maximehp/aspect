// Fourier–Galerkin evolution of density and velocity potential. Products add
// wavevectors. No spatial samples enter a time step or an impulse.
import {capillaryEnergy} from '../water/capillary-energy.js';

export function capillaryTransform({degree, lengths, material, maxProducts=4_000_000}) {
  if (!Number.isInteger(degree) || degree < 1 || degree > 32 ||
      !(Number.isSafeInteger(maxProducts) && maxProducts>=0) || lengths.length !== 3 || !lengths.every(x => x > 0 && Number.isFinite(x)))
    throw RangeError('Invalid spectral domain');
  const {A,kappa,midpoint,halfJump}=capillaryEnergy(material);
  const waves=[], K=degree, stride=4*K+1, center=2*K*(1+stride+stride**2);
  const index=new Int32Array(stride**3).fill(-1);
  const encode=(i,j,k)=>i+stride*j+stride**2*k;
  for(let i=-K;i<=K;i++) for(let j=-K+Math.abs(i);j<=K-Math.abs(i);j++){
    const span=K-Math.abs(i)-Math.abs(j);
    for(let k=-span;k<=span;k++){
      const code=encode(i,j,k);index[code+center]=waves.length;
      waves.push({n:[i,j,k],code,q:[i,j,k].map((v,a)=>2*Math.PI*v/lengths[a])});
    }
  }
  const count=waves.length, zero=index[center], volume=lengths.reduce((a,b)=>a*b);
  const newField=()=>new Float64Array(4*count);
  function addMode(field,k,offset,re,im){
    if(k.length!==3 || !k.every(Number.isSafeInteger) || k.reduce((s,v)=>s+Math.abs(v),0)>K)
      throw RangeError('Input mode exceeds the retained degree');
    const p=4*index[center+encode(...k)]+offset;field[p]+=re;field[p+1]+=im;
  }
  function addReal(field,terms,offset){
    for(const {k,cos=0,sin=0} of terms){
      if(!Number.isFinite(cos+sin))throw RangeError('Invalid mode amplitude');
      addMode(field,k,offset,cos/2,-sin/2);
      addMode(field,k.map(x=>-x),offset,cos/2,sin/2);
    }
  }
  function initial({mean,density=[],potential=[],boost=[0,0,0]}){
    if(boost.length!==3 || !boost.every(Number.isFinite) || !(mean>0 && Number.isFinite(mean)))throw RangeError('Invalid mean density');
    const field=newField();field[4*zero]=mean;addReal(field,density,0);addReal(field,potential,2);
    return {time:0,field,boost:[...boost]};
  }
  function impulse(state,potential){
    const field=state.field.slice();addReal(field,potential,2);
    return {...state,field};
  }

  // Precompute ordered interactions admitted by the Galerkin projection.
  // The projected quartic energy is A ||P[(rho-midpoint)^2]-halfJump^2||^2.
  // Its derivative and the kinetic flux use the same orthogonal projection.
  let table;
  function products(){
    if(table)return table;
    const starts=new Int32Array(count+1);
    let total=0;
    for(let p=0;p<count;p++){
      starts[p]=total;
      for(const w of waves)if(index[center+waves[p].code+w.code]>=0)total++;
      if(total>maxProducts)throw RangeError('Fourier interaction memory budget exceeded');
    }
    starts[count]=total;
    const right=new Int32Array(total),outMode=new Int32Array(total);
    const pq=new Float64Array(total),kq=new Float64Array(total);
    let e=0;
    for(let p=0;p<count;p++){
      const {code,q:a}=waves[p];
      for(let j=0;j<count;j++){
        const dest=index[center+code+waves[j].code];if(dest<0)continue;
        const b=waves[j].q,dot=a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
        right[e]=j;outMode[e]=dest;pq[e]=dot;kq[e]=dot+b[0]**2+b[1]**2+b[2]**2;e++;
      }
    }
    return table={starts,right,outMode,pq,kq};
  }
  function rate(f){
    const {starts,right,outMode,pq,kq}=products();
    const out=newField(),square=new Float64Array(count*2);
    for(let p=0;p<count;p++){
      const i=4*p,zr=f[i]-(p===zero?midpoint:0),zi=f[i+1],pr=f[i+2],pi=f[i+3];
      if(zr===0 && zi===0 && pr===0 && pi===0 && p!==zero)continue;
      for(let e=starts[p];e<starts[p+1];e++){
        const q=right[e],j=4*q,k=outMode[e],s=2*k,l=4*k;
        const yr=f[j]-(q===zero?midpoint:0),yi=f[j+1],vr=f[j+2],vi=f[j+3];
        square[s]+=zr*yr-zi*yi;square[s+1]+=zr*yi+zi*yr;
        out[l]+=kq[e]*(f[i]*vr-zi*vi);out[l+1]+=kq[e]*(f[i]*vi+zi*vr);
        out[l+2]+=.5*pq[e]*(pr*vr-pi*vi);out[l+3]+=.5*pq[e]*(pr*vi+pi*vr);
      }
    }
    square[2*zero]-=halfJump**2;
    for(let p=0;p<count;p++){
      const i=4*p,zr=-4*A*(f[i]-(p===zero?midpoint:0)),zi=-4*A*f[i+1];
      const q=waves[p].q,cap=-kappa*(q[0]**2+q[1]**2+q[2]**2);
      out[i+2]+=cap*f[i];out[i+3]+=cap*f[i+1];
      if(zr===0 && zi===0)continue;
      for(let e=starts[p];e<starts[p+1];e++){
        const j=2*right[e],l=4*outMode[e];
        out[l+2]+=zr*square[j]-zi*square[j+1];out[l+3]+=zr*square[j+1]+zi*square[j];
      }
    }
    // The mean potential is a gauge. Total mass is the zero density harmonic.
    out.fill(0,4*zero,4*zero+4);
    return out;
  }
  function step(state,h){
    if(!(h>0 && Number.isFinite(h)))throw RangeError('Invalid time step');
    // Spatially uniform density and constant potential are an exact fixed point.
    if(state.field.every((v,i)=>v===0 || Math.floor(i/4)===zero))
      return {...state,time:state.time+h};
    const f=state.field, stage=(der,t)=>f.map((v,i)=>v+t*der[i]);
    const a=rate(f),b=rate(stage(a,h/2)),c=rate(stage(b,h/2)),d=rate(stage(c,h));
    const field=f.map((v,i)=>v+h/6*(a[i]+2*b[i]+2*c[i]+d[i]));
    if(!field.every(Number.isFinite))throw RangeError('Unresolved capillary evolution');
    const next={time:state.time+h,field,boost:state.boost};
    return state.boost.some(v=>v!==0)?translate(next,state.boost.map(v=>v*h)):next;
  }
  function reverseFlow(state){
    const field=state.field.slice();
    for(let i=2;i<field.length;i+=4){field[i]=-field[i];field[i+1]=-field[i+1];}
    return {...state,field,boost:state.boost.map(v=>-v)};
  }
  function translate(state,displacement){
    if(displacement.length!==3 || !displacement.every(Number.isFinite))throw RangeError('Invalid translation');
    const field=state.field.slice();
    for(let p=0;p<count;p++){
      const phase=-waves[p].q.reduce((s,v,i)=>s+v*displacement[i],0),c=Math.cos(phase),s=Math.sin(phase);
      for(const i of [4*p,4*p+2]){
        const re=field[i],im=field[i+1];field[i]=re*c-im*s;field[i+1]=re*s+im*c;
      }
    }
    return {...state,field};
  }
  function sample({field,boost},point){
    let density=0;const velocity=[...boost];
    for(let p=0;p<count;p++){
      const i=4*p,q=waves[p].q,t=q[0]*point[0]+q[1]*point[1]+q[2]*point[2],c=Math.cos(t),s=Math.sin(t);
      density+=field[i]*c-field[i+1]*s;
      const u=-field[i+2]*s-field[i+3]*c;
      for(let d=0;d<3;d++)velocity[d]+=q[d]*u;
    }
    return {density,velocity};
  }
  function inventory({field,boost}){
    const momentum=boost.map(v=>v*field[4*zero]*volume);let active=0;
    for(let p=0;p<count;p++){
      const i=4*p;const j=volume*(field[i+1]*field[i+2]-field[i]*field[i+3]);
      for(let d=0;d<3;d++)momentum[d]+=j*waves[p].q[d];
      if(Math.max(...field.subarray(i,i+4).map(Math.abs))>1e-10)active++;
    }
    return {mass:field[4*zero]*volume,momentum,active};
  }
  // Sparse snapshot with explicit pointwise error budgets. Frequencies are
  // conjugate-paired, so removing a pair preserves a real physical field.
  function compact(state,densityBudget=0,speedBudget=0){
    if(![densityBudget,speedBudget].every(v=>Number.isFinite(v)&&v>=0))throw RangeError('Invalid simplification budget');
    const candidates=[],f=state.field,mean=f[4*zero];
    for(let p=0;p<count;p++){
      if(waves[p].code<=0)continue;
      const i=4*p, amp=2*Math.hypot(f[i],f[i+1]), speed=2*Math.hypot(...waves[p].q)*Math.hypot(f[i+2],f[i+3]);
      if(amp===0 && speed===0)continue;
      const drift=2*(f[i+1]*f[i+2]-f[i]*f[i+3])/mean;
      const compensation=waves[p].q.map(v=>v*drift);
      const cost=speed+Math.hypot(...compensation);
      const score=(amp?amp/(densityBudget||Number.MIN_VALUE):0)+(cost?cost/(speedBudget||Number.MIN_VALUE):0);
      candidates.push({p,amp,cost,compensation,score});
    }
    candidates.sort((a,b)=>a.score-b.score);
    let densityBound=0,speedBound=0;const boost=[...state.boost],ids=[],terms=[];
    for(const c of candidates){
      if(densityBound+c.amp<=densityBudget && speedBound+c.cost<=speedBudget){
        densityBound+=c.amp;speedBound+=c.cost;
        for(let d=0;d<3;d++)boost[d]+=c.compensation[d];
      }else{
        ids.push(c.p);terms.push(...f.subarray(4*c.p,4*c.p+4));
      }
    }
    return {time:state.time,degree,domain:[...lengths],mean,boost,ids:Uint32Array.from(ids),
      terms:Float64Array.from(terms),densityBound,speedBound};
  }
  function restore(saved){
    if(saved.degree!==degree || !saved.domain.every((v,d)=>v===lengths[d]))throw RangeError('Snapshot domain mismatch');
    const f=newField();f[4*zero]=saved.mean;
    saved.ids.forEach((p,j)=>{
      const opposite=index[center-waves[p].code],offset=4*j;
      for(let d=0;d<4;d++){
        const v=saved.terms[offset+d];f[4*p+d]=v;f[4*opposite+d]=d%2?-v:v;
      }
    });
    return {time:saved.time,field:f,boost:[...saved.boost]};
  }
  return {initial,impulse,reverseFlow,translate,step,sample,inventory,compact,restore,waves,lengths:[...lengths],degree,
    get orderedProducts(){return table?.right.length??0;},coefficientBytes:4*count*8};
}
