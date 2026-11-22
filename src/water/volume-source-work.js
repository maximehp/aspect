// Passive labels measure the pair energy after the occupied support and its
// geometric integration rule have been selected. They add no physical modes.
import { clipHull, length, scale, sub } from './geometry.js';
import { axes, extensionForms, extensionMetric, volumeBlock } from './volume-moments.js';
import { radialBoxIntegral } from './volume-displacement.js';
import { radialSupport } from './exchange-law.js';

export function pairBlock(a,b,A,B,domain,weight,accessible) {
  const leftShare=A.shares.get(a.material),rightShare=B.shares.get(b.material);
  const probe=A===B && leftShare && rightShare && leftShare!==rightShare;
  return {a,b,A,B,domain,weight,accessible,forms:extensionForms(A,B,probe),probe,leftShare,rightShare};
}

function sourceFractions(block) {
  if(block.fractions) return block.fractions;
  if(!block.slices) return new Map([[block.material,1]]);
  const volumes=new Map();
  for(const s of block.slices) volumes.set(s.material,(volumes.get(s.material) ?? 0)+s.moments[0]);
  const total=[...volumes.values()].reduce((a,b)=>a+b,0);
  return new Map([...volumes].map(([id,v])=>[id,v/total]));
}

// The two physical halves already exist. If clipping a source sliver loses
// precision, retain its parent labels for bounded measurements on both sides.
export function labelHalves(block,halves,owner) {
  const widths=sub(block.max,block.min),axis=widths.indexOf(Math.max(...widths));
  const mid=block.min[axis]+widths[axis]/2;
  for(const [i,half] of halves.entries()) {
    half.material=block.material;
    if(block.fractions) { half.fractions=block.fractions; continue; }
    if(!block.slices) continue;
    const slices=[];
    try {
      for(const part of block.slices) {
        if(i===0 ? part.max[axis]<=mid : part.min[axis]>=mid) { slices.push(part); continue; }
        if(i===0 ? part.min[axis]>=mid : part.max[axis]<=mid) continue;
        const poly=clipHull(part.polygons,{points:[scale(axes[axis],mid)],normal:scale(axes[axis],i===0 ? 1 : -1)},0);
        if(poly.length) slices.push({...volumeBlock(poly,owner.center,owner.length),material:part.material});
      }
      const total=slices.reduce((s,b)=>s+b.moments[0],0);
      if(slices.length && Math.abs(total-half.moments[0])<=2048*Number.EPSILON*block.moments[0]) {
        if(slices.every(s=>s.material===slices[0].material)) half.material=slices[0].material;
        else half.slices=slices;
        continue;
      }
    } catch(error) { if(!(error instanceof RangeError)) throw error; }
    half.fractions=sourceFractions(block);
  }
}

export function sourceWork(size,radius) {
  const bounded=new Set();
  let integrals=0;

  function record(share,block,local,start,weight) {
    if(share===share.carrier) return;
    if(!share.pairRows) share.pairRows=Array.from({length:6},()=>new Float64Array(size));
    for(let j=0;j<block.forms.length;j++) {
      const col=block.forms[j].column;
      if(col<0) continue;
      for(let i=0;i<6;i++) share.pairRows[i][col]+=weight*local[start+i][j];
    }
  }
  function known(block,local) {
    const {A,B,probe,leftShare,rightShare}=block;
    if(probe) {
      record(leftShare,block,local,block.forms.length-6,1);
      record(rightShare,block,local,block.forms.length-6,-1);
    } else if(A!==B) {
      record(leftShare,block,local,0,1);
      record(rightShare,block,local,A.modes.length,1);
    }
  }
  function exactSlices(block,full) {
    const {a,b,A,B,domain,weight}=block;
    if(a.fractions || b.fractions) return false;
    const left=a.slices ?? [a],right=b.slices ?? [b],plans=[];
    for(let i=0;i<left.length;i++) for(let j=a===b ? i : 0;j<right.length;j++) {
      const c=pairBlock(left[i],right[j],A,B,domain,weight*(a===b && i!==j ? 2 : 1),true);
      if(!c.probe && (A===B || (c.leftShare===A && c.rightShare===B))) continue;
      const support=full ? 'full' : radialSupport(c.a,c.b,radius);
      if(support==='empty') continue;
      const plan=support==='full' ? ()=>extensionMetric(c.forms,c.a,c.b,c.weight) : radialBoxIntegral(c,radius);
      if(!plan) return false;
      plans.push([c,plan]);
    }
    const measured=plans.map(([c,plan])=>[c,plan()]);
    for(const [c,metric] of measured) { known(c,metric); integrals++; }
    return true;
  }
  function add(block,local,extent) {
    if(block.leftShare && block.rightShare) { known(block,local); return; }
    if(extent) {
      try { if(exactSlices(block,extent==='full')) return; }
      catch(error) { if(!(error instanceof RangeError)) throw error; }
    }
    bounded.add(block);
    if(block.A===block.B) return; // The net central wrench on this field vanishes.
    for(const [part,owner,start] of [[block.a,block.A,0],[block.b,block.B,block.A.modes.length]])
      for(const [id,fraction] of sourceFractions(part)) record(owner.shares.get(id),block,local,start,fraction);
  }
  function bounds(relative,amount) {
    const errors=new Map();
    for(const {a,b,A,B,weight} of bounded) {
      const points=x=>[...new Set(x.polygons.flat())];
      const left=points(a),right=points(b);
      const va=left.map(relative.get(A)),vb=right.map(relative.get(B));
      let speed=0;
      for(const u of va) for(const v of vb) speed=Math.max(speed,length(sub(u,v)));
      const m=a.moments[0],n=b.moments[0],measure=weight*Math.min(m*n,4*Math.PI*radius**3/3*Math.min(m,n));
      const impulse=amount*measure*radius**2*speed;
      for(const [part,owner,vertices] of [[a,A,left],[b,B,right]]) {
        if(A!==B && part.material!==undefined) continue;
        for(const id of sourceFractions(part).keys()) {
          const share=owner.shares.get(id),old=errors.get(share) ?? [0,0];
          old[0]+=impulse;
          old[1]+=impulse*Math.max(...vertices.map(p=>length(sub(p,share.center))));
          errors.set(share,old);
        }
      }
    }
    return errors;
  }
  return {add,bounds,get integrals(){return integrals;},get boundedBlocks(){return bounded.size;}};
}
