// The packet records a closed convex dielectric and the settled quadratic
// source on its tetrahedra. Bound a single affine source everywhere using
// the ten degree-two Bernstein coefficients per tetrahedron. This bound is
// for the in-volume supply; the refracted and reflected boundary inputs are
// distinct terms in the optical equation.
import {dielectric} from '../optical-operations.js';
import {factorSystem} from '../linear-system.js';
import {tetraVertices} from './solid-chord-field.js';
import {along,dot,minus,unit} from './region-geometry.js';

function sourceFit(medium,bank){
  const {base,c}=medium,at=4*(base+4),nodes=bank[at],tree=bank[at+1];
  if(!nodes)return;
  const rhs=Array.from({length:3},()=>[0,0,0,0]);
  const gram=Array.from({length:4},()=>[0,0,0,0]);
  let controls=0;
  function visit(write){
    for(let j=0;j<nodes;j++){
      const row=bank[4*(tree+2*j)+7];if(row<0)continue;
      const points=tetraVertices(bank,row),curved=bank[4*row+3]>0,values=[];
      if(!points)return false;
      for(let i=0;i<4;i++){
        const addr=4*bank[4*(row+1+i)+3],v=Array.from(bank.subarray(addr,addr+3));
        if(curved)for(let k=0;k<3;k++)v[k]+=bank[4*(row+5+i)+k];
        values.push(v);write(points[i],v);
      }
      let pair=0;
      for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
        const v=values[i].map((n,k)=>(n+values[j][k]+(curved?bank[4*(row+9+pair)+k]:0))/2);
        write(points[i].map((n,k)=>(n+points[j][k])/2),v);pair++;
      }
    }
    return true;
  }
  if(!visit((p,v)=>{
    const x=[1,...minus(p,c)];controls++;
    for(let i=0;i<4;i++){
      for(let j=0;j<4;j++)gram[i][j]+=x[i]*x[j];
      for(let k=0;k<3;k++)rhs[k][i]+=x[i]*v[k];
    }
  }) || !controls)return;
  const tetrahedra=controls/10;
  const solve=factorSystem(gram),affine=rhs.map(b=>Array.from(solve(b)));
  const low=[Infinity,Infinity,Infinity],high=low.map(x=>-x);
  visit((p,v)=>{
    const delta=minus(p,c);
    for(let k=0;k<3;k++){
      const residual=v[k]-affine[k].reduce((s,b,i)=>s+b*(i?delta[i-1]:1),0);
      low[k]=Math.min(low[k],residual);high[k]=Math.max(high[k],residual);
    }
  });
  return {affine,low,high,tetrahedra,controls};
}

export function convexInteriorFields(shapes,media,bank){
  const fields=new Map();
  for(const [i,m] of media.entries()){
    if(!m.faces || !m.scatter)continue;
    const faces=shapes.filter(s=>s.mediumIndex===i);
    if(faces.length!==m.faces || faces.some(s=>s.kind!==3 || s.r || s.emissive || s.contactLinks.length || s.mat[3]!==faces[0].mat[3]))continue;
    // The geometry compiler certifies closure and convexity. Other owners
    // must also lie strictly outside this solid before a named exit suffices.
    if(shapes.some(s=>s.mediumIndex!==i && !m.c.some((v,k)=>s.lo[k]>v+m.half[k]+1e-6 || s.hi[k]<v-m.half[k]-1e-6)))continue;
    const fit=sourceFit(m,bank);if(!fit)continue;
    const albedo=Array.from(bank.subarray(4*(m.base+3),4*(m.base+3)+3)),ior=faces[0].mat[3];
    function chord(entry,p,d){
      let end=Infinity,exit;
      for(const f of faces){
        if(f.i===entry)continue;
        const v=dot(f.n,d);if(v<=0)continue;
        const t=dot(f.n,minus(f.c,p))/v;
        if(t<end){end=t;exit=f;}
      }
      if(!exit || !(end>0))return;
      const q=along(p,d,end),T=m.sigma.map(k=>Math.exp(-k*end));
      const rgb=[],low=[],high=[];
      for(let k=0;k<3;k++){
        const a=fit.affine[k],x=m.sigma[k]*end,absorbed=-Math.expm1(-x);
        const moment=x<.001?x*(.5+x*(-1/3+x/8)):absorbed/x-T[k];
        const grad=a.slice(1),value=a[0]+dot(grad,minus(p,m.c));
        rgb[k]=albedo[k]*(absorbed*value+end*moment*dot(grad,d));
        low[k]=rgb[k]+absorbed*albedo[k]*fit.low[k];high[k]=rgb[k]+absorbed*albedo[k]*fit.high[k];
      }
      return {end,q,T,exit:exit.i,law:dielectric(d,unit(exit.n),1,ior),rgb,low,high,planeTests:faces.length-1};
    }
    const field={sides:faces.map(s=>s.i),fit,chord};
    for(const f of faces)fields.set(f.i,field);
  }
  return fields;
}

// A normal ray between opposite parallel faces visits exactly the same two
// boundary states. Their attenuation and Fresnel return are independent of
// position throughout the overlap of the two finite faces.
export function opposedInteriorPairs(solids,shapes,media){
  const pairs=new Map();
  for(const group of new Set(solids.values()))for(const id of group.ids){
    const a=shapes[id],medium=media[a.mediumIndex],n=unit(a.n);
    for(const other of group.ids){
      const b=shapes[other],m=unit(b.n);
      if(id===other || !n.every((v,k)=>v===-m[k]) || a.mat[3]!==b.mat[3])continue;
      const length=dot(minus(b.c,a.c),m);if(length<=0)continue;
      const R=((a.mat[3]-1)/(a.mat[3]+1))**2,ratio=medium.sigma.map(s=>R*Math.exp(-length*s));
      if(ratio.some(v=>v>=1))continue;
      const normalizers=ratio.map(v=>1/(1-v*v));
      pairs.set(id,{from:id,to:other,d:m,length,ratio,normalizers});break;
    }
  }
  return pairs;
}
