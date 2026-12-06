// Pull the flat part of each rounded-box face back through the continuous
// camera projection. In local coordinates its supporting distance is H/Dk.
// The two tangential slab inequalities are linear after multiplying by Dk
// of fixed sign. A preceding interface and a rear plane have linear inverse
// depth, including in a reflected virtual camera.
const sub=(a,b)=>a.map((x,k)=>x-b[k]);
const dot=(a,b)=>a.reduce((sum,x,k)=>sum+x*b[k],0);
const value=(l,p)=>l[0]*p[0]+l[1]*p[1]+l[2];
export function flatFilletRegions(view,gate,clip,put,stats){
  const cache=new Map(),basis=[view.r,view.v,view.f];
  const maxRay=basis.reduce((sum,q)=>sum+Math.hypot(...q),0);
  function faces(shape,rear){
    const key=shape.i+'/'+(rear?.i??-1);
    if(cache.has(key))return cache.get(key);
    const axes=shape.v.slice(0,3),eye=sub(view.eye,shape.c);
    const local=axes.map(n=>dot(n,eye)),slope=axes.map(n=>basis.map(v=>dot(n,v)));
    const result=[];
    for(let k=0;k<3;k++){
      const sign=Math.sign(local[k]),H=sign*shape.half[k]-local[k];
      if(-sign*H<.0002*(1+Math.hypot(...eye)))continue;
      const forward=Math.sign(H),lines=[];
      function add(coeff,guard){
        const line=[coeff[0],coeff[1],coeff[2]-guard];
        const scale=Math.max(...line.map(Math.abs),1e-20);
        lines.push(line.map(v=>Math.fround(v/scale)));
      }
      add(slope[k].map(v=>forward*v),.002*maxRay);
      for(let j=0;j<3;j++)if(j!==k)for(const side of [-1,1]){
        const core=shape.half[j]+shape.r;
        add(slope[k].map((v,i)=>forward*((core-side*local[j])*v-side*H*slope[j][i])),
          .00004*maxRay*(1+Math.abs(local[j])+Math.abs(H)+core));
      }
      let valid=true;
      for(const [s,side] of [[rear,1],[gate,-1]]){
        if(!s)continue;
        const h=dot(s.n,sub(s.c,view.eye));
        if(Math.abs(h)<.0001){valid=false;break;}
        add(basis.map((v,i)=>side*(slope[k][i]/H-dot(s.n,v)/h)),
          .00006*maxRay*(1+Math.abs(1/H)+Math.abs(1/h)));
      }
      if(valid)result.push({code:-5-2*k-Number(sign<0),lines});
    }
    cache.set(key,result);return result;
  }
  return function overlay(shape,rear,domain,original,expression){
    if(shape.contacts || gate?.contacts || rear?.contacts)return original;
    let fallback=original;
    for(const {code,lines} of faces(shape,rear)){
      let poly=domain;const cuts=[];
      for(const l of lines){
        const values=poly.map(p=>value(l,p));
        if(Math.max(...values)<-.000005){poly=[];break;}
        if(Math.min(...values)>.000005)continue;
        const padded=[l[0],l[1],l[2]+.000005];
        stats.visibilityPolygonClips++;
        poly=clip(poly,padded)[1];
        if(poly.length<3)break;
        cuts.push(l);
      }
      if(poly.length<3)continue;
      let child=expression(shape.i,code,poly);
      for(let i=cuts.length-1;i>=0;i--){
        const node=put(...cuts[i],child);put(fallback,0,0,0);child=node;
      }
      stats.flatFilletRegions=(stats.flatFilletRegions??0)+1;
      fallback=child;
      if(!cuts.length)break;
    }
    return fallback;
  };
}
export const flatFilletHit=`
      if(other<= -5){
        let s=shapes[id];let face=-5-other;let axis=s.vertices[face/2];
        let o=dot(axis.xyz,p-s.center.xyz);let slope=dot(axis.xyz,d);
        let t=(select(axis.w,-axis.w,(face%2)!=0)-o)/slope;
        let n=bodyNormal(s,p+d*t);return Hit(id,t,n,i32(dot(n,d)>0));
      }`;
