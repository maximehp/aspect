// For a straight material-to-emitter path, an entry or exit support changes
// when the path meets a medium edge, or the material point meets a medium
// boundary. Restrict those incidences to the finite receiving surface.
import {dot,cross,minus,times,along,plus,unit} from './region-geometry.js';

function section(poly,point,normal){
  const h=poly.map(p=>dot(normal,minus(p,point))),out=[];
  if(Math.min(...h)>=-1e-12 || Math.max(...h)<=1e-12)return null;
  for(let i=0;i<poly.length;i++){
    const j=(i+1)%poly.length;if(h[i]===0)out.push(poly[i]);
    if(h[i]*h[j]<0)out.push(along(poly[i],minus(poly[j],poly[i]),h[i]/(h[i]-h[j])));
  }
  return out.length===2?out:null;
}
function restricted(pair,planes){
  if(!pair)return null;
  const [a,b]=pair,d=minus(b,a);let lo=0,hi=1;
  for(const test of planes){
    const x=test(a),y=test(b);
    if(x<0 && y<0)return null;
    if(x*y<0){const t=x/(x-y);if(x<0)lo=Math.max(lo,t);else hi=Math.min(hi,t);}
  }
  return hi>lo?[along(a,d,lo),along(a,d,hi),1]:null;
}

export function sourceExtinctionEdges(s,lamps,shapes,bank,layout,work){
  const result=[],seen=new Set(),emit=pair=>{
    if(!pair)return;const key=pair.slice(0,2).map(p=>p.map(n=>Math.round(1e8*n)).join('/')).sort().join(';');
    if(!seen.has(key)){result.push(pair);seen.add(key);}
  };
  const clip=(p,n)=>{work.extinctionReceiverSections=(work.extinctionReceiverSections??0)+1;return section(s.v,p,n);};
  function cone(c,a,b){
    const u=minus(a,c),v=minus(b,c),n=cross(u,v),norm=dot(n,n);if(norm<1e-16)return;
    const line=clip(c,n);if(!line)return;
    const A=times(cross(v,n),1/norm),B=times(cross(n,u),1/norm),both=plus(A,B);
    emit(restricted(line,[p=>dot(A,minus(p,c)),p=>dot(B,minus(p,c)),p=>dot(both,minus(p,c))-1]));
  }
  function circle(c,n,r){
    const u=unit(cross(Math.abs(n[1])<.8?[0,1,0]:[1,0,0],n)),v=cross(n,u);
    const steps=Math.ceil(Math.PI/Math.acos(1-.0003));
    return Array.from({length:steps},(_,k)=>plus(along(c,u,r*Math.cos(2*Math.PI*k/steps)),times(v,r*Math.sin(2*Math.PI*k/steps))));
  }
  for(let j=0;j<layout.mediumCount;j++){
    const base=bank[4*(layout.mediumBase+j)],at=4*base,center=Array.from(bank.subarray(at,at+3)),id=bank[at+3];
    if(bank[at+8]===0 && bank[at+9]===0 && bank[at+10]===0)continue;
    if(id>=0){
      const b=shapes[id],height=dot(s.n,minus(b.c,s.c)),rr=b.r*b.r-height*height;
      if(rr>0){
        const ring=circle(along(b.c,s.n,-height),s.n,Math.sqrt(rr));
        for(let i=0;i<ring.length;i++)emit([ring[i],ring[(i+1)%ring.length],1]);
      }
      for(const l of lamps){
        const d=minus(b.c,l.c),dist=dot(d,d),f=1-b.r*b.r/dist;if(f<=0)continue;
        const ring=circle(along(l.c,d,f),unit(d),b.r*Math.sqrt(f));
        for(let i=0;i<ring.length;i++)cone(l.c,ring[i],ring[(i+1)%ring.length]);
      }continue;
    }
    let faces=[];
    const count=bank[at+11];
    if(count)faces=Array.from({length:count},(_,j)=>{
      const f=shapes[bank[4*(bank[at+7]+j)]];return {n:f.n,c:f.c,v:f.v};
    });
    else for(let k=0;k<3;k++)for(const sign of [-1,1]){
      const u=(k+1)%3,v=(k+2)%3,c=center.slice(),n=[0,0,0];n[k]=sign;c[k]+=sign*bank[at+4+k];
      faces.push({c,n,v:[[-1,-1],[1,-1],[1,1],[-1,1]].map(([a,b])=>{const q=c.slice();q[u]+=a*bank[at+4+u];q[v]+=b*bank[at+4+v];return q;})});
    }
    const inside=faces.map(f=>p=>dot(f.n,minus(f.c,p))+1e-8);
    for(const f of faces){
      emit(restricted(clip(f.c,f.n),inside));
      for(const l of lamps)for(let k=0;k<f.v.length;k++)cone(l.c,f.v[k],f.v[(k+1)%f.v.length]);
    }
  }
  work.extinctionEventEdges=(work.extinctionEventEdges??0)+result.length;return result;
}
