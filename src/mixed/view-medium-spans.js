// A camera region on a visible plane sweeps the convex hull of its projected
// corners and the eye. Separate this entire hull from a medium, enclose it,
// or name the only medium face which can truncate its far endpoint.
const minus = (a,b) => a.map((x,k)=>x-b[k]);
const dot = (a,b) => a.reduce((s,x,k)=>s+x*b[k],0);
const cross = (a,b) => a.map((_,k)=>a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]);
const axes = [[1,0,0],[0,1,0],[0,0,1]];
export function viewMediumRegions(shapes,bank,layout,put,stats) {
  if(!layout?.mediumCount)return ()=>-1;
  const media=Array.from({length:layout.mediumCount},(_,i)=>{
    const base=bank[4*(layout.mediumBase+i)], offset=4*base;
    const id=bank[offset+3],count=bank[offset+11],list=bank[offset+7];
    if(id>=0)return {sphere:shapes[id]};
    const c=Array.from(bank.slice(offset,offset+3));
    const faces=count?Array.from({length:count},(_,j)=>{
      const s=shapes[bank[4*(list+j)]];return {n:s.n,c:s.c,code:5+j};
    }):axes.flatMap((v,k)=>[-1,1].map(sign=>{
      const n=v.map(x=>x*sign), h=bank[offset+4+k];
      return {n,c:c.map((x,j)=>x+n[j]*h),code:2+k};
    }));
    return {faces};
  });
  const programs=new Map();
  return (face,view,poly,gate)=>{
    const eye=view.eye;
    const rays=poly.map(([x,y])=>view.f.map((v,k)=>v+view.r[k]*x+view.v[k]*y));
    const planes=gate?[gate,face]:[face];
    const cos=Math.min(...planes.flatMap(s=>rays.map(d=>Math.abs(dot(d,s.n))/Math.hypot(...d))));
    if(cos<.005)return -1;
    const times=s=>rays.map(d=>dot(s.n,minus(s.c,eye))/dot(d,s.n));
    const ends=times(face),starts=gate?times(gate):rays.map(()=>0);
    if(ends.some((t,i)=>starts[i]<0 || t<=starts[i]))return -1;
    const project=ts=>rays.map((d,i)=>d.map((v,k)=>eye[k]+v*ts[i]));
    const near=gate?project(starts):[eye],hull=[...near,...project(ends)];
    const pad=.00008*(1+Math.max(...hull.flat().map(Math.abs)))/cos;
    const codes=[];
    for(const m of media){
      stats.viewMediumTests=(stats.viewMediumTests??0)+1;
      if(m.sphere){
        const {c,r}=m.sphere,q=hull.map(p=>minus(p,c));
        if(q.every(d=>Math.hypot(...d)<r-pad)){codes.push(1);continue;}
        const dirs=[...axes,...q,...rays.map((d,k)=>cross(d,rays[(k+1)%rays.length]))];
        if(dirs.some(n=>{
          const s=Math.hypot(...n);if(s<1e-12)return false;
          const t=q.map(v=>dot(n,v)/s);return Math.min(...t)>r+pad||Math.max(...t)<-r-pad;
        })){codes.push(0);continue;}
        codes.push(-1);continue;
      }
      let separated=false;
      const boundaries=[];
      for(const f of m.faces){
        const ds=hull.map(p=>dot(f.n,minus(p,f.c)));
        if(Math.min(...ds)>pad){separated=true;break;}
        if(Math.max(...ds)>=-pad)boundaries.push({f,ds});
      }
      if(separated){codes.push(0);continue;}
      if(!boundaries.length){codes.push(1);continue;}
      if(boundaries.length!==1 || boundaries[0].f.code>=5){codes.push(-1);continue;}
      const {f,ds}=boundaries[0];
      if(ds.slice(0,near.length).some(v=>v>=-pad) ||
         rays.some(d=>dot(d,f.n)<.0002*Math.hypot(...d))){codes.push(-1);continue;}
      codes.push(f.code);
    }
    if(codes.every(v=>v<0))return -1;
    const key=codes.join();
    if(!programs.has(key)){
      let first=-1;
      for(let i=0;i<codes.length;i+=4){
        const at=put(...[0,1,2,3].map(k=>codes[i+k]??0));
        if(first<0)first=at;
      }
      programs.set(key,first);
      stats.viewMediumPrograms=programs.size;
    }
    return programs.get(key);
  };
}

// Keep the numerical box endpoint at the packet's shared arithmetic site.
export const viewSpanWGSL=`
fn namedViewSpan(code:i32,base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{
  if(code==0){return vec2f(1,0);}if(code==1){return vec2f(0,end);}
  return spanZone(base,p,d,end,select(-1,8*(code-2),code>=2));
}`;

export function terminalMediumShader(source,layout) {
  const call='let medium=segment(eye,d,hit.t,true);';
  const oldGenerics=`mediumIntervals[i]=regionSpan(i32(bank[${layout.mediumBase}+i].x),p,d,end);`;
  const start=source.indexOf('fn segmentZone('),end=source.indexOf('\n}',start);
  if(!source.includes(call)||start<0||end<0)return source;
  const original=source.slice(start,end+2);
  if(!original.includes(oldGenerics))return source;
  const selected=original.replace('fn segmentZone(', 'fn terminalSegment(')
    .replace('node:i32)->Segment','node:i32,program:i32)->Segment')
    .replace(oldGenerics,`var code=-1;
      if(program>=0){code=i32(viewRegions[program+i/4][i%4]);}
      mediumIntervals[i]=namedViewSpan(code,i32(bank[${layout.mediumBase}+i].x),p,d,end);`);
  return source.replace(call,'let medium=terminalSegment(eye,d,hit.t,true,-1,terminalSpan);')
    .replace('let path=segment(p,ray,hit.t,true);',
      'let path=terminalSegment(p,ray,hit.t,true,-1,i32(viewRegions[i32(viewRegions[0].y)+ids[k]].z)-2);')
    +viewSpanWGSL+selected;
}
