// For a source seen through a convex pane, every surviving source vertex lies
// on a line through that pane. Certify inactive clip terms of a rounded hull
// over a receiver volume. Positions on either side of an uncertain boundary
// keep the ordinary operator.
const dot=(a,b)=>a.reduce((v,x,k)=>v+x*b[k],0);
const sub=(a,b)=>a.map((x,k)=>x-b[k]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=p=>Math.hypot(...p);
function corners(lo,hi){
  return Array.from({length:8},(_,i)=>lo.map((x,k)=>(i>>k)&1?hi[k]:x));
}
function activeSource(positions,pane,lamp){
  const points=[];
  let sign=0;
  for(const p of positions)for(const q of pane.v){
    const ray=sub(q,p),den=dot(lamp.n,ray);
    if(Math.abs(den)<.002 || sign && Math.sign(den)!==sign)return null;
    sign=Math.sign(den);
    const t=dot(lamp.n,sub(lamp.c,p))/den;
    if(t<1.001 || t>1e6)return null;
    points.push(p.map((x,k)=>x+t*ray[k]));
  }
  // The source-plane intersections are ratios of multi-affine functions.
  // All corner denominators have the same sign. Their convex hull therefore
  // bounds the intersections over the complete receiver and pane.
  return points;
}
// A prefix of the control's ordered clips can tighten the remaining source
// support. A linear half-space over a convex receiver attains its extrema
// at a receiver vertex. The convex envelope of the possible clips is an
// outer bound for every output polygon of that prefix.
function clipped(poly, evaluate, allowance) {
  const out=[];
  if(!poly.length)return out;
  let a=poly.at(-1),va=evaluate(a)+allowance;
  for(const b of poly){
    const vb=evaluate(b)+allowance;
    if((va<0)!==(vb<0)){
      const t=va/(va-vb);out.push(a.map((x,k)=>x+t*(b[k]-x)));
    }
    if(vb>=0)out.push(b);
    a=b;va=vb;
  }
  return out;
}
function envelope(points,normal){
  if(points.length<=2)return points;
  const drop=normal.findIndex(x=>Math.abs(x)===Math.max(...normal.map(Math.abs)));
  const x=(drop+1)%3,y=(drop+2)%3;
  const sorted=points.slice().sort((a,b)=>a[x]-b[x] || a[y]-b[y]);
  const determinant=(a,b,c)=>(b[x]-a[x])*(c[y]-a[y])-(b[y]-a[y])*(c[x]-a[x]);
  function chain(list){
    const half=[];
    for(const p of list){while(half.length>1 && determinant(half.at(-2),half.at(-1),p)<=0)half.pop();half.push(p);}
    return half.slice(0,-1);
  }
  return [...chain(sorted),...chain(sorted.reverse())];
}
function terms(body,positions,pane,projected,light,prefix){
  let region=prefix ? light.v.map(v=>v.map((x,k)=>light.c[k]+(x-light.c[k])*1.0001)) : [];
  const flags=[];
  const faceWords=[0,0], edgeWords=Array.from({length:Math.ceil(body.edges.length/16)},()=>[0,0,0,0]);
  let count=0;
  for(const [i,face] of body.faces.entries()){
    const n=face.slice(0,3),h=face[3],guard=.0005*Math.max(1,Math.abs(h),...projected.map(p=>norm(p)*norm(n)));
    const heights=positions.map(p=>dot(n,p)-h);
    flags.push(Math.min(...heights)>0.0005?1:Math.max(...heights)<-0.0005?0:-1);
    const value=p=>h-dot(n,p);
    if(projected.every(p=>value(p)>guard) || prefix && region.every(p=>value(p)>guard)){
      faceWords[i>>4]|=1<<(i&15);count++;
    }else if(prefix && flags.at(-1)===1)region=clipped(region,value,guard);
  }
  for(const [i,e] of body.edges.entries()){
    let low=Infinity,high=-Infinity,guard=1e-5;
    for(const p of positions){
      const a=sub(e.a,p),b=sub(e.b,p),axis=cross(a,b);
      for(const q of pane.v){
        const ray=sub(q,p),v=dot(axis,ray);
        low=Math.min(low,v);high=Math.max(high,v);
        guard=Math.max(guard,.0005*norm(a)*norm(b)*norm(ray));
      }
    }
    const planes=prefix ? positions.map(p=>({p,n:cross(sub(e.a,p),sub(e.b,p))})) : [];
    let rlow=0,rhigh=0,rguard=Infinity;
    if(prefix && region.length){
      const vals=planes.flatMap(({p,n})=>region.map(q=>dot(n,sub(q,p))));
      rlow=Math.min(...vals);rhigh=Math.max(...vals);
      rguard=.0005*Math.max(1,...planes.map(({p})=>norm(sub(e.a,p))*norm(sub(e.b,p))*Math.max(...region.map(q=>norm(sub(q,p))))));
    }
    const positive=low>guard || rlow>rguard,negative=high< -guard || rhigh< -rguard;
    if(positive || negative){
      edgeWords[i>>4][positive?0:1]|=1<<(i&15);count++;
    }
    if(prefix){
      const left=flags[e.left],right=flags[e.right],sign=right-left;
      if(left>=0 && right>=0 && sign!==0 && !((sign>0 && positive)||(sign<0 && negative))){
        if(!region.length)break;
        region=envelope(planes.flatMap(({p,n})=>clipped(region,q=>sign*dot(n,sub(q,p)),rguard)),light.n);
      }
    }
  }
  const empty=prefix && !region.length;
  return count||empty?{faceWords,edgeWords,count,empty}:null;
}
export function compilePortalHullTerms(shapes,paths,put,data,root,prefix=false){
  const P=paths.length,N=shapes.length;
  const headers=Array.from({length:N*P},()=>put(-1,0,0,0));
  data[4*root]=headers[0];
  const stats={charts:0,slabs:0,programs:0,omittedTerms:0,empty:0},programs=new Map();
  const bodies=shapes.filter(s=>s.r<0 && s.faces.length<=32);
  for(const [j,{lamp,mirror,gate}] of paths.entries()){
    if(mirror>=0 || gate<0 || !bodies.length)continue;
    const pane=shapes[gate],light=shapes[lamp],axis=pane.n.findIndex((x,k)=>Math.abs(x)===1&&pane.n.every((v,i)=>i===k||v===0));
    if(axis<0 || norm(sub(light.hi,light.lo))<=8*norm(sub(pane.hi,pane.lo)))continue;
    const allCuts=[...new Set(shapes.filter(s=>!s.emissive).flatMap(s=>[s.lo[axis],s.hi[axis]]))];
    for(const r of shapes){
      if(r.emissive || r.i===gate || !(r.kind===0 || r.kind===2))continue;
      const cuts=[r.lo[axis], ...allCuts.filter(t=>t>r.lo[axis] && t<r.hi[axis]).sort((a,b)=>a-b),r.hi[axis]];
      const bounds=put(...r.lo,0);put(...r.hi,0);
      const slab=cuts.slice(1).map((t,i)=>put(cuts[i],t,-1,0));
      const header=4*headers[r.i*P+j];
      let populated=false;
      for(let i=0;i<slab.length;i++){
        const lo=r.lo.slice(),hi=r.hi.slice();
        lo[axis]=cuts[i];hi[axis]=cuts[i+1];
        const ps=corners(lo,hi),projected=activeSource(ps,pane,light);
        if(!projected)continue;
        const chosen=[];
        for(const body of bodies){
          const result=terms(body,ps,pane,projected,light,prefix);
          if(!result)continue;
          const key=JSON.stringify([result.faceWords,result.edgeWords,result.empty]);
          let loc=programs.get(key);
          if(loc===undefined){
            loc=put(...result.faceWords,Number(result.empty),0);
            for(const edge of result.edgeWords)put(...edge);
            programs.set(key,loc);stats.programs++;
          }
          chosen.push([body.i,loc]);stats.omittedTerms+=result.count;if(result.empty)stats.empty++;
        }
        if(!chosen.length)continue;
        const refs=Array.from({length:Math.ceil(N/4)},()=>put(-1,-1,-1,-1));
        for(const [id,loc] of chosen)data[refs[0]*4+id]=loc;
        data[4*slab[i]+2]=refs[0];populated=true;stats.slabs++;
      }
      if(populated){
        data[header]=slab[0];data[header+1]=slab.length;data[header+2]=axis;data[header+3]=bounds;stats.charts++;
      }
    }
  }
  return stats;
}
export function portalHullShader(source,shapeCount,pathCount,root){
  const lookup='var total=0;var vertices=0;';
  const call='filletMask(l,p,s,mirror,fold,side,poly);';
  const face='cut(poly,vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c)));';
  const edge='cut(poly,line(l,cross(a.xyz-p,b.xyz-p)*f32(right-left),p));';
  if(![lookup,call,face,edge].every(t=>source.includes(t)))throw Error('Unsupported rounded portal program');
  return source.replace(lookup,'portalHullSlab=locatePortalHull(p,owner,zonePath);'+lookup)
    .replace(call,'portalHull=-1;if(fold==0 && portalHullSlab>=0){portalHull=i32(zones[portalHullSlab+id/4][id%4]);}if(portalHull>=0 && zones[portalHull].z>0.){(*poly).n=0;return;}'+call)
    .replace(face,'if(portalHull<0 || (u32(zones[portalHull][i/16]) & (1u<<u32(i%16)))==0u){'+face+'}')
    .replace(edge,'if(portalHull<0 || (u32(zones[portalHull+1+i/16][select(1,0,right>left)]) & (1u<<u32(i%16)))==0u){'+edge+'}')
    +`
    var<private> portalHullSlab:i32;var<private> portalHull:i32;
    fn locatePortalHull(p:vec3f,owner:i32,path:i32)->i32{
      if(owner<0||path<0){return -1;}let headers=i32(zones[${root}].x);
      let h=vec4i(zones[headers+owner*${pathCount}+path]);if(h.x<0){return -1;}
      if(any(p<zones[h.w].xyz)||any(p>zones[h.w+1].xyz)){return -1;}
      let t=p[h.z];var a=0;var b=h.y;
      while(a<b){let m=(a+b)/2;let row=zones[h.x+m];if(t<row.x){b=m;}else if(t>row.y){a=m+1;}else{return i32(row.z);}}
      return -1;
    }`;
}
