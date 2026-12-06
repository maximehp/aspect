// Seen from a fixed source, an incidence of two supporting planes is a line
// in the angular view. Partition that view before evaluating attenuation on
// any receiver. Each regular cell names its two material boundaries.
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const sub=(a,b)=>a.map((v,k)=>v-b[k]);
const cube=[[-1,-1],[1,-1],[1,1],[-1,1]];
function cut(poly,line){
  const groups=[[],[]];
  for(let j=0;j<poly.length;j++){
    const a=poly[j],b=poly[(j+1)%poly.length];
    const x=line[0]*a[0]+line[1]*a[1]+line[2],y=line[0]*b[0]+line[1]*b[1]+line[2];
    if(x<=0)groups[0].push(a);if(x>=0)groups[1].push(a);
    if(x*y<0){const v=a.map((t,k)=>t+(b[k]-t)*x/(x-y));groups.forEach(g=>g.push(v));}
  }
  return groups;
}
function boundaryPlanes(bank,base,shapes){
  if(bank[4*base+3]>=0)return null;
  const count=bank[4*(base+2)+3],face=bank[4*(base+1)+3];
  if(count)return Array.from({length:count},(_,j)=>{
    const id=bank[4*(face+j)],s=shapes[id];return {n:s.n,c:s.c,code:j};
  });
  const c=Array.from(bank.slice(4*base,4*base+3));
  return Array.from({length:6},(_,j)=>{
    const k=j%3,sign=j<3?-1:1,n=c.map((_,i)=>i===k?sign:0);
    const at=c.map((v,i)=>v+n[i]*bank[4*(base+1)+i]);return {n,c:at,code:-2-j};
  });
}
export function compileSourceMediumRegions(bank,layout,shapes,paths,put,data,header){
  const stats={cells:0,splits:0,charts:0,guardCells:0};
  const base=paths.map(()=>put(-1,0,0,0));data[4*header+3]=base[0];
  const cache=new Map(),endpoints=new Map();
  function leaf(a,b){
    const key=a+'/'+b;if(!endpoints.has(key))endpoints.set(key,put(a,b,0,-1));return endpoints.get(key);
  }
  for(const [j,{lamp,mirror}]of paths.entries()){
    if(mirror>=0)continue;
    if(cache.has(lamp)){data[4*base[j]]=cache.get(lamp);continue;}
    const charts=Array.from({length:layout.mediumCount},()=>Array.from({length:6},()=>put(-1,0,0,0)));
    const start=charts[0][0];data[4*base[j]]=start;cache.set(lamp,start);
    const C=shapes[lamp].c;
    // The line from the evaluated receiver to C uses the packet's rounded
    // normalized direction. Bound the displacement of that line at the source
    // and the two face divisions over the supported receiver coordinates.
    const sceneBound=Math.max(1,...shapes.filter(s=>!s.emissive).flatMap(s=>s.lo.concat(s.hi).map(Math.abs)));
    data[4*base[j]+1]=sceneBound*1.001+.01;
    for(let m=0;m<layout.mediumCount;m++){
      const medium=bank[4*(layout.mediumBase+m)],faces=boundaryPlanes(bank,medium,shapes);
      if(!faces || faces.length>16)continue;
      const H=faces.map(f=>dot(f.n,sub(f.c,C)));
      const err=2.5e-6*(1+sceneBound+Math.max(...C.map(Math.abs)));
      for(let side=0;side<6;side++){
        const k=side>>1,sgn=side%2?-1:1,x=(k+1)%3,y=(k+2)%3;
        const projection=n=>[n[x],n[y],sgn*n[k]];
        const normals=faces.map(f=>projection(f.n));
        function partition(poly,spent){
          let event=null;const negative=[],positive=[];
          function sign(line,e){
            const ds=poly.map(p=>line[0]*p[0]+line[1]*p[1]+line[2]);
            const lo=Math.min(...ds),hi=Math.max(...ds);
            if(lo>=e-.000000001)return 1;if(hi<=-e+.000000001)return -1;
            for(const offset of [-e,e]){
              const score=Math.min(hi-offset,offset-lo);
              const cutLine=[line[0],line[1],Math.fround(line[2]-offset)],key=cutLine.join();
              if(score>1e-8 && !spent.has(key) && (!event||score>event.score))event={line:cutLine,score,key};
            }
            return 0;
          }
          const slopes=normals.map(n=>sign(n,2e-6));
          for(let i=0;i<slopes.length;i++){if(slopes[i]<0)negative.push(i);if(slopes[i]>0)positive.push(i);}
          function order(i,j){
            const line=normals[i].map((v,k)=>H[i]*normals[j][k]-H[j]*v);
            const scale=1+Math.max(...line.map(Math.abs));
            return sign(line,err+2e-6*scale);
          }
          function best(candidates,high){
            if(!candidates.length)return -1;
            let winner=candidates[0];
            for(const i of candidates.slice(1)){
              const s=order(i,winner);if(!s)return -2;
              if(high?s>0:s<0)winner=i;
            }
            return winner;
          }
          if(slopes.every(Boolean)){
            const a=best(negative,true),b=best(positive,false);
            if(a>=-1&&b>=-1){stats.cells++;return leaf(a<0?-1:faces[a].code,b<0?-1:faces[b].code);}
          }
          if(!event){stats.guardCells++;return -1;}
          const pieces=cut(poly,event.line);
          if(pieces.some(p=>p.length<3)){stats.guardCells++;return -1;}
          stats.splits++;
          const used=new Set(spent);used.add(event.key);
          const a=partition(pieces[0],used),b=partition(pieces[1],used);
          if(a===b)return a;
          const row=put(...event.line,1);put(a,b,0,0);return row;
        }
        stats.charts++;data[4*charts[m][side]]=partition(cube,new Set());
      }
    }
  }
  // Equal authored source centres share the same angular chart and bound.
  for(const [j,path]of paths.entries())if(path.mirror<0 && !data[4*base[j]+1]){
    const first=paths.findIndex(r=>r.lamp===path.lamp && r.mirror<0);
    data[4*base[j]+1]=data[4*base[first]+1];
  }
  return stats;
}
export function sourceMediumShader(source,header){
  const call='T=segmentZone(p,d,len,false,lastZoneNode).T;';
  const spans='mediumIntervals[i]=regionSpan(i32(bank[';
  if(!source.includes(call)||!source.includes(spans))return source;
  source=source.replace(call,`let mediumRoot=zones[i32(zones[${header}].w)+j];
    sourceMedium=-1;if(all(abs(p)<=vec3f(mediumRoot.y))){sourceMedium=i32(mediumRoot.x);}
    T=segmentZone(p,d,len,false,lastZoneNode).T;sourceMedium=-1;`);
  const facetLoop='for(var j=0;j<i32(sigma.w);j++){';
  const box='let entry=code<0 || (code&(1<<u32(j)))!=0;';
  if((!source.includes(facetLoop) && !source.includes('let chosen=activeFacetPair.x>=0;'))||!source.includes(box))throw Error('Unknown medium boundary expressions');
  source=source.replace(/mediumIntervals\[i\]=regionSpan\(i32\(bank\[(\d+)\+i\].x\),p,d,end\);/,
    `let base=i32(bank[$1+i].x);var pair=vec2i(-100);
     if(!sources && sourceMedium>=0){pair=sourceFaces(i,d);}
     mediumIntervals[i]=selectedSpan(base,p,d,end,-1,pair);`);
  const signature='fn spanZone(base:i32,p:vec3f,d:vec3f,end:f32,code:i32)->vec2f{';
  source=source.replace(signature,signature+'return selectedSpan(base,p,d,end,code,vec2i(-100));}'+
    signature.replace('spanZone','selectedSpan').replace('code:i32)','code:i32,pair:vec2i)')+'let specified=pair.x!= -100;');
  source=source.replace(facetLoop,`for(var term=0;term<select(i32(sigma.w),2,specified);term++){
    var j=term;if(specified){j=pair[term];if(j<0){continue;}}`)
    .replace('let chosen=activeFacetPair.x>=0;', 'let chosen=specified || activeFacetPair.x>=0;')
    .replace('if(chosen){j=activeFacetPair[termIndex];}', 'if(chosen){j=select(activeFacetPair[termIndex],pair[termIndex],specified);if(j<0){continue;}}')
    .replace(box,'let entry=(code<0 || (code&(1<<u32(j)))!=0) && (!specified || j==(-2-pair.x)%3);')
    .replace('let exit=code<0 || j==code/8;', 'let exit=(code<0 || j==code/8) && (!specified || j==(-2-pair.y)%3);');
  return source+`
    var<private> sourceMedium:i32=-1;
    fn sourceFaces(m:i32,d:vec3f)->vec2i{
      let q=abs(d);var k=0;if(q.y>q.x){k=1;}if(q.z>q[k]){k=2;}
      let side=2*k+i32(d[k]<0.);let uv=vec3f(d[(k+1)%3]/q[k],d[(k+2)%3]/q[k],1);
      var node=i32(zones[sourceMedium+6*m+side].x);
      while(node>=0){
        let r=zones[node];
        if(r.w<0.){return vec2i(r.xy);}
        let pair=vec2i(zones[node+1].xy);let next=select(pair.x,pair.y,dot(r.xyz,uv)>=0.);
        if(next>=node){break;}node=next;
      }return vec2i(-100);
    }`;
}
