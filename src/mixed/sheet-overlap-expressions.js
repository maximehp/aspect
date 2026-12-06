// A fixed sheet contour comes with enclosures for the actual interpolated
// corners, in their canonical cyclic order. For a second shadow inside a
// rectangle Q, orient(x,y,q) is multi-affine in the coordinates of the two
// sheet corners and q. Its extrema on three boxes occur among their corners.
// Remove half-planes that strictly contain both endpoints of every edge in Q.
const corners=([[l,r],[b,t]])=>[[l,b],[r,b],[r,t],[l,t]];
function operations(vertices,range){
  let remaining=0;
  const targets=corners(range);
  for(let i=0;i<vertices.length;i++){
    let low=Infinity,high=-Infinity;
    for(const x of corners(vertices[i]))for(const y of corners(vertices[(i+1)%vertices.length])){
      const dx=y[0]-x[0],dy=y[1]-x[1];
      for(const q of targets){
        const l=dx*(q[1]-x[1]),r=dy*(q[0]-x[0]),v=l-r;
        const guard=.000003*(1+Math.abs(l)+Math.abs(r)+Math.abs(dx)+Math.abs(dy));
        low=Math.min(low,v-guard);high=Math.max(high,v+guard);
      }
    }
    if(high<0)return -1;
    if(low<=0)remaining|=1<<i;
  }
  return remaining;
}
function targetRange(shape,points,input,lamp,{u,v,w,du,dv}){
  const bounds=[[Infinity,-Infinity],[Infinity,-Infinity]];
  // A near-plane crossing has no finite projected box.
  for(const p of points)for(const q of shape.vertices){
    const t=(lamp.c[w]-p[w])/(q[w]-p[w]);
    if(!(t>1) || t>1e4)return null;
    const uv=[(p[u]+t*(q[u]-p[u])-lamp.c[u])/du,(p[v]+t*(q[v]-p[v])-lamp.c[v])/dv];
    for(let k=0;k<2;k++){bounds[k][0]=Math.min(bounds[k][0],uv[k]);bounds[k][1]=Math.max(bounds[k][1],uv[k]);}
  }
  return bounds.map(([a,b],k)=>[Math.fround(Math.max(a,input[0][k][0])-.0001),
    Math.fround(Math.min(b,input[2][k][1])+.0001)]);
}
export function sheetOverlapExpressions(shapes,ids,sheets,points,input,lamp,axes,put,cache,stats){
  if(!sheets.size)return -1;
  const ranges=ids.map(id=>targetRange(shapes[id],points,input,lamp,axes));
  function vector(rows){
    const key='index/'+rows.join();
    if(cache.has(key))return cache.get(key);
    let at;
    for(let i=0;i<rows.length;i+=4){
      const addr=put(...[0,1,2,3].map(j=>rows[i+j]??-1));
      at??=addr;
    }
    cache.set(key,at);return at;
  }
  const bySheet=shapes.map(()=>-1);
  for(const [j,{vertices,offsets}] of sheets){
    const n=vertices.length;if(n<3||n>15)continue;
    const rows=shapes.map(()=>-1);
    for(const [k,id] of ids.entries()){
      const range=ranges[k];
      if(id===j || !range || range.some(([lo,hi])=>lo>=hi))continue;
      const mask=operations(vertices,range),all=(1<<n)-1;
      if(mask===all)continue;
      const masks=offsets.map(h=>mask<0?-1:((mask>>h)|(mask<<(n-h)))&all);
      const bounds=[range[0][0],range[1][0],range[0][1],range[1][1]];
      const key='edge/'+bounds+'/'+n+'/'+masks;
      if(!cache.has(key)){
        const at=put(...bounds);put(...masks);put(n,0,0,0);cache.set(key,at);
      }
      rows[id]=cache.get(key);
      const kind=mask<0?'excludedSheetPairs':mask===0?'enclosedSheetPairs':'partialSheetPairs';
      stats[kind]=(stats[kind]??0)+1;
    }
    if(rows.some(v=>v>=0))bySheet[j]=vector(rows);
  }
  return bySheet.some(v=>v>=0)?vector(bySheet):-1;
}
export function sheetOverlapShader(source){
  const call='if(ranges[i].x>=0){iv=packedCover';
  if(!source.includes(call))throw Error('Missing packed overlap evaluation');
  const start=source.indexOf('fn packedCover('),end=source.indexOf('fn classify(',start);
  const halfplane='for(var j=0;j<range.y;j++){';
  const body=source.slice(start,end);
  if(!body.includes(halfplane))throw Error('Missing packed overlap half-plane');
  source=source.slice(0,start)+body.replace(halfplane,halfplane+
    'if((overlapPlanes&(1u<<u32(j)))==0u){continue;}')+source.slice(end);
  return source.replace(call,`overlapPlanes=0xffffffffu;
      if(ranges[i].x>=0 && polygonRefs>=0){
        let root=i32(zones[polygonRefs-2].y);
        if(root>=0){
          let B=refs[i].x;let row=i32(zones[root+B/4][B%4]);
          if(row>=0){
            let A=refs[j].x;let addr=i32(zones[row+A/4][A%4]);
            if(addr>=0 && ranges[i].y==i32(zones[addr+2].x)){
              let range=zones[addr];
              if(all(min(a,b)>=range.xy) && all(max(a,b)<=range.zw)){
                let bits=i32(zones[addr+1][polygonStart]);
                if(bits<0){continue;}if(bits==0){hidden=true;break;}
                overlapPlanes=u32(bits);
              }
            }
          }
        }
      }`+call)+'\nvar<private> overlapPlanes:u32;';
}
