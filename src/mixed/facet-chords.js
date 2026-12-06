// Visible exits of a convex dielectric can be partitioned in line space.
// A chord from x on its entry face to y on an exit face changes side at a
// body edge [a,b] when det(b-a,y-x,a-x) vanishes. This is affine in x and
// y separately. The vertex pairs therefore bound the whole pair of faces.
const sub = (a, b) => a.map((v, k) => v - b[k]);
const dot = (a, b) => a.reduce((sum, v, k) => sum + v * b[k], 0);
const cross = (a, b) => a.map((_, k) => a[(k+1)%3] * b[(k+2)%3] - a[(k+2)%3] * b[(k+1)%3]);

function shellEdges(faces, shapes, pad) {
  const edges = new Map();
  for (const face of faces) {
    if (face.r || face.contacts || face.v.length !== 4) return null;
    for (const other of faces) {
      if (other.v.some(p => dot(face.n, sub(p,face.c)) > pad/8)) return null;
    }
    for (const [j,a] of face.v.entries()) {
      const b=face.v[(j+1)%4],key=[a.join(),b.join()].sort().join('/');
      const edge=edges.get(key);
      if (edge) edge.uses++;
      else {
        const d=sub(b,a),len=Math.hypot(...d);
        if (len<10*pad) return null;
        edges.set(key,{a,axis:d.map(v=>v/len),uses:1});
      }
    }
  }
  if ([...edges.values()].some(e=>e.uses!==2)) return null;
  // The entire inside chord must be free of foreign geometry. A strictly
  // supporting face separates the other shape's complete convex enclosure.
  for (const other of shapes) {
    if (!faces.includes(other) && !faces.some(f=>other.vertices.every(p=>dot(f.n,sub(p,f.c))>pad))) return null;
  }
  return [...edges.values()];
}

// Every segment joining two points of the certified shell lies in its convex
// hull. Positive clearance at its vertices certifies a containing medium or
// a separating halfspace for the entire family of internal returns.
function surroundingMedia(vertices,shapes,bank,layout,self,pad,put){
  const rows=[];
  for(let m=0;m<layout.mediumCount;m++){
    const base=4*bank[4*(layout.mediumBase+m)],center=Array.from(bank.slice(base,base+3));
    const id=bank[base+3],count=bank[base+11];
    let relation=0; // unresolved
    if(m===self)relation=3;
    else if(id>=0){
      const s=shapes[id];
      const nearest=s.c.map((v,k)=>{const a=vertices.map(p=>p[k]);return Math.max(Math.min(...a)-v,0,v-Math.max(...a));});
      if(Math.hypot(...nearest)>s.r+pad)relation=1;
      else if(vertices.every(p=>Math.hypot(...sub(p,s.c))<s.r-pad))relation=2;
    }else if(count){
      const sep=Array.from({length:count},(_,j)=>shapes[bank[4*(bank[base+7]+j)]]);
      if(sep.some(f=>vertices.every(p=>dot(f.n,sub(p,f.c))>pad)))relation=1;
      else if(sep.every(f=>vertices.every(p=>dot(f.n,sub(p,f.c))< -pad)))relation=2;
    }else{
      const half=Array.from(bank.slice(base+4,base+7));
      if(half.some((h,k)=>[-1,1].some(sign=>vertices.every(p=>sign*(p[k]-center[k])>h+pad))))relation=1;
      else if(half.every((h,k)=>vertices.every(p=>Math.abs(p[k]-center[k])<h-pad)))relation=2;
    }
    rows.push(relation);
  }
  const first=put(...[0,1,2,3].map(k=>rows[k]??0));
  for(let i=4;i<rows.length;i+=4)put(...[0,1,2,3].map(k=>rows[i+k]??0));
  return first;
}

export function compileFacetChords(shapes, bank, layout, headers, put, data, stats) {
  if(!layout?.mediumCount)return;
  for(let m=0;m<layout.mediumCount;m++) {
    const base=bank[4*(layout.mediumBase+m)],count=bank[4*(base+2)+3];
    if(bank[4*base+3]>=0 || count<4 || count>12)continue;
    const start=bank[4*(base+1)+3];
    const faces=Array.from({length:count},(_,i)=>shapes[bank[4*(start+i)]]);
    if(faces.some(f=>!f || f.kind!==3 || f.medium!==m))continue;
    const pad=Math.fround(.00008*(1+Math.max(...faces.flatMap(f=>f.vertices.flat().map(Math.abs)))));
    const edges=shellEdges(faces,shapes,pad);
    if(!edges)continue;
    const media=surroundingMedia(faces.flatMap(f=>f.vertices),shapes,bank,layout,m,pad,put);
    const rows=edges.map(e=>{const i=put(...e.a,0);put(...e.axis,0);return i;});
    const cache=new Map();
    for(const entry of faces){
      const signs=edges.map(e=>faces.map(exit=>{
        const values=entry.v.flatMap(x=>exit.v.map(y=>dot(cross(e.axis,sub(y,x)),sub(e.a,x))));
        const eps=1e-12*(1+Math.max(...values.map(Math.abs)));
        return [Math.min(...values)<-eps,Math.max(...values)>eps];
      }));
      let visits=0;
      function partition(ids,used){
        if(ids.length===1)return -2-faces[ids[0]].i;
        if(++visits>8192){stats.facetChordUnresolved=(stats.facetChordUnresolved??0)+1;return -1;}
        let best=null;
        for(let k=0;k<edges.length;k++){
          if(used.has(k))continue;
          const left=ids.filter(i=>signs[k][i][0]),right=ids.filter(i=>signs[k][i][1]);
          const score=2*ids.length-left.length-right.length;
          if(score<=0 || !left.length || !right.length)continue;
          const rank=score/(1+Math.max(left.length,right.length));
          if(!best || rank>best.rank)best={k,left,right,rank};
        }
        if(!best)return -1;
        const {k,left,right}=best,next=new Set(used);next.add(k);
        const a=partition(left,next),b=partition(right,next);
        if(a===b)return a;
        const key=[k,a,b].join();
        if(!cache.has(key))cache.set(key,put(rows[k],a,b,0));
        return cache.get(key);
      }
      const root=partition(faces.map((_,i)=>i).filter(i=>faces[i]!==entry),new Set());
      if(root===-1)continue;
      const header=put(root,pad,media,faces.indexOf(entry));
      data[4*headers[entry.i]+1]=header;
      stats.facetChordCharts=(stats.facetChordCharts??0)+1;
    }
    stats.facetChordBranches=(stats.facetChordBranches??0)+cache.size;
  }
}

export const facetChordShader = `
var<private> facetMedia:i32=-1;
var<private> facetMediumPair:vec2i;
fn regularFace(s:Shape,p:vec3f,pad:f32)->bool{
  for(var j=0;j<4;j++){
    if(dot(p-s.vertices[j].xyz,bank[i32(s.indices.z)+j].xyz)<=pad){return false;}
  }
  return true;
}
fn facetExit(p:vec3f,d:vec3f,owner:i32)->i32{
  if(owner<0){return -1;}
  let header=i32(viewRegions[i32(viewRegions[0].z)+owner].y);
  if(header<0){return -1;}let row=viewRegions[header];
  let face=shapes[owner];let pad=row.y;
  if(dot(face.normal.xyz,d)>=-.0001 || abs(dot(p-face.center.xyz,face.normal.xyz))>=pad*.1){return -1;}
  if(!regularFace(face,p,pad)){return -1;}
  var node=i32(row.x);
  while(node>=0){
    let branch=vec3i(viewRegions[node].xyz);let a=viewRegions[branch.x].xyz;
    let dir=viewRegions[branch.x+1].xyz;
    let side=dot(cross(dir,d),a-p);
    if(abs(side)<=pad){return -1;}node=select(branch.y,branch.z,side>0.);
  }
  if(node== -1){return -1;}
  let id=-2-node;let targetFace=shapes[id];let slope=dot(targetFace.normal.xyz,d);
  if(slope<=.0001){return -1;}let t=dot(targetFace.normal.xyz,targetFace.center.xyz-p)/slope;
  if(t<=eps || !regularFace(targetFace,p+t*d,pad)){return -1;}
  let targetHeader=i32(viewRegions[i32(viewRegions[0].z)+id].y);
  if(targetHeader>=0){facetMedia=i32(row.z);facetMediumPair=vec2i(i32(row.w),i32(viewRegions[targetHeader].w));}
  return id;
}
`;

// Install the same line-space exit tree for the whole renderer. A guarded
// bundle may use a leaf before fitting any view polygons to the exit image.
export function prepareFacetField(shapes,bank,layout,stats){
  const rows=[],put=(...v)=>{const i=rows.length/4;rows.push(...v);return i;};
  const headers=shapes.map(()=>put(-1,-1,0,0));
  compileFacetChords(shapes,bank,layout,headers,put,rows,stats);
  const charts=new Map();
  const bound=(a,b)=>{let lo=0,hi=0;for(let k=0;k<3;k++){
    const v=a[k]*b[k][0],w=a[k]*b[k][1];lo+=Math.min(v,w);hi+=Math.max(v,w);
  }return [lo,hi];};
  for(const s of shapes){
    const head=rows[4*headers[s.i]+1];if(head<0)continue;
    const root=rows[4*head],pad=rows[4*head+1];
    const faces=shapes.filter(f=>f.medium===s.medium && f!==s);
    const media=rows.slice(4*rows[4*head+2],4*rows[4*head+2]+layout.mediumCount);
    charts.set(s.i,{faces,media,choose(p,d){
      let node=root;
      while(node>=0){
        const at=4*rows[4*node],axis=rows.slice(at+4,at+7),a=rows.slice(at,at+3);
        const sign=dot(cross(axis,d),sub(a,p));if(Math.abs(sign)<=pad)return;
        node=rows[4*node+(sign>0?2:1)];
      }
      if(node!==-1)return -2-node;
    },bundle(ray){
      if(bound(s.n,ray.d)[1]>=-.0001)return;
      let node=root;
      while(node>=0){
        const at=4*rows[4*node],axis=rows.slice(at+4,at+7),a=rows.slice(at,at+3);
        let lo=0,hi=0;
        for(let k=0;k<3;k++){
          const j=(k+1)%3,l=(k+2)%3;
          const da=ray.d[l].map(x=>x*axis[j]),db=ray.d[j].map(x=>x*axis[l]);
          const c=[Math.min(...da)-Math.max(...db),Math.max(...da)-Math.min(...db)];
          const v=ray.p[k].flatMap(x=>c.map(y=>y*(a[k]-x)));lo+=Math.min(...v);hi+=Math.max(...v);
        }
        if(lo<=pad && hi>=-pad)return {faces};
        node=rows[4*node+(lo>pad?2:1)];
      }
      return {faces,id:node===-1?undefined:-2-node};
    },hit(p,d){
      if(dot(s.n,d)>=-.0001 || Math.abs(dot(s.n,sub(p,s.c)))>=pad*.1 ||
        !s.sides.every((n,i)=>dot(n,sub(p,s.v[i]))>pad))return;
      const id=this.choose(p,d);if(id===undefined)return;
      const f=shapes[id],slope=dot(f.n,d);if(slope<=.0001)return;
      const t=dot(f.n,sub(f.c,p))/slope;if(t<=2e-6)return;
      const q=p.map((v,k)=>v+t*d[k]);
      if(f.sides.every((n,i)=>dot(n,sub(q,f.v[i]))>pad))return {id,t,face:-1,n:f.n,side:1,facetEntry:s.i};
    }});
  }
  return {charts,bytes:rows.length*8};
}
