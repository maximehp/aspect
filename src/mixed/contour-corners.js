// A fixed convex clipping history names its output corners even when their
// positions vary. Retain only the ordered interpolations contributing to those
// corners. Rotating the input changes the first output, never an operand pair.
export function contourCorners(ops) {
  if(!ops.length)return null;
  let ring=[0,1,2,3],heads=ring.slice();
  const terms=[];
  for(const [axis,face,...masks] of ops){
    const mask=masks[0],n=ring.length,next=[],first=[];
    for(let i=0;i<n;i++){
      const j=(i+1)%n;
      first.push(next.length);
      if(mask&(1<<i))next.push(ring[i]);
      if(((mask>>i)^(mask>>j))&1){
        next.push(4+terms.length);
        terms.push({axis,face,a:ring[i],b:ring[j]});
      }
    }
    if(next.length<3)return null;
    for(let r=0;r<4;r++){
      const bits=(1<<n)-1,h=heads[r];
      if(masks[r]!==(((mask>>h)|(mask<<(n-h)))&bits))return null;
      heads[r]=first[h]%next.length;
    }
    ring=next;
  }
  const live=new Set(ring);
  for(let i=terms.length-1;i>=0;i--)if(live.has(i+4)){
    live.add(terms[i].a);live.add(terms[i].b);
  }
  const rows=[],registers=[0,1,2,3];
  for(const [i,t] of terms.entries()){
    if(!live.has(4+i))continue;
    registers[4+i]=4+rows.length;
    rows.push([t.axis,t.face,registers[t.a],registers[t.b]]);
  }
  if(rows.length+4>32)return null;
  return {rows,heads,output:ring.map(i=>registers[i])};
}

export function storeContourCorners(ops,put,cache,stats) {
  const tape=contourCorners(ops);
  if(!tape)return -1;
  const {rows,heads,output}=tape,key=[rows,heads,output,ops.length].join('/');
  if(cache.has(key))return cache.get(key);
  const at=put(ops.length,rows.length,output.length,0);
  put(...heads);
  for(const row of rows)put(...row);
  for(let i=0;i<output.length;i+=4)put(...[0,1,2,3].map(k=>output[i+k]??0));
  cache.set(key,at);stats.contourCornerPrograms=cache.size;
  stats.contourCornerRows=(stats.contourCornerRows??0)+rows.length;
  return at;
}

export const contourCornerShader=capacity=>`
override COMPILED_CONTOUR_CORNERS:bool=true;
fn evaluateContourCorners(at:i32,l:Light,p:vec3f,poly:ptr<function,Poly>)->bool{
  let h=vec3i(zones[at].xyz);let outputStart=${capacity}-h.z;
  if(outputStart<4+h.y){return false;}
  let a0=(*poly).p[0];let a1=(*poly).p[1];let a2=(*poly).p[2];let a3=(*poly).p[3];
  (*poly).p[polygonStart]=a0;(*poly).p[(polygonStart+1)%4]=a1;
  (*poly).p[(polygonStart+2)%4]=a2;(*poly).p[(polygonStart+3)%4]=a3;
  for(var i=0;i<h.y;i++){
    let row=vec4i(zones[at+2+i]);var plane:vec3f;
    if(row.y<0){plane=fixedSheetPlane(row.xy,l,p);}else if(row.x==0){
      let f=bank[row.y];plane=vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c));
    }else{
      let e=abs(row.x)-1;let q=bank[e].xyz;let r=bank[e+1].xyz;
      plane=line(l,cross(q-p,r-p)*f32(sign(row.x)),p);
    }
    let a=(*poly).p[row.z];let b=(*poly).p[row.w];
    let da=dot(plane,vec3f(a,1));let db=dot(plane,vec3f(b,1));
    (*poly).p[4+i]=mix(a,b,da/(da-db));
  }
  let start=i32(zones[at+1][polygonStart]);
  for(var i=0;i<h.z;i++){
    let j=(start+i)%h.z;let id=i32(zones[at+2+h.y+j/4][j%4]);
    (*poly).p[outputStart+i]=(*poly).p[id];
  }
  for(var i=0;i<h.z;i++){(*poly).p[i]=(*poly).p[outputStart+i];}
  (*poly).n=h.z;return true;
}`;
