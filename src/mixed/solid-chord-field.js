// The optical input is a point on an actual solid face and a refracted
// direction. Store boundary cell owners in that face's own coordinates.
// Vertex identities link adjacent polynomial pieces of the settled source.
import {along,cross,dot,minus} from './region-geometry.js';

export function tetraVertices(bank,row){
  const vec=i=>bank.subarray(4*(row+i),4*(row+i)+3),g=[vec(2),vec(3),vec(4)],origin=vec(0);
  const det=dot(g[0],cross(g[1],g[2]));if(!det)return;
  return [origin,...g.map((_,i)=>along(origin,cross(g[(i+1)%3],g[(i+2)%3]),1/det))];
}

export function solidChordField(reflections,shapes,media,bank){
  const words=[shapes.length,...Array(shapes.length).fill(0)],result={cells:0,paired:0,boundaryTriangles:0,
    bins:0,storedCandidates:0,faceClassificationTests:0,boundaryBinTests:0,solids:0};
  const floating=new Float32Array(1),integer=new Uint32Array(floating.buffer);
  const bits=x=>(floating[0]=x,integer[0]);
  for(const solid of new Set(reflections.values())){
    const faces=solid.ids.map(i=>shapes[i]),medium=media[faces[0].mediumIndex];
    if(!medium.scatter || shapes.some(s=>!solid.ids.includes(s.i) && !medium.c.some((v,k)=>
      s.lo[k]>v+medium.half[k]+1e-6 || s.hi[k]<v-medium.half[k]-1e-6)))continue;
    const [size,tree]=bank.subarray(4*(medium.base+4),4*(medium.base+4)+2);
    const mesh=[],byFace=new Map(),boundaries=faces.map(()=>[]);
    let valid=true;
    for(let t=0;t<size;t++){
      const row=bank[4*(tree+2*t)+7];if(row<0)continue;
      const p=tetraVertices(bank,row);if(!p){valid=false;break;}
      const id=mesh.length,adj=[-1,-1,-1,-1];mesh.push({row,adj});
      const ids=[1,2,3,4].map(i=>bank[4*(row+i)+3]);
      for(let f=0;f<4;f++){
        const key=ids.filter((_,i)=>i!==f).sort((a,b)=>a-b).join('/');
        const previous=byFace.get(key);
        if(previous){
          if(previous.duplicate){valid=false;break;}
          const {id:other,f:side}=previous;adj[f]=other;mesh[other].adj[side]=id;
          previous.duplicate=true;result.paired+=2;
        }else byFace.set(key,{id,f,vertices:p.filter((_,i)=>i!==f)});
      }
    }
    if(!valid || !mesh.length)continue;
    for(const {id,vertices,duplicate} of byFace.values()){
      if(duplicate)continue;
      for(const [j,f] of faces.entries()){
        result.faceClassificationTests++;
        if(vertices.every(p=>Math.abs(dot(f.n,minus(p,f.c)))<2e-6)){
          boundaries[j].push({id,vertices});result.boundaryTriangles++;break;
        }
      }
    }
    if(boundaries.some(b=>!b.length))continue;
    const meta=words.length,rows=meta+4+faces.length;
    words.push(medium.base,rows,mesh.length,faces.length,...solid.ids);
    for(const {row,adj} of mesh)words.push(row,...adj);
    for(const [j,face] of faces.entries()){
      const major=face.n.reduce((m,v,k)=>Math.abs(v)>Math.abs(face.n[m])?k:m,0),axes=[(major+1)%3,(major+2)%3];
      const regions=boundaries[j].map(({id,vertices})=>({id,lo:axes.map(k=>Math.min(...vertices.map(p=>p[k]))-2e-6),
        hi:axes.map(k=>Math.max(...vertices.map(p=>p[k]))+2e-6)}));
      // Use distinct authored mesh coordinates. Conservative triangle boxes
      // include both incident bins at a float32 cut.
      const limit=Math.ceil(2*Math.sqrt(regions.length));
      const cuts=axes.map(k=>{
        const sorted=[...new Set(boundaries[j].flatMap(r=>r.vertices.map(p=>Math.fround(p[k]))))].sort((a,b)=>a-b);
        if(sorted.length<=limit)return sorted;
        return Array.from({length:limit},(_,i)=>sorted[Math.floor(i*(sorted.length-1)/(limit-1))]);
      });
      const [nx,ny]=cuts.map(c=>c.length),start=words.length,x=start+8,y=x+nx,lists=y+ny;
      words[1+face.i]=start;words.push(meta,...axes,nx,ny,x,y,lists,...cuts.flat().map(bits));
      const bins=(nx+1)*(ny+1);for(let i=0;i<bins;i++)words.push(0);result.bins+=bins;
      const listsById=new Map();
      for(let b=0;b<=ny;b++)for(let a=0;a<=nx;a++){
        const ix=[a,b],live=regions.filter(r=>ix.every((i,k)=>r.lo[k]<=(cuts[k][i]??Infinity) && r.hi[k]>=(cuts[k][i-1]??-Infinity))).map(r=>r.id);
        result.boundaryBinTests+=regions.length;
        const key=live.join(',');let at=listsById.get(key);
        if(at===undefined){at=words.length;listsById.set(key,at);words.push(live.length);for(const id of live)words.push(id);result.storedCandidates+=live.length;}
        words[lists+b*(nx+1)+a]=at;
      }
    }
    result.solids++;result.cells+=mesh.length;
  }
  return {...result,data:Uint32Array.from(words)};
}
