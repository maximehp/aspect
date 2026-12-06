// Partition the occupied material coordinates of the settled tetrahedra.
// A cell retains every tetrahedron that may intersect it. Its separating
// planes and the tetrahedron's packed bounds are both conservative. A
// segment visits consecutive cells and tests each candidate at most once.
export function donorGrid(bank,tree){
  const donors=[];
  for(let i=0;i<tree[0];i++){
    const at=4*(tree[1]+2*i),offset=bank[at+7];
    if(offset<0)continue;
    const lo=Array.from(bank.subarray(at,at+3)),hi=Array.from(bank.subarray(at+4,at+7));
    const o=4*offset,planes=[];
    for(let j=0;j<4;j++){
      const a=o+4*(1+j),x=bank[a],y=bank[a+1],z=bank[a+2];
      planes.push([x,y,z,Number(j===0)-x*bank[o]-y*bank[o+1]-z*bank[o+2]]);
    }
    donors.push({offset,lo,hi,planes});
  }
  if(!donors.length)return;
  const shape=bank.subarray(4*tree[1],4*tree[1]+8);
  const low=Array.from(shape.subarray(0,3),v=>v-2e-6),high=Array.from(shape.subarray(4,7),v=>v+2e-6);
  // Index the tetrahedra in their own material coordinates. The grid stores
  // only primitive IDs. Face inequalities conservatively reject unoccupied
  // cells. A ray advances across consecutive cell walls in parameter order.
  const extent=high.map((v,k)=>v-low[k]);
  const size=Math.cbrt(extent[0]*extent[1]*extent[2]/(12*donors.length));
  const counts=extent.map(v=>Math.max(1,Math.min(96,Math.ceil(v/size))));
  const invStep=counts.map((n,k)=>n/extent[k]),stride=[1,counts[0],counts[0]*counts[1]];
  const coordinate=(v,k)=>Math.max(0,Math.min(counts[k]-1,Math.floor((v-low[k])*invStep[k])));
  for(const d of donors){
    d.from=d.lo.map((v,k)=>coordinate(v-2e-6,k));d.to=d.hi.map((v,k)=>coordinate(v+2e-6,k));
  }
  return {donors,low,high,counts,invStep,stride,coordinate};
}
export function donorPartition(bank,tree,work,prepared){
  const grid=prepared?.grid??donorGrid(bank,tree);if(!grid)return ()=>[];
  const {donors,low,high,counts,invStep,stride,coordinate}=grid;
  const material=new Uint32Array(donors.length);let serial=0;
  function occupies(id,lo,hi,certain){
    const d=donors[id];
    for(let k=0;k<3;k++)if(hi[k]<d.lo[k]-2e-6 || lo[k]>d.hi[k]+2e-6)return false;
    if(prepared){
      if(certain)return true;
      work.donorIndexGuardCells=(work.donorIndexGuardCells??0)+1;
    }
    for(const [x,y,z,h] of d.planes){
      work.donorIndexFaceTests=(work.donorIndexFaceTests??0)+1;
      if(x*(x>0?hi[0]:lo[0])+y*(y>0?hi[1]:lo[1])+z*(z>0?hi[2]:lo[2])+h < -2e-6*(1+Math.abs(x)+Math.abs(y)+Math.abs(z)))return false;
    }
    return true;
  }
  const cells=new Array(stride[2]*counts[2]),lo=[0,0,0],hi=[0,0,0];
  for(let id=0;id<donors.length;id++){
    const d=donors[id],{from,to}=d,k=d.axis??0,a=(k+1)%3,b=(k+2)%3;
    let row=d.row;
    for(let z=from[b];z<=to[b];z++){
      lo[b]=low[b]+z/invStep[b];hi[b]=low[b]+(z+1)/invStep[b];
      for(let y=from[a];y<=to[a];y++){
        lo[a]=low[a]+y/invStep[a];hi[a]=low[a]+(y+1)/invStep[a];
        let l=from[k],h=to[k]+1,inside=0,end=0;
        if(prepared){
          const mask=prepared.rows[row++];
          h=l+((mask>>>7)&127);inside=l+((mask>>>14)&127);end=l+((mask>>>21)&127);l+=mask&127;
        }
        for(let x=l;x<h;x++){
          lo[k]=low[k]+x/invStep[k];hi[k]=low[k]+(x+1)/invStep[k];
          if(occupies(id,lo,hi,x>=inside && x<end))(cells[x*stride[k]+y*stride[a]+z*stride[b]]??=[]).push(id);
        }
      }
    }
  }
  const directory=new Uint32Array(cells.length+1);
  for(let i=0;i<cells.length;i++)directory[i+1]=directory[i]+(cells[i]?.length??0);
  const list=new Uint32Array(directory[cells.length]);
  for(let i=0;i<cells.length;i++)if(cells[i])list.set(cells[i],directory[i]);
  work.donorIndexCells=(work.donorIndexCells??0)+cells.length;
  work.donorIndexMemberships=(work.donorIndexMemberships??0)+list.length;
  const boxes=Float64Array.from(donors.flatMap(d=>[...d.lo,...d.hi]));
  const offsets=Uint32Array.from(donors,d=>d.offset),words=new Uint32Array(Math.ceil(donors.length/32));
  const pages=new Uint32Array(Math.ceil(words.length/32));
  const cell=new Int32Array(3),next=new Float64Array(3),step=new Int32Array(3);
  let cameraSlabs;
  function query(p,d,a,b,work,planes){
    if(++serial>0xffffffff){material.fill(0);serial=1;}
    let enter=a,exit=b,boxTests=0,visits=0,slabReads=0,slabBuilds=0,excluded=0,faceTests=0;
    for(let k=0;k<3;k++){
      if(d[k]===0){if(p[k]<low[k] || p[k]>high[k])return [];continue;}
      const x=(low[k]-p[k])/d[k],y=(high[k]-p[k])/d[k];
      enter=Math.max(enter,Math.min(x,y));exit=Math.min(exit,Math.max(x,y));
    }
    if(exit<enter)return [];
    for(let k=0;k<3;k++){
      cell[k]=coordinate(p[k]+d[k]*enter,k);
      step[k]=Math.sign(d[k]);
      next[k]=step[k]?(low[k]+(cell[k]+Number(step[k]>0))/invStep[k]-p[k])/d[k]:Infinity;
    }
    if(planes && cameraSlabs===undefined){
      const started=performance.now();
      cameraSlabs=sharedSlabs(boxes);
      work.donorSlabBuildMs=(work.donorSlabBuildMs??0)+performance.now()-started;
      if(cameraSlabs){
        work.donorSlabTableBytes=(work.donorSlabTableBytes??0)+cameraSlabs.bytes;
        work.donorSlabPlanes=(work.donorSlabPlanes??0)+cameraSlabs.coordinates.length;
      }
    }
    // A short chord can often cross just one spatial cell. Bound its
    // itinerary by the number of grid walls along its three projections
    // and keep the direct slab predicates when the shared table is larger.
    const walls=planes && cameraSlabs?1+(exit-enter)*(Math.abs(d[0])*invStep[0]+Math.abs(d[1])*invStep[1]+Math.abs(d[2])*invStep[2]):0;
    const shared=planes && cameraSlabs && walls*(6*list.length/(directory.length-1))>=cameraSlabs.coordinates.length?cameraSlabs:null;
    let lowerX,upperX,lowerY,upperY,lowerZ,upperZ;
    if(shared){
      const {coordinates,lower,upper,starts,axes}=shared;
      for(let k=0;k<3;k++){
        const o=p[k],slope=d[k],begin=starts[k],end=starts[k+1];
        if(Math.abs(slope)<1e-9){
          for(let i=begin;i<end;i++){
            lower[i]=o<coordinates[i]-1e-6?Infinity:-Infinity;
            upper[i]=o>coordinates[i]+1e-6?-Infinity:Infinity;
          }
        }else{
          for(let i=begin;i<end;i++)lower[i]=upper[i]=(coordinates[i]-o)/slope;
        }
      }
      const x=Number(d[0]<=-1e-9),y=Number(d[1]<=-1e-9),z=Number(d[2]<=-1e-9);
      lowerX=axes[x];upperX=axes[1-x];lowerY=axes[2+y];upperY=axes[3-y];lowerZ=axes[4+z];upperZ=axes[5-z];
      slabBuilds=coordinates.length;
    }
    for(;;){
      visits++;
      const at=cell[0]+cell[1]*stride[1]+cell[2]*stride[2];
      for(let j=directory[at];j<directory[at+1];j++){
        const id=list[j];if(material[id]===serial)continue;material[id]=serial;
        // The previous ray identifies two potential separating supports.
        // Check both signed slopes and their actual depths on this ray.
        // A new expression arena searches until its face rows are present.
        const faces=planes?.[id],code=faces?.[29];
        if(code){
          const entry=(code&7)-1,exit=(code>>3)-1;
          let first=a,last=b;
          if(entry>=0){
            const at=7*entry,x=faces[at],y=faces[at+1],z=faces[at+2],den=x*d[0]+y*d[1]+z*d[2];faceTests++;
            first=den<0 && den<=-1e-7*faces[at+5]?(faces[at+3]-(x*p[0]+y*p[1]+z*p[2]))/den:-Infinity;
          }
          if(exit>=0){
            const at=7*exit,x=faces[at],y=faces[at+1],z=faces[at+2],den=x*d[0]+y*d[1]+z*d[2];faceTests++;
            last=den>0 && den>=1e-7*faces[at+5]?(faces[at+3]-(x*p[0]+y*p[1]+z*p[2]))/den:Infinity;
          }
          if(first>=last){excluded++;continue;}
        }
        boxTests++;
        let near=a,far=b;const row=6*id;
        if(shared){
          near=Math.max(near,shared.lower[lowerX[id]],shared.lower[lowerY[id]],shared.lower[lowerZ[id]]);
          far=Math.min(far,shared.upper[upperX[id]],shared.upper[upperY[id]],shared.upper[upperZ[id]]);slabReads+=6;
        }
        else for(let k=0;k<3 && far>near;k++){
          const lo=boxes[row+k],hi=boxes[row+3+k];
          if(Math.abs(d[k])<1e-9){if(p[k]<lo-1e-6 || p[k]>hi+1e-6)far=near;continue;}
          const x=(lo-p[k])/d[k],y=(hi-p[k])/d[k];
          near=Math.max(near,Math.min(x,y));far=Math.min(far,Math.max(x,y));
        }
        if(far>near){
          const word=id>>>5;words[word]|=1<<(id&31);pages[word>>>5]|=1<<(word&31);
        }
      }
      const k=next[0]<=next[1] && next[0]<=next[2]?0:next[1]<=next[2]?1:2;
      if(next[k]>exit || !step[k])break;
      cell[k]+=step[k];
      if(cell[k]<0 || cell[k]>=counts[k])break;
      next[k]=(low[k]+(cell[k]+Number(step[k]>0))/invStep[k]-p[k])/d[k];
    }
    if(planes){
      work.certifiedDonorExclusions=(work.certifiedDonorExclusions??0)+excluded;
      work.donorSeparatorFaceTests=(work.donorSeparatorFaceTests??0)+faceTests;
    }
    if(shared){
      work.donorBoxPlaneReads=(work.donorBoxPlaneReads??0)+slabReads;
      work.donorBoxPlaneEvaluations=(work.donorBoxPlaneEvaluations??0)+slabBuilds;
    }
    work.dustBoxTests+=boxTests;work.donorCellVisits=(work.donorCellVisits??0)+visits;
    const result=[];
    for(let i=0;i<pages.length;i++){
      for(let page=pages[i];page;page&=page-1){
        const j=32*i+31-Math.clz32(page&-page);
        for(let bits=words[j];bits;bits&=bits-1){
          const id=32*j+31-Math.clz32(bits&-bits);
          result.push(planes?id:offsets[id]);
        }
        words[j]=0;
      }
      pages[i]=0;
    }
    return result;
  }
  // Read existing scene-space memberships for a bounded set of chords.
  query.box=(lo,hi,work)=>{
    const first=lo.map((x,k)=>coordinate(x-2e-5,k)),last=hi.map((x,k)=>coordinate(x+2e-5,k));
    const count=last.reduce((n,x,k)=>n*(x-first[k]+1),1);
    if(count>16)return;
    work.chordGridCells=(work.chordGridCells??0)+count;
    const ids=new Set();
    for(let z=first[2];z<=last[2];z++)for(let y=first[1];y<=last[1];y++)for(let x=first[0];x<=last[0];x++){
      const cell=x+y*stride[1]+z*stride[2];
      for(let i=directory[cell];i<directory[cell+1];i++)ids.add(list[i]);
    }
    return [...ids].sort((a,b)=>a-b).map(i=>donors[i]);
  };
  query.offsets=offsets;
  query.membership={starts:directory,donors:list};
  return query;
}

// A packed box face at coordinate h has the same crossing depth (h-p)/d
// for every donor on that plane. Factors come from the scene's binary32
// geometry; the resulting expression is evaluated in the original binary64.
function sharedSlabs(boxes){
  const count=boxes.length/6,axes=Array.from({length:6},()=>new Uint32Array(count)),coordinates=[],starts=[];
  for(let k=0;k<3;k++){
    const group=new Map();starts.push(coordinates.length);
    for(let i=0;i<count;i++){
      for(let side=0;side<2;side++){
        const h=boxes[6*i+3*side+k];
        if(!group.has(h)){group.set(h,coordinates.length);coordinates.push(h);}
        axes[2*k+side][i]=group.get(h);
      }
    }
  }
  starts.push(coordinates.length);
  if(coordinates.length>count)return null;
  return {axes,starts,bytes:6*4*count+24*coordinates.length,coordinates:Float64Array.from(coordinates),
    lower:new Float64Array(coordinates.length),upper:new Float64Array(coordinates.length)};
}
