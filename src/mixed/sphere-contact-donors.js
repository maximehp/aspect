// At a rounded absorbing chord's endpoints the surrounding material has a
// segment at most a few floating-point steps long. Certify the complete
// donor list in material space, including the margin used to name endpoint
// faces. Cells intersecting a simplex face use the ordinary interval law.
export function sphereContactDonors(bank,tree,ball){
  const margin=8e-6*(1+ball.r),extent=ball.r+margin;
  const donors=[];
  for(let i=0;i<tree[0];i++){
    const base=4*(tree[1]+2*i),offset=bank[base+7];if(offset<0)continue;
    const lo=bank.subarray(base,base+3),hi=bank.subarray(base+4,base+7);
    if(ball.c.some((v,k)=>hi[k]<v-extent || lo[k]>v+extent))continue;
    const origin=bank.subarray(4*offset,4*offset+3),planes=[];
    for(let j=0;j<4;j++){
      const n=bank.subarray(4*(offset+j+1),4*(offset+j+1)+3);
      planes.push([n,Number(j===0)-n[0]*origin[0]-n[1]*origin[1]-n[2]*origin[2]]);
    }
    donors.push({lo,hi,offset,planes});
  }
  const root={c:ball.c,r:extent,candidates:donors};
  function prepare(cell,work){
    const {c,r}=cell,pad=r+margin,possible=[],inside=[];
    let tests=0;
    for(const donor of cell.candidates){
      if(c.some((v,k)=>v+pad<donor.lo[k] || v-pad>donor.hi[k]))continue;
      let full=c.every((v,k)=>v-pad>=donor.lo[k] && v+pad<=donor.hi[k]),outside=false;
      for(const [n,h] of donor.planes){
        const d=n[0]*c[0]+n[1]*c[1]+n[2]*c[2]+h;
        const bound=pad*(Math.abs(n[0])+Math.abs(n[1])+Math.abs(n[2]));
        tests++;
        if(d < -bound){outside=true;break;}
        if(d<=bound)full=false;
      }
      if(outside)continue;
      possible.push(donor);if(full)inside.push(donor.offset);
    }
    work.chordEndpointPlaneTests=(work.chordEndpointPlaneTests??0)+tests;
    work.dustTetrahedronTests+=cell.candidates.length;
    work.chordContactCells=(work.chordContactCells??0)+1;
    if(possible.length===inside.length)cell.donors=inside;
    else if(r>extent/32){cell.children=[];cell.candidates=possible;}
    else cell.donors=null;
  }
  return (point,work)=>{
    if(point.some((v,k)=>Math.abs(v-root.c[k])>extent))return null;
    let cell=root;
    for(;;){
      if(!cell.children && cell.donors===undefined)prepare(cell,work);
      if(!cell.children)return cell.donors;
      const k=Number(point[0]>=cell.c[0])+2*Number(point[1]>=cell.c[1])+4*Number(point[2]>=cell.c[2]),r=cell.r*.5;
      cell=cell.children[k]??={c:cell.c.map((v,j)=>v+((k>>j)&1?1:-1)*r),r,candidates:cell.candidates};
    }
  };
}
