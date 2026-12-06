// On parallel planes, the reflection point between two coplanar Lambertian
// sites is their midpoint projected onto the mirror plane. Disjointness from
// the projected receiver hull rules out every diffuse return, on either side.
// Coplanar mirrors cannot see one another. The remaining source paths are
// emission, direct Lambertian supply and its finite one-mirror image.
import {rectVertices} from '../sheet-geometry.js';

export function sheetSupplyClass(room){
  if(!room?.rectangles?.length || room.roundedBoxes?.length || room.solids?.length ||
     room.media?.some(m=>m.scattering?.some(x=>x!==0)) || room.lampRGB?.some(x=>x!==0))return false;
  let axis,receiverZ,mirrorZ,independent=!room.media?.length;
  const mirrors=[],planes=new Map(),lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];
  for(const s of room.rectangles){
    const mat=s.material??{kind:'diffuse',color:s.color};
    if(!['diffuse','mirror','thinGlass'].includes(mat.kind) || mat.kind!=='diffuse' && s.emission)return false;
    if(![s.center,s.axisU,s.axisV].every(a=>Array.isArray(a) && a.length===3 && a.every(Number.isFinite)))return false;
    const dims=[s.axisU,s.axisV].map(a=>a.findIndex(x=>x!==0));
    if(dims[0]===dims[1] || dims.some((d,j)=>d<0 || [s.axisU,s.axisV][j].some((x,k)=>k!==d && x!==0)))return false;
    const k=3-dims[0]-dims[1],z=s.center[k];
    if(axis!==undefined && k!==axis)return false;
    axis=k;
    const vertices=rectVertices(s),u=(k+1)%3,v=(k+2)%3;
    const rect=[Math.min(...vertices.map(p=>p[u])),Math.min(...vertices.map(p=>p[v])),
      Math.max(...vertices.map(p=>p[u])),Math.max(...vertices.map(p=>p[v]))];
    const coplanar=planes.get(z)??[];
    if(coplanar.some(a=>rect[0]<a[2] && a[0]<rect[2] && rect[1]<a[3] && a[1]<rect[3]))return false;
    coplanar.push(rect);planes.set(z,coplanar);
    if(mat.kind!=='diffuse'){
      if(mat.kind==='thinGlass')independent=false;
      if(mirrorZ!==undefined && z!==mirrorZ)return false;
      mirrorZ=z;mirrors.push(rect);
    }else if(mat.color.some(x=>x>0)){
      if(receiverZ!==undefined && z!==receiverZ)independent=false;
      receiverZ=z;
      for(let j=0;j<2;j++){lo[j]=Math.min(lo[j],rect[j]);hi[j]=Math.max(hi[j],rect[j+2]);}
    }
  }
  return independent && mirrors.every(r=>r[2]<lo[0] || hi[0]<r[0] || r[3]<lo[1] || hi[1]<r[1])?'independent':'coupled';
}

// Match only supported edits and keep the original authored records intact.
// In-plane translation of a black emitter cannot introduce a diffuse return.
export function sheetLampEdit(previous,next,equal,axis){
  if(previous.rectangles.length!==next.rectangles.length ||
     !equal({...previous,rectangles:null},{...next,rectangles:null}))return;
  const colors=[],moves=[];
  for(const [i,r] of next.rectangles.entries()){
    const p=previous.rectangles[i];
    if(equal(r,p))continue;
    const rgb=r.emission?.[0]?.rgb;
    if(!p.emission || !Array.isArray(rgb) || rgb.length!==3 ||
       !rgb.every(x=>Number.isFinite(Math.fround(x)) && x>=0))return;
    const moved=!equal(p.center,r.center);
    if(moved){
      if(!Array.isArray(r.center) || r.center.length!==3 || r.center[axis]!==p.center[axis] ||
         !r.center.every(x=>Number.isFinite(Math.fround(x))) ||
         (p.material?.color??p.color).some(x=>x!==0))return;
      moves.push(i);
    }
    const emission=p.emission.map((e,j)=>j?e:{...e,rgb});
    if(!equal({...p,center:r.center,emission},r))return;
    if(!equal(p.emission[0].rgb,rgb))colors.push(i);
  }
  if(moves.length>1 || !(moves.length || colors.length))return;
  return {colors,moved:moves[0]};
}

export function independentSheetSupply(room){return sheetSupplyClass(room)==='independent';}
