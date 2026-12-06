// Lower the published mathematical field to immutable numeric operands. Each
// floor interval selects the same signed corner list used by settledRadiance.
import { roundedNumber } from './authored-scalar.js';
import { sceneGeometry, cross, dot, unit } from './cpu-geometry.js';
import {partitionAbsorbingCover,coveredSurface} from './sheet-cover.js';
import { sheetChart } from './sheet-geometry.js';
import { prepareSettledField, settledRadiance, settledTransferDensity } from './settled-field.js';
export {rectangleFieldShader} from './rectangle-field-shader.js';
export {rectangleEditBounds,projectEditBounds} from './rectangle-edit-bounds.js';

const midpoint = ([a,b]) => (a+b)*0.5;
function cutPlane(cut) {
  if (cut.row) {
    const scale = cut.row.reduce((m,v)=>v>m?v:-v>m?-v:m,1n);
    return cut.row.map(n=>roundedNumber({n,d:scale}));
  }
  const row=[0,0,0,-roundedNumber(cut.bound)];
  row[cut.k]=Number(cut.sign);
  return row;
}

export function prepareRectangleField(scene) {
  const covered=partitionAbsorbingCover(scene.rectangles);
  const geometry=sceneGeometry(covered?{...scene,rectangles:covered.pieces}:scene);
  const field=prepareSettledField(geometry);
  if (!field.published || field.shadows || field.certificate ||
      field.emission.some(e=>!e.constant) || field.sides.some(pair=>pair.some(trace=>
        !trace.supplied || trace.panelGroups || trace.laws?.some(l=>l.kind!=='rectangular-aperture')))) return null;

  const rows=[];
  function append(data) {
    const at=rows.length;
    for(const row of data) rows.push(row);
    return at;
  }
  const lists=new Map();
  let cellCount=0;
  function compileLaw(law) {
    const axes=law.axes.map(axis=>{
      const cuts=append(axis.cuts.map(cutPlane));
      const lines=append(axis.lines.map(line=>{
        const row=[0,0,0,midpoint(line.constant)];
        for(const [k,c] of line.terms) row[k]=midpoint(c);
        return row;
      }));
      return [cuts,axis.cuts.length,lines,0];
    });
    // An unrelated moving edge can change the compiler's traversal order
    // in an optically unchanged region. Use a canonical sum for GPU rounding.
    function compareLine(axis,a,b){
      const left=rows[axes[axis][2]+a],right=rows[axes[axis][2]+b];
      for(let k=0;k<4;k++)if(left[k]!==right[k])return left[k]-right[k];
      return 0;
    }
    const cells=law.cases.flat().map(cell=>{
      const terms=[...cell].sort(([x,y],[u,v])=>compareLine(0,x,u)||compareLine(1,y,v));
      const key=JSON.stringify(terms);
      if(!lists.has(key)) lists.set(key,append(terms.map(([x,y,sign])=>[x,y,sign,0])));
      return [lists.get(key),terms.length,0,0];
    });
    cellCount+=cells.length;
    const selection=append(cells);
    return append([...axes,[selection,...law.gainRGB.map(roundedNumber)]]);
  }
  let drawing=field.pose.shapes.map((shape,i)=>({shape,i}));
  let wholeSheets=!covered;
  if(covered){
    // Keep the original camera boundary when a sheet is split at contact
    // and all exposed pieces carry the same outgoing expression. Draw the
    // absorbing overlay first for coincident first-hit ties.
    const traceKeys=field.sides.map((s,i)=>JSON.stringify([s,field.emission[i]],
      (_,v)=>typeof v==='bigint'?String(v):v));
    const proposed=[{shape:covered.pieces[0],i:geometry.authoredToSurface[0]}];
    wholeSheets=covered.regions.every((regions,owner)=>{
      const ids=regions.filter(r=>r.index!==0).map(r=>geometry.authoredToSurface[r.index]);
      if(!ids.length)return true;
      if(!ids.every(i=>traceKeys[i]===traceKeys[ids[0]]))return false;
      proposed.push({shape:scene.rectangles[owner],i:ids[0]});
      return true;
    });
    if(wholeSheets)drawing=proposed;
  }
  const geo=new Float32Array(drawing.length*44);
  for(const [index,{shape,i}] of drawing.entries()) {
    const {center,axisU,axisV}=sheetChart(shape);
    const c=center.map(roundedNumber),u=axisU.map(roundedNumber),v=axisV.map(roundedNumber);
    const n=unit(cross(u,v)),area=dot(cross(u,v),n);
    const dualU=cross(v,n).map(x=>x/area),dualV=cross(n,u).map(x=>x/area);
    const sides=field.sides[i].map((trace,side)=>{
      const laws=(trace.laws??[]).filter(l=>l.receivingSide===side).map(compileLaw);
      return [append(laws.map(index=>[index,0,0,0])),laws.length];
    });
    const at=index*44;
    [c,n,dualU,dualV,field.emission[i].constant,sides.flat()].forEach((r,j)=>geo.set(r,at+j*4));
  }
  const bank=new Float32Array(rows.length?rows.flat():[0,0,0,0]);
  if (!geo.every(Number.isFinite) || !bank.every(Number.isFinite) || rows.length>=2**24) return null;
  const ownerAt=(owner,p)=>geometry.authoredToSurface[covered?coveredSurface(covered.regions,owner,p):owner];
  const locate=site=>({...site,owner:ownerAt(site.owner,site.p)});
  return {field,geo,bank,cellCount,wholeSheets,cornerLists:lists.size,
    radiance:(owner,p,...args)=>settledRadiance(field,ownerAt(owner,p),p,...args),
    transferDensity:(receiver,donor)=>settledTransferDensity(field,locate(receiver),locate(donor))};
}
