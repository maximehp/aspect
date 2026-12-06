// A translated absorber can change eye visibility on the sheet itself and
// lighting on receivers reached by a segment through it. Between parallel
// planes, projection from an emitter point is affine in both endpoints.
// The corner pairs therefore enclose the entire changed footprint.
import {cross,dot,sub} from './cpu-geometry.js';
import {sheetChart} from './sheet-geometry.js';
import {roundedNumber} from './authored-scalar.js';

function corners(s){
  const frame=sheetChart(s);
  const [c,u,v]=[frame.center,frame.axisU,frame.axisV].map(a=>a.map(roundedNumber));
  return [-1,1].flatMap(a=>[-1,1].map(b=>c.map((v0,k)=>v0+a*u[k]+b*v[k])));
}
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
function parallel(a,b){return cross(a,b).every(x=>x===0);}
export function rectangleEditBounds(before,after){
  const a=before?.rectangles,b=after.rectangles;
  if(!a || a.length!==b.length)return;
  const edited=[];
  for(let i=0;i<b.length;i++){
    // An absolute-edge change, reauthoring, or optical edit requires a full frame.
    if(a[i].edgeCoordinates || b[i].edgeCoordinates || a[i].absorbingCover!==b[i].absorbingCover || !same(a[i].axisU,b[i].axisU) ||
       !same(a[i].axisV,b[i].axisV) || !same(a[i].color,b[i].color) ||
       JSON.stringify(a[i].emission)!==JSON.stringify(b[i].emission))return;
    if(!same(a[i].center,b[i].center)){
      if(b[i].color.some(Boolean)||b[i].emission)return;
      edited.push(a[i],b[i]);
    }
  }
  if(!edited.length)return;
  const groups=[];
  for(const mask of edited){
    const body=corners(mask);
    groups.push(body);
    for(const floor of b.filter(s=>s.color.some(Boolean))){
      const n=cross(floor.axisU,floor.axisV);
      // This bound uses strictly parallel planes. A camera that crosses any
      // enclosing box also falls back to the complete drawing.
      for(const lamp of b.filter(s=>s.emission)){
        if(!parallel(n,cross(mask.axisU,mask.axisV))||!parallel(n,cross(lamp.axisU,lamp.axisV)))return;
        const lampHeight=dot(n,sub(lamp.center,floor.center));
        const maskHeight=dot(n,sub(mask.center,floor.center));
        const t=maskHeight/lampHeight;
        // At emitter contact the actual emitting area can change everywhere.
        if(t===1)return;
        if(!(t>0 && t<1))continue;
        if(1-t<1e-7)return;
        const footprint=[];
        for(const q of corners(lamp))for(const v of body)
          footprint.push(v.map((x,k)=>(x-t*q[k])/(1-t)));
        groups.push(footprint);
      }
    }
  }
  return groups;
}

export function projectEditBounds(groups,camera,width,height){
  if(!groups?.length)return;
  const c=Math.cos(camera.yaw),s=Math.sin(camera.yaw),v=Math.cos(camera.pitch),t=Math.sin(camera.pitch);
  const scale=height/(2*Math.tan(camera.fov/2)),bandHeight=64;
  const bands=new Map();
  for(const group of groups){
    const points=[];
    for(const p of group){
      const [x,y,z]=sub(p,camera.position),depth=s*v*x+t*y-c*v*z;
      if(depth<1e-4 || !Number.isFinite(depth))return;
      points.push([width/2+scale*(c*x+s*z)/depth,height/2-scale*(-s*t*x+v*y+c*t*z)/depth]);
    }
    // Every extreme of a clipped convex hull is a vertex or lies on a
    // segment between two vertices. Including all pairs avoids hull ordering.
    const top=Math.max(0,Math.floor((Math.min(...points.map(p=>p[1]))-2)/bandHeight)*bandHeight);
    const bottom=Math.min(height,Math.ceil(Math.max(...points.map(p=>p[1])))+2);
    for(let y=top;y<bottom;y+=bandHeight){
      const lo=y-2,hi=y+bandHeight+2;
      let left=Infinity,right=-Infinity;
      const include=x=>{left=Math.min(left,x);right=Math.max(right,x);};
      for(const [i,a] of points.entries()){
        if(a[1]>=lo && a[1]<=hi)include(a[0]);
        for(let j=0;j<i;j++){
          const b=points[j];
          for(const edge of [lo,hi]){
            if((a[1]<edge)===(b[1]<edge))continue;
            include(a[0]+(b[0]-a[0])*((edge-a[1])/(b[1]-a[1])));
          }
        }
      }
      left=Math.max(0,Math.floor(left)-2);right=Math.min(width,Math.ceil(right)+2);
      if(left<right){
        if(!bands.has(y))bands.set(y,[]);
        bands.get(y).push([left,right]);
      }
    }
  }
  const rects=[];
  for(const [y,row] of bands){
    row.sort((a,b)=>a[0]-b[0]);
    let last;
    for(const [left,right] of row){
      if(last && left<=last[0]+last[2])last[2]=Math.max(last[2],right-last[0]);
      else{last=[left,y,right-left,Math.min(bandHeight,height-y)];rects.push(last);}
    }
  }
  return rects;
}
