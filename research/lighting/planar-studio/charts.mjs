// Geometry-local charts. Every test layout enters through the same construction.
import {sceneGeometry, dot, sub, unit, cross} from '../../../src/cpu-geometry.js';
import {angleAt} from './wall-study/tangent-angle.mjs';
import {latitudeRamp,polarAt,polarCoords,polarPoint} from './wall-study/conic.mjs';
import {quadAt,quadCoords,withinQuad} from './contact-charts.mjs';
import {opticalTopology} from '../../../src/optical-topology.js';
import {referenceGeometry} from '../../../scripts/reference-geometry.mjs';

export const scale=(a,s)=>a.map(x=>x*s);
export const add=(p,a,s)=>p.map((x,k)=>x+s*a[k]);
const clip=(a)=>Math.max(-1,Math.min(1,a));
const pi=Math.PI;
function inside(poly,u,v) {
  let pos=false,neg=false;
  for(let i=0;i<poly.length;i++){
    const a=poly[i],b=poly[(i+1)%poly.length],h=(b[0]-a[0])*(v-a[1])-(b[1]-a[1])*(u-a[0]);
    if(h>1e-13)pos=true;
    if(h< -1e-13)neg=true;
  }
  return !(pos&&neg);
}
function partition(rect,cut) {
  const [l,r,b,t]=rect,[a,c,d,e]=cut;
  if(Math.min(r,c)-Math.max(l,a)<1e-7 || Math.min(t,e)-Math.max(b,d)<1e-7)return [rect];
  const xs=[l,...[a,c].filter(x=>x>l+1e-7&&x<r-1e-7),r];
  const out=[];
  for(let k=1;k<xs.length;k++){
    const x=(xs[k-1]+xs[k])/2,ys=x>a&&x<c?[b,...[d,e].filter(y=>y>b+1e-7&&y<t-1e-7),t]:[b,t];
    for(let j=1;j<ys.length;j++)out.push([xs[k-1],xs[k],ys[j-1],ys[j]]);
  }
  return out;
}
const square=[-1,1,-1,1];
export function world(room) {
  const pose=sceneGeometry(room),shapes=pose.shapes,geom=referenceGeometry({...room,rectangles:shapes.filter(s=>!s.axes),roundedBoxes:shapes.filter(s=>s.axes)});
  return {room,pose,shapes,...geom};
}
function solidPoint(s,chart,u,v){
 const h=s.halfSize.map(x=>x-s.radius),p=[0,0,0],n=[0,0,0],{axes,signs,free}=chart;
 if(axes.length===1){n[axes[0]]=signs[0];p[free[0]]=h[free[0]]*u;p[free[1]]=h[free[1]]*v;}
 if(axes.length===2){let a=(1+v)*pi/4;n[axes[0]]=signs[0]*Math.cos(a);n[axes[1]]=signs[1]*Math.sin(a);p[free[0]]=u*h[free[0]];}
 if(axes.length===3){const z=chart.latitude?Math.sin((v+1)*pi/4):(v+1)/2,a=(u+1)*pi/4,r=Math.sqrt(Math.max(0,1-z*z));n[0]=signs[0]*r*Math.cos(a);n[1]=signs[1]*r*Math.sin(a);n[2]=signs[2]*z;}
 axes.forEach((a,i)=>p[a]=signs[i]*h[a]+s.radius*n[a]);
 const rot=(x)=>[0,1,2].map(k=>dot(x,(chart.normalFrame??s.axes).map(a=>a[k])));
 return [add(s.center,rot(p),1),rot(n)];
}
export function position(w,ch,u,v) {
 const s=w.shapes[ch.owner];
 if(s.axes){
   if(ch.endQuad){const [x,y]=quadAt(ch.endQuad,u,v);return solidPoint(s,ch,x,y);}
   const [a,b,d,e]=ch.localBounds??square;
   const y=latitudeRamp(ch,(d+e+(e-d)*v)/2);return solidPoint(s,ch,angleAt(ch,(a+b+(b-a)*u)/2,y),y);
 }
 if(ch.polarSheet){const [x,y]=polarAt(ch,u,v);return [add(add(s.center,s.axisU,x),s.axisV,y),scale(w.faces[ch.owner].normal,ch.sign)];}
 if(ch.uvQuad){const [x,y]=quadAt(ch.uvQuad,u,v);return [add(add(s.center,s.axisU,x),s.axisV,y),scale(w.faces[ch.owner].normal,ch.sign)];}
 const [l,r,b,t]=ch.bounds;
 return [add(add(s.center,s.axisU,(l+r+(r-l)*u)/2),s.axisV,(b+t+(t-b)*v)/2),scale(w.faces[ch.owner].normal,ch.sign)];
}
function local(w,id,p){const f=w.faces[id],d=sub(p,f.center);return [dot(d,f.dualU),dot(d,f.dualV)];}
function bounds(q){return [Math.min(...q.map(a=>a[0])),Math.max(...q.map(a=>a[0])),Math.min(...q.map(a=>a[1])),Math.max(...q.map(a=>a[1]))];}
export function buildCharts(w,options){
 const top=opticalTopology(w.shapes,w.room.lightPosition);
 const live=new Set(w.room.lampRGB.some(x=>x>0)?top.lampDomains:[]);
 for(let i=0;i<w.shapes.length;i++)if(w.shapes[i].emission?.some(t=>t.rgb.some(x=>x!==0))){
   for(const t of top.traces[i]){live.add(t.front);live.add(t.back);}
   if(w.shapes[i].axes)for(const d of top.solidDomains(i))live.add(d);
 }
 const charts=[],dark=w.shapes.map(()=>[[],[]]);
 w.shapes.forEach((s,owner)=>{
  if(s.axes){
    const core=s.halfSize.map(x=>x-s.radius);
    for(let mask=1;mask<8;mask++){
      const axes=[0,1,2].filter(i=>mask&(1<<i)),free=[0,1,2].filter(i=>!(mask&(1<<i)));
      if(free.some(i=>core[i]<=0))continue;
      for(let k=0;k<(1<<axes.length);k++){
        const signs=axes.map((_,i)=>k&(1<<i)?1:-1);
        charts.push({owner,axes,signs,free,degree:Math.min(options.degree,options.solidDegree),off:0,dead:!top.solidDomains(owner).some(x=>live.has(x))});
      }
    }
    return;
  }
  const contactCuts=[],layers=[[],[]];
  const f=w.faces[owner],edge3=(j)=>[-1,1].flatMap(a=>[-1,1].map(b=>add(add(w.faces[j].center,w.faces[j].axisU,a),w.faces[j].axisV,b)));
  if(options.features)for(let j=0;j<w.faces.length;j++)if(j!==owner){
    const g=w.faces[j],corners=edge3(j);
    if(Math.abs(dot(f.normal,g.normal))>.999999){
      const dist=Math.abs(dot(f.normal,sub(f.center,g.center))),width=Math.min(Math.hypot(...g.axisU),Math.hypot(...g.axisV),Math.hypot(...f.axisU),Math.hypot(...f.axisV));
      if(dist<.36*width){const rect=bounds(corners.map(x=>local(w,owner,x)));contactCuts.push(rect);
        if(dist>1e-7&&options.rims){const du=2*dist*Math.hypot(...f.dualU),dv=2*dist*Math.hypot(...f.dualV);
          contactCuts.push([rect[0]-du,rect[1]+du,rect[2]-dv,rect[3]+dv]);}
        if(options.layers&&dist>1e-7){
          const side=Number(dot(f.normal,sub(g.center,f.center))<0),foot=[...rect];
          foot[0]=Math.max(-1,foot[0]);foot[1]=Math.min(1,foot[1]);foot[2]=Math.max(-1,foot[2]);foot[3]=Math.min(1,foot[3]);
          if(foot[0]<foot[1]&&foot[2]<foot[3]){
            const du=dist*Math.hypot(...f.dualU),dv=dist*Math.hypot(...f.dualV);
            for(const scale of [1,4]){const cell=[foot[0]+du*scale,foot[1]-du*scale,foot[2]+dv*scale,foot[3]-dv*scale];
              if(cell[0]<cell[1]&&cell[2]<cell[3])layers[side].push(cell);}
            const rays=corners.map(x=>sub(x,w.room.lightPosition));
            const k=rays.map(d=>dot(f.normal,sub(f.center,w.room.lightPosition))/dot(f.normal,d));
            if(k.every(t=>Number.isFinite(t)&&t>1)){
              const proj=bounds(rays.map((d,j)=>local(w,owner,add(w.room.lightPosition,d,k[j]))));layers[side].push(proj);
            }
          }
        }
      }
    }
  }
  for(const sign of [1,-1]){
    const side=sign===1?'front':'back',ds=top.traces[owner].filter(t=>!live.has(t[side])).map(t=>t.vertices.map(x=>local(w,owner,x)));
    dark[owner][Number(sign<0)]=ds;
    // Include changes of optical domain even when the physical sheet is a single rectangle.
    let tiles=[square];if(ds.length!==top.traces[owner].length)for(const cut of [...ds.map(bounds),...contactCuts,...layers[Number(sign<0)]])tiles=tiles.flatMap(t=>partition(t,cut));
    for(const t of tiles){
      // Only omit a patch if a single convex dark polygon contains all four corners.
      const dead=ds.length===top.traces[owner].length||ds.some(poly=>[t[0],t[1]].every(u=>[t[2],t[3]].every(v=>inside(poly,u,v))));
      charts.push({owner,sign,bounds:t,degree:options.degree,dead,off:0});
    }
  }
 });
 return {charts,dark,domains:top.components,live:[...live]};
}
export function indexCharts(w,desc) {
 const maps=w.shapes.map(()=>({pos:[],neg:[],solid:new Map()}));
 for(const c of desc.charts){
   if(c.buried||c.cornerParent!==undefined)continue;
   const m=maps[c.owner];
   if(c.axes){if(c.normalFrame)m.normalFrame=c.normalFrame;const code=c.axes.reduce((v,k,i)=>v+(c.signs[i]+3)/2*3**k,0);if(!m.solid.has(code))m.solid.set(code,[]);m.solid.get(code).push(c);}
   else m[c.sign===1?'pos':'neg'].push(c);
 }
 return function locate(id,p,n){
  const s=w.shapes[id],m=maps[id];
  if(!s.axes){
   if(desc.occupiedVolumes?.[id]?.some(j=>{const s=w.shapes[j],d=sub(p,s.center);return dot(d,d)<s.radius**2*(1-3e-13);}))return null;
   const [u,v]=local(w,id,p),sg=dot(w.faces[id].normal,n)>0,cs=sg?m.pos:m.neg;
   let polarRay,polarId,coords;
   const c=cs.length===1?cs[0]:cs.find(c=>u>=c.bounds[0]-1e-12&&u<=c.bounds[1]+1e-12&&v>=c.bounds[2]-1e-12&&v<=c.bounds[3]+1e-12&&(!c.uvQuad||withinQuad(c.uvQuad,[u,v]))&&(!c.polarSheet||(coords=polarCoords(c,polarId===c.polarSheet.id?polarRay:(polarId=c.polarSheet.id,polarRay=polarPoint(c.polarSheet,u,v))))));
   if(!c)throw Error('Point outside sheet chart '+id);
   const [a,b,d,e]=c.bounds;
   if(c.dead||desc.dark[id][Number(!sg)].some(poly=>inside(poly,u,v)))return null;
   if(c.polarSheet){const [s,t]=coords??polarCoords(c,polarPoint(c.polarSheet,u,v));return [c,clip(s),clip(t)];}
   if(c.uvQuad){const [s,t]=quadCoords(c.uvQuad,[u,v]);return [c,clip(s),clip(t)];}
   return [c,clip((2*u-a-b)/(b-a)),clip((2*v-d-e)/(e-d))];
  }
  const d=sub(p,s.center),nn=(m.normalFrame??s.axes).map(a=>dot(a,n)),x=s.axes.map(a=>dot(a,d)),h=s.halfSize.map(v=>v-s.radius);
  let code=0;for(let k=0;k<3;k++)if(Math.abs(nn[k])>1e-7||h[k]===0)code+=3**k*(nn[k]>=0?2:1);
  const family=m.solid.get(code);if(!family)throw Error('Invalid native fillet chart '+code);
  const ch=family[0];if(ch.dead)return null;
  const {axes:a,free:b}=ch;
  function locateSolid(u,v){
    u=clip(u);v=clip(v);
    if(!ch.localBounds)return [ch,u,v];
    const c=family.find(c=>{const [l,r,b,t]=c.localBounds;const y=latitudeRamp(c,v,true);const x=angleAt(c,u,v,true);return x>=l-1e-12&&x<=r+1e-12&&y>=b-1e-12&&y<=t+1e-12&&(!c.endQuad||withinQuad(c.endQuad,[u,v]));});
    if(c.endQuad){const [a,b]=quadCoords(c.endQuad,[u,v]);return [c,clip(a),clip(b)];}
    const [l,r,b,t]=c.localBounds;return [c,clip((2*angleAt(c,u,v,true)-l-r)/(r-l)),clip((2*latitudeRamp(c,v,true)-b-t)/(t-b))];
  }
  if(a.length===1)return locateSolid(x[b[0]]/h[b[0]],x[b[1]]/h[b[1]]);
  if(a.length===2)return locateSolid(x[b[0]]/h[b[0]],4/pi*Math.atan2(Math.abs(nn[a[1]]),Math.abs(nn[a[0]]))-1);
  return locateSolid(4/pi*Math.atan2(Math.abs(nn[1]),Math.abs(nn[0]))-1,ch.latitude?4/pi*Math.asin(Math.min(1,Math.abs(nn[2])))-1:2*Math.abs(nn[2])-1);
 };
}
export function supply(w,i,p,n,blocked){
 const s=w.shapes[i],v=sub(w.room.lightPosition,p),r=dot(v,v),c=dot(n,v);
 const g=w.room.lampRGB.some(x=>x!==0)&&c>0&&!(blocked?blocked(i,p):w.trace(p,v,i,true))?c/(r*Math.sqrt(r)):0;
 const rgb=s.color.map((a,k)=>a*w.room.lampRGB[k]*g);
 for(const term of s.emission??[]){
   const a=term.powers.reduce((v,e,k)=>v*(p[k]-s.center[k])**e,1);
   for(let k=0;k<3;k++)rgb[k]+=term.rgb[k]*a;
 }
 return rgb;
}
