// A source-calibrated paper material for the actual black-occluder studio aperture.
import { pathToFileURL } from 'node:url';
import { buildRoom } from '../../src/room.js';
import { exact, approximate, addQ, subQ, absQ } from '../../src/authored-scalar.js';
import { sheetChart } from '../../src/sheet-geometry.js';
import { compileIncidence, bindIncidence, obstructed } from '../../src/optical-incidence.js';

function exactBounds(surface) {
  const chart = sheetChart(surface);
  return [0, 1].map(axis => {
    const c = chart.center[axis];
    const width = addQ(absQ(chart.axisU[axis]), absQ(chart.axisV[axis]));
    return [subQ(c, width), addQ(c, width)];
  });
}
function transfer(region, point, h) {
  let result = 0;
  region[0].forEach((a,i) => region[1].forEach((b,j) => {
    const u = a-point[0], v = b-point[1], ru = Math.hypot(h,u), rv = Math.hypot(h,v);
    result += (-1)**(i+j)*(u*Math.atan(v/ru)/ru+v*Math.atan(u/rv)/rv);
  }));
  return result/(2*Math.PI);
}
const inRegion = (point,region) => point.every((x,i) => subQ(exact(x),region[i][0]).n>=0n && subQ(region[i][1],exact(x)).n>=0n);
const numeric = region => region.map(row=>row.map(approximate));

function bilinearField(corners,p,h) {
  let result=0;
  for (const [x,y,n,b,c,d] of corners) {
    const u=x-p[0],v=y-p[1],ru=Math.hypot(h,u),rv=Math.hypot(h,v);
    const av=Math.atan(v/ru)/ru, au=Math.atan(u/rv)/rv;
    result+=(n-b*u-c*v+d*u*v)*(u*av+v*au)-h*h*((b-d*v)*av+(c-d*u)*au+d*Math.log(h*h+u*u+v*v)/2);
  }
  return result/(2*Math.PI);
}
export function prepareLampWall(certificate) {
  const room=buildRoom({slats:1,angle:24*Math.PI/180});
  const light=room.lightPosition;
  const shapes=[...room.rectangles,...room.roundedBoxes];
  const owner=shapes.findIndex(s=>s.id==='north-wall');
  const wall=shapes[owner], paper=shapes.find(s=>s.id==='print-paper');
  const domain=bindIncidence(compileIncidence(shapes),light);
  const exactW=exactBounds(wall),exactQ=certificate.region.map(row=>row.map(exact));
  const W=numeric(exactW),Q=numeric(exactQ);
  const wallZ=sheetChart(wall).center[2];
  const h=paper.center[2]-wall.center[2], H=light[2]-wall.center[2];
  const scalar = s => approximate(exact(s));
  const epsilon=scalar(certificate.epsilon);
  const donors=(certificate.donors ?? [{region:exactBounds(paper),weight:certificate.b}]).map(d=>{
    const region=d.region.map(row=>row.map(exact));
    return {region,box:numeric(region),weight:scalar(d.weight)};
  });
  const eta=scalar(certificate.eta ?? 0), radii=(certificate.radii ?? []).map(scalar);
  function localWeight(p) {
    return donors.reduce((sum,d)=>sum+(inRegion(p,d.region) ? d.weight : 0),0);
  }
  function driveWeight(w) {
    let result=0;
    for(const {box,weight} of donors) radii.forEach((r,j)=>{
      const area=box.reduce((prod,[a,b],i)=>prod*Math.max(0,Math.min(b,w[i]+r)-Math.max(a,w[i]-r)),1);
      result+=weight*area/16**j;
    });
    return eta*result/(Math.PI*h*h);
  }
  function lit(xy) {
    return !obstructed(domain,[...xy,wallZ],owner);
  }
  function profile(xy) {
    const position=xy.map(v=>approximate(exact(v)));
    const visible=lit(xy);
    const t=donors.reduce((sum,donor)=>sum+donor.weight*transfer(donor.box,position,h),0);
    const d=epsilon+Number(inRegion(xy,exactQ))+driveWeight(position);
    const distance=Math.hypot(H,light[0]-position[0],light[1]-position[1]);
    const direct=wall.color.map((rw,i)=>visible ? rw*room.lampRGB[i]*H/distance**3 : 0);
    const g=direct.map((e,i)=>(e+Math.sqrt(e*e+4*wall.color[i]*paper.color[i]*t*d))/2);
    return {visible,direct,g,d,t,B:g.map(value=>d/value)};
  }
  function angular(intercept) {
    if (!inRegion(intercept,exactW)) return [1,1,1];
    return profile(intercept).B;
  }
  function fields(w,outgoingIntercept,intensity=1,paperPoint=[.25,1.94]) {
    const b=localWeight(paperPoint);
    const old=profile(w);
    return {visible:old.visible,direct:old.direct.map(a=>intensity*a),wall:old.g.map(a=>intensity*a),
            paper:angular(outgoingIntercept).map((a,i)=>intensity*paper.color[i]*b*a)};
  }
  function material(p,incoming,outgoing) {
    const point=p.map(v=>approximate(exact(v)));
    const b=localWeight(p);
    const s=epsilon*transfer(W,point,h)+transfer(Q,point,h)+eta*bilinearField(certificate.corners ?? [],point,h)/(Math.PI*h*h);
    const Bi=angular(incoming),Bo=angular(outgoing);
    return Bi.map((a,i)=>paper.color[i]*b*a*Bo[i]/(Math.PI*s));
  }
  return {fields,material,profile,lit};
}
if(process.argv[1] && import.meta.url===pathToFileURL(process.argv[1]).href) {
  let input=''; for await(const chunk of process.stdin) input+=chunk;
  const {certificate,probes}=JSON.parse(input);
  const start=performance.now(), prepared=prepareLampWall(certificate), elapsed=performance.now()-start;
  const results=probes.map(w=>({...prepared.fields(w,w),profile:prepared.profile(w),
                                  brdf:prepared.material([.25,1.94],w,[.25,1.94])}));
  console.log(JSON.stringify({results,elapsed}));
}
