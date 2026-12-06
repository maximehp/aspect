// Bound the part of the *projection* that can depend on a changing pose.
// The complete continuous optical and mechanical fields stay resident.
function corners(lo,hi) {
  const points=[];
  for(const x of [lo[0],hi[0]])for(const y of [lo[1],hi[1]])for(const z of [lo[2],hi[2]])points.push([x,y,z]);
  return points;
}
export function groupBounds(tree,roots) {
  return roots.map(i=>({lo:Array.from(tree.slice(8*i,8*i+3)),hi:Array.from(tree.slice(8*i+4,8*i+7))}));
}
export function opticalPose(bounds,sun,tank,amplitude,level,blade,cork,jet,tray) {
  function moving(box,position,angle){
    const c=Math.cos(angle),s=Math.sin(angle);
    const points=corners(box.lo,box.hi).map(([x,y,z])=>
      [position[0]+c*x-s*y,position[1]+s*x+c*y,position[2]+z]);
    return points;
  }
  const bodies=[moving(bounds[1],blade,blade[3]),moving(bounds[2],cork,0)];
  const bottom=Math.min(bounds[0].lo[1],...bodies.flat().map(p=>p[1]))-.01;
  const shadows=bodies.map(body=>body.concat(body.map(p=>{
    const distance=(p[1]-bottom)/sun[1];
    return p.map((x,k)=>x-sun[k]*distance);
  })));
  return {amplitude,level,tank,sun,shadows,blade,cork,jet,tray};
}
const same=(a,b)=>a.length===b.length && a.every((x,i)=>x===b[i]);

function hull(points){
  points.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  function half(order){
    const result=[];
    for(const p of order){
      while(result.length>=2){
        const a=result.at(-2),b=result.at(-1);
        if((b[0]-a[0])*(p[1]-a[1])>(b[1]-a[1])*(p[0]-a[0]))break;
        result.pop();
      }
      result.push(p);
    }
    result.pop();return result;
  }
  return half(points).concat(half(points.reverse()));
}

// null requests a full projection. The bounds include both poses, both direct
// shadow volumes, all four subpixel rays, and the derivative quad used for AA.
export function changedStrips(before,after,camera,[w,h]) {
  const clouds=[];
  const waves=before.amplitude>0 || after.amplitude>0 || before.level!==after.level;
  const bodies=[!same(before.blade,after.blade),!same(before.cork,after.cork)];
  const floorY=Math.min(before.level-before.amplitude,after.level-after.amplitude);
  const topY=Math.max(before.level+before.amplitude,after.level+after.amplitude);
  for(const pose of [before,after]){
    if(pose.sun[1]<=.0001)return null;
    // From the liquid, a changing surface can change illumination on any
    // visible receiver, including a ray which never crosses the interface.
    if(camera.position[1]<=topY+.003)return null;
    bodies.forEach((changed,i)=>{if(changed)clouds.push(pose.shadows[i]);});
    if(pose.jet)clouds.push(pose.jet);
    if(pose.tray)clouds.push(pose.tray);
  }
  // A body can also move in the reflection or transmission of flat water.
  if(waves || bodies.some(Boolean))clouds.push(corners([0,floorY,0],[after.tank[0],topY,after.tank[1]]));
  if(!clouds.length)return [];

  const cy=Math.cos(camera.yaw),sy=Math.sin(camera.yaw),cp=Math.cos(camera.pitch),sp=Math.sin(camera.pitch);
  const polygons=[];
  for(const cloud of clouds){
    const points=[];
    for(const p of cloud){
      const x=p[0]-camera.position[0],y=p[1]-camera.position[1],z=p[2]-camera.position[2];
      const forward=sy*x-cy*z,depth=cp*forward+sp*y;
      if(depth<=.01)return null;
      const right=cy*x+sy*z,up=cp*y-sp*forward,focal=h/(2*.57);
      const px=w/2+focal*right/depth,py=h/2+focal*up/depth;
      // Bound surface offsets, shadow-ray offsets and float arithmetic in
      // world space before expanding for pixel footprint and derivatives.
      const pad=3+.004*focal*(1+Math.max(Math.abs(right),Math.abs(up))/depth)/(depth-.004);
      points.push([px-pad,py-pad],[px+pad,py-pad],[px-pad,py+pad],[px+pad,py+pad]);
    }
    polygons.push(hull(points));
  }
  const strips=[],step=Math.max(32,2*Math.ceil(h/40));
  for(let y=0;y<h;y+=step){
    const end=Math.min(h,y+step);
    let left=w,right=0;
    for(const polygon of polygons){
      for(let i=0;i<polygon.length;i++){
        const a=polygon[i],b=polygon[(i+1)%polygon.length];
        if(a[1]>=y && a[1]<=end){left=Math.min(left,a[0]);right=Math.max(right,a[0]);}
        for(const cut of [y,end])if((a[1]<cut)!==(b[1]<cut)){
          const x=a[0]+(b[0]-a[0])*(cut-a[1])/(b[1]-a[1]);
          left=Math.min(left,x);right=Math.max(right,x);
        }
      }
    }
    left=Math.max(0,2*Math.floor(left/2));right=Math.min(w,2*Math.ceil(right/2));
    if(right>left)strips.push([left,y,right-left,end-y]);
  }
  return strips;
}
export function jetBounds(spout,rate,speed,flight) {
  if(!flight || flight.front<=flight.tail)return null;
  const [x,y,z]=spout,r=Math.sqrt(rate/(Math.PI*speed));
  const level=t=>y-t*(speed+4.905*t);
  return corners([x-r,level(flight.front),z-r],[x+r,level(flight.tail),z+r]);
}
export function trayBounds(tray,volume) {
  if(!(volume>0))return null;
  const {x,z,floor,half}=tray,y=floor+volume/(4*half*half);
  return corners([x-half,y,z-half],[x+half,y,z+half]);
}
