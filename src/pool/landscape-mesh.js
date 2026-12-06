// Small construction operations for authored triangle scenery. All surfaces,
// including the undersides, enter the same visibility and diffuse operators.
export function lookAt(position,target){
  const [x,y,z]=target.map((v,i)=>v-position[i]);
  return {position,yaw:Math.atan2(x,-z),pitch:Math.atan2(y,Math.hypot(x,z))};
}
export function sequence(seed){
  return ()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed/4294967296;};
}
export function beam({quad},a,b,width,depth,mat){
  const delta=b.map((v,i)=>v-a[i]),len=Math.hypot(...delta);
  const dir=delta.map(v=>v/len),h=Math.hypot(dir[0],dir[2]);
  const side=h>1e-7?[dir[2]/h,0,-dir[0]/h]:[1,0,0];
  const up=[dir[1]*side[2],dir[2]*side[0]-dir[0]*side[2],-dir[1]*side[0]];
  const cap=p=>[[-1,-1],[1,-1],[1,1],[-1,1]].map(([x,y])=>p.map((v,k)=>v+x*width*.5*side[k]+y*depth*.5*up[k]));
  const start=cap(a),end=cap(b);
  quad(...start,mat);quad(...end.slice().reverse(),mat);
  for(let i=0;i<4;i++){const j=(i+1)%4;quad(start[i],end[i],end[j],start[j],mat);}
}
export function stone(mesh,x,y,z,scale,mat,rnd,snow){
  const n=9,radii=Array.from({length:n},()=>.78+.35*rnd()),tilt=rnd()*6;
  let last;
  for(const [height,radius] of [[-.25,.59],[.14,1],[.57,.8],[.78,.37]]){
    const rim=radii.map((r,i)=>{
      const a=i*Math.PI*2/n+tilt;
      return [x+scale[0]*(r*radius*Math.cos(a)+.16*height),y+scale[1]*(height+.15*rnd()),z+scale[2]*r*radius*Math.sin(a)];
    });
    for(let i=0;i<n;i++){
      const j=(i+1)%n;
      if(last)mesh.quad(last[i],rim[i],rim[j],last[j],height>.7 && snow!==undefined?snow:mat);
      if(height>.7)mesh.tri(rim[i],[x+.12*scale[0],y+.88*scale[1],z],rim[j],snow??mat);
    }
    last=rim;
  }
}
export function ground({quad},mat,y=-.18){
  for(const [x,z,X,Z] of [[-140,-140,140,-3],[-140,8,140,140],[-140,-3,-3,8],[15,-3,140,8]])
    quad([x,y,z],[x,y,Z],[X,y,Z],[X,y,z],mat);
}
