// Authored demonstration. The ordinary compiler receives only geometry,
// materials and finite emission, including during playback.
export const lampSequenceCamera={position:[.19,.02,3.12],yaw:0,pitch:0,fov:.79};
export const lampSequenceEnd=60;
export function lampSequenceRoom(frame=0,power=1){
  const colors=[[42,32,21],[0,39,8],[47,0,12],[0,0,0],[16,31,49]];
  const phase=Math.min(4,Math.max(0,frame/7.5)),i=Math.floor(phase),t=phase-i;
  const rgb=colors[i].map((x,k)=>power*(x+(colors[Math.min(i+1,4)][k]-x)*t));
  const x=2.25-.025*Math.max(0,frame-30);
  const black=[0,0,0];
  const sheet=(x,z,w,h,color,extra={})=>({center:[x,0,z],axisU:[w,0,0],axisV:[0,h,0],color,...extra});
  const emit=rgb=>({emission:[{powers:[0,0,0],rgb}]});
  return {transport:'mixed',lampRGB:black,lightPosition:black,roundedBoxes:[],rectangles:[
    sheet(0,0,1,.8,[.72,.63,.49]),sheet(x,2,-.35,.32,black,emit(rgb)),
    sheet(.98,1,.15,.39,black),sheet(1.65,-1,.62,.83,black,{material:{kind:'mirror',reflectance:[.91,.84,.79]}}),
    sheet(-2,2,-.14,.15,black,emit([.3,.7,1.2]))
  ]};
}
