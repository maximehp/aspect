// The black sheet absorbs incident light on both sides. The matte floor can
// donate its full outgoing field to either absorbing sheet.
export const areaLightCamera = {position:[2.25, 2.25, 3.65], yaw:-0.48, pitch:-0.46, fov:Math.PI/3};
export function areaLightRoom(center = [0, 0.92, 0], intensity = 1) {
  return {
    lightPosition:[0,0,0], lampRGB:[0,0,0], roundedBoxes:[],
    rectangles:[
      {id:'floor', center:[0,0,0], axisU:[3.6,0,0], axisV:[0,0,-3.2], color:[0.62,0.56,0.48]},
      {id:'area light', center:[-0.52,2.8,-0.38], axisU:[0.58,0,0], axisV:[0,0,0.42],
        color:[0,0,0], emission:[{powers:[0,0,0], rgb:[10,9,8].map(v=>v*intensity)}]},
      {id:'opaque panel', absorbingCover:true, center:[...center], axisU:[0.50,0,0], axisV:[0,0,0.33], color:[0,0,0]},
    ],
  };
}
