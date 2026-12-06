// A column emitted at a constant rate for a finite interval. Integrate its
// release-time measure exactly up to each receiving plane.
import {FreeFlight} from '../../water-study/flume-law.js';
export const spout=[7.30,1.05,4.69], tray={x:spout[0],z:spout[2],floor:.38,half:.22};
export const rate=.0025, duration=1.50, initialSpeed=.88;
const flight=level=>new FreeFlight(spout,[0,-initialSpeed,0],[spout[0],level,spout[2]],[0,1,0]);
const poolFlight=flight(0),cupFlight=flight(tray.floor);
export const pourMode=stroke=>stroke==='pour'||stroke==='catch';
export function inventory(time,caught){
  const clamp=t=>Math.max(0,Math.min(duration,t));
  const emitted=rate*clamp(time),arrival=(caught?cupFlight:poolFlight).duration;
  const received=rate*clamp(time-arrival);
  return {emitted,air:emitted-received,pool:caught?0:received,tray:caught?received:0,
    front:Math.min(time,arrival),tail:Math.max(0,Math.min(time-duration,arrival))};
}
export function impactModes(geometry,areas){
  const sinc=x=>x?Math.sin(x)/x:1;
  // Project the receiving flux over a 12 cm square contact footprint.
  return Float64Array.from(geometry.modes,([m,n],i)=>{
    const x=m*Math.PI/geometry.length,z=n*Math.PI/geometry.width;
    return Math.cos(x*spout[0])*Math.cos(z*spout[2])*sinc(.06*x)*sinc(.06*z)/areas[i];
  });
}
