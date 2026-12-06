// A local contact layer on top of the resolved exterior solution. The ratio
// K*dphi^2 / gap measures radial motion of the light's limb in gap lengths.
import {angleAt} from './tangent-angle.mjs';import {latitudeRamp,radial,ramp,wedgeLongitude} from './conic.mjs';
function cheb(t,n){const a=[1];if(n)a.push(t);for(let i=2;i<=n;i++)a.push(2*t*a[i-1]-a[i-2]);return a;}
const smoothOff=x=>{x=Math.min(1,Math.max(0,x));return (1-x)**3*(1+3*x+6*x*x);};
export function bindLimbProfiles(P){
 if(!P.limbProfiles?.length)return null;
 return (c,u,v)=>{
  const s=P.limbProfiles[c.limbProfileId];if(!s)return null;
  const src=s.chart,a=src.angularBase??src.polarSheet.angular,z=src.polarSheet;
  let t,h,layerV,X,Y,W;
  if(z){
   const q=c.polarLocal??[-1,1,-1,1];X=(q[0]+q[1]+(q[1]-q[0])*u)/2;Y=(q[2]+q[3]+(q[3]-q[2])*v)/2;
   t=(1+X)/2;const frac=(1+Y)/2,l=z.a+(z.b-z.a)*t,rr=z.radialWarp?ramp(frac,z.radialWarp):frac;
   h=Math.max(0,rr*(radial(z.hi,l)-radial(z.lo,l)));layerV=frac;W=wedgeLongitude(z,X,rr,true);
  }else{
   const [l,r,b,e]=c.localBounds,[L,R,B,E]=src.localBounds,x=.5*(l+r+u*(r-l)),y=.5*(b+e+v*(e-b)),lat=latitudeRamp(c,y);
   X=(2*x-L-R)/(R-L);Y=(2*y-B-E)/(E-B);t=(1+X)/2;W=(2*angleAt(src,x,lat,true)-L-R)/(R-L);
   h=a.radius*Math.abs(c.signs[2]*Math.sin((lat+1)*Math.PI/4)-a.mu);layerV=src.warpBase[2]<0?(1+Y)/2:(1-Y)/2;
  }
  t=a.end<0?t:1-t;const displacement=a.K*(a.width*t)**2;
  const gate=(h||displacement?h*h/(h*h+displacement*displacement):1)*smoothOff(t)*smoothOff(layerV);
  const old=cheb(X,s.degree),now=cheb(W,s.degree),y=cheb(Y,s.degree),rgb=[0,0,0];let j=0;
  for(let i=0;i<old.length;i++)for(const b of y)for(let k=0;k<3;k++){rgb[k]+=gate*b*(now[i]*s.next[j]-old[i]*s.old[j]);j++;}
  return rgb;
 };
}
