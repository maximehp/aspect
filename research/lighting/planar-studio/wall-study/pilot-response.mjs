// Local moments of the planar diffuse spreading kernel in a physical tangent
// frame. The numerator measures constant, odd or even directional variation.
// Only compact continuous functions survive the offline discovery experiment.
const bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
function edge(x){const t=Math.max(0,Math.min(1,(1-x*x)/.035));return t**3*(10+t*(-15+6*t));}
export function bindPilotResponse(P){
 if(!P.pilotResponses?.length)return null;const sides=new Map();
 for(const s of P.pilotResponses){
  const grid=Array.from({length:256},()=>[]);
  for(const a of s.atoms){
   const [sx,sy,tx,ty]=a.frame,det=Math.abs(sx*ty-sy*tx),rx=4*Math.hypot(ty,sy)/det,ry=4*Math.hypot(sx,tx)/det;
   for(let i=bin(a.x-rx);i<=bin(a.x+rx);i++)for(let j=bin(a.y-ry);j<=bin(a.y+ry);j++)grid[16*i+j].push(a);
  }sides.set(2*s.owner+Number(s.sign<0),grid);
 }
 return (c,u,v)=>{
  if(c.axes)return 1;const grid=sides.get(c.owner*2+Number(c.sign<0));if(!grid)return 1;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2;let z=0;
  for(const a of grid[16*bin(x)+bin(y)]){
   const [sx,sy,tx,ty]=a.frame,X=x-a.x,Y=y-a.y,s=sx*X+sy*Y,h=tx*X+ty*Y,R=s*s+h*h;if(R>=16)continue;
   const D=1+R,m=a.kind===0?1:a.kind===1?3*s/D:1-6*s*s/D;
   z+=a.gain*m*(1-R/16)**3/(D*D);
  }return 1+.5*Math.tanh(2*z*edge(x)*edge(y));
 };
}
