// A bounded relative response on a physical sheet. A zero field remains zero;
// a common energy scaling commutes with this frozen optical multiplier.
export function bindRelativeResponse(P){
 if(!P.relativeResponses?.length)return null;
 const bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
 const sides=new Map();
 for(const s of P.relativeResponses){
  const grid=Array.from({length:256},()=>[]);
  for(const a of s.atoms){
   const rx=4.5*Math.abs(a.dx)*a.width+4*Math.abs(a.dy)*a.span,ry=4.5*Math.abs(a.dy)*a.width+4*Math.abs(a.dx)*a.span;
   for(let i=bin(a.x-rx);i<=bin(a.x+rx);i++)for(let j=bin(a.y-ry);j<=bin(a.y+ry);j++)grid[16*i+j].push(a);
  }
  sides.set(2*s.owner+Number(s.sign<0),grid);
 }
 function edge(x){const t=Math.max(0,Math.min(1,(1-x*x)/.035));return t**3*(10+t*(-15+6*t));}
 return (c,u,v)=>{
  const g=sides.get(c.owner*2+Number(c.sign<0));if(!g||c.axes)return 1;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2;
  let h=0;
  for(const a of g[16*bin(x)+bin(y)]){
   const X=x-a.x,Y=y-a.y,s=(X*a.dx+Y*a.dy)/a.width,z=(Y*a.dx-X*a.dy)/a.span;
   if(Math.abs(z)>=4||Math.abs(s)>=4.5)continue;
   let sum=0;
   for(let j=0;j<4;j++){
    const pos=2*j/3-1,rad=((s-pos)/.85)**2+z*z;
    if(rad<16)sum+=(a.odd?[1,-3,3,-1]:[1,-1,-1,1])[j]*(1-rad/16)**3/(1+rad)**2;
   }h+=a.amplitude*sum;
  }
  return 1+.5*Math.tanh(2*edge(x)*edge(y)*h);
 };
}
