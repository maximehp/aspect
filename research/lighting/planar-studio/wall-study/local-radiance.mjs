// A finite sum of positive local radiance functions in physically connected
// sheet interiors. Smooth compact weights combine overlapping predictions.
export function bindLocalRadiance(P){
 if(!P.localRadiances?.length)return null;
 const bucket=x=>Math.min(15,Math.max(0,Math.floor(8*(1+x)))),sides=new Map();
 for(const g of P.localRadiances){
  const bins=Array.from({length:256},()=>[]);for(const a of g.functions){
   const [A,B,C,D]=a.frame,det=Math.abs(A*D-B*C),dx=Math.hypot(B,D)/det,dy=Math.hypot(A,C)/det;
   for(let i=bucket(a.x-dx);i<=bucket(a.x+dx);i++)for(let j=bucket(a.y-dy);j<=bucket(a.y+dy);j++)bins[i*16+j].push(a);
  }sides.set(2*g.owner+Number(g.sign<0),{bins,partition:g.partition});
 }
 return (c,u,v,old)=>{
  if(c.axes||c.dead)return old??1;const group=sides.get(2*c.owner+Number(c.sign<0));if(!group)return old??1;const {bins,partition}=group;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2;
  let weight=0,retained=0,free=1;const col=[0,0,0];
  for(const a of bins[16*bucket(x)+bucket(y)]){
   const [A,B,C,D]=a.frame,s=A*(x-a.x)+B*(y-a.y),h=C*(x-a.x)+D*(y-a.y),r2=s*s+h*h;if(r2>=1)continue;
   const z=Math.min(1,1.8*(1-r2)),base=z**3*(10+z*(6*z-15)),w=a.gain*base;weight+=partition?base:w;retained+=w;free*=1-(partition?base:w);
   if(!old||!w)continue;
   const basis=[1,s,h,s*s,s*h,h*h];if(a.degree===3)basis.push(s**3,s*s*h,s*h*h,h**3);
   const p=[0,0,0];for(const [j,m]of basis.entries())for(let k=0;k<3;k++)p[k]+=m*a.coeff[3*j+k];
   for(let k=0;k<3;k++)col[k]+=w*p[k]*p[k];
  }
  const transfer=partition&&weight?1-(1-free)*retained/weight:free;return old?(weight?old.map((v,k)=>transfer*v+(1-free)*col[k]/weight):old):transfer;
 };
}
