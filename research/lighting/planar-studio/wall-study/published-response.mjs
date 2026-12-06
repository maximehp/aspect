// Carry the polynomial feedback through an affine replacement at full strength.
export function recordResponse(packet,delta,owners){
 return {...packet,charts:packet.charts.map(c=>{
  if(c.dead||!owners.has(c.owner))return c;
  const h=delta.slice(3*c.off,3*(c.off+(1+c.degree)**2));
  if(c.publishedResponse)for(let i=0;i<h.length;i++)h[i]+=c.publishedResponse[i];
  return h.some(v=>v!==0)?{...c,publishedResponse:h}:c;
 })};
}
export function responseAt(stencil){
 const value=[0,0,0];
 for(const [c,U,V,z]of stencil){
  if(!c.publishedResponse)continue;let i=0;
  for(const x of U)for(const y of V){const m=z*x*y;for(let k=0;k<3;k++)value[k]+=m*c.publishedResponse[i++];}
 }
 return value;
}
