// Integrate the Lambertian transfer between two half-planes along their
// inward distances. The remaining coordinate runs along their common edge.
// c is the cosine between the two inward tangents. h is arclength from
// the receiver to the joint, and x is longitudinal displacement.
export function wedgePrimitive(c,h,x){
 const a=h*c,b=h*Math.sqrt((1-c)*(1+c)),q=Math.hypot(b,x);
 const g=Math.PI/2+Math.atan2(a,q);
 return [(Math.atan2(x,h)+c*(x/q)*g)/(2*Math.PI),
  h*(1-c*c)/(2*Math.PI)*(Math.log(Math.hypot(h,x))-a*g/q)];
}
export function wedgeInterval(c,h,l,r){
 const [f,a]=wedgePrimitive(c,h,l),[g,b]=wedgePrimitive(c,h,r);
 return [g-f,b-a];
}
