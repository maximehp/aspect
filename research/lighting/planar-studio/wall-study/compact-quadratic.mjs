// Centered density of four independent line segments of slopes ±1/2, ±3/2.
// Five truncated cones suffice on the x<=0 half of the symmetric support.
function cone(x,y){
 const a=Math.abs(y);if(x<=0||a>=1.5*x)return 0;
 return a<.5*x?(1.5*x*x-2*a*a)/12:(1.5*x-a)**2/12;
}
export function smoothBox(x,y){
 const t=2-Math.abs(x);if(t<=0||Math.abs(y)>=2)return 0;
 return cone(t,y)-cone(t-1,y+1.5)-cone(t-1,y+.5)-cone(t-1,y-.5)-cone(t-1,y-1.5);
}
