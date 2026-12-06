// For parallel planes at distance d, integrating along a straight edge gives
// k_d(x)=d²/(2(x²+d²)^(3/2)). Its step and absolute-value responses are
// (1+x/hypot(x,d))/2 and hypot(x,d). Differences remove their common far field.
export function profileValues(s,t,depth) {
  const b=4*depth,u=s/(4*b);
  if(Math.abs(u)>=1||Math.abs(t)>=1)return null;
  const n=Math.hypot(s,depth),w=Math.hypot(s,b);
  const gate=(1-u*u)**3*(1-t*t)**3;
  const odd=gate*s*(b*b-depth*depth)/(n*w*(n+w));
  const even=gate*(b+depth)/(n+w);
  return [odd,t*odd,even,t*even];
}
export function lambertMap(atoms,depth) {
  const boxes=Array.from({length:256},()=>[]),bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
  for(const [j,e] of atoms.entries()){
    const a=[e.cut-16*depth*e.width,e.cut+16*depth*e.width],b=[e.mid-e.span,e.mid+e.span],x=e.axis?b:a,y=e.axis?a:b;
    for(let i=bin(x[0]);i<=bin(x[1]);i++)for(let k=bin(y[0]);k<=bin(y[1]);k++)boxes[16*i+k].push([j,e]);
  }
  return (x,y,add)=>{
    for(const [j,e] of boxes[16*bin(x)+bin(y)]){
      const w=profileValues(((e.axis?y:x)-e.cut)/e.width,((e.axis?x:y)-e.mid)/e.span,depth);
      if(w)for(let k=0;k<4;k++)add(4*j+k,w[k]);
    }
  };
}
