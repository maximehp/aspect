// Response representer of a signed material measurement in the continuous
// planar diffuse kernel d²/(pi*(d²+r²)²). Direction and stretch are expressed
// in material coordinates. The radial cutoff has two zero derivatives.
const positions=[-1,-.3,.3,1],weights=[[.3,-1,1,-.3],[.5,-.5,-.5,.5]];
export function dilationMap(atoms){
  const grid=Array.from({length:256},()=>[]),bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
  for(const [j,a]of atoms.entries()){
    const normal=[a.cut-4.4*a.width,a.cut+4.4*a.width],along=[a.mid-4*a.span,a.mid+4*a.span],U=a.axis?along:normal,V=a.axis?normal:along;
    for(let u=bin(U[0]);u<=bin(U[1]);u++)for(let v=bin(V[0]);v<=bin(V[1]);v++)grid[16*u+v].push([j,a]);
  }
  return (x,y,add)=>{
    const edge=t=>{const z=Math.max(0,Math.min(1,(1-t*t)/.035));return z**3*(10+z*(-15+6*z));},g=edge(x)*edge(y);
    for(const [j,a]of grid[16*bin(x)+bin(y)]){
      const s=((a.axis?y:x)-a.cut)/a.width,t=((a.axis?x:y)-a.mid)/a.span;
      if(Math.abs(t)>=4||Math.abs(s)>=4.4)continue;
      let v=0;for(let k=0;k<4;k++){
        const r=((s-positions[k])/.85)**2+t*t;if(r>=16)continue;
        v+=weights[a.parity][k]*(1-r/16)**3/(1+r)**2;
      }if(v)add(j,g*v);
    }
  };
}
