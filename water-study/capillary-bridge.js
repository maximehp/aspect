export const box=Array(3).fill(2*Math.PI);
export const material={vapor:1,liquid:3,A:1,kappa:.1};
export const bridge={mean:1.703,density:[{k:[1,0,0],cos:.1},{k:[2,0,0],cos:-.2},
  {k:[0,1,0],cos:.2},{k:[0,0,1],cos:.2}]};
// Potential impulse J = strength sin(y) cos^8((x-pi/2)/2).
// Its gradient is zero at the left lobe's center and maximal at the right.
export function lobeImpulse(strength=.24) {
  const terms=[];
  const binomial=[70,56,28,8,1];
  for(let n=-4;n<=4;n++){
    const w=strength*binomial[Math.abs(n)]/256,phase=n*Math.PI/2;
    terms.push({k:[n,1,0],cos:-w*Math.sin(phase),sin:w*Math.cos(phase)});
  }
  return terms;
}

export function axialGap(model,state,threshold=2){
  const density=x=>model.sample(state,[x,0,0]).density;
  if(density(0)>=threshold)return 0;
  let width=0;
  for(const sign of [-1,1]){
    let dry=0,wet=Math.PI/2;
    if(density(sign*wet)<=threshold)throw RangeError('Lobe absent from observation bracket');
    for(let j=0;j<38;j++){
      const mid=(dry+wet)/2;
      if(density(sign*mid)>threshold)wet=mid;else dry=mid;
    }
    width+=(dry+wet)/2;
  }
  return width;
}
