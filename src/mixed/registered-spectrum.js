// All transport operators in the mixed packet act independently on RGB.
// A common positive change in each channel of every emitter commutes with
// the settled linear equations, interpolation, and the homogeneous P2
// limiter. Keep the source and coefficient addresses, including the
// volume's signed residual polynomials, distinct from geometric operands.
export function commonSourceGain(base,next,equal){
  if(base?.transport!=='mixed' || !Array.isArray(next.rectangles) || base.rectangles.length!==next.rectangles.length ||
     !equal({...base,rectangles:null},{...next,rectangles:null}))return;
  const gains=[null,null,null];let sources=0;
  for(const [i,s] of base.rectangles.entries()){
    const t=next.rectangles[i];
    if(!s.emission){if(!equal(s,t))return;continue;}
    const e=s.emission[0],rgb=t?.emission?.[0]?.rgb;
    if(!rgb || rgb.length!==3 || s.emission.length!==1 || !equal({...s,emission:[{...e,rgb}]},t))return;
    sources++;
    for(let k=0;k<3;k++){
      const a=e.rgb[k],b=rgb[k];
      if(!a){if(b!==0)return;continue;}
      if(!(b>0 && b<=a && Math.fround(b)>0))return;
      gains[k]??=b/a;
      if(b!==a*gains[k])return;
    }
  }
  return sources?gains.map(v=>v??1):undefined;
}
export function registeredSpectrum(fields,layout,room){
  const {geo,bank}=fields,rows=new Set(),count=bank[4*geo[33]];
  if(!Number.isSafeInteger(count) || count<0 || count*4>bank.length)return;
  for(let j=0;j<count;j++)rows.add(j);
  for(let i=0;i<geo.length;i+=44){
    const row=geo[i+27],expected=room.rectangles[i/44]?.emission?.[0]?.rgb??[0,0,0];
    if(expected.some((v,k)=>Math.fround(v)!==bank[row*4+k]))return;
    rows.add(row);
  }
  for(let j=0;j<layout.mediumCount;j++){
    const base=bank[4*(layout.mediumBase+j)],nodes=bank[4*(base+4)],tree=bank[4*(base+4)+1];
    for(let i=0;i<nodes;i++){
      const row=bank[4*(tree+i*2)+7];
      if(row>=0 && bank[4*row+3]>0)for(let t=5;t<15;t++)rows.add(row+t);
    }
  }
  const original=bank.slice(),addresses=Uint32Array.from(rows);
  return {room,rows:addresses.length,bytes:original.byteLength+addresses.byteLength,apply(gain){
    const next=original.slice();
    for(const row of addresses)for(let k=0;k<3;k++)next[4*row+k]=original[4*row+k]*gain[k];
    return next;
  }};
}
