// The reference GPU basis forms |vx| + (|vy| + vz). In a larger kernel
// Metal can reassociate these additions and move a half-float film word.
// Form the inner nonnegative binary32 sum with explicit rounding. The outer
// addition keeps the reference order in every caller of the material field.
export function directionalWeights(source){
  const sum='let mag=abs(vx)+abs(vy)+vz;';
  if(!source.includes(sum))return source;
  return source.replace(sum,'let mag=abs(vx)+basisMagnitudePair(abs(vy),vz);')+`
    fn basisMagnitudePair(a:f32,b:f32)->f32{
      let x=bitcast<u32>(a);let y=bitcast<u32>(b);
      let high=max(x,y);let low=min(x,y);
      if(high>=0x7f800000u){return a+b;}
      var exponent=max(high>>23u,1u);
      let shift=exponent-max(low>>23u,1u);
      if(shift>=25u){return bitcast<f32>(high);}
      let lead=select(0u,0x800000u,high>=0x800000u)|(high&0x7fffffu);
      let trail=(select(0u,0x800000u,low>=0x800000u)|(low&0x7fffffu))<<3u;
      let sticky=u32((trail&((1u<<shift)-1u))!=0u);
      var bits=(lead<<3u)+((trail>>shift)|sticky);
      if(bits>=0x8000000u){bits=(bits>>1u)|(bits&1u);exponent++;}
      let tail=bits&7u;
      var mantissa=(bits>>3u)+u32(tail>4u || (tail==4u && (bits&8u)!=0u));
      if(mantissa>=0x1000000u){mantissa>>=1u;exponent++;}
      if(mantissa<0x800000u){return bitcast<f32>(mantissa);}
      return bitcast<f32>((exponent<<23u)+(mantissa-0x800000u));
    }`;
}
