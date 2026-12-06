// Convert the fixed-point intersection of a camera ray and a finite face to
// the same ordered binary64 coordinate used by the material's support table.
export const projectedPointKey = `
fn projectionLimb(a:Fixed,j:i32)->u32{
 if(j<0 || j>6){return 0;}
 if(j>=4){return (u32(a.v[4])>>u32(12*(j-4)))&4095u;}
 return u32(a.v[u32(j)]);
}
fn projectionChunk(a:Fixed,shift:i32)->u32{
 let j=(shift+96)/12-8;let off=u32(shift-12*j);
 let bits=projectionLimb(a,j)|(projectionLimb(a,j+1)<<12u)|(projectionLimb(a,j+2)<<24u);
 return (bits>>off)&65535u;
}
fn projectedKey(value:Fixed)->vec4u{
 var zero:Fixed;let negative=value.v[4]<0;var a=value;
 if(negative){a=combine(zero,a,-1);}
 var top=4;while(top>=0 && a.v[u32(top)]==0){top--;}
 if(top<0){return floatKey(0);}
 let highest=12*top+31-i32(countLeadingZeros(u32(a.v[u32(top)])));
 let shift=highest-52;
 var k=vec4u((u32(highest+975)<<4u)|(projectionChunk(a,shift+48)&15u),
              projectionChunk(a,shift+32),projectionChunk(a,shift+16),projectionChunk(a,shift));
 if(shift>0){
   let guard=projectionChunk(a,shift-1)&1u;
   var sticky=false;
   for(var b=0;b<shift-1;b+=12){
     let count=min(12,shift-1-b);
     sticky=sticky || (projectionChunk(a,b)&((1u<<u32(count))-1u))!=0u;
   }
   if(guard!=0u && (sticky || (k.w&1u)!=0u)){
     k.w++;k.z+=k.w>>16u;k.w&=65535u;k.y+=k.z>>16u;k.z&=65535u;k.x+=k.y>>16u;k.y&=65535u;
   }
 }
 return select(k^vec4u(32768u,0u,0u,0u),(k^vec4u(65535u))^vec4u(32768u,0u,0u,0u),negative);
}
`;
