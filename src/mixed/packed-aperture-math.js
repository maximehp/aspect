// The packed support planes can be nearly parallel to an edge of a distant
// finite source. Classify their incidence in the same operand order as the
// projected float32 field. A binary64 scalar triple product can select a
// different clipping ancestry even at the generating material point.
const f=Math.fround;
export const packedDifference=(a,b)=>[f(a[0]-b[0]),f(a[1]-b[1]),f(a[2]-b[2])];
export const packedDot=(a,b)=>f(f(f(a[0]*b[0])+a[1]*b[1])+a[2]*b[2]);
export const packedCross=(a,b)=>[
  f(a[1]*b[2]-f(a[2]*b[1])),f(a[2]*b[0]-f(a[0]*b[2])),f(a[0]*b[1]-f(a[1]*b[0])),
];
export const packedHeight=(line,p)=>f(f(f(line[0]*p[0])+line[1]*p[1])+line[2]);
export const packedMix=(a,b,t)=>f(f(a*f(1-t))+f(b*t));
export const packedWedge=(a,b)=>f(a[0]*b[1]-f(a[1]*b[0]));
