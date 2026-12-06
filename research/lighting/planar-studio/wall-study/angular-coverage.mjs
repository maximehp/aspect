// Scale the zero-mean aperture mode with bounded functions of actual covered
// angular mass. The complement represents light reaching all other donors.
export function coverageBasis(m){
 const e=1-m;return [e**8,8*m*e**7,1-e**8-8*m*e**7-m**8-8*e*m**7,8*e*m**7,m**8];
}
export function coverageScale(s,m,k){
 if(!s.coverage)return 1;
 const b=coverageBasis(m);return 1-b.reduce((v,x,j)=>v+x*s.coverage[3*j+k],0);
}
