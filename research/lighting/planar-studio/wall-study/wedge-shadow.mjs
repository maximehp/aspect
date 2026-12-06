// Two finite modal profiles of the collective tangent-wedge response. They
// use the same material product for either order of the interacting pair.
export function shadowResponse(law,x,delta,channel,side){
 const f=law.channels[channel][side],z=Math.log(x/delta),knots=law.knots;
 if(z<=knots[0])return 0;if(z>=knots.at(-1))return f.high;
 const j=knots.findIndex(v=>v>z)-1,t=(2*z-knots[j]-knots[j+1])/(knots[j+1]-knots[j]),a=f.coeff[j];let b=0,c=0;
 for(let k=a.length-1;k>0;k--){const next=2*t*b-c+a[k];c=b;b=next;}
 return t*b-c+a[0];
}
