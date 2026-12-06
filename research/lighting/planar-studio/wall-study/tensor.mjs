// Fixed local evaluation of a nonuniform bicubic B-spline in native material coordinates.
function span(k,x){
 const n=k.length-4;if(x>=k[n])return n-1;if(x<=k[3])return 3;
 let lo=3,hi=n;while(hi-lo>1){const m=(lo+hi)>>1;if(x>=k[m])lo=m;else hi=m;}return lo;
}
function weights(k,x,i){
 const b=[1,0,0,0],L=[0],R=[0];
 for(let j=1;j<=3;j++){L[j]=x-k[i+1-j];R[j]=k[i+j]-x;let s=0;
  for(let m=0;m<j;m++){const v=b[m]/(R[m+1]+L[j-m]);b[m]=s+R[m+1]*v;s=L[j-m]*v;}b[j]=s;
 }return b;
}
export function tensorValue(s,x,y,channels){
 const i=span(s.x,x),j=span(s.y,y),U=weights(s.x,x,i),V=weights(s.y,y,j),ny=s.y.length-4,rgb=Array(channels).fill(0);
 for(let l=0;l<4;l++)for(let m=0;m<4;m++){const z=U[l]*V[m],at=channels*((i-3+l)*ny+j-3+m);for(let k=0;k<channels;k++)rgb[k]+=s.coeff[at+k]*z;}
 return rgb;
}
export function bindTensors(P){
 if(!P.tensors?.length)return null;const map=new Map(P.tensors.map(v=>[2*v.owner+Number(v.sign<0),v]));
 return (c,u,v)=>{
  const s=map.get(2*c.owner+Number(c.sign<0));if(!s||c.axes)return null;
  const [a,b,d,e]=c.bounds,x=(a+b+(b-a)*u)/2,y=(d+e+(e-d)*v)/2;
  return tensorValue(s,x,y,3);
 };
}
