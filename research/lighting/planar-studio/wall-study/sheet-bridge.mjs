// Cubic continuation between opposite traces of a material interval. Only
// reflected light enters. Its amplitude and colour scale with the donor field.
const knots=7;
const hermite=t=>[1-3*t*t+2*t**3,t*(1-t)**2,3*t*t-2*t**3,t*t*(t-1)];
function coefficients(values){
 return Array.from({length:knots},(_,j)=>values[0].map((_,k)=>
  values.reduce((sum,v,i)=>sum+v[k]*Math.cos(Math.PI*j*i/(knots-1))*(i===0||i===knots-1?.5:1),0)*2/(knots-1)*(j===0||j===knots-1?.5:1)));
}
export function makeBridgeBank(F,owner,sign,edges,scale){
 const f=F.w.faces[owner],n=f.normal.map(v=>sign*v);
 return edges.map(edge=>{
  const {axis,cut}=edge,width=Math.min(scale*edge.width,.94*(1-Math.abs(cut))),lo=Math.max(-1,edge.mid-1.6*edge.span),hi=Math.min(1,edge.mid+1.6*edge.span),mid=(hi+lo)/2,span=(hi-lo)/2;
  function sample(s,t){const x=axis?t:s,y=axis?s:t,p=f.center.map((v,k)=>v+x*f.axisU[k]+y*f.axisV[k]);return F.indirect(owner,p,n);}
  const vals=[];
  for(let i=0;i<knots;i++){
   const t=mid+span*Math.cos(i*Math.PI/(knots-1)),row=[];
   for(const sg of [-1,1]){
    const at=cut+sg*width,v=sample(at,t),step=Math.min(.016*width,.4*(1-Math.abs(at)));
    const near=sample(at-step,t),far=sample(at+step,t);row.push(...v,...v.map((_,k)=>width*(far[k]-near[k])/step));
   }vals.push(row);
  }
  return {axis,cut,width,mid,span,coeff:coefficients(vals)};
 });
}
export function bridgeMap(bank){
 const boxes=Array.from({length:256},()=>[]),bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
 for(const a of bank){const norm=[a.cut-a.width,a.cut+a.width],tang=[a.mid-a.span,a.mid+a.span],x=a.axis?tang:norm,y=a.axis?norm:tang;
  for(let i=bin(x[0]);i<=bin(x[1]);i++)for(let j=bin(y[0]);j<=bin(y[1]);j++)boxes[16*i+j].push(a);
 }
 return (x,y,colour=true)=>{
  let weight=0,none=1;const sum=[0,0,0];
  for(const a of boxes[16*bin(x)+bin(y)]){
   const s=((a.axis?y:x)-a.cut)/a.width,t=((a.axis?x:y)-a.mid)/a.span;
   if(Math.abs(s)>=1||Math.abs(t)>=1)continue;
   const m=(1-s*s)**3*(1-t**4)**3;none*=1-m;weight+=m;if(!colour)continue;
   const H=hermite((1+s)/2);let p=1,q=t;
   for(const row of a.coeff){
    for(let i=0;i<4;i++)for(let k=0;k<3;k++)sum[k]+=m*p*H[i]*row[3*i+k];
    [p,q]=[q,2*t*q-p];
   }
  }
  const g=1-none;return [g,...sum.map(v=>weight?g*v/weight:0)];
 };
}
export function bindSheetBridges(P){
 if(!P.sheetBridges?.length)return null;
 const sides=new Map(P.sheetBridges.map(s=>[2*s.owner+Number(s.sign<0),s.banks.map(b=>[b.gain,bridgeMap(b.atoms)])]));
 return (c,u,v,old)=>{
  const side=sides.get(2*c.owner+Number(c.sign<0));if(!side||c.axes)return old??1;
  const [l,r,b,t]=c.bounds,x=(l+r+(r-l)*u)/2,y=(b+t+(t-b)*v)/2;let free=1;const source=[0,0,0];
  for(const [a,F]of side){const [g,...h]=F(x,y,!!old);free-=a*g;if(old)for(let k=0;k<3;k++)source[k]+=a*h[k];}
  return old?source.map((v,k)=>v+free*old[k]):free;
 };
}
