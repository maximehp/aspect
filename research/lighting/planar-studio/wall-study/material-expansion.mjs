import {dilationMap} from './dilation-mode.mjs';
import {lambertMap} from './lambert-profile.mjs';
// Tensor cubic continuation of the slow material response and compact
// even/odd residuals at geometrically identified interfaces.
export function splineWeights(x,n){
 const s=Math.max(0,Math.min(n,(x+1)*n/2)),i=Math.min(n-1,Math.floor(s)),t=s-i;
 return [i,[(1-t)**3/6,(4-6*t*t+3*t**3)/6,(1+3*t+3*t*t-3*t**3)/6,t**3/6]];
}
export function materialExpansion(model,waveMap){
 if(model.dilation){
   const at=dilationMap(model.atoms);
   return (x,y)=>{const v=[0,0,0];at(x,y,(j,w)=>{for(let k=0;k<3;k++)v[k]+=w*model.coeff[j][k];});return v;};
 }
 const {atoms,coeff,n,parity,slow}=model,cols=parity?4:2,local=Boolean(atoms.length),map=local&&!model.depth?waveMap(atoms):null;
 const physical=model.depth?lambertMap(atoms,model.depth):null;
 const boxes=Array.from({length:256},()=>[]),bin=x=>Math.max(0,Math.min(15,Math.floor(8*(x+1))));
 if(parity&&!physical)for(const [id,a]of atoms.entries()){
  const p=[a.cut-2.6*a.width,a.cut+2.6*a.width],t=[a.mid-a.span,a.mid+a.span],x=a.axis?t:p,y=a.axis?p:t;
  for(let i=bin(x[0]);i<=bin(x[1]);i++)for(let j=bin(y[0]);j<=bin(y[1]);j++)boxes[16*i+j].push([id,a]);
 }
 return (x,y)=>{
  const v=[0,0,0],add=(idx,w)=>{for(let k=0;k<3;k++)v[k]+=w*coeff[idx][k];};
  if(physical)physical(x,y,add);
  if(map)for(const [i,q,t]of map(x,y)){add(i/2*cols,q);add(i/2*cols+1,t);}
  if(parity)for(const [id,a]of boxes[16*bin(x)+bin(y)]){
   const s=((a.axis?y:x)-a.cut)/(2.6*a.width),t=((a.axis?x:y)-a.mid)/a.span;
   if(Math.abs(s)>=1||Math.abs(t)>=1)continue;
   const h=(1-s*s)**3*(1-t*t)**3;add(cols*id+2,h);add(cols*id+3,h*s);
  }
  if(slow){const [i,A]=splineWeights(x,n),[j,B]=splineWeights(y,n),k=cols*atoms.length;
   const edge=Math.min(1,Math.max(0,1-Math.abs(x))*n,Math.max(0,1-Math.abs(y))*n),gate=edge*edge*(3-2*edge);
   for(let a=0;a<4;a++)for(let b=0;b<4;b++)add(k+(i+a)*(n+3)+j+b,gate*A[a]*B[b]);
  }return v;
 };
}
