import { pool } from './pool-stroke.js';

const nx=80,nz=32;
let m,cx,cz,cut,rest;
export function setPoolViewModes(modes){
  m=modes.length;
  cx=Array.from({length:nx+1},(_,i)=>Float64Array.from(modes,([a])=>Math.cos(Math.PI*a*i/nx)));
  cz=Array.from({length:nz},(_,i)=>Float64Array.from(modes,([,b])=>Math.cos(Math.PI*b*(i+.5)/nz)));
  cut=Float64Array.from(modes,([,b])=>Math.cos(Math.PI*b*pool.origin[2]/pool.width));
  rest=new Float64Array(m+3);
}
setPoolViewModes(pool.waveNumbers);
export function drawPaddlePool(ctx,w,h,position,gain,cork=null){
  const q=position??rest;
  const scale=Math.min((w-72)/pool.length,(h-174)/(pool.width+pool.depth));
  const left=(w-pool.length*scale)/2, top=(h-(pool.width+pool.depth)*scale-37)/2-10;
  const X=x=>left+x*scale, Z=z=>top+scale*z;
  const surface=Z(pool.width)+34, Y=y=>surface-y*scale;
  ctx.fillStyle='#122e34'; ctx.fillRect(0,0,w,h);
  ctx.font='11px system-ui,sans-serif';ctx.textAlign='left';ctx.fillStyle='#c2dcd8';
  ctx.fillText('Surface height · plan view',left,top-8);
  for(let j=0;j<nz;j++){
    const rows=cz[j].map((z,k)=>z*q[k]);
    for(let i=0;i<nx;i++){
      let eta=0;for(let k=0;k<m;k++)eta+=cx[i][k]*rows[k];
      const t=Math.max(-1,Math.min(1,eta/0.015));
      ctx.fillStyle='rgb('+Math.round(48+38*t)+' '+Math.round(115+55*t)+' '+Math.round(116+29*t)+')';
      ctx.fillRect(X(pool.length*i/nx),Z(pool.width*j/nz),pool.length*scale/nx+0.5,pool.width*scale/nz+0.5);
    }
  }
  ctx.strokeStyle='#94bcb6';ctx.strokeRect(left,top,pool.length*scale,pool.width*scale);
  const [bx,by,roll]=q.slice(m), angle=gain*roll,c=Math.cos(angle),s=Math.sin(angle);
  const blade=pool.outline.map(([x,y])=>[pool.origin[0]+gain*bx+c*x-s*y,pool.origin[1]+gain*by+s*x+c*y]);
  const xx=pool.outline.map(([x,y])=>pool.origin[0]+bx+Math.cos(roll)*x-Math.sin(roll)*y);
  const lo=Math.min(...xx),hi=Math.max(...xx);
  ctx.fillStyle='#cd9565';ctx.fillRect(X(lo),Z(pool.origin[2]-pool.span/2),(hi-lo)*scale,pool.span*scale);
  ctx.strokeStyle='#dff9ed88';ctx.setLineDash([3,5]);ctx.beginPath();
  ctx.moveTo(left,Z(pool.origin[2]));ctx.lineTo(X(pool.length),Z(pool.origin[2]));ctx.stroke();ctx.setLineDash([]);
  if(cork){
    ctx.fillStyle='#ffdf91';ctx.beginPath();ctx.arc(X(cork.x),Z(cork.z),3.5,0,2*Math.PI);ctx.fill();
    ctx.fillStyle='#fff5dc';ctx.fillText('Cork',X(cork.x)+8,Z(cork.z)+3);
  }
  ctx.fillStyle='#c2dcd8';ctx.fillText('Lengthwise section through paddle',left,surface-11);
  ctx.beginPath();
  for(let i=0;i<=nx;i++){
    let eta=0;for(let k=0;k<m;k++)eta+=q[k]*cx[i][k]*cut[k];
    const x=X(pool.length*i/nx),y=Y(gain*eta);
    if(i)ctx.lineTo(x,y);else ctx.moveTo(x,y);
  }
  ctx.strokeStyle='#a1e1d4';ctx.lineWidth=2;ctx.stroke();
  ctx.lineTo(X(pool.length),Y(-pool.depth));ctx.lineTo(left,Y(-pool.depth));ctx.closePath();
  ctx.fillStyle='#22545b';ctx.fill();
  ctx.strokeStyle='#85a7a5';ctx.lineWidth=1;ctx.beginPath();
  ctx.moveTo(left,Y(0.09));ctx.lineTo(left,Y(-pool.depth));ctx.lineTo(X(pool.length),Y(-pool.depth));ctx.lineTo(X(pool.length),Y(0.09));ctx.stroke();
  ctx.beginPath();
  blade.forEach(([x,y],i)=>{if(i)ctx.lineTo(X(x),Y(y));else ctx.moveTo(X(x),Y(y));});
  ctx.closePath();ctx.fillStyle='#cd9565';ctx.fill();ctx.strokeStyle='#ffe0ad';ctx.stroke();
  ctx.fillStyle='#b6cccb';ctx.textAlign='center';ctx.font='10px ui-monospace,monospace';
  for(let i=0;i<=pool.length;i+=2){ctx.fillRect(X(i),Y(-pool.depth),1,4);ctx.fillText(i===12?'12 m':String(i),X(i),Y(-pool.depth)+15);}
}
