// The boundary solve is stored as geometry operators, not a time history.
// Positions are surface elevations (m), psi is surface potential (m²/s).
export function createPoolEcho(buffer) {
  const bytes=new Uint8Array(buffer), size=new DataView(buffer).getUint32(0,true);
  const geometry=JSON.parse(new TextDecoder().decode(bytes.subarray(4,4+size)));
  if(geometry.version!==1)throw Error('Unsupported pool operator');
  const numbers=new Float32Array(bytes.slice(4+size).buffer);
  const m=geometry.modes.length, rho=1000, gravity=9.81;
  let offset=0;
  function take(count){const data=numbers.subarray(offset,offset+count);offset+=count;return data;}
  function lowRank(rank,n){return {w:take(rank),axes:take(rank*n),n};}
  const poses=geometry.ranks.map(([rd,rp])=>({
    waves:lowRank(rd,m),drive:take(m),load:take(m),added:take(1)[0],pressure:lowRank(rp,m+1)
  }));
  if(offset!==numbers.length)throw Error('Truncated or invalid pool operator');
  const area=[],diagonal=[],foot=[];
  const [cx,cz,side,draft]=geometry.cork;
  const sinc=x=>x===0?1:Math.sin(x)/x;
  for(const [i,j] of geometry.modes){
    const kx=Math.PI*i/geometry.length,kz=Math.PI*j/geometry.width,k=Math.hypot(kx,kz);
    area.push(geometry.length*geometry.width/(i?2:1)/(j?2:1));
    diagonal.push(k*Math.tanh(k*geometry.depth));
    const pressureAtDraft=Math.cosh(k*(geometry.depth-draft))/Math.cosh(k*geometry.depth);
    foot.push(Math.cos(kx*cx)*Math.cos(kz*cz)*sinc(kx*side/2)*sinc(kz*side/2)*pressureAtDraft);
  }
  const dot=(a,b)=>{let v=0;for(let i=0;i<a.length;i++)v+=a[i]*b[i];return v;};
  function apply(form,x,out) {
    let quadratic=0;
    for(let i=0;i<form.w.length;i++){
      let v=0;const base=i*form.n;
      for(let j=0;j<form.n;j++)v+=form.axes[base+j]*x[j];
      const wv=form.w[i]*v;quadratic+=v*wv;
      if(out)for(let j=0;j<form.n;j++)out[j]+=form.axes[base+j]*wv;
    }
    return quadratic;
  }
  function weights(travel){
    const u=Math.max(0,Math.min(1,travel/.1))*(poses.length-1), i=Math.min(Math.floor(u),poses.length-2);
    return [[poses[i],1-(u-i)],[poses[i+1],u-i]];
  }
  function rate(state,travel,speed,footprint=foot){
    const eta=state.subarray(0,m),psi=state.subarray(m,2*m),out=new Float64Array(state.length);
    const force=rho*gravity*side**2*(dot(footprint,eta)-state[2*m]);
    for(let j=0;j<m;j++){
      out[j]=diagonal[j]*psi[j];out[m+j]=-gravity*eta[j]-force*footprint[j]/(rho*area[j]);
    }
    const delta=new Float64Array(m);
    for(const [p,w] of weights(travel)){
      if(!w)continue;
      delta.fill(0);apply(p.waves,psi,delta);
      for(let j=0;j<m;j++)out[j]+=w*(delta[j]-p.drive[j]*speed)/area[j];
    }
    out[2*m]=state[2*m+1];out[2*m+1]=force/(rho*side**2*draft);
    return out;
  }
  function pressure(state,travel,speed){
    const psi=state.subarray(m,2*m),aug=new Float64Array(m+1);aug.set(psi);aug[m]=speed;
    let momentum=0,correction=0;
    for(const [p,w] of weights(travel))if(w){
      momentum+=w*rho*(dot(p.load,psi)+p.added*speed);
      correction+=w*rho*apply(p.pressure,aug);
    }
    return {momentum,correction};
  }
  function initial(){return {time:0,data:new Float64Array(2*m+2),travel:0,speed:0,momentum:0,correction:0,force:0};}
  function step(s,h,a){
    if(!(h>0 && h<=.03 && Number.isFinite(a)))throw RangeError('Invalid wave interval');
    const xm=s.travel+s.speed*h/2+a*h*h/8,vm=s.speed+a*h/2;
    const x=s.travel+s.speed*h+a*h*h/2,v=s.speed+a*h;
    if(x < -1e-9 || x > .100000001)throw RangeError('Stroke exceeds the calibrated paddle path');
    const y=s.data, u=rate(y,s.travel,s.speed);
    const shifted=(k,t)=>y.map((value,i)=>value+t*k[i]);
    const b=rate(shifted(u,h/2),xm,vm),c=rate(shifted(b,h/2),xm,vm),d=rate(shifted(c,h),x,v);
    const data=y.map((v,i)=>v+h/6*(u[i]+2*b[i]+2*c[i]+d[i]));
    const {momentum,correction}=pressure(data,x,v);
    return {time:s.time+h,data,travel:x,speed:v,momentum,correction,
      force:-(momentum-s.momentum)/h+(correction+s.correction)/2};
  }
  return {initial,step,geometry,surfaceRate:rate,modeAreas:area};
}
