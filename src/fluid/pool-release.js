// Three free paddle coordinates and a small freely translating cork in the echo pool.
export const releaseTime = 6.6;

function dot(a,b) {
  let result=0;
  for(let i=0;i<a.length;i++) result+=a[i]*b[i];
  return result;
}

function inverse3(a) {
  const [xx,xy,xz,,yy,yz,,,zz]=a;
  const u=yy*zz-yz*yz,v=xz*yz-xy*zz,w=xy*yz-xz*yy;
  const h=xx*zz-xz*xz,i=xy*xz-xx*yz,j=xx*yy-xy*xy;
  const det=xx*u+xy*v+xz*w;
  if(!(det>0)) throw Error('Invalid rigid-body inertia');
  return [u,v,w,v,h,i,w,i,j].map(n=>n/det);
}

export function createPoolRelease(base,buffer) {
  const size=new DataView(buffer).getUint32(0,true);
  const meta=JSON.parse(new TextDecoder().decode(new Uint8Array(buffer,4,size)));
  const {geometry}=base, m=geometry.modes.length, end=2*m, rho=1000;
  if(meta.version!==1 || meta.length!==geometry.length || JSON.stringify(meta.modes)!==JSON.stringify(geometry.modes))
    throw Error('Mismatched release and pool geometry');
  const floats=new Float32Array(buffer.slice(size+4));
  let offset=0;
  function take(n){const block=floats.subarray(offset,offset+n);offset+=n;return block;}
  const dry=[meta.mass,meta.mass,meta.inertia];
  const poses=meta.ranks.map(ranks=>{
    const coupling=Array.from({length:3},()=>take(m)), added=take(9);
    const pressure=ranks.map(r=>({values:take(r),axes:take(r*(m+3))}));
    return {coupling,added,pressure};
  });
  if(offset!==floats.length) throw Error('Invalid release operators');
  const inverse=inverse3(Array.from(poses[0].added,(v,i)=>rho*v+(i%4===0?dry[i/4]:0)));
  const [cx,cz,side,draft]=geometry.cork, depth=geometry.depth;
  const sinc=x=>x?Math.sin(x)/x:1;
  const modes=geometry.modes.map(([i,j])=>{
    const kx=i*Math.PI/geometry.length,kz=j*Math.PI/geometry.width,k=Math.hypot(kx,kz);
    const footprint=sinc(kx*side/2)*sinc(kz*side/2);
    return {kx,kz,bottom:footprint*Math.cosh(k*(depth-draft))/Math.cosh(k*depth),
      average:footprint*(Math.sinh(k*depth)-Math.sinh(k*(depth-draft)))/(k*draft*Math.cosh(k*depth))};
  });
  const displacementMass=rho*side**2*draft;
  const lateralInertia=meta.corkAdded.map(a=>a+displacementMass);
  function horizontal(psi,eta,x,z) {
    const footprint=new Float64Array(m);
    const gx=new Float64Array(m),gz=new Float64Array(m);
    let vx=0,vz=0,uxx=0,uxz=0,uzz=0,slopeX=0,slopeZ=0;
    for(let j=0;j<m;j++){
      const w=modes[j],ax=w.kx*x,az=w.kz*z,xx=Math.cos(ax),zz=Math.cos(az);
      footprint[j]=xx*zz*w.bottom;
      const sx=Math.sin(ax),sz=Math.sin(az), dx=-w.kx*sx*zz, dz=-w.kz*xx*sz;
      gx[j]=dx*w.average;gz[j]=dz*w.average;
      vx+=gx[j]*psi[j];vz+=gz[j]*psi[j];
      uxx-=w.kx*w.kx*xx*zz*w.average*psi[j];uzz-=w.kz*w.kz*xx*zz*w.average*psi[j];
      uxz+=w.kx*w.kz*sx*sz*w.average*psi[j];
      slopeX+=dx*w.bottom*eta[j];slopeZ+=dz*w.bottom*eta[j];
    }
    return {vx,vz,footprint,gx,gz,uxx,uzz,uxz,slopeX,slopeZ};
  }
  function pressure(p,psi,v) {
    const aug=new Float64Array(m+3);aug.set(psi);aug.set(v,m);
    return p.pressure.map(({values,axes})=>{
      let sum=0;
      for(let i=0;i<values.length;i++) {
        const proj=dot(axes.subarray(i*aug.length,(i+1)*aug.length),aug);
        sum+=values[i]*proj*proj;
      }
      return rho*sum;
    });
  }
  function evaluate(y,travel,speed,free,measure=false) {
    const psi=y.subarray(m,end), at=Math.min(poses.length-1,Math.max(0,travel*10*(poses.length-1)));
    const lo=Math.min(Math.floor(at),poses.length-2), fraction=at-lo;
    const weights=free?[[poses[0],1]]:[[poses[lo],1-fraction],[poses[lo+1],fraction]];
    const v=geometry.direction.map(k=>k*speed);
    if(free){
      const rhs=poses[0].coupling.map((c,i)=>y[end+5+i]-rho*dot(c,psi));
      for(let i=0;i<3;i++)v[i]=dot(inverse.slice(3*i,3*i+3),rhs);
    }
    const eta=y.subarray(0,m);
    const cork=horizontal(psi,eta,cx+y[end+8],cz+y[end+9]);
    const dy=base.surfaceRate(y,free?0:travel,free?0:speed,cork.footprint);
    const impulse=[0,0,0], corr=[0,0,0];
    for(const [p,w] of weights){
      if(w===0)continue;
      if(free || measure){
        const force=pressure(p,psi,v);
        for(let i=0;i<3;i++)corr[i]+=w*force[i];
      }
      for(let i=0;i<3;i++){
        if(free) for(let j=0;j<m;j++)dy[j]-=p.coupling[i][j]*v[i]/base.modeAreas[j];
        if(measure) impulse[i]+=w*rho*(dot(p.coupling[i],psi)+dot(p.added.subarray(3*i,3*i+3),v));
      }
    }
    dy.set(v,end+2);
    if(free)dy.set(corr,end+5);
    // Relative kinetic energy is 1/2 (dry + added mass) |v - u|².
    // Its derivatives give free translation, the reciprocal surface flux
    // and the change in lateral momentum as the footprint crosses the wave.
    const px=y[end+10],pz=y[end+11];
    const lift=rho*9.81*side**2*(dot(cork.footprint,eta)-y[end]);
    for(let j=0;j<m;j++)dy[j]+=(cork.gx[j]*px+cork.gz[j]*pz)/(rho*base.modeAreas[j]);
    dy[end+8]=cork.vx+px/lateralInertia[0];dy[end+9]=cork.vz+pz/lateralInertia[1];
    dy[end+10]=-cork.uxx*px-cork.uxz*pz-lift*cork.slopeX;
    dy[end+11]=-cork.uxz*px-cork.uzz*pz-lift*cork.slopeZ;
    return {dy,v,impulse,corr};
  }
  function initial(){
    return {time:0,data:new Float64Array(end+12),travel:0,speed:0,free:false,v:[0,0,0],
      impulse:[0,0,0],corr:[0,0,0],load:[0,0,0]};
  }
  function step(s,h,acceleration){
    if(!(h>0 && h<=.03) || !(acceleration===null || Number.isFinite(acceleration)))throw RangeError('Invalid release step');
    const free=acceleration===null, a=acceleration??0;
    let y=s.data;
    if(free && !s.free){
      if(Math.abs(s.travel)+Math.abs(s.speed)>1e-7)throw RangeError('Release requires the held rest pose');
      y=y.slice();y.set(s.impulse,end+5);
    }
    if(!free && s.free)throw Error('Cannot reattach a released paddle');
    const xm=s.travel+h*s.speed/2+h*h*a/8, vm=s.speed+h*a/2;
    const x=s.travel+h*s.speed+h*h*a/2,v=s.speed+h*a;
    if(x < -1e-9 || x>.100000001)throw RangeError('Drive outside calibrated poses');
    const shifted=(k,t)=>y.map((value,i)=>value+t*k[i]);
    const A=evaluate(y,s.travel,s.speed,free).dy, B=evaluate(shifted(A,h/2),xm,vm,free).dy;
    const C=evaluate(shifted(B,h/2),xm,vm,free).dy, D=evaluate(shifted(C,h),x,v,free).dy;
    const data=y.map((value,i)=>value+h*(A[i]+2*B[i]+2*C[i]+D[i])/6);
    const result=evaluate(data,x,v,free,true);
    const load=result.impulse.map((p,i)=>(s.impulse[i]-p)/h+(result.corr[i]+s.corr[i])/2);
    return {time:s.time+h,travel:x,speed:v,free,data,v:result.v,load,impulse:result.impulse,corr:result.corr};
  }
  return {geometry,initial,step};
}
