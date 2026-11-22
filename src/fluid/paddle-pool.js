import { factorSystem } from '../water/section-linear.js';
import { paddleField } from './paddle-field.js';

// Reduced Lagrangian T(q,v)-V(q) for small surface waves and finite rigid pose.
// Integrate the analytic empty-pool kinetic form exactly. Only the blade and
// its finite collar need volume quadrature, once at each calibration pose.
export function createPaddlePool(config, spacing=0.085) {
  const {density,gravity,outline,collar,span,bodyMass,inertia,poseBounds,origin,length,width,depth,waveNumbers}=config;
  if (![density,gravity,collar,span,bodyMass,inertia,length,width,depth,spacing].every(v=>Number.isFinite(v)&&v>0) ||
      origin.length!==3 || !origin.every(Number.isFinite) || poseBounds.length!==3 ||
      !poseBounds.every(([lo,hi])=>Number.isFinite(lo)&&Number.isFinite(hi)&&lo<=0&&hi>=0&&hi>lo) ||
      outline.length<3 || !outline.every(p=>p.length===2&&p.every(Number.isFinite)) ||
      !waveNumbers.length || !waveNumbers.every(([a,b])=>Number.isInteger(a)&&Number.isInteger(b)&&a>=0&&b>=0&&a+b>0) ||
      new Set(waveNumbers.map(pair=>pair.join(','))).size!==waveNumbers.length) {
    throw RangeError('Invalid paddle, pool, pose range or surface modes.');
  }
  let twiceArea=0;
  for(const [i,[x,y]] of outline.entries()){
    const [u,v]=outline[(i+1)%outline.length];
    if(x===u&&y===v)throw RangeError('Zero-length paddle edge.');
    twiceArea+=x*v-y*u;
    const arcBound=Math.hypot(x,y)*Math.max(...poseBounds[2].map(Math.abs));
    if(origin[0]+x+poseBounds[0][0]-arcBound-collar<=0 || origin[0]+x+poseBounds[0][1]+arcBound+collar>=length ||
       origin[1]+y+poseBounds[1][0]-arcBound-collar<=-depth || origin[1]+y+poseBounds[1][1]+arcBound+collar>=0) {
      throw RangeError('The submerged paddle collar must clear the tank boundaries throughout calibration.');
    }
  }
  if(twiceArea<=0 || origin[2]-span/2-collar<=0 || origin[2]+span/2+collar>=width){
    throw RangeError('Expected a counterclockwise outline with clearance at both ends.');
  }
  const field=paddleField(config), {modes,count:n}=field, m=modes.length;
  const dry=[bodyMass,bodyMass,inertia], zeros=new Float64Array(n);
  const stiffness=modes.map(w=>density*gravity*w.area);
  const cork=config.cork;
  const sinc=x=>x===0?1:Math.sin(x)/x;
  const footprint=cork && modes.map(w=>Math.cos(w.x*cork.x)*Math.cos(w.z*cork.z)*
    sinc(w.x*cork.side/2)*sinc(w.z*cork.side/2));
  const corkStiffness=cork ? density*gravity*cork.side**2 : 0;
  const corkMass=cork ? density*cork.side**2*cork.draft : 0;
  const localElevation=q=>footprint.reduce((s,f,i)=>s+f*q[i],0);
  const bounds=[0,1].map(i=>[Math.min(...outline.map(v=>v[i]))-collar,Math.max(...outline.map(v=>v[i]))+collar]);
  bounds.push([-span/2-collar,span/2+collar]);
  const steps=bounds.map(([lo,hi])=>Math.ceil((hi-lo)/spacing));
  const delta=bounds.map(([lo,hi],i)=>(hi-lo)/steps[i]), weight=density*delta.reduce((a,b)=>a*b);
  const samples=[];
  for(let i=0;i<steps[0];i++)for(let j=0;j<steps[1];j++)for(let k=0;k<steps[2];k++){
    const xyz=[i,j,k].map((a,d)=>bounds[d][0]+(a+0.5)*delta[d]), mask=field.mask(...xyz);
    if(mask.solid || mask.f!==1)samples.push({xyz,mask});
  }
  let builds=0;
  function assemble(b){
    builds++;
    const p=field.pose(b), mass=new Float64Array(n*n);
    modes.forEach((w,i)=>mass[i*n+i]=density*w.area/(w.k*Math.tanh(w.k*config.depth)));
    dry.forEach((v,i)=>mass[(m+i)*n+m+i]=v);
    const col=new Float64Array(3*n), empty=new Float64Array(3*n);
    for(const {xyz,mask} of samples){
      field.columns(p,...field.world(p,...xyz),mask,col,empty);
      if(mask.solid)col.fill(0);
      for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
        const a=3*i,b=3*j;
        mass[i*n+j]+=weight*(col[a]*col[b]+col[a+1]*col[b+1]+col[a+2]*col[b+2]
          -empty[a]*empty[b]-empty[a+1]*empty[b+1]-empty[a+2]*empty[b+2]);
      }
    }
    for(let i=0;i<n;i++)for(let j=0;j<i;j++)mass[j*n+i]=mass[i*n+j];
    return mass;
  }
  const table=Array.from({length:8},(_,i)=>assemble(poseBounds.map((range,d)=>range[(i>>d)&1])));
  function metric(q){
    const u=poseBounds.map(([lo,hi],d)=>(q[m+d]-lo)/(hi-lo));
    if(u.some(v=>!Number.isFinite(v)||v < -1e-8||v > 1+1e-8))throw RangeError('Paddle left its calibrated pose range');
    const mass=new Float64Array(n*n), derivatives=Array.from({length:3},()=>new Float64Array(n*n));
    table.forEach((corner,i)=>{
      const weights=u.map((v,d)=>(i>>d)&1?v:1-v);
      const w=weights[0]*weights[1]*weights[2];
      const dw=weights.map((_,d)=>(((i>>d)&1)?1:-1)*weights[(d+1)%3]*weights[(d+2)%3]/(poseBounds[d][1]-poseBounds[d][0]));
      for(let k=0;k<mass.length;k++){
        const v=corner[k];mass[k]+=w*v;
        for(let d=0;d<3;d++)derivatives[d][k]+=dw[d]*v;
      }
    });
    return {mass,derivatives};
  }
  function derivative(state,drive){
    const {q,v}=state,{mass,derivatives}=metric(q);
    const rhs=new Float64Array(n);
    for(let i=0;i<m;i++)rhs[i]=-stiffness[i]*q[i];
    // A freely heaving buoy with a hydrostatic waterplane. The equal and
    // opposite distributed load is applied to the very same surface modes.
    const corkLoad=cork ? corkStiffness*(localElevation(q)-state.heave) : 0;
    if(cork) for(let i=0;i<m;i++)rhs[i]-=corkLoad*footprint[i];
    for(let d=0;d<3;d++)for(let i=0;i<n;i++){
      let row=0;
      for(let j=0;j<n;j++)row+=derivatives[d][i*n+j]*v[j];
      rhs[i]-=v[m+d]*row;
      rhs[m+d]+=0.5*v[i]*row;
    }
    const solved=drive===null?n:m;
    const rows=Array.from({length:solved},(_,i)=>mass.subarray(i*n,i*n+solved));
    if(drive!==null)for(let i=0;i<m;i++)for(let d=0;d<3;d++)rhs[i]-=mass[i*n+m+d]*drive[d];
    const acceleration=new Float64Array(n);
    acceleration.set(factorSystem(rows)(rhs));
    if(drive!==null)acceleration.set(drive,m);
    // Applied actuator force is M a - rhs, so fluid reaction is dry a minus actuator.
    const force=dry.map((dryMass,d)=>{
      if(drive===null)return dryMass*acceleration[m+d];
      let actuator=-rhs[m+d];
      for(let j=0;j<n;j++)actuator+=mass[(m+d)*n+j]*acceleration[j];
      return dryMass*drive[d]-actuator;
    });
    return {q:v,v:acceleration,impulse:force,heave:state.heaveRate,heaveRate:cork ? corkLoad/corkMass : 0};
  }
  const initial=()=>({time:0,q:zeros.slice(),v:zeros.slice(),impulse:new Float64Array(3),heave:0,heaveRate:0});
  function shifted(s,k,h){
    return {time:s.time+h,q:s.q.map((v,i)=>v+h*k.q[i]),v:s.v.map((v,i)=>v+h*k.v[i]),
      impulse:s.impulse.map((v,i)=>v+h*k.impulse[i]),heave:s.heave+h*k.heave,heaveRate:s.heaveRate+h*k.heaveRate};
  }
  function step(s,h,drive=null){
    if(!Number.isFinite(h)||h<0 || (drive!==null && (drive.length!==3||!drive.every(Number.isFinite))))throw RangeError('Invalid step');
    const a=derivative(s,drive), b=derivative(shifted(s,a,h/2),drive);
    const c=derivative(shifted(s,b,h/2),drive), d=derivative(shifted(s,c,h),drive);
    const out={time:s.time+h};
    for(const key of ['q','v','impulse'])out[key]=s[key].map((v,i)=>v+h/6*(a[key][i]+2*b[key][i]+2*c[key][i]+d[key][i]));
    for(const key of ['heave','heaveRate'])out[key]=s[key]+h/6*(a[key]+2*b[key]+2*c[key]+d[key]);
    return out;
  }
  function energy(s){
    const {mass}=metric(s.q);
    let total=0;
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)total+=0.5*s.v[i]*mass[i*n+j]*s.v[j];
    for(let i=0;i<m;i++)total+=0.5*stiffness[i]*s.q[i]**2;
    const fluid=total-dry.reduce((sum,w,d)=>sum+0.5*w*s.v[m+d]**2,0);
    if(cork)total+=0.5*(corkMass*s.heaveRate**2+corkStiffness*(s.heave-localElevation(s.q))**2);
    return {total,fluid};
  }
  function velocityReader(s){
    const p=field.pose(s.q.subarray(m));
    return point=>field.velocity(p,s.v,point);
  }
  return {initial,step,energy,velocityReader,modes,field,stats:()=>({localAssemblies:builds,localQuadratureSites:samples.length})};
}
