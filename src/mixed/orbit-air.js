// Enclose the registered tetrahedral source on an entire physical azimuth
// interval. The temporary proof intervals are discarded. A receiving arc
// retains an affine function of sin(phase-center) and a sup-norm residual.
import {dot,minus} from './region-geometry.js';
const tau=2*Math.PI;
function mass(s,a,b){return b>a?Math.exp(-s*a)*(-Math.expm1(-s*(b-a))):0;}
export function orbitAir(bank,gas,center,rad,n,u,dx,dy,stats){
  const at=4*gas.base,alb=Array.from(bank.subarray(at+12,at+15)),nodes=bank[at+16],tree=bank[at+17];
  const cells=[],axis=[n[1]*u[2]-n[2]*u[1],n[2]*u[0]-n[0]*u[2],n[0]*u[1]-n[1]*u[0]];
  stats.airBoxTests=0;stats.airCellTests=0;stats.airMomentIntervals=0;stats.airProofIntervals=0;
  for(let i=0;i<nodes;){
    const a=4*(tree+2*i),row=bank[a+7],end=bank[a+3];
    const hi=Array.from(bank.subarray(a+4,a+7)),lo=bank.subarray(a,a+3);
    let lower=0,upper=0;
    for(let j=0;j<3;j++){const x=(lo[j]-center[j])*axis[j],y=(hi[j]-center[j])*axis[j];lower+=Math.min(x,y);upper+=Math.max(x,y);}
    stats.airBoxTests++;
    if(lower>1e-5 || upper < -1e-5){i=end;continue;}i++;
    if(row<0)continue;
    const k=4*row,o=bank.subarray(k,k+3),curved=bank[k+3]!==0;
    const values=[],planes=[],gradients=[],pairs=[],sumGradient=[0,0,0];
    for(let j=0;j<4;j++){
      const adr=k+4+4*j,v=Array.from(bank.subarray(adr,adr+3)),base=4*bank[adr+3];
      for(let k=0;k<3;k++)sumGradient[k]+=v[k];
      const x=dot(v,n),y=dot(v,u),norm=Math.hypot(x,y);
      planes.push([dot(v,minus(center,o))+Number(!j),rad*x,rad*y,dot(v,dx),dot(v,dy),norm,2e-11*(1+Math.hypot(...v)*(1+rad+Math.hypot(...minus(center,o))))]);
      gradients.push([x,y]);
      values.push(alb.map((al,c)=>al*(bank[base+c]+(curved?bank[k+4*(5+j)+c]:0))));
    }
    if(curved)for(let j=0;j<6;j++)pairs.push(alb.map((al,c)=>al*bank[k+4*(9+j)+c]));
    // The four independently packed barycentric gradients need not sum
    // exactly to zero. Normalizing positive coordinates to a simplex changes
    // the linear term by at most e and the quadratic by 2e+e squared.
    const e=sumGradient.reduce((a,v,k)=>a+Math.abs(v)*Math.max(Math.abs(hi[k]-o[k]),Math.abs(lo[k]-o[k])),1e-12);
    const limits=[],slope=[];
    for(let ch=0;ch<3;ch++){
      const v=values.map(x=>x[ch]),controls=[...v];
      const gr=gradients.reduce((a,g,i)=>[a[0]+v[i]*g[0],a[1]+v[i]*g[1]],[0,0]),G=v.map(()=>[...gr]);
      let j=0;
      for(let s=0;s<3;s++)for(let t=s+1;t<4;t++,j++){
        const z=pairs[j]?.[ch]??0;
        controls.push((v[s]+v[t]+z)/2);
        for(let k=0;k<2;k++){G[s][k]+=z*gradients[t][k];G[t][k]+=z*gradients[s][k];}
      }
      const packing=e*Math.max(...v.map(Math.abs))+(2+e)*e*3/8*Math.max(0,...pairs.map(x=>Math.abs(x[ch])));
      limits.push([Math.min(...controls)-packing,Math.max(...controls)+packing]);
      slope.push(Math.max(...G.map(v=>Math.hypot(...v)))+e*Math.max(...G.map(v=>Math.hypot(v[0]-gr[0],v[1]-gr[1]))));

    }
    const slabs=[];
    for(let k=0;k<3;k++)for(const sign of [-1,1]){
      const pos=sign<0?hi[k]:lo[k];
      slabs.push([sign*(center[k]-pos),sign*rad*n[k],sign*rad*u[k],sign*dx[k],sign*dy[k],Math.hypot(n[k],u[k])]);
    }
    cells.push({planes,slabs,values,pairs,limits,slope});
  }
  stats.airPlaneCells=cells.length;
  function enclose(l,h,near,far,candidates,retain){
    const mid=(l+h)*Math.PI,cs=Math.cos(mid),sn=Math.sin(mid),angle=2*Math.sin(Math.PI*(h-l)*.5);
    const lo=[0,0,0],hi=[0,0,0],z=[],g=[];
    for(const cell of candidates){
      stats.airCellTests++;
      let a=0,b=far,c=0,d=near;
      for(let j=0;j<4;j++){
        const p=cell.planes[j];z[j]=p[0]+p[1]*cs+p[2]*sn;g[j]=p[3]*cs+p[4]*sn;
        const dz=rad*p[5]*angle+p[6],dg=p[5]*angle+p[6];
        const f=z[j]+dz,v=g[j]+dg;
        if(v>0)a=Math.max(a,-f/v);else if(v<0)b=Math.min(b,-f/v);else if(f<0)b=-1;
        if(a>=b)break;
        const e=z[j]-dz,w=g[j]-dg;
        if(w>0)c=Math.max(c,-e/w);else if(w<0)d=Math.min(d,-e/w);else if(e<0)d=-1;
      }
      if(a>=b)continue;
      if(retain){retain.push(cell);continue;}
      // Leaf AABBs are nested in the packed tree. A common positive
      // subinterval strictly inside the leaf visits all its ancestors.
      for(const p of cell.slabs){
        if(d<=c)break;
        const norm=p[5],z=p[0]+p[1]*cs+p[2]*sn,g=p[3]*cs+p[4]*sn;
        // The ray stays exactly on this coordinate for the entire orbit.
        if(!norm){if(z<0)d=-1;continue;}
        const f=z-rad*norm*angle-1e-11,v=g-norm*angle-1e-11;
        if(v>0)c=Math.max(c,-f/v);else if(v<0)d=Math.min(d,-f/v);else if(f<0)d=-1;
      }
      const len=Math.max(0,d-c);
      for(let k=0;k<3;k++){
        const sigma=gas.sigma[k],possible=mass(sigma,a,b),sure=mass(sigma,c,d),other=Math.max(0,possible-sure);
        const [vmin,vmax]=cell.limits[k];
        lo[k]+=other*Math.min(0,vmin);hi[k]+=other*Math.max(0,vmax);
        if(!len || !sure)continue;
        // Integrate the central polynomial on the interval common to
        // every ray. Bound its change by the maximal Bernstein gradient.
        const x=sigma*len,A=-Math.expm1(-x),T=Math.exp(-x);
        const B=x<.001?x*(.5+x*(-1/3+x/8)):A/x-T;
        const D=x<.02?x*(1/3+x*(-.25+x*.1)):2*B/x-T;
        let val=0,jp=0;
        for(let i=0;i<4;i++){
          const v=z[i]+c*g[i],w=len*g[i];
          val+=cell.values[i][k]*(A*v+B*w);
          if(cell.pairs.length)for(let j=i+1;j<4;j++){
            const e=z[j]+c*g[j],f=len*g[j];
            val+=cell.pairs[jp++][k]*(A*v*e+B*(v*f+w*e)+D*w*f);
          }
        }
        val*=Math.exp(-sigma*c);
        const err=sure*(cell.slope[k]*(rad+d)*angle+2e-6*(1+Math.max(Math.abs(vmin),Math.abs(vmax))));
        lo[k]+=Math.max(sure*vmin-err*1e-5,val-err);hi[k]+=Math.min(sure*vmax+err*1e-5,val+err);
      }
      if(len)stats.airMomentIntervals++;
    }
    return {lo,hi};
  }
  function fit(l,h,distances,maxProof){
    const center=(l+h)*.5,full=distances(l,h),candidates=[];
    enclose(l,h,...full,cells,candidates);
    // Fit from enclosures of the already registered angular expression.
    // Proof refinement costs setup only; exactly one law is kept per arc.
    const pieces=Math.max(1,Math.ceil(maxProof*(h-l))),samples=[];
    let xx=0,mean=[0,0,0],gradient=[0,0,0];
    for(let i=0;i<pieces;i++){
      const a=l+(h-l)*i/pieces,b=l+(h-l)*(i+1)/pieces,x=Math.sin(tau*((a+b)*.5-center));
      const s=enclose(a,b,...distances(a,b),candidates);
      stats.airProofIntervals++;samples.push({a,b,...s});xx+=x*x;
      for(let k=0;k<3;k++){const y=(s.lo[k]+s.hi[k])*.5;mean[k]+=y/pieces;gradient[k]+=y*x;}
    }
    gradient=gradient.map(x=>xx>1e-16?x/xx:0);
    const error=[0,0,0],support=[Infinity,Infinity,Infinity];
    for(const s of samples){
      // The sine extrema include a quarter turn whenever the arc spans it.
      const a=s.a-center,b=s.b-center,y=Math.sin(tau*a),z=Math.sin(tau*b);
      const low=a<=-.25 && b>=-.25?-1:Math.min(y,z),high=a<=.25 && b>=.25?1:Math.max(y,z);
      for(let k=0;k<3;k++){
        const f=mean[k]+gradient[k]*low,g=mean[k]+gradient[k]*high;
        error[k]=Math.max(error[k],Math.max(f,g)-s.lo[k],s.hi[k]-Math.min(f,g));
        support[k]=Math.min(support[k],s.lo[k]);
      }
    }
    const proof=[];
    for(let i=0;i<samples.length;i+=32){
      const group=samples.slice(i,i+32);
      proof.push({l:group[0].a,h:group.at(-1).b,
        lo:[0,1,2].map(k=>Math.min(...group.map(s=>s.lo[k]))),
        hi:[0,1,2].map(k=>Math.max(...group.map(s=>s.hi[k])))});
    }
    return {center,mean,gradient,error,support,proof};
  }
  return {fit};
}
