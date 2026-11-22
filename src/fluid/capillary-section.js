// Spatial observations of the stored continuous Fourier function. The upper
// bound between samples uses the 1-D linear interpolation remainder twice.
export function densityPlane(model,state,axis,coordinate,size){
  if(!Number.isInteger(size)||size<2||![0,1,2].includes(axis))throw RangeError('Invalid observation plane');
  const other=[0,1,2].filter(d=>d!==axis),[a,b]=other;
  const K=model.degree,span=2*K+1,coeff=new Float64Array(2*span**2);
  for(let p=0;p<model.waves.length;p++){
    const {n,q}=model.waves[p],phase=q[axis]*coordinate,c=Math.cos(phase),s=Math.sin(phase);
    const i=4*p,j=2*((n[a]+K)*span+n[b]+K),u=state.field[i],v=state.field[i+1];
    coeff[j]+=c*u-s*v;coeff[j+1]+=s*u+c*v;
  }
  const cosine=new Float64Array(size*span),sine=cosine.slice();
  for(let i=0;i<size;i++)for(let j=0;j<span;j++){
    const phase=(i/size-.5)*2*Math.PI*(j-K);
    cosine[i*span+j]=Math.cos(phase);sine[i*span+j]=Math.sin(phase);
  }
  const result=new Float64Array(size**2),row=new Float64Array(2*span);
  let remainder=0,maximum=-Infinity;
  for(let u=0;u<span;u++)for(let v=0;v<span;v++){
    const j=2*(u*span+v);
    remainder+=Math.hypot(coeff[j],coeff[j+1])*((u-K)**2+(v-K)**2);
  }
  for(let i=0;i<size;i++){
    row.fill(0);
    for(let u=0;u<span;u++){
      const c=cosine[i*span+u],s=sine[i*span+u];
      for(let v=0;v<span;v++){
        const k=2*(u*span+v);
        row[2*v]+=c*coeff[k]-s*coeff[k+1];row[2*v+1]+=s*coeff[k]+c*coeff[k+1];
      }
    }
    for(let j=0;j<size;j++){
      let value=0;
      for(let v=0;v<span;v++)value+=row[2*v]*cosine[j*span+v]-row[2*v+1]*sine[j*span+v];
      result[i*size+j]=value;maximum=Math.max(maximum,value);
    }
  }
  return {values:result,maximum,upperBound:maximum+remainder*(2*Math.PI/size)**2/8};
}

export function phaseComponents(model,state,size,thresholds){
  const n=size,plane=n*n,volume=new Float64Array(n*plane);
  for(let i=0;i<n;i++)
    volume.set(densityPlane(model,state,0,(i/n-.5)*model.lengths[0],n).values,i*plane);
  return thresholds.map(level=>{
    const wet=Uint8Array.from(volume,v=>v>level),queue=new Int32Array(wet.length);let count=0;
    for(let seed=0;seed<wet.length;seed++)if(wet[seed]){
      let head=0,tail=1;queue[0]=seed;wet[seed]=0;count++;
      while(head<tail){
        const p=queue[head++],x=Math.floor(p/plane),y=Math.floor(p/n)%n,z=p%n;
        for(const q of [p+(x===0?n-1:-1)*plane,p+(x===n-1?1-n:1)*plane,
          p+(y===0?n-1:-1)*n,p+(y===n-1?1-n:1)*n,p+(z===0?n-1:-1),p+(z===n-1?1-n:1)]){
          if(wet[q]){wet[q]=0;queue[tail++]=q;}
        }
      }
    }
    return count;
  });
}
