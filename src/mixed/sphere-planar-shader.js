// Evaluate the precompiled acyclic chain of planar responses. A curved or
// contacting interface owns a different response and is explicitly recorded.
export function planarSupplyShader(inc){
  return `
  fn recordContinuation(id:i32,p:vec3f,d:vec3f,gain:vec3f){
    let at=atomicAdd(&readQueue.count,1u);
    if(at<arrayLength(&fieldReads)){
      atomicAdd(&readQueue.x,1u);fieldReads[at]=FieldRead(vec4f(p,-3.-f32(id)),vec4f(d,f32(lastRead)),vec4f(gain*legWeight,0.));
      lastRead=at+1u;
    }
  }
  fn hostSpan(base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{
    let c=bank[base].xyz;let half=bank[base+1].xyz;var lo=0.;var hi=end;
    for(var i=0u;i<3u;i++){
      if(d[i]==0.){if(abs(p[i]-c[i])>half[i]){return vec2f(0);}}
      else{let a=(c[i]-half[i]-p[i])/d[i];let b=(c[i]+half[i]-p[i])/d[i];
        lo=max(lo,min(a,b));hi=min(hi,max(a,b));}
    }return vec2f(lo,hi);
  }
  fn exteriorSupply(launch:vec3f,incident:vec3f,landing:Landing,fromBall:bool,solidOwner:u32)->vec3f{
    var p=launch;var d=incident;var h=landing;
    var gain=vec3f(1);var result=vec3f(0);var order=0u;var firstLeg=fromBall;var reflectedSolid=solidOwner;
    let airBase=neighbors[0];let sigma=bank[airBase+2].xyz;
    loop{
      let span=hostSpan(airBase,p,d,h.t);let length=max(0.,span.y-span.x);
      if(length>0.){
        if(!firstLeg){${inc('planarAirChords')}}
        let start=select(p+span.x*d,p,firstLeg);
        let end=select(length,h.t,firstLeg);
        let at=atomicAdd(&readQueue.count,1u);
        if(at<arrayLength(&fieldReads)){
          atomicAdd(&readQueue.x,1u);
          fieldReads[at]=FieldRead(vec4f(start,select(-2.,-1.,firstLeg)),vec4f(d,f32(lastRead)),vec4f(gain*legWeight,end));
          lastRead=at+1u;
        }
      }
      gain*=exp(-length*sigma);
      if(h.id<0){break;}
      let s=shapes[h.id];let q=p+h.t*d;
      if(s.normal.w==0. || s.normal.w==2.){
        result+=gain*receiverValue(h.id,q,d,gain);break;
      }
      let solidTable=operands[operands[17]+u32(h.id)];
      var directory=operands[operands[9]+u32(h.id)];
      if(solidTable!=0u && dot(d,s.normal.xyz)<0. && reflectedSolid==0u){
        // Split the known external reflection from the unknown *interior*
        // boundary value. An ensuing solid encounter is a coupling input.
        let normal=normalize(s.normal.xyz);let eta=1./bank[i32(s.v.w)].w;let c=clamp(-dot(d,normal),0.,1.);
        let disc=1.-eta*eta*(1.-c*c);var R=1.;
        if(disc>0.){
          ${inc('solidFrontRoots')}let ct=sqrt(disc);let a=(eta*c-ct)/(eta*c+ct);let b=(c-eta*ct)/(c+eta*ct);
          R=select(.5*(a*a+b*b),0.,eta==1.);
          ${inc('solidInteriorInputs')}recordContinuation(h.id+i32(arrayLength(&shapes)),q,eta*d+(eta*c-ct)*normal,gain*(1.-R)*eta*eta);
        }
        gain*=R;if(all(gain==vec3f(0))){break;}
        ${inc('solidFrontReflections')}reflectedSolid=solidTable;directory=solidTable;order=0u;
      }else if(s.center.w>0. || s.normal.w==3.){
        if(solidTable!=0u && reflectedSolid!=0u){${inc('solidReflectorFeedback')}}
        if(s.center.w>0.){${inc('returnToSphere')}}else{${inc('unboundSolidReads')}}recordContinuation(h.id,q,d,gain);break;
      }else{
        if(directory==0u || order>=operands[10]){${inc('unboundPlanarReads')}recordContinuation(h.id,q,d,gain);break;}
        let material=bank[i32(s.v.w)];result+=gain*bank[i32(s.u.w)].xyz*f32(dot(d,s.normal.xyz)<0.);
        if(s.normal.w==1.){gain*=material.xyz;}
        else{
          var gate=0u;
          for(var j=0u;j<operands[3];j++){
            let addr=operands[operands[4]+j];
            if(i32(operands[addr])==h.id && dot(d,s.normal.xyz)*word(addr+1u)>1e-8){gate=addr;break;}
          }
          if(gate==0u){${inc('unboundPlanarReads')}recordContinuation(h.id,q,d,gain);break;}
          let e=beyondWindow(gate,q,d);let eta=1./material.w;let c=clamp(abs(dot(d,s.normal.xyz)),0.,1.);
          let ct=sqrt(max(0.,1.-eta*eta*(1.-c*c)));let a=(eta*c-ct)/(eta*c+ct);let b=(c-eta*ct)/(c+eta*ct);
          let R=select(.5*(a*a+b*b),0.,eta==1.);let T=(1.-R)/(1.+R);${inc('paneLaws')}
          if(e.id>=0){let through=gain*T*material.xyz;result+=through*receiverValue(e.id,q+e.t*d,d,through);}
          gain*=1.-T;
        }
        order++;${inc('planarReflectionReads')}
      }
      if(all(gain==vec3f(0))){break;}
      let r=reflect(d,normalize(s.normal.xyz));let lo=vec3f(word(11u),word(12u),word(13u));let hi=vec3f(word(14u),word(15u),word(16u));
      if(any((q<=lo+1e-6)&(r<vec3f(0))) || any((q>=hi-1e-6)&(r>vec3f(0)))){${inc('unboundPlanarReads')}recordContinuation(h.id,q,d,gain);break;}
      p=q;d=r;firstLeg=false;
      h=forwardOwnerAt(h.id,directory,p,d);
    }
    return result;
  }
  fn forwardSupply(launch:vec3f,d:vec3f)->vec3f{return exteriorSupply(launch,d,forwardOwner(launch,d),true,0u);}`;
}
