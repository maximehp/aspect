import {materialIntervals} from './sphere-pair.js';
export const spherePairShader=`
struct PairLaw { ct:f32,R:f32,loss:vec3f }
fn pairLaw(at:i32,c:f32)->PairLaw{
  let mat=expr[at];
  if(expr[at+2].x==0.){
    let eta=1./mat.y;let ct=sqrt(1.-eta*eta*(1.-c*c));
    let rs=(eta*c-ct)/(eta*c+ct);let rp=(c-eta*ct)/(c+eta*ct);
    return PairLaw(ct,.5*(rs*rs+rp*rp),exp((-2.*mat.x*ct)*expr[at+1].xyz));
  }
  let x=c*${materialIntervals}.;let k=min(i32(x),${materialIntervals-1});let t=x-f32(k);
  let a=at+3+3*k;let b=a+3;let l=expr[a];let h=expr[b];
  let s=t*t*(3.-2.*t);let u=t*(1.-t)*(1.-t);let v=t*t*(t-1.);
  let cr=mix(l.xy,h.xy,s)+u*l.zw+v*h.zw;
  let loss=mix(expr[a+1].xyz,expr[b+1].xyz,s)+u*expr[a+2].xyz+v*expr[b+2].xyz;
  return PairLaw(cr.x,clamp(cr.y,0.,1.),loss);
}
struct PairRay { p:vec3f, d:vec3f, w:vec3f, owner:i32, inside:i32, successor:i32, normal:vec3f, c:f32, law:PairLaw }
fn pairWeight(w:vec3f)->f32{return max(w.x,max(w.y,w.z));}
fn pairRoot(s:Shape,p:vec3f,d:vec3f,known:bool)->vec2f{
  let v=p-s.center.xyz;let moment=cross(v,d);let disc=s.center.w*s.center.w-dot(moment,moment);
  let toward= -dot(v,d);
  if(!known && (disc<=0. || toward<=0.)){return vec2f(1e25,0.);}
  let h=sqrt(max(0.,disc));return vec2f(toward-h,h/s.center.w);
}
fn pairException(head:i32,p:vec3f,d:vec3f,limit:f32)->bool{
  let lo=expr[head+1];if(lo.w==0.){return false;}
  let hi=expr[head+2].xyz;
  var near=0.;var far=limit;
  for(var k=0;k<3;k++){
    if(abs(d[k])<1e-20){if(p[k]<lo[k] || p[k]>hi[k]){return false;}}
    else{let a=(lo[k]-p[k])/d[k];let b=(hi[k]-p[k])/d[k];
      near=max(near,min(a,b));far=min(far,max(a,b));}
  }return near<=far;
}
// The only exterior successor of a departing sphere is its named partner.
// Its visible region has positive forward depth and |(p-C) x d|^2 < r^2.
// The other side of that curved boundary reads the finite emitter function.
fn pairValue(head:i32,origin:vec3f,dir:vec3f)->vec4f{
  let ids=vec3i(expr[head].xyz);let tables=vec2i(expr[head+3].xy);
  let sky=shapes[ids.z];let source=bank[i32(sky.u.w)].xyz;
  var ray:PairRay;ray.p=origin;ray.d=dir;ray.w=vec3f(1);ray.owner= -1;
  var pending:array<PairRay,20>;var count=0;var result=vec3f(0);
  loop{
    var a=ray;var b=ray;b.w=vec3f(0);
    if(ray.inside!=0){
      let ball=shapes[ids[ray.owner]];let eta=expr[tables[ray.owner]].y;
      let ct=ray.law.ct;let normal=normalize(ray.normal+2.*ct*ray.d);
      let q=ball.center.xyz+ball.center.w*normal;
      let w=ray.w*ray.law.loss;
      a.p=q;a.successor=0;a.normal=normal;a.d=ray.d-2.*ct*normal;a.w=w*ray.law.R;
      b.p=q;b.d=normalize(eta*ray.d+(ray.c-eta*ct)*normal);
      b.inside=0;b.w=(w*(1.-ray.law.R))*(eta*eta);
    }else{
      var near=vec2f(1e25,0);var owner=0;
      if(ray.successor>=0 && ray.owner!=0){near=pairRoot(shapes[ids.x],ray.p,ray.d,ray.successor==1);}
      if(ray.successor>=0 && ray.owner!=1){let q=pairRoot(shapes[ids.y],ray.p,ray.d,ray.successor==1);if(q.x<near.x){near=q;owner=1;}}
      if(pairException(head,ray.p,ray.d,near.x)){return vec4f(0,0,0,-1);}
      if(near.x==1e25){
        let den=dot(sky.normal.xyz,ray.d);
        if(den<0.){
          let t=dot(sky.normal.xyz,sky.center.xyz-ray.p)/den;let q=ray.p+t*ray.d;
          var inside=t>0.;
          for(var k=0;k<4;k++){inside=inside && dot(q-sky.vertices[k].xyz,bank[i32(sky.indices.z)+k].xyz)>=0.;}
          if(inside){result+=ray.w*source;}
        }
        a.w=vec3f(0);
      }else{
        let ball=shapes[ids[owner]];let eta=1./expr[tables[owner]].y;let c=clamp(near.y,0.,1.);
        let off=ray.p-ball.center.xyz;
        let normal=normalize(cross(ray.d,cross(off,ray.d))/ball.center.w-c*ray.d);
        let q=ball.center.xyz+ball.center.w*normal;let law=pairLaw(tables[owner],c);
        a.p=q;a.successor=0;a.owner=owner;a.d=reflect(ray.d,normal);a.w=ray.w*law.R;
        b.p=q;b.owner=owner;b.inside=1;b.successor=0;
        if(expr[tables[owner]+2].x==1.){
          let at=i32(expr[head+8][owner]);let band=expr[at+3+min(255,i32(c*256.))];
          if(ray.owner<0 && all(origin==view.eye.xyz) && expr[at+2].x!=0.){b.successor=i32(band.x);}
          else{
            let axis=expr[at+1].xyz;let angle=length(cross(axis,ray.d));
            if(angle<band.y && dot(axis,ray.d)>band.w){b.successor=1;}
            if(angle>band.z){b.successor= -1;}
          }
        }b.normal=normal;b.c=c;b.law=law;
        b.d=eta*ray.d+(eta*c-law.ct)*normal;b.w=ray.w*(eta*eta*(1.-law.R));
      }
    }
    let aw=pairWeight(a.w);let bw=pairWeight(b.w);
    if(min(aw,bw)>=1e-5){
      if(count>=20){return vec4f(0,0,0,-1);}
      var fluxA=aw;var fluxB=bw;
      if(a.inside!=0){let n=expr[tables[a.owner]].y;fluxA*=n*n;}
      if(b.inside!=0){let n=expr[tables[b.owner]].y;fluxB*=n*n;}
      if(fluxA<fluxB){pending[count]=b;ray=a;}else{pending[count]=a;ray=b;}count++;
    }else if(aw>=1e-5){ray=a;}else if(bw>=1e-5){ray=b;}
    else{if(count==0){break;}count--;ray=pending[count];}
  }
  return vec4f(result,1);
}

fn pairPixelTouches(at:i32,lo:vec2f,hi:vec2f)->bool{
  for(var k=0;k<2;k++){
    let disk=expr[at+4+2*k];
    if(all(lo<=disk.xy+disk.zw) && all(hi>=disk.xy-disk.zw)){return true;}
  }return false;
}
fn pupilSlice(at:i32,u:f32,lo:f32,hi:f32)->vec2f{
  let disk=expr[at];let span=expr[at+1];let du=u-disk.x;let x=du/disk.z;
  let delta=1.-x*x;if(delta<=0.){return vec2f(hi,lo);}
  let mid=disk.y+span.x*du;let height=span.y*sqrt(delta);
  return vec2f(max(lo,mid-height),min(hi,mid+height));
}
// Integrate only the contrast to the known direct emitter, over the union
// of the two analytically clipped pupil slices. Thus a constant field keeps
// exactly unit area even for overlapping pupils and subpixel silhouettes.
fn pairFootprint(at:i32,site:vec2u,lane:u32,regular:u32)->vec4f{
  let sky=bank[i32(shapes[i32(expr[at].z)].u.w)].xyz;
  let side=select(2u,4u,regular==16u);let cell=2./(vec2f(view.size.xy)*f32(side));
  let lo=filmCoordinate(vec2f(site)+vec2f(vec2u(lane%side,lane/side))/f32(side));let hi=lo+cell;
  if(!pairPixelTouches(at,lo,hi)){return vec4f(sky,1);}
  let first=expr[at+4];let second=expr[at+6];
  let extent=max(cell.x/min(first.z,second.z),cell.y/min(first.w,second.w));
  let steps=u32(clamp(ceil(32.*extent),1.,24.));let inv=1./f32(steps);
  var left=hi.x;var right=lo.x;
  for(var k=0;k<2;k++){
    let disk=expr[at+4+2*k];
    if(all(lo<=disk.xy+disk.zw) && all(hi>=disk.xy-disk.zw)){
      left=min(left,max(lo.x,disk.x-disk.z));right=max(right,min(hi.x,disk.x+disk.z));
    }
  }
  var result=sky;
  for(var j=0u;j<steps;j++){
    // Put the midpoint in angle for cells ending on an ellipse extremum.
    // Adjacent endpoints supply the actual width of each integration strip.
    let tj=f32(j)*inv;
    var a0=tj;var a1=f32(j+1u)*inv;
    let tipLeft=left>lo.x;let tipRight=right<hi.x;
    if(tipLeft && tipRight){a0=.5-.5*cos(3.14159265*a0);a1=.5-.5*cos(3.14159265*a1);}
    else if(tipLeft){a0*=a0;a1*=a1;}
    else if(tipRight){a0*=2.-a0;a1*=2.-a1;}
    let u=mix(left,right,.5*(a0+a1));
    var a=pupilSlice(at+4,u,lo.y,hi.y);var b=pupilSlice(at+6,u,lo.y,hi.y);
    if(b.x<a.x){let old=a;a=b;b=old;}
    b.x=max(b.x,a.y);
    for(var k=0;k<2;k++){
      let y=select(a,b,k!=0);if(y.y<=y.x){continue;}
      let weight=(right-left)/cell.x*((y.y-y.x)/cell.y)*(a1-a0)*inv;
      for(var h=0u;h<steps;h++){
        let v=mix(y.x,y.y,(f32(h)+.5)*inv);
        let d=normalize(view.forward.xyz+(.5*f32(view.size.x)*u)*view.right.xyz-(.5*f32(view.size.y)*v)*view.up.xyz);
        let value=pairValue(at,view.eye.xyz,d);if(value.w<0.){return value;}
        result+=(value.xyz-sky)*weight;
      }
    }
  }return vec4f(result,1);
}
`;
