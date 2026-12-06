// Intersect the shadow volume of a convex support hull with the source polygon.
fn filletMask(lamp:Light,eye:vec3f,s:Shape,mirror:i32,fold:i32,side:f32,base:Poly)->Poly {
  var poly=base;var l=lamp;var p=eye;
  let table=i32(s.pad1.x);var addr=i32(bank[table].x);
  if(fold!=0){
    let row=vec2i(bank[table+1+mirror].xy);addr=select(row.x,row.y,side>0);
    if(addr<0){poly.n=0;return poly;}
    if(fold<0){
      let m=shapes[mirror];let n=m.normal.xyz;
      p=m.center.xyz+reflect(eye-m.center.xyz,n);
      l.c=m.center.xyz+reflect(lamp.c-m.center.xyz,n);l.u=reflect(lamp.u,n);l.v=reflect(lamp.v,n);
    }
  }
  let header=vec4i(bank[addr]);var flags=0u;
  for(var i=0;i<header.y;i++){
    let f=bank[header.x+i];
    if(dot(f.xyz,p)<=f.w+1e-7){continue;}
    flags|=1u<<u32(i);
    cut(&poly,vec3f(-dot(f.xyz,l.u),-dot(f.xyz,l.v),f.w-dot(f.xyz,l.c)));
    if(poly.n<3){return poly;}
  }
  for(var i=0;i<header.w;i++){
    let a=bank[header.z+2*i];let b=bank[header.z+2*i+1];
    let left=i32((flags>>u32(a.w))&1u);let right=i32((flags>>u32(b.w))&1u);
    if(left!=right){
      cut(&poly,line(l,cross(a.xyz-p,b.xyz-p)*f32(right-left),p));
      if(poly.n<3){return poly;}
    }
  }
  return poly;
}
fn filletClass(l:Light,p:vec3f,s:Shape)->i32{
  let delta=l.c-p;let dist=length(delta);let radius=length(l.u)+length(l.v);
  if(radius>=.2*dist){return 0;}
  let halfSize=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w);
  let width=radius*(distance(s.center.xyz,p)+length(halfSize))/(dist-radius)+1e-5;
  var lo=0.;var hi=1.;
  for(var k=0;k<3;k++){
    let axis=s.vertices[k].xyz;let a=dot(axis,p-s.center.xyz);let d=dot(axis,delta);let h=halfSize[k]+width;
    if(abs(d)<1e-9){if(abs(a)>h){return -1;}}
    else{let u=(-h-a)/d;let v=(h-a)/d;lo=max(lo,min(u,v));hi=min(hi,max(u,v));}
  }
  return select(0,-1,hi<lo);
}
fn roundedIndirect(s:Shape,p:vec3f,n:vec3f,start:i32)->vec3f{
  let axes=mat3x3f(s.vertices[0].xyz,s.vertices[1].xyz,s.vertices[2].xyz);
  let core=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w)+s.center.w;
  let uv=clamp(vec3f(1)+transpose(axes)*(p-s.center.xyz)/max(core,vec3f(1e-15)),vec3f(0),vec3f(2));
  let weights=transpose(axes)*n;var response=vec3f(0);
  for(var k=0;k<3;k++){
    let u=uv[(k+1)%3];let v=uv[(k+2)%3];let i=min(1,i32(u));let j=min(1,i32(v));
    let b=start+(2*k+i32(weights[k]<0))*9+3*j+i;
    response+=weights[k]*weights[k]*mix(mix(bank[b].xyz,bank[b+1].xyz,u-f32(i)),
      mix(bank[b+3].xyz,bank[b+4].xyz,u-f32(i)),v-f32(j));
  }
  return response;
}
