// Projection of a resident mixed-material field. View and material-space data
// occupy independent buffers. All RGB coefficients have already been settled.
struct Shape {
  center:vec4f,normal:vec4f,vertices:array<vec4f,4>,u:vec4f,v:vec4f,
  indices:vec4f,pad0:vec4f,pad1:vec4f,
}
struct View {
  eye:vec4f,forward:vec4f,right:vec4f,up:vec4f,lamp:vec4f,intensity:vec4f,
  size:vec4u,eyeLow:vec4f,forwardLow:vec4f,rightLow:vec4f,upLow:vec4f,
}
@group(0) @binding(0) var<storage,read> shapes:array<Shape>;
@group(0) @binding(1) var<uniform> view:View;
@group(0) @binding(2) var<storage,read> bank:array<vec4f>;
const inf=1e25;
const eps=2e-6;
const pi=3.141592653589793;
struct Hit {id:i32,t:f32,n:vec3f,side:i32}
fn sphereSpan(p:vec3f,d:vec3f,s:Shape)->vec2f{
  let off=p-s.center.xyz;let perp=cross(off,d);
  let disc=s.center.w*s.center.w-dot(perp,perp);
  if(disc<=0){return vec2f(inf,-inf);}
  return vec2f(-sqrt(disc),sqrt(disc))-dot(off,d);
}
#if ROUNDED_BODY
FILLET_FUNCTION
fn bodyNormal(s:Shape,p:vec3f)->vec3f{
  let axes=mat3x3f(s.vertices[0].xyz,s.vertices[1].xyz,s.vertices[2].xyz);
  let o=transpose(axes)*(p-s.center.xyz);
  let core=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w)+s.center.w;
  return normalize(axes*(sign(o)*max(abs(o)-core,vec3f(0))));
}
#endif
fn first(p:vec3f,d:vec3f,owner:i32)->Hit{
  var hit=Hit(-1,inf,vec3f(0),0);
  if(owner>=0){
    let links=vec2i(shapes[owner].pad0.xy);
    for(var j=0;j<links.y;j++){
      let link=bank[links.x+2*j];let dir=bank[links.x+2*j+1].xyz;
      if(dot(dir,d)>0 && distance(p,link.xyz)<4e-7){
        let id=i32(link.w);let s=shapes[id];var n=s.normal.xyz;
        if(s.center.w>0){n=normalize(link.xyz-s.center.xyz);}
        return Hit(id,0.,n,i32(dot(n,d)>0));
      }
    }
  }
  for(var i=0;i<N_SHAPES;i++){
    let s=shapes[i];var t=inf;var n=s.normal.xyz;
#if ROUNDED_BODY
    if(s.center.w<0){
      if(owner==i){continue;}
      let axes=mat3x3f(s.vertices[0].xyz,s.vertices[1].xyz,s.vertices[2].xyz);
      let h=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w);
      t=fillet(transpose(axes)*(p-s.center.xyz),transpose(axes)*d,h,-s.center.w,hit.t);
      if(t<=eps||t>=hit.t){continue;}n=bodyNormal(s,p+d*t);
    }else
#endif
    if(s.center.w>0){
      if(owner==i){t=-2*dot(p-s.center.xyz,d);}
      else{let h=sphereSpan(p,d,s);t=select(h.y,h.x,h.x>eps);}
      n=normalize(p+d*t-s.center.xyz);
    }else{
      if(i==owner){continue;}
      let den=dot(n,d);if(abs(den)<1e-9){continue;}
      t=dot(n,s.center.xyz-p)/den;
      if(t<=eps||t>=hit.t){continue;}
      let q=p+d*t;var inside=true;
      for(var j=0;j<4;j++){inside=inside && dot(q-s.vertices[j].xyz,bank[i32(s.indices.z)+j].xyz)>=-2e-7;}
      if(!inside){continue;}
    }
    if(t>eps && t<hit.t){hit=Hit(i,t,n,i32(dot(n,d)>0));}
  }
  if(hit.id>=0){
    let links=vec2i(shapes[hit.id].pad0.xy);
    for(var j=0;j<links.y;j++){
      let link=bank[links.x+2*j];let dir=bank[links.x+2*j+1].xyz;let id=i32(link.w);
      if(dot(dir,d)<0 && distance(p+d*hit.t,link.xyz)<4e-7){
        let s=shapes[id];var n=s.normal.xyz;if(s.center.w>0){n=normalize(link.xyz-s.center.xyz);}
        return Hit(id,hit.t,n,i32(dot(n,d)>0));
      }
    }
  }
  return hit;
}
fn regionSpan(base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{
  let rc=bank[base];let halfSize=bank[base+1];let sigma=bank[base+2];var a=0.;var b=end;
  if(rc.w>=0){
    let t=sphereSpan(p,d,shapes[i32(rc.w)]);return vec2f(max(t.x,a),min(t.y,b));
  }
  if(sigma.w>0){
    for(var j=0;j<i32(sigma.w);j++){
      let s=shapes[i32(bank[i32(halfSize.w)+j].x)];
      let h=dot(s.center.xyz-p,s.normal.xyz);let slope=dot(d,s.normal.xyz);
      if(abs(slope)<1e-8){if(h<=0){return vec2f(1,0);}continue;}
      if(slope>0){b=min(b,h/slope);}else{a=max(a,h/slope);}
    }
    return vec2f(a,b);
  }
  for(var j=0;j<3;j++){
    let delta=rc[j]-p[j];
    if(abs(d[j])<1e-9){if(abs(delta)>=halfSize[j]){return vec2f(1,0);}continue;}
    let along=delta/d[j];let h=abs(halfSize[j]/d[j]);a=max(a,along-h);b=min(b,along+h);
  }
  return vec2f(a,b);
}
MEDIUM_LENGTH_FUNCTIONstruct Segment {T:vec3f,S:vec3f}
fn segment(p:vec3f,d:vec3f,end:f32,sources:bool)->Segment{
  var result=Segment(vec3f(1),vec3f(0));
  for(var j=0;j<N_MEDIA;j++){
    let base=i32(bank[REG_BASE+j].x);let sp=regionSpan(base,p,d,end);
    if(sp.y<=sp.x){continue;}
    let k=bank[base+2].xyz;ACTIVE_MEDIUMlet trans=exp(-k*MEDIUM_DISTANCE);
    if(sources){AIR_INTERVAL_START
      let alb=bank[base+3];var scatter=vec3f(0);
      let tree=vec2i(bank[base+4].xy);
      for(var t=0;t<tree.x;){
        let low=bank[tree.y+2*t];let high=bank[tree.y+2*t+1];var near=sp.x;var far=sp.y;
        for(var axis=0;axis<3;axis++){
          if(abs(d[axis])<1e-8){if(p[axis]<low[axis]-1e-6||p[axis]>high[axis]+1e-6){far=near;break;}}
          else{let l=(low[axis]-p[axis])/d[axis];let h=(high[axis]-p[axis])/d[axis];near=max(near,min(l,h));far=min(far,max(l,h));}
        }
        if(far<=near){t=i32(low.w);continue;}t++;
        let offset=i32(high.w);if(offset<0){continue;}let off=p-bank[offset].xyz;
        var lo=sp.x;var hi=sp.y;var z:array<f32,4>;var g:array<f32,4>;
        for(var i=0;i<4;i++){
          let v=bank[offset+i+1].xyz;z[i]=dot(v,off)+f32(i==0);g[i]=dot(v,d);
          let mag=max(abs(v.x),max(abs(v.y),abs(v.z)));
          if(abs(g[i])<1e-7*mag){
            let leading=select(select(v.z,v.y,abs(v.y)>1e-6*mag),v.x,abs(v.x)>1e-6*mag);
            let tol=2e-7*mag;
            if(z[i] < -tol || (abs(z[i])<=tol && leading<0)){hi=lo;break;}
            continue;
          }
          if(g[i]>0){lo=max(lo,-z[i]/g[i]);}else{hi=min(hi,-z[i]/g[i]);}
        }
        if(hi<=lo){continue;}
        let len=hi-lo;let x=k*len;let e=exp(-x);
        let absorbed=select(1-e,x*(1-x*(.5-x/6)),x<vec3f(.01));
        let moment=select(absorbed/max(x,vec3f(1e-20))-e,x*(.5+x*(-1./3.+x/8)),x<vec3f(.01));
        let weight=exp(-k*(lo-sp.x))*alb.xyz;
        for(var i=0;i<4;i++){
          let w=max(vec3f(0),weight*(absorbed*(z[i]+g[i]*lo)+moment*len*g[i]));
          scatter+=bank[i32(bank[offset+1+i].w)].xyz*w;
          if(bank[offset].w>0.){scatter+=bank[offset+5+i].xyz*w;}
        }
        if(bank[offset].w>0.){
          let second=select(2*moment/max(x,vec3f(1e-20))-e,x*(1./3.+x*(-.25+x*.1)),x<vec3f(.05));
          var pair=0;
          for(var i=0;i<3;i++){for(var j=i+1;j<4;j++){
            let u=z[i]+g[i]*lo;let v=z[j]+g[j]*lo;let a=g[i]*len;let b=g[j]*len;
            scatter+=weight*bank[offset+9+pair].xyz*(absorbed*u*v+moment*(u*b+v*a)+second*a*b);pair++;
          }}
        }
      }
      var upstream=vec3f(1);
      for(var l=0;l<N_MEDIA;l++){
        SKIP_CURRENT_MEDIUMlet b=i32(bank[REG_BASE+l].x);let before=regionSpan(b,p,d,sp.x);
        upstream*=exp(-bank[b+2].xyz*UPSTREAM_DISTANCE);
      }
      result.S+=upstream*scatter;AIR_INTERVAL_END
    }
    result.T*=trans;
  }
  return result;
}
fn duv(a:vec2f,b:vec2f)->f32{return a.x*b.y-a.y*b.x;}
struct Poly {p:array<vec2f,N_VERTS>,n:i32}
fn square()->Poly{
  var p:Poly;p.n=4;p.p[0]=vec2f(-1,-1);p.p[1]=vec2f(1,-1);p.p[2]=vec2f(1,1);p.p[3]=vec2f(-1,1);return p;
}
fn cut(poly:ptr<function,Poly>,line:vec3f){
  if((*poly).n<3){return;}
  var inside=0;var val:array<f32,N_VERTS>;
  for(var i=0;i<(*poly).n;i++){val[i]=dot(line,vec3f((*poly).p[i],1));inside+=i32(val[i]>=0);}
  if(inside==(*poly).n){return;}if(inside==0){(*poly).n=0;return;}
  var out:Poly;
  for(var i=0;i<(*poly).n;i++){
    let j=(i+1)%(*poly).n;let a=(*poly).p[i];let b=(*poly).p[j];
    if(val[i]>=0){out.p[out.n]=a;out.n++;}
    if(val[i]*val[j]<0){out.p[out.n]=mix(a,b,val[i]/(val[i]-val[j]));out.n++;}
  }
  *poly=out;
}
struct Light {c:vec3f,u:vec3f,v:vec3f,n:vec3f}
fn line(l:Light,n:vec3f,o:vec3f)->vec3f{return vec3f(dot(n,l.u),dot(n,l.v),dot(n,l.c-o));}
ROUNDED_SHADOW_FUNCTIONfn foot(l:Light,p:vec3f,id:i32,mirror:i32,fold:i32,side:f32,base:Poly)->Poly{
  var poly=base;let s=shapes[id];var c=s.center.xyz;var n=s.normal.xyz;
  let m=shapes[max(0,mirror)];let mn=m.normal.xyz;
#if ROUNDED_BODY
  if(s.center.w<0){return filletMask(l,p,s,mirror,fold,side,base);}
#endif
  if(fold<0){c=m.center.xyz+reflect(c-m.center.xyz,mn);n=reflect(n,mn);}
  var verts:array<vec3f,26>;var nv=4;
  if(s.center.w>0){
    let delta=c-p;let r=s.center.w;let d2=dot(delta,delta);
    if(fold==0 || side*f32(fold)*dot(mn,p-m.center.xyz)>=0){
      let links=vec2i(s.pad0.xy);
      for(var j=0;j<links.y;j++){
        let link=bank[links.x+2*j];
        if(distance(p,link.xyz)<4e-7){
          cut(&poly,line(l,-bank[links.x+2*j+1].xyz,p));return poly;
        }
      }
      let clearance=sqrt(d2)-r;let tol=4e-8*max(1.,r);
      if(clearance < -tol){return poly;}
      if(clearance<=tol){cut(&poly,line(l,delta,p));return poly;}
    }
    if(d2<=r*r){poly.n=0;return poly;}
    n=normalize(delta);let seed=select(vec3f(1,0,0),vec3f(0,1,0),abs(n.y)<.8);
    let u=normalize(cross(seed,n));let v=cross(n,u);c=p+delta*(1-r*r/d2);
    let rad=r*sqrt(1-r*r/d2);nv=24;
    for(var j=0;j<nv;j++){let a=f32(j)*pi/12;verts[j]=c+rad*(u*cos(a)+v*sin(a));}
  }else{
    for(var j=0;j<4;j++){
      var q=s.vertices[j].xyz;
      if(fold<0){q=m.center.xyz+reflect(s.vertices[3-j].xyz-m.center.xyz,mn);}
      verts[j]=q;
    }
  }
  let h=dot(n,c-p);if(abs(h)<2e-7){poly.n=0;return poly;}
  var depth=line(l,n*sign(h),c);
  if(depth.z+abs(depth.x)+abs(depth.y)<2e-7){poly.n=0;return poly;}
  cut(&poly,depth);
  if(fold!=0 && poly.n>=3){
    var trimmed:array<vec3f,26>;var count=0;
    for(var j=0;j<nv;j++){
      let a=verts[j];let b=verts[(j+1)%nv];let da=side*f32(fold)*dot(mn,a-m.center.xyz);let db=side*f32(fold)*dot(mn,b-m.center.xyz);
      if(da>=0){trimmed[count]=a;count++;}
      if(da*db<0){trimmed[count]=mix(a,b,da/(da-db));count++;}
    }
    nv=count;verts=trimmed;if(nv<3){poly.n=0;return poly;}
  }
  for(var j=0;j<nv&&poly.n>=3;j++){
    let axis=cross(verts[j]-p,verts[(j+1)%nv]-p)*sign(h);cut(&poly,line(l,axis,p));
  }
  return poly;
}
struct Kernel {A:mat3x3f,n:vec3f,amp:f32}
fn edge(l:Light,p:vec3f,k:Kernel,a:vec2f,b:vec2f)->f32{
  let v=k.A*(l.c-p+l.u*a.x+l.v*a.y);let w=k.A*(l.c-p+l.u*b.x+l.v*b.y);
  if(k.amp<0){return .5*duv(v.xy/v.z,w.xy/w.z);}
  let delta=b-a;let axis=cross(v,k.A*(l.u*delta.x+l.v*delta.y));let len=length(axis);
  if(len<1e-13){return 0;}return dot(k.n,axis)*atan2(len,dot(v,w))/len;
}
fn area(l:Light,p:vec3f,k:Kernel,poly:ptr<function,Poly>)->f32{
  var sum=0.;for(var i=0;i<(*poly).n;i++){sum+=edge(l,p,k,(*poly).p[i],(*poly).p[(i+1)%(*poly).n]);}return sum;
}
fn intersection(subject:Poly,clip:ptr<function,Poly>)->Poly{
  var out=subject;
  for(var j=0;j<(*clip).n && out.n>=3;j++){
    let a=(*clip).p[j];let d=(*clip).p[(j+1)%(*clip).n]-a;
    cut(&out,vec3f(-d.y,d.x,duv(d,-a)));
  }
  return out;
}
fn covered(poly:ptr<function,Poly>,a:vec2f,b:vec2f,priority:bool)->vec2f{
  var lo=0.;var hi=1.;
  for(var j=0;j<(*poly).n;j++){
    let x=(*poly).p[j];let d=(*poly).p[(j+1)%(*poly).n]-x;
    let left=duv(d,a-x);let right=duv(d,b-x);let tol=1e-6*length(d);
    if(max(left,right)<-tol){return vec2f(1,0);}
    if(abs(left)<tol&&abs(right)<tol){if(dot(b-a,d)>0 && priority){return vec2f(1,0);}continue;}
    if(max(left,right)<0.){return vec2f(1,0);}
    if(left<0){lo=max(lo,left/(left-right));}else if(right<0){hi=min(hi,left/(left-right));}
  }
  return vec2f(lo,hi);
}
#if STREAM_MASKS
fn packedCover(points:ptr<function,array<vec2f,256>>,range:vec2i,a:vec2f,b:vec2f,priority:bool)->vec2f{
  var lo=0.;var hi=1.;
  for(var j=0;j<range.y;j++){
    let x=(*points)[range.x+j];let d=(*points)[range.x+(j+1)%range.y]-x;
    let left=duv(d,a-x);let right=duv(d,b-x);let tol=1e-6*length(d);
    if(max(left,right)<-tol){return vec2f(1,0);}
    if(abs(left)<tol&&abs(right)<tol){if(dot(b-a,d)>0 && priority){return vec2f(1,0);}continue;}
    if(max(left,right)<0.){return vec2f(1,0);}
    if(left<0){lo=max(lo,left/(left-right));}else if(right<0){hi=min(hi,left/(left-right));}
  }
  return vec2f(lo,hi);
}
#else
#endif
// -1 means the whole lamp is clear, +1 means completely blocked. These
// separating-plane tests avoid constructing any polygon for either case.
fn classify(l:Light,p:vec3f,id:i32)->i32{
  let s=shapes[id];
#if ROUNDED_BODY
  if(s.center.w<0){return filletClass(l,p,s);}
#endif
  if(s.center.w>0){
    let axis=s.center.xyz-p;let dist=length(axis);let rad=s.center.w;
    if(dist<=rad){return 0;}
    let d=l.c-p;let L=length(d);let size=length(l.u)+length(l.v);
    if(dist-rad>=L+size){return -1;}
    let forward=dot(axis,d)/L;let off=length(cross(axis,d))/L;
    if(forward+rad<=0||off>rad+(dist+rad)*size/max(1e-9,L-size)){return -1;}
    if(dist+rad<L-size && off+dist*size/max(1e-9,L-size)<rad){return 1;}
    return 0;
  }
  let h=dot(s.normal.xyz,s.center.xyz-p);if(abs(h)<2e-7){return -1;}
  let signH=sign(h);let depth=line(l,s.normal.xyz*signH,s.center.xyz);
  var spread=abs(depth.x)+abs(depth.y);if(depth.z+spread<=2e-7){return -1;}
  var full=depth.z-spread>2e-7;
  for(var i=0;i<4;i++){
    let v=cross(s.vertices[i].xyz-p,s.vertices[(i+1)%4].xyz-p)*signH;
    let edgeLine=line(l,v,p);spread=abs(edgeLine.x)+abs(edgeLine.y);
    if(edgeLine.z+spread< -2e-7*length(v)){return -1;}
    full=full && edgeLine.z-spread>2e-7*length(v);
  }
  return i32(full);
}
#if THIN_GLASS
fn paneTransmission(cosine:f32,ior:f32)->f32{
  if(ior==1){return 1.;}
  let c=min(1.,abs(cosine));let ct=sqrt(1-(1-c*c)/(ior*ior));
  let rs=(c-ior*ct)/(c+ior*ct);let rp=(ior*c-ct)/(ior*c+ct);
  let R=.5*(rs*rs+rp*rp);return (1-R)/(1+R);
}
#endif
COPLANAR_COVER_FUNCTIONfn aperture(l:Light,p:vec3f,n:vec3f,k:Kernel,owner:i32,lamp:i32,mirror:i32,side:f32PANE_PARAMETER)->f32{
  COPLANAR_COVER_TEST
  var base=square();cut(&base,line(l,n,p));
  let c=l.c-p;
  if(k.amp<0){
    let u=k.A*l.u;let v=k.A*l.v;let z=k.A*c;
    for(var j=0;j<2;j++){
      cut(&base,vec3f(.5*u.z-u[j],.5*v.z-v[j],.5*z.z-z[j]));
      cut(&base,vec3f(.5*u.z+u[j],.5*v.z+v[j],.5*z.z+z[j]));
    }
  }else{cut(&base,vec3f(dot(k.n,k.A*l.u),dot(k.n,k.A*l.v),dot(k.n,k.A*c)));}
  if(mirror>=0){base=foot(l,p,mirror,-1,0,0.,base);}
#if THIN_GLASS
  if(gate>=0){base=foot(l,p,gate,-1,0,0.,base);}
#endif
  if(base.n<3){return 0;}
#if STREAM_MASKS
  var masks:array<Poly,3>;var refs:array<vec2i,N_MASKS>;
  var ranges:array<vec2i,N_MASKS>;var bounds:array<vec4f,N_MASKS>;var points:array<vec2f,256>;var used=0;
  var total=0;var vertices=0;
  var low=base.p[0];var high=low;
  for(var j=1;j<base.n;j++){low=min(low,base.p[j]);high=max(high,base.p[j]);}
  let middle=.5*(low+high);let halfSize=.5*(high-low)+vec2f(1e-6);
  let local=Light(l.c+l.u*middle.x+l.v*middle.y,l.u*halfSize.x,l.v*halfSize.y,l.n);
#else
  var masks:array<Poly,N_MASKS>;var total=0;
#endif
  for(var leg=0;leg<=i32(mirror>=0);leg++){
    for(var i=0;i<N_SHAPES;i++){
#if THIN_GLASS
      if(i==gate || (gate>=0 && bank[i32(shapes[gate].pad0.z)+i].x>0)){continue;}
#endif
      if(i==mirror||(leg==0&&i==owner)||(i==lamp&&(mirror<0||leg==1))){continue;}
#if STREAM_MASKS
      if(leg==0 && owner>=0){
        let a=shapes[owner];let b=shapes[i];
        if(b.center.w==0 && all(abs(a.normal.xyz)==abs(b.normal.xyz)) &&
           all(cross(a.normal.xyz,b.normal.xyz)==vec3f(0)) &&
           dot(a.normal.xyz,b.center.xyz-a.center.xyz)==0){continue;}
      }
      if(mirror<0){
        let state=classify(local,p,i);if(state<0){continue;}if(state>0){return 0.;}
      }
#else
      if(mirror<0){
        let state=classify(l,p,i);if(state<0){continue;}if(state>0){return 0.;}
      }
#endif
      var mask=foot(l,p,i,mirror,select(0,1-2*leg,mirror>=0),side,base);
      if(mask.n<3){continue;}
      var full=base.n==mask.n;
      if(full){for(var j=0;j<base.n;j++){full=full&&all(base.p[j]==mask.p[j]);}}
      if(full){return 0.;}
      var twiceArea=0.;for(var j=1;j+1<mask.n;j++){twiceArea+=duv(mask.p[j]-mask.p[0],mask.p[j+1]-mask.p[0]);}
#if STREAM_MASKS
      if(twiceArea>1e-12){
        if(total<3){masks[total]=mask;}
        var lo=mask.p[0];var hi=lo;
        for(var j=1;j<mask.n;j++){lo=min(lo,mask.p[j]);hi=max(hi,mask.p[j]);}
        bounds[total]=vec4f(lo,hi);
        ranges[total]=vec2i(-1,mask.n);
        if(used+mask.n<=256){
          ranges[total].x=used;
          for(var j=0;j<mask.n;j++){points[used+j]=mask.p[j];}used+=mask.n;
        }
        refs[total]=vec2i(i,select(0,1-2*leg,mirror>=0));
        vertices+=mask.n;total++;
      }
#else
      if(twiceArea>1e-12){masks[total]=mask;total++;}
#endif
    }
  }
  var sum=area(l,p,k,&base);
  // For small unions sum closed polygon integrals. Shared shutter edges
  // cancel without assigning two nearly coincident open edges to owners.
#if STREAM_MASKS
#else
  var vertices=0;for(var j=0;j<total;j++){vertices+=masks[j].n;}
#endif
  if(total<=3 && vertices<=N_VERTS){
    for(var j=0;j<total;j++){
      sum-=area(l,p,k,&masks[j]);
      for(var i=0;i<j;i++){
        var both=intersection(masks[j],&masks[i]);sum+=area(l,p,k,&both);
        if(j==2 && i==1){var triple=intersection(both,&masks[0]);sum-=area(l,p,k,&triple);}
      }
    }
    if(k.amp<0){return clamp(abs(sum),0.,1.);}
    return abs(sum)*k.amp/(2*pi);
  }
  // With a few short masks the exact inclusion-exclusion sum is cheaper
  // than constructing a boundary arrangement. Empty intersections stop early.
  if(total<=6 && vertices<=N_VERTS){
    for(var subset=1u;subset<(1u<<u32(total));subset++){
      var piece=base;
      for(var i=0;i<total && piece.n>=3;i++){
        if((subset&(1u<<u32(i)))==0u){continue;}
#if STREAM_MASKS
        let r=ranges[i];var mask:Poly;mask.n=r.y;
        for(var h=0;h<r.y;h++){mask.p[h]=points[r.x+h];}
        piece=intersection(piece,&mask);
#else
        piece=intersection(piece,&masks[i]);
#endif
      }
      if(piece.n>=3){sum+=select(1.,-1.,(countOneBits(subset)&1u)!=0u)*area(l,p,k,&piece);}
    }
    if(k.amp<0){return clamp(abs(sum),0.,1.);}
    return abs(sum)*k.amp/(2*pi);
  }
  for(var j=0;j<total;j++){
#if STREAM_MASKS
    var poly:Poly;
    let range=ranges[j];
    if(range.x>=0){poly.n=range.y;for(var h=0;h<range.y;h++){poly.p[h]=points[range.x+h];}}
    else{let blocker=refs[j];poly=foot(l,p,blocker.x,mirror,blocker.y,side,base);}
    for(var e=0;e<poly.n;e++){
      let a=poly.p[e];let b=poly.p[(e+1)%poly.n];
#else
    for(var e=0;e<masks[j].n;e++){
      let a=masks[j].p[e];let b=masks[j].p[(e+1)%masks[j].n];
#endif
      var ivs:array<vec2f,N_MASKS>;var nv=0;
      for(var i=0;i<total;i++){
#if STREAM_MASKS
        if(i==j){continue;}var iv:vec2f;
        let box=bounds[i];if(any(max(a,b)<box.xy-1e-6)||any(min(a,b)>box.zw+1e-6)){continue;}
        if(ranges[i].x>=0){iv=packedCover(&points,ranges[i],a,b,j<i);}
        else{let blocker=refs[i];var other=foot(l,p,blocker.x,mirror,blocker.y,side,base);iv=covered(&other,a,b,j<i);}
        if(iv.y<=iv.x){continue;}
#else
        if(i==j){continue;}let iv=covered(&masks[i],a,b,j<i);if(iv.y<=iv.x){continue;}
#endif
        var idx=nv;for(;idx>0&&ivs[idx-1].x>iv.x;idx--){ivs[idx]=ivs[idx-1];}
        ivs[idx]=iv;nv++;
      }
      var start=0.;for(var i=0;i<nv;i++){if(ivs[i].x>start){sum-=edge(l,p,k,mix(a,b,start),mix(a,b,ivs[i].x));}start=max(start,ivs[i].y);}
      if(start<1){sum-=edge(l,p,k,mix(a,b,start),b);}
    }
  }
  if(k.amp<0){return clamp(abs(sum),0.,1.);}
  return abs(sum)*k.amp/(2*pi);
}
fn knots(addr:i32,n:i32,x:f32)->vec2f{
  var i=0;for(;i+2<n && bank[addr+i+1].x<x;i++){}
  let l=bank[addr+i].x;return vec2f(f32(i),clamp((x-l)/(bank[addr+i+1].x-l),0.,1.));
}
fn bilinear(s:Shape,p:vec3f)->vec2f{
  let a=s.vertices[0].xyz;let e=s.vertices[1].xyz-a;let f=s.vertices[3].xyz-a;
  let g=a-s.vertices[1].xyz+s.vertices[2].xyz-s.vertices[3].xyz;let q=p-a;let n=s.normal.xyz;
  let A=-dot(n,cross(e,g));let B=dot(n,cross(q,g)-cross(e,f));let C=dot(n,cross(q,f));
  let disc=sqrt(max(0.,B*B-4*A*C));var u=-2*C/(B-disc);
  if(B>0 && A!=0){u=(-B-disc)/(2*A);}let h=f+u*g;
  return vec2f(u,dot(q-u*e,h)/dot(h,h));
}
fn settled(id:i32,p:vec3f,side:i32,wo:vec3f)->vec3f{
  let s=shapes[id];let basis=bank[i32(s.indices.x)];ROUNDED_NORMAL_VAR n=s.normal.xyz*f32(1-2*side);
  let emission=bank[i32(s.u.w)].xyz*f32(side==0);if(basis.x<0){return emission;}
#if ROUNDED_BODY
  let nd=i32(basis.z);var indirect=vec3f(0);
  if(s.center.w<0){
    if(side!=0){return vec3f(0);}n=bodyNormal(s,p);indirect=roundedIndirect(s,p,n,i32(basis.x));
  }else{
#endif
  let uv=bilinear(s,p);let b=vec4i(bank[i32(s.indices.y)+side]);
  let x=knots(b.x,b.y,uv.x);let y=knots(b.z,b.w,uv.y);
  ROUNDED_PLANAR_DECLlet base=i32(basis[side])+(i32(x.x)+b.y*i32(y.x))*nd;
  ROUNDED_INDIRECT_DECL
  let vx=dot(wo,s.u.xyz);let vy=dot(wo,s.v.xyz);let vz=abs(dot(wo,n));let mag=abs(vx)+abs(vy)+vz;
  for(var j=0;j<select(1,3,nd>1);j++){
    var dir=0;var w=1.;
    if(nd>1){
      switch(j){
        case 0:{w=vz/mag;}
        case 1:{w=abs(vx)/mag;dir=select(2,1,vx>=0);}
        default:{w=abs(vy)/mag;dir=select(4,3,vy>=0);}
      }
    }
    let z=base+dir;
    indirect+=w*mix(mix(bank[z].xyz,bank[z+nd].xyz,x.y),mix(bank[z+b.y*nd].xyz,bank[z+(b.y+1)*nd].xyz,x.y),y.y);
  }
#if ROUNDED_BODY
  }
#endif
  var kernel=Kernel(mat3x3f(vec3f(1,0,0),vec3f(0,1,0),vec3f(0,0,1)),n,1.);
  if(nd>1){
    let cosine=clamp(dot(n,wo),0.,1.);let y0=63*sqrt(1-cosine);let i=min(62,i32(floor(y0)));let f=y0-f32(i);
    let addr=i32(basis.w)+2*i;let t=mix(bank[addr],bank[addr+2],f);
    var u=normalize(wo-n*cosine);
    if(cosine>.9999999){u=normalize(cross(select(vec3f(1,0,0),vec3f(0,1,0),abs(n.y)<.8),n));}
    let v=cross(n,u);
    kernel=Kernel(transpose(mat3x3f(t.x*u+t.z*n,v,t.y*u+t.w*n)),vec3f(0,0,1),mix(bank[addr+1].x,bank[addr+3].x,f));
  }
  var drive=vec3f(0);
  for(var j=0;j<N_PATHS;j++){
    let path=vec2i(bank[PATH_BASE+j].xy);let light=shapes[path.x];let mirror=path.y;
    var l=Light(light.center.xyz,(light.vertices[1].xyz-light.vertices[0].xyz)*.5,(light.vertices[3].xyz-light.vertices[0].xyz)*.5,light.normal.xyz);
    var le=bank[i32(light.u.w)].xyz;var signSide=0.;let m=shapes[max(0,mirror)];let mn=m.normal.xyz;
    if(mirror>=0){
      if(id==mirror){continue;}signSide=sign(dot(mn,p-m.center.xyz));
      l.c=m.center.xyz+reflect(l.c-m.center.xyz,mn);
      if(signSide*dot(mn,l.c-m.center.xyz)>=0){continue;}
      // Reflection reverses winding. Reverse the two coordinates to keep CCW.
      let u=reflect(l.u,mn);l.u=reflect(l.v,mn);l.v=u;l.n=reflect(l.n,mn);
      le*=bank[i32(m.v.w)].xyz;
    }
    let delta=l.c-p;if(dot(l.n,delta)>=0||dot(n,delta)+abs(dot(n,l.u))+abs(dot(n,l.v))<=0){continue;}
#if THIN_GLASS
    let gate=i32(bank[PATH_BASE+j].z)-1;
    if(gate>=0){
      let pane=shapes[gate];let glass=bank[i32(pane.v.w)];
      le*=glass.xyz*paneTransmission(dot(normalize(delta),pane.normal.xyz),glass.w);
    }
#endif
    let frac=aperture(l,p,n,kernel,id,path.x,mirror,signSidePANE_ARGUMENT);if(frac<=0){continue;}
    let len=length(delta);let d=delta/len;var T=vec3f(1);
    if(mirror<0){T=segment(p,d,len,false).T;}
    else{let t=dot(m.center.xyz-p,mn)/dot(d,mn);T=segment(p,d,t,false).T*segment(p+d*t,reflect(d,mn),len-t,false).T;}
    drive+=frac*le*T;
  }
  return emission+indirect+drive*bank[i32(s.v.w)].xyz;
}
struct Branch {p:vec3f,d:vec3f,w:vec3f,owner:i32}
fn radiance(eye:vec3f,dir:vec3f)->vec3f{
  var stack:array<Branch,BRANCH_CAP>;var pending=1;stack[0]=Branch(eye,dir,vec3f(1),-1);var out=vec3f(0);
  while(pending>0){
    pending--;var q=stack[pending];
    loop{
      let h=first(q.p,q.d,q.owner);let path=segment(q.p,q.d,h.t,true);out+=q.w*path.S;q.w*=path.T;
      if(h.id<0){break;}q.p+=q.d*h.t;q.owner=h.id;
      let s=shapes[h.id];let kind=i32(s.normal.w);let mat=bank[i32(s.v.w)];
      if(kind==1){q.w*=mat.xyz;q.d=reflect(q.d,h.n);}
#if THIN_GLASS
      else if(kind==4){
        let T=paneTransmission(dot(q.d,h.n),mat.w);
        let rw=q.w*(1.-T);let tw=q.w*T*mat.xyz;let reflected=reflect(q.d,h.n);
        let smallR=max(rw.x,max(rw.y,rw.z))<=max(tw.x,max(tw.y,tw.z));
        let sw=select(tw,rw,smallR);let lw=select(rw,tw,smallR);
        let sd=select(q.d,reflected,smallR);let ld=select(reflected,q.d,smallR);
        if(max(max(sw.x,sw.y),sw.z)>1e-5){
          stack[pending]=Branch(q.p,ld,lw,h.id);pending++;q.w=sw;q.d=sd;
        }else{q.w=lw;q.d=ld;}
      }
#endif
      else if(kind==3){
        let n=h.n*f32(1-2*h.side);let ratio=select(1/mat.w,mat.w,h.side!=0);let c=clamp(-dot(n,q.d),0.,1.);
        let sin2=ratio*ratio*(1-c*c);let reflected=reflect(q.d,n);
        if(sin2>=1){
          if(h.side!=0&&s.center.w>0&&all(bank[i32(bank[REG_BASE+i32(s.indices.w)].x)+3].xyz==vec3f(0))){break;}
          q.d=reflected;
        }
        else{
          let ct=sqrt(1-sin2);let rs=(ratio*c-ct)/(ratio*c+ct);let rp=(c-ratio*ct)/(c+ratio*ct);
          let R=.5*(rs*rs+rp*rp);let T=1-R;let rw=q.w*R;let tw=q.w*(ratio*ratio*T);
          let transmitted=ratio*q.d+(ratio*c-ct)*n;
          let sw=select(tw,rw,R<=T);let lw=select(rw,tw,R<=T);
          let sd=select(transmitted,reflected,R<=T);let ld=select(reflected,transmitted,R<=T);
          if(max(max(sw.x,sw.y),sw.z)>1e-5){
            if(max(max(lw.x,lw.y),lw.z)>1e-5){stack[pending]=Branch(q.p,ld,lw,h.id);pending++;}
            q.w=sw;q.d=sd;
          }else{q.w=lw;q.d=ld;}
        }
      }else{out+=q.w*settled(h.id,q.p,h.side,-q.d);break;}
      if(max(max(q.w.x,q.w.y),q.w.z)<1e-5){break;}
    }
  }
  return out;
}
// Resolve the primary image of a finite emitter even when it falls between
// all four corner rays. The aperture test works in continuous film coordinates.
fn emitterEdge(p:vec3f,dir:vec3f,multi:bool)->bool{
  let u=.5*view.right.xyz;let v=.5*view.up.xyz;
  for(var i=0;i<N_PATHS;i++){
    let path=vec2i(bank[PATH_BASE+i].xy);if(path.y>=0){continue;}
    let s=shapes[path.x];if(dot(s.normal.xyz,p-s.center.xyz)<=0){continue;}
    var full=true;var outside=false;
    for(var j=0;j<4;j++){
      let axis=-cross(s.vertices[j].xyz-p,s.vertices[(j+1)%4].xyz-p);
      let z=dot(axis,dir);let h=abs(dot(axis,u))+abs(dot(axis,v));
      if(z+h<0){outside=true;break;}full=full&&z-h>=0;
    }
    if(!outside && (!full||multi)){return true;}
  }
  return false;
}
fn primaryEmitter(p:vec3f,uv:vec2f)->vec3f{
  let forward=view.forward.xyz;let u=view.right.xyz/dot(view.right.xyz,view.right.xyz)-uv.x*forward;
  let v=view.up.xyz/dot(view.up.xyz,view.up.xyz)+uv.y*forward;
  let k=Kernel(transpose(mat3x3f(u,v,forward)),forward,-1.);
  var supply=vec3f(0);
  for(var i=0;i<N_PATHS;i++){
    let path=vec2i(bank[PATH_BASE+i].xy);if(path.y>=0){continue;}
    let lamp=shapes[path.x];if(dot(lamp.normal.xyz,p-lamp.center.xyz)<=0){continue;}
    let l=Light(lamp.center.xyz,(lamp.vertices[1].xyz-lamp.vertices[0].xyz)*.5,(lamp.vertices[3].xyz-lamp.vertices[0].xyz)*.5,lamp.normal.xyz);
#if THIN_GLASS
    if(bank[PATH_BASE+i].z>0){continue;}
#endif
    let area=aperture(l,p,forward,k,-1,path.x,-1,0.PANE_PRIMARY);
    if(area<=0){continue;}
    let d=normalize(forward+view.right.xyz*uv.x-view.up.xyz*uv.y);
    let t=dot(l.c-p,l.n)/dot(d,l.n);
    let T=segment(p,d,max(t,0.),false).T;
    supply+=area*bank[i32(lamp.u.w)].xyz*T;
  }
  return supply;
}
fn directImage(p:vec3f,d:vec3f)->vec3f{
  let hit=first(p,d,-1);
  if(hit.id<0||hit.side!=0){return vec3f(0);}
  let le=bank[i32(shapes[hit.id].u.w)].xyz;
  if(all(le==vec3f(0))){return le;}
  return le*segment(p,d,hit.t,false).T;
}
struct Vertex { @builtin(position) pos:vec4f, @location(0) @interpolate(flat) sampleIndex:u32 }
@vertex fn vs(@builtin(vertex_index) i:u32,@builtin(instance_index) sampleIndex:u32)->Vertex{
  let p=vec2f(f32((i<<1u)&2u),f32(i&2u));return Vertex(vec4f(p*2-1,0,1),sampleIndex);
}
// One outgoing ray per invocation lets high-order dielectric returns finish
// independently for each covered sample. Accumulate radiance in linear space.
@fragment fn fs(vertex:Vertex)->@location(0) vec4f{
  let pos=vertex.pos;
  let uv=pos.xy-vec2f(view.size.xy)*.5;var linear=vec3f(0);
  var primary=-2;var singleSurface=true;
  for(var i=0;i<4;i++){
    let v=vec2f(f32(i%2),f32(i/2))-.5;
    let d=normalize(view.forward.xyz+view.right.xyz*(uv.x+v.x)-view.up.xyz*(uv.y+v.y));
    let h=first(view.eye.xyz,d,-1);
    if(i==0){primary=h.id;}else if(h.id!=primary){singleSurface=false;}
  }
  let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
  let emitterPixel=emitterEdge(view.eye.xyz,center,!singleSurface);
  let count=select(4,1,singleSurface && (primary<0 || shapes[max(primary,0)].normal.w==0.));
  let i=i32(vertex.sampleIndex);
  if(i>=count){return vec4f(0);}
  let off=select(vec2f(f32(i%2),f32(i/2))*.5-.25,vec2f(0),count==1);
  let d=normalize(view.forward.xyz+view.right.xyz*(uv.x+off.x)-view.up.xyz*(uv.y+off.y));
  linear=radiance(view.eye.xyz,d);
  if(emitterPixel){linear-=directImage(view.eye.xyz,d);}
  linear/=f32(count);
  if(i==0 && emitterPixel){linear+=primaryEmitter(view.eye.xyz,uv);}
  return vec4f(linear,1./f32(count));
}
