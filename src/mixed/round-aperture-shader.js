// Same plane/disk Boolean expression and oriented circular primitive as
// roundFraction. The compiler bounds the number of operands before upload.
export const roundApertureShader=`
struct RoundCircle {axis:vec3f,s:f32}
var<private> rc:array<RoundCircle,64>;
var<private> rcCount:i32;
var<private> rcRows:array<vec2i,64>;
var<private> rcRowCount:i32;
var<private> rcEnds:array<i32,64>;
var<private> rcGroups:i32;
var<private> rcSource:array<vec3f,4>;
var<private> rcPole:vec3f;
var<private> rcExtent:f32;
fn rcHeight(c:RoundCircle)->f32{return sqrt(max(0.,1.-c.s*c.s));}
fn rcSide(c:RoundCircle,d:vec3f)->f32{
  if(c.s==1.){return dot(c.axis,d);}
  let e=d-c.axis;return c.s*c.s/(1.+rcHeight(c))-.5*dot(e,e);
}
fn rcDisk(x:vec4f,p:vec3f)->RoundCircle{
  let v=x.xyz-p;let inv=inverseSqrt(dot(v,v));return RoundCircle(v*inv,x.w*inv);
}
fn rcOperand(c:RoundCircle,mandatory:bool)->i32{
  if(!mandatory){
    if(c.s!=1.){
      let r=c.s*sqrt(2./(1.+rcHeight(c)));let d=distance(c.axis,rcPole);
      if(d+rcExtent<r-2e-6){return -1;}if(d-rcExtent>r+2e-6){return -2;}
    }else{
      var lo=1.;var hi= -1.;for(var k=0;k<4;k++){let v=dot(c.axis,rcSource[k]);lo=min(lo,v);hi=max(hi,v);}
      if(lo>2e-6){return -1;}if(hi< -2e-6){return -2;}
    }
  }
  for(var i=0;i<rcCount;i++){
    if(c.s==rc[i].s && all(c.axis==rc[i].axis)){return i;}
    if(c.s==1. && rc[i].s==1. && all(c.axis== -rc[i].axis)){return 64+i;}
  }
  let i=rcCount;rc[i]=c;rcCount++;return i;
}
fn rcClause(a:i32,b:i32)->bool{
  if(a== -1 || b== -1){return true;}if(a== -2 && b== -2){return false;}
  rcRows[rcRowCount]=vec2i(max(a,b),select(min(a,b),max(a,b),min(a,b)<0));rcRowCount++;return true;
}
fn rcRect(id:i32,p:vec3f,mandatory:bool)->bool{
  let s=shapes[id];
  for(var i=0;i<4;i++){
    let a=s.vertices[i].xyz;let e=s.vertices[(i+1)%4].xyz-a;
    let v=normalize(cross(a-p,e));let m=v*sign(dot(v,s.center.xyz-p));
    if(!rcClause(rcOperand(RoundCircle(m,1.),mandatory),-2)){return false;}
  }return true;
}
fn rcBit(bits:vec2u,j:i32)->bool{
  let i=u32(j)%64u;return (((bits[i/32u]>>(i%32u))&1u)!=0u)!=(j>=64);
}
fn rcLit(bits:vec2u)->bool{
  var first=0;
  for(var g=0;g<rcGroups;g++){
    var hit=true;
    for(var k=first;k<rcEnds[g];k++){let row=rcRows[k];
      if(!rcBit(bits,row.x) && !rcBit(bits,row.y)){hit=false;break;}
    }
    if(hit!=(g==0)){return false;}first=rcEnds[g];
  }
  return true;
}
fn rcCross(a:vec2f,b:vec2f)->f32{return a.x*b.y-a.y*b.x;}
fn rcBefore(a:vec2f,b:vec2f)->bool{
  let ha=a.y>0. || (a.y==0. && a.x>=0.);let hb=b.y>0. || (b.y==0. && b.x>=0.);
  if(ha!=hb){return ha;}return rcCross(a,b)>0.;
}
// Four original source arcs and one cut. Convexity makes the two
// crossings the endpoints of a single great-circle chord.
fn rcCut(n:vec3f,m:vec3f)->f32{
  var h:array<f32,4>;var origin=rcPole;var hasLight=false;
  for(var i=0;i<4;i++){h[i]=dot(m,rcSource[i]);if(h[i]<0.){hasLight=true;origin=rcSource[i];}}
  if(!hasLight){return 0.;}
  var flux=0.;var enter=origin;var leave=origin;
  for(var i=0;i<4;i++){
    let j=(i+1)%4;let lit=h[i]<0.;let next=h[j]<0.;
    var a=rcSource[i];var b=rcSource[j];
    if(lit!=next){
      let hit=normalize(a+(b-a)*(h[i]/(h[i]-h[j])));
      if(lit){b=hit;leave=hit;}else{a=hit;enter=hit;}
    }
    if(lit || next){flux+=windowCosineArc(a,b,origin,n);}
  }
  flux+=windowCosineArc(leave,enter,origin,n);
  let orient=sign(dot(cross(rcSource[1]-rcSource[0],rcSource[3]-rcSource[0]),rcPole));
  return max(0.,orient*flux/(2.*pi));
}
fn rcFlux(n:vec3f)->f32{
  var flux=0.;var origin=rcPole;var firstArc=true;
  for(var i=0;i<rcCount;i++){
    let c=rc[i];let H=rcHeight(c);let center=H*c.axis;
    var pole=rcPole;
    if(length(cross(c.axis,pole))<1e-6){pole=select(vec3f(1,0,0),vec3f(0,1,0),abs(c.axis.x)>.7);}
    let b=normalize(cross(c.axis,pole));let a=cross(b,c.axis);
    var events:array<vec2f,128>;events[0]=vec2f(1,0);var count=1;
    for(var j=0;j<rcCount;j++){
      if(j==i){continue;}let t=rc[j];let xy=vec2f(dot(t.axis,a),dot(t.axis,b));
      if(dot(xy,xy)<1e-18){continue;}let top=normalize(xy);let d=c.s*(a*top.x+b*top.y);
      let hi=rcSide(t,center+d);let lo=rcSide(t,center-d);if(hi<=0. || lo>=0.){continue;}
      let co=(-lo-hi)/(hi-lo);let si=2.*sqrt(-hi*lo)/(hi-lo);
      for(var k=0;k<2;k++){
        let sn=select(-si,si,k!=0);let root=normalize(vec2f(top.x*co-top.y*sn,top.y*co+top.x*sn));
        var h=count;for(;h>0 && rcBefore(root,events[h-1]);h--){events[h]=events[h-1];}events[h]=root;count++;
      }
    }
    for(var k=0;k<count;k++){
      let l=events[k];let r=events[(k+1)%count];let sn=rcCross(l,r);let co=dot(l,r);
      var mid=vec2f(-l.y,l.x);if(count==1){mid=-l;}else{
        if(all(l==r)){continue;}
        if(dot(l+r,l+r)>1e-12){mid=normalize(l+r)*select(1.,-1.,sn<0.);}
      }
      let d=center+c.s*(mid.x*a+mid.y*b);var bits=vec2u(0);
      for(var j=0;j<rcCount;j++){if(rcSide(rc[j],d)>=0.){bits[u32(j)/32u]|=1u<<(u32(j)%32u);}}
      let word=u32(i)/32u;let mask=1u<<(u32(i)%32u);bits[word]|=mask;let inside=rcLit(bits);
      bits[word]&=~mask;let outside=rcLit(bits);if(inside==outside){continue;}
      let start=c.s*(l.x*a+l.y*b);if(firstArc){origin=center+start;firstArc=false;}
      let A=(center-origin)+start;
      let delta=c.s*((r.x-l.x)*a+(r.y-l.y)*b);
      var seg=2.*pi;
      if(count>1){
        if(sn>=0. && co>0. && sn<.05){seg=sn*sn*sn*(1./6.+sn*sn*(3./40.+sn*sn*5./112.));}
        else{seg=atan2(sn,co)-sn;if(sn<0.){seg+=2.*pi;}}
      }
      flux+=select(-1.,1.,inside)*dot(n,cross(A,delta)+c.axis*(c.s*c.s*seg));
    }
  }
  return max(0.,flux/(2.*pi));
}
fn roundWindow(at:i32,p:vec3f,n:vec3f,uv:vec2f)->f32{
  let h=vec4i(expr[at]);var op=0;
  for(var i=0;i<h.x;i++){let box=expr[at+1+2*i];if(all(uv>=box.xy) && all(uv<=box.zw)){op=at+i32(expr[at+2+2*i].x);break;}}
  if(op==0){return -1.;}
  let lamp=shapes[h.y];rcPole=normalize(lamp.center.xyz-p);rcExtent=0.;
  for(var k=0;k<4;k++){rcSource[k]=normalize(lamp.vertices[k].xyz-p);rcExtent=max(rcExtent,distance(rcPole,rcSource[k]));}
  rcCount=0;rcRowCount=0;rcGroups=1;
  if(!rcRect(h.y,p,true) || !rcRect(h.z,p,false)){return 0.;}rcEnds[0]=rcRowCount;
  let groups=i32(expr[op].x);op++;
  for(var g=0;g<groups;g++){
    let head=vec4i(expr[op]);op++;let first=rcCount;let row=rcRowCount;var ok=true;
    if(head.x==0){ok=rcRect(head.y,p,false);}
    else if(head.x==1){ok=rcClause(rcOperand(rcDisk(shapes[head.y].center,p),false),-2);}
    else{
      var normals:array<vec3f,12>;
      for(var k=0;k<head.z;k++){
        let core=expr[op+2*k];let axis=expr[op+2*k+1];let q=p-core.xyz;let d=q-axis.xyz*dot(q,axis.xyz);
        let inv=inverseSqrt(dot(d,d));let x=core.w*inv;
        let m=inv*(x*d+axis.w*sqrt(1.-x*x)*cross(axis.xyz,d));normals[k]=m;
        if(!rcClause(rcOperand(RoundCircle(-m,1.),false),-2)){ok=false;break;}
      }
      op+=2*head.z;
      if(ok){for(var k=0;k<head.w;k++){
        let c=rcDisk(expr[op+2*k],p);let ids=vec2i(expr[op+2*k+1].xy);let H=rcHeight(c);
        let t=(normals[ids.x]+c.axis*c.s)/H;let u=(normals[ids.y]+c.axis*c.s)/H;
        let mid=normalize(t+u);let chord=c.axis*(c.s*dot(t,mid))-mid*H;
        let a=rcOperand(RoundCircle(normalize(chord),1.),false);let b=rcOperand(c,false);
        if(!rcClause(a,b)){ok=false;break;}
      }}
      op+=2*head.w;
    }
    if(!ok){rcCount=first;rcRowCount=row;continue;}
    if(rcRowCount==row){return 0.;}rcEnds[rcGroups]=rcRowCount;rcGroups++;
  }
  if(rcGroups==2 && rcEnds[0]==4 && rcRowCount==5){
    let row=rcRows[4];let c=rc[row.x%64];
    if(row.x==row.y && c.s==1.){return rcCut(n,c.axis*select(1.,-1.,row.x>=64));}
  }
  return rcFlux(n);
}
`;
