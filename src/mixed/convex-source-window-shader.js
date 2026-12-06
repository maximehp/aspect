// One invocation owns the support scratch for one material read. The cache
// and the compact ID list fit the default 16 KiB workgroup limit. Excess
// active supports can be reread from the immutable expression.
export const convexWindowShader=`
var<workgroup> cwIds:array<u32,2048>;
var<workgroup> cwLines:array<vec3f,384>;
var<workgroup> cwGroups:array<vec2i,80>;
var<workgroup> cwBounds:array<vec4f,80>;
var<private> cwStart:i32;
var<private> cwHeader:i32;var<private> cwDirectory:i32;var<private> cwSquare:bool;
var<private> cwUV:vec2f;
var<private> cwP:vec3f;var<private> cwNormal:vec3f;
var<private> cwAxes:mat3x3f;
var<private> cwBall:i32;
var<private> cwFrame:mat3x3f;var<private> cwCircle:mat3x3f;
var<private> cwContact:i32;
fn convexSupport(id:i32)->vec3f{
  let b=cwStart+5*id;let r=expr[b];
  if(r.w==0.){
    let h=expr[b+3].xyz;let v=expr[b+4].xyz;
    if(dot(h.xy,cwUV)+h.z<0. || dot(v.xy,cwUV)+v.z<0.){return vec3f(0,0,1);}
    return r.xyz+cwUV.x*expr[b+1].xyz+cwUV.y*expr[b+2].xyz;
  }
  if(r.w<0.){
    if(r.w== -3.){return vec3f(0,0,select(-1.,1.,dot(expr[b+2],vec4f(cwP,1.))>1e-11));}
    var line=cwNormal*cwAxes;
    if(r.w== -2.){
      if(min(dot(expr[b+2],vec4f(cwP,1.)),dot(expr[b+3],vec4f(cwP,1.)))<0.){return vec3f(0,0,1);}
      let e=expr[b+1];let normal=e.w*cross(e.xyz,cwP-r.xyz);
      line=vec3f(dot(normal,cwAxes[0]),dot(normal,cwAxes[1]),dot(normal,(cwP-r.xyz)+cwAxes[2]));
    }
    return line/max(1e-20,max(max(abs(line.x),abs(line.y)),abs(line.z)));
  }
  let ball=i32(r.w);
  if(cwBall!=ball){
    let s=shapes[ball-1].center;let o=s.xyz-cwP;let len=length(o);let z=o/max(1e-20,len);
    let x=normalize(cross(select(vec3f(1,0,0),vec3f(0,1,0),abs(z.y)<.8),z));
    let sn=min(1.,s.w/max(1e-20,len));let cs=sqrt(max(0.,1.-sn*sn));
    cwFrame=mat3x3f(-cs*x,-cs*cross(z,x),sn*z);cwCircle=mat3x3f(sn*x,sn*cross(z,x),cs*z);
    cwBall=ball;cwContact=select(select(0,1,len<=s.w),2,len<s.w);
  }
  if(cwContact==2 || (cwContact==1 && expr[b+1].w!=0.)){return vec3f(0,0,1);}
  let line=(cwFrame*r.xyz)*cwAxes;return line/max(max(abs(line.x),abs(line.y)),max(abs(line.z),1e-20));
}
fn convexId(i:i32)->u32{return (cwIds[i/2]>>u32(16*(i%2)))&65535u;}
fn convexActive(i:i32)->vec3f{
  if(i<384){return cwLines[i];}
  return convexSupport(i32(convexId(i)));
}
// The registered rim has 24 equal chords. Fold the circle to its
// first octant and use the two physical vertex directions there. The
// signed cross product gives distance to a vertex without an atan.
fn convexRimSector(v:vec2f,slack:f32)->i32{
  let a=abs(v);let x=max(a.x,a.y);let y=min(a.x,a.y);
  let s15=.965925826*y-.258819045*x;let s30=.866025404*y-.5*x;
  if(min(min(y,.707106781*(x-y)),min(abs(s15),abs(s30)))<=slack*(x+y)){return -1;}
  var i=i32(s15>0.)+i32(s30>0.);
  if(a.y>a.x){i=5-i;}if(v.x<0.){i=11-i;}if(v.y<0.){i=23-i;}
  return i;
}
fn convexRange(it:vec2f,group:i32,edge:i32,id:u32,l:vec3f,o:vec2f,d:vec2f,own:bool)->vec2f{
  var range=it;let b=cwBounds[group];
  let lo=o+range.x*d;let hi=o+range.y*d;
  if(any(max(lo,hi)<b.xy) || any(min(lo,hi)>b.zw)){return vec2f(1,-1);}
  let entry=cwGroups[group];
  if(group>0 && group==edge && own){
    let cycle=vec2i(expr[cwDirectory+group].zw);
    if(cycle.x>0 && entry.y>2){
      let i=i32(id)-cycle.x+1;
      let prev=cycle.x-1+(i+cycle.y-1)%cycle.y;let next=cycle.x-1+(i+1)%cycle.y;
      let a=convexSupport(prev);let z=convexSupport(next);
      // Near a parallel or coincident edge, preserve the full tie rule.
      if(min(abs(dot(a.xy,d)),abs(dot(z.xy,d)))>2e-6){
        range=windowClip(range,a,o,d,true);return windowClip(range,z,o,d,true);
      }
    }
  }
  let descriptor=vec4i(expr[cwDirectory+group]);let ball=i32(expr[cwHeader+descriptor.x].z);
  if(!own && ball>0){
    if(cwBall!=ball){let frame=convexSupport(descriptor.z-1);}
    if(cwContact==0){
      // The section plane cuts the circular rim at two phases. Each
      // phase names the chord of the registered polygon that it crosses.
      let ray=cwAxes*vec3f(o,1.);let slope=cwAxes*vec3f(d,0.);
      let ab=cross(ray,slope)*cwCircle;let h=length(ab.xy);
      let roundoff=2e-5*length(ray)*length(slope);
      if(abs(ab.z)>h+roundoff){return vec2f(1,-1);}
      let disc=(h-abs(ab.z))*(h+abs(ab.z));
      if(disc>8.*roundoff*(h+roundoff)){
        let mid= -ab.z*ab.xy;let wing=sqrt(disc)*vec2f(-ab.y,ab.x);
        let r=mid+wing;let t=mid-wing;
        let slack=(pi/12.)*(8.*roundoff/sqrt(disc)+2e-4);
        let ids=vec2i(convexRimSector(r,slack),convexRimSector(t,slack));
        if(min(ids.x,ids.y)>=0){
          if(ids.x==ids.y){return vec2f(1,-1);}
          let lo=convexSupport(descriptor.z-1+ids.x);let hi=convexSupport(descriptor.z-1+ids.y);
          range=windowClip(range,lo,o,d,true);return windowClip(range,hi,o,d,true);
        }
      }
    }
  }
  var first=0;
  if(group==0 && cwSquare){
    if(id<4u){
      let positive=id==1u || id==2u;
      range=vec2f(max(range.x,select(-1.,0.,positive)),min(range.y,select(0.,1.,positive)));
      first=4;
    }else if(all(abs(d)>=vec2f(2e-7))){
      let a= -o/d;let z=(vec2f(1)-o)/d;
      let near=min(a,z);let far=max(a,z);
      range=vec2f(max(range.x,max(near.x,near.y)),min(range.y,min(far.x,far.y)));first=4;
    }
    if(range.x>=range.y){return range;}
  }
  for(var k=first;k<entry.y;k++){
    let i=entry.x+k;let j=convexId(i);if(j==id && own){continue;}
    let c=convexActive(i);let same=dot(c.xy,l.xy)>0.;
    let keep=select(select(!same || group<edge,same,edge==0),same && !((group==0 && edge!=0) || j<id),own);
    range=windowClip(range,c,o,d,keep);if(range.x>=range.y){break;}
  }return range;
}
fn convexIntegral(at:i32,id:i32,p:vec3f,n:vec3f,uv:vec2f,base:vec3f,u:vec3f,v:vec3f,pole:vec3f)->f32{
  let boxes=i32(expr[at].w);
  if(boxes>0){
    for(var j=0;j<i32(expr[at+boxes].x);j++){
      let lo=expr[at+boxes+1+2*j];let hi=expr[at+boxes+2+2*j];
      if(convexEnclosed(p,n,id,lo.xyz,hi.xyz,u32(lo.w),u32(hi.w))){return 0.;}
    }
  }
  let dir=vec4i(expr[at+1]);cwHeader=at;cwDirectory=at+dir.z;cwSquare=expr[cwDirectory].w==1.;cwStart=at+dir.x;cwUV=uv;cwP=p;cwNormal=n;cwBall=0;cwAxes=mat3x3f(u,v,base);
  var cursor=0;
  for(var g=0;g<dir.w;g++){
    var header=vec2i(expr[at+dir.z+g].xy);let begin=cursor;var excluded=false;
    var state=i32(expr[at+header.x].w);
    while(state>0){
      let law=expr[at+state];
      if(law.w<0.){header=vec2i(state,i32(law.y));excluded=header.y<0;break;}
      let sign=dot(law.xyz,vec3f(uv,1.));if(abs(sign)<=law.w){break;}
      state=i32(expr[at+state+1][select(1,0,sign>0.)]);
    }
    var box=vec4f(0,0,1,1);
    for(var k=0;k<header.y;k++){
      let id=i32(expr[at+header.x+1+k/4][k%4]);let c=convexSupport(id);let pos=max(c.xy,vec2f(0));let neg=min(c.xy,vec2f(0));
      if(c.z+pos.x+pos.y< -2e-7){excluded=true;break;}
      if(c.z+neg.x+neg.y>2e-7){continue;}
      if(c.x>0.){box.x=max(box.x,(-c.z-pos.y-2e-7)/c.x);}else if(c.x<0.){box.z=min(box.z,(-c.z-pos.y-2e-7)/c.x);}
      if(c.y>0.){box.y=max(box.y,(-c.z-pos.x-2e-7)/c.y);}else if(c.y<0.){box.w=min(box.w,(-c.z-pos.x-2e-7)/c.y);}
      if(any(box.xy>box.zw)){excluded=true;break;}
      let shift=u32(16*(cursor%2));cwIds[cursor/2]=(cwIds[cursor/2]&~(65535u<<shift))|(u32(id)<<shift);if(cursor<384){cwLines[cursor]=c;}cursor++;
    }
    box+=vec4f(-2e-6,-2e-6,2e-6,2e-6);
    if(g>0 && (any(box.xy>cwBounds[0].zw) || any(box.zw<cwBounds[0].xy))){excluded=true;}
    if(excluded){if(g==0){return 0.;}cursor=begin;}
    if(!excluded && cursor==begin && g>0){return 0.;}
    cwGroups[g]=vec2i(begin,cursor-begin);cwBounds[g]=box;
  }
  var total=0.;
  for(var g=0;g<dir.w;g++){
    let live=cwGroups[g];if(live.y==0){continue;}
    var apart:array<u32,3>;let membership=i32(expr[cwDirectory+g].x);
    let relations=i32(expr[at+membership].y);
    if(relations>0){
      var atRule=at+relations+1;
      for(var rule=0;rule<i32(expr[at+relations].x);rule++){
        let key=vec2i(expr[atRule].xy);atRule++;var separate=true;
        for(var j=0;j<key.y;j++){if(dot(expr[atRule+j].xyz,vec3f(uv,1.))<=2e-6){separate=false;break;}}
        if(separate){apart[key.x/32]|=1u<<u32(key.x%32);}atRule+=key.y;
      }
    }
    for(var k=0;k<live.y;k++){
      let idx=live.x+k;let id=convexId(idx);let l=convexActive(idx);
      let m=max(abs(l.x),abs(l.y));if(m<1e-12){continue;}
      let d=vec2f(l.y,-l.x)/m;let o=select(vec2f(0,-l.z/l.y),vec2f(-l.z/l.x,0),abs(l.x)>abs(l.y));
      let support=cwStart+5*i32(id);
      var law=select(0,i32(expr[support+4].w),expr[support].w==0.);
      if(law>0){
        let guard=expr[support+3];
        if(guard.w>0. && min(dot(guard.xyz,vec3f(uv,1.)),dot(expr[support+4].xyz,vec3f(uv,1.)))<=guard.w){law=0;}
      }
      var it=vec2f(-1,1);var masks=0;var maskCount=dir.w-1;
      if(law>0){
        let entry=vec4i(expr[at+law]);if(entry.w<0){continue;}let pivot=abs(l.x)>abs(l.y);
        let a=windowVertex(at+entry.x,uv,d,pivot);let b=windowVertex(at+entry.y,uv,d,pivot);
        it=vec2f(max(-1.,min(a,b)),min(1.,max(a,b)));
        let aperture=at+entry.z;
        for(var j=0;j<i32(expr[aperture].x) && it.x<it.y;j++){
          let k=i32(expr[aperture+1+j/4][j%4]);it=windowClip(it,convexSupport(k),o,d,false);
        }
        masks=at+entry.w;maskCount=i32(expr[masks].x)/2;
      }else{
        it=convexRange(it,0,g,id,l,o,d,true);if(it.x>=it.y){continue;}
        if(g!=0){
          var inBase=false;let b=cwGroups[0];for(var i=0;i<b.y;i++){if(convexId(b.x+i)==id){inBase=true;break;}}
          if(inBase){continue;}it=convexRange(it,g,g,id,l,o,d,true);
        }
      }
      if(it.x>=it.y){continue;}
      var holes:array<vec2f,80>;var count=0;
      for(var h0=0;h0<maskCount;h0++){
        var h=h0+1;var subset=0;
        if(law>0){let pair=vec4i(expr[masks+1+h0/2]);let slot=2*(h0%2);h=pair[slot];subset=pair[slot+1];}
        if(h==g || cwGroups[h].y==0 || (apart[h/32]&(1u<<u32(h%32)))!=0u){continue;}
        var r=it;
        if(subset>0){
          let box=cwBounds[h];let a=o+it.x*d;let b=o+it.y*d;
          if(any(max(a,b)<box.xy) || any(min(a,b)>box.zw)){continue;}
          for(var j=0;j<i32(expr[at+subset].x) && r.x<r.y;j++){
            let key=i32(expr[at+subset+1+j/4][j%4]);let c=convexSupport(key);
            r=windowClip(r,c,o,d,dot(l.xy,c.xy)<=0. || h<g);
          }
        }else{r=convexRange(it,h,g,id,l,o,d,false);}if(r.y<=r.x){continue;}
        var i=count;while(i>0 && holes[i-1].x>r.x){holes[i]=holes[i-1];i--;}holes[i]=r;count++;
      }
      let root=base+o.x*u+o.y*v;let slope=d.x*u+d.y*v;var low=it.x;var sum=0.;
      for(var h=0;h<count;h++){sum+=windowArc(root,slope,low,holes[h].x,pole,n);low=max(low,holes[h].y);}
      sum+=windowArc(root,slope,low,it.y,pole,n);total+=select(-sum,sum,g==0);
    }
  }return max(0.,expr[at].z*total/(2.*pi));
}
`;
