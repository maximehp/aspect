import {convexWindowShader} from './convex-source-window-shader.js';
import {receiverWindowShader} from './receiver-window-shader.js';
import {spherePairShader} from './sphere-pair-shader.js';
import {exteriorDrawingWGSL} from './exterior-drawing.js';
import {residentMaterialShader} from './resident-material-shader.js';
import {emitterProjectionShader} from './emitter-projection.js';
import {apertureArithmeticShader} from './aperture-arithmetic.js';
import {auditWholeView} from './whole-view-audit.js';
import {volumeExpressionShader} from './region-volume.js';
export function wholeViewShader(source,audited,residentMaterial=false,convexReceivers=false){
  const end=source.indexOf('struct Branch');
  if(end<0)throw Error('Unknown mixed optical branch layout');
  const fields=source.slice(0,end)
    .replace('if(len<1e-13){return 0;}','if(len<1e-13){return 0.;}')
    .replace('if(base.n<3){return 0;}','if(base.n<3){return 0.;}');
  const start=fields.indexOf('fn settled(');
  let material=fields.slice(start).replace('wo:vec3f)->vec3f','wo:vec3f,program:i32,namedNormal:vec3f)->vec3f');
  const frac='aperture(l,p,n,kernel,id,path.x,mirror,signSide,gate)';
  if(start<0||!material.includes(frac)||!material.includes('program:i32'))throw Error('Unsupported settled material layout');
  material=material.replace('n=bodyNormal(s,p);','n=namedNormal;').replace(frac,'regionAperture(i32(expr[program+j].x),l,p,n,kernel,id)')
    .replace('segment(p,d,len,false).T','regionAir(i32(expr[program+j].y),p,d,len).T')
    .replace('segment(p,d,t,false).T','regionAir(i32(expr[program+j].y),p,d,t).T')
    .replace('segment(p+d*t,reflect(d,mn),len-t,false).T','regionAir(i32(expr[program+j].z),p+d*t,reflect(d,mn),len-t).T');
  material=material.replace(/for\(var j=0;j<(\d+);j\+\+\)\{(\s*)let path=vec2i\(bank/,
    'for(var term=0;term<i32(expr[program].x);term++){let addr=i32(expr[program+1+term/4][term%4]);let drawing=materialRegionDrawing(expr[addr],p,n,id);if(drawing.x<0.){continue;}let j=i32(drawing.w);$2let path=vec2i(bank')
    .replaceAll('expr[program+j]','drawing')
    .replace(/regionAir\(i32\(drawing\.([yz])\),(.*?)\)\.T/g,'regionTransmission(i32(drawing.$1),$2)');
  if(!material.includes('let drawing=materialRegionDrawing('))throw Error('Unknown settled source directory');
  const footprint=source.match(/let fineLight=([^;]+);let count=select/);
  if(!footprint)throw Error('Missing the optical field sampling law');
  // The packet emits occupiedLength only for displaced media. Otherwise
  // the whole positive span is occupied, including on restored packets.
  const windowShader=fields.includes('fn occupiedLength(')?receiverWindowShader:
    receiverWindowShader.replace('occupiedLength(m.y,p,d,s)','(s.y-s.x)');
  const enclosure=fields.includes('fn enclosedPoint(')?'enclosedPoint':'convexNoEnclosure';
  const noEnclosure='fn convexNoEnclosure(p:vec3f,n:vec3f,id:i32,lo:vec3f,hi:vec3f,low:u32,high:u32)->bool{return false;}';
  const windows=convexReceivers?noEnclosure+convexWindowShader.replace('convexEnclosed(',enclosure+'(')+windowShader.replace('var total=0.;','if(dir.y<0){return convexIntegral(at,id,p,n,uv,base,u,v,centerDirection); }var total=0.;'):windowShader;
  const program=fields.slice(0,start)+material+windows+volumeExpressionShader(source)+`
  @group(0) @binding(5) var<storage,read> expr:array<vec4f>;
  @group(1) @binding(0) var ids:texture_2d_array<u32>;
  @group(1) @binding(1) var image:texture_storage_2d<rgba16float,write>;
  ${audited?'@group(1) @binding(2) var<storage,read_write> receipt:array<atomic<u32>>;':''}
  @group(1) @binding(3) var<uniform> evaluationOrigin:vec4u;
  @group(1) @binding(4) var<storage,read_write> sampleValues:array<vec4f>;
  @group(1) @binding(5) var dustIDs:texture_2d_array<u32>;
  @group(1) @binding(6) var cornerIDs:texture_2d<u32>;
  struct RegionVertex{@builtin(position) pos:vec4f,@location(0) @interpolate(flat) id:u32}
  struct CoverageVertex{
    @builtin(position) pos:vec4f,@location(0) @interpolate(flat) id:u32,
    @location(1) @interpolate(flat) a:vec2f,@location(2) @interpolate(flat) b:vec2f,
    @location(3) @interpolate(flat) c:vec2f,@location(4) @interpolate(flat) sample:u32
  }
  fn sampleOffset(i:u32)->vec2f{
    let n=select(2u,4u,view.size.y<=180u);
    if(i==n*n){return vec2f(0);}
    if(i==n*n+1u){return vec2f(-.5);}
    return (vec2f(f32(i%n),f32(i/n))+.5)/f32(n)-.5;
  }
  fn filmCoordinate(site:vec2f)->vec2f{
    // Subtract the viewport center before division. Near a thin sheet,
    // rounding a number near one first can skip its entire projected width.
    let extent=vec2f(view.size.xy);
    return (2.*site-extent)/extent;
  }
  fn viewportPoint(xy:vec2f,sample:u32)->vec4f{
    let n=select(2u,4u,view.size.y<=180u);
    var q=xy;
    if(sample==n*n+1u){
      // The rightmost and bottommost footprint corners occupy one extra
      // column and row. Preserve the continuous film coordinates there.
      let extent=vec2f(view.size.xy);q=(xy*extent-1.)/(extent+1.);
    }
    return vec4f(q.x,-q.y,0,1);
  }
  @vertex fn regionVertex(@location(0) v:vec4f,@builtin(instance_index) sample:u32)->RegionVertex{
    // The top layer owns ordinary top-left rasterization. Four translated
    // copies underneath cover cracks made by subpixel vertex rounding.
    let shift=array<vec2f,5>(vec2f(-1,-1),vec2f(1,-1),vec2f(-1,1),vec2f(1,1),vec2f(0));
    let xy=v.xy-2.*(sampleOffset(sample/5u)+shift[sample%5u]/32.)/vec2f(view.size.xy);
    return RegionVertex(viewportPoint(xy,sample/5u),u32(v.z)+1u);
  }
  @fragment fn regionID(v:RegionVertex)->@location(0) vec4u{return vec4u(v.id);}
  fn materialInterpolant(law:vec3i,p:vec3f,n:vec3f)->bool{
    let lamp=shapes[law.z];
    let l=Light(lamp.center.xyz,(lamp.vertices[1].xyz-lamp.vertices[0].xyz)*.5,
      (lamp.vertices[3].xyz-lamp.vertices[0].xyz)*.5,lamp.normal.xyz);
    let k=Kernel(mat3x3f(vec3f(1,0,0),vec3f(0,1,0),vec3f(0,0,1)),n,1.);
    let h=arithmeticValue(law.x,l,p,n,k,law.y);return h>=0.;
  }
  fn silhouetteRun(root:i32,lamp:i32,p:vec3f,n:vec3f)->i32{
    var at=root;
    while(at>=0){
      let decision=vec4i(expr[at]);
      at=select(decision.x,decision.y,materialInterpolant(vec3i(decision.zw,lamp),p,n));
    }
    return -2-at;
  }
  // A drawing on an opaque receiver can reference its material-space
  // partition directly. Each leaf already names the complete boundary
  // expression and extinction operands of this finite emitter.
  fn materialRegionDrawing(term:vec4f,p:vec3f,n:vec3f,id:i32)->vec4f{
    if(term.x>= -1.){return term;}
    var at=-2-i32(term.x);
    var pos=p;
    if(term.y< -1.){
      let k=-2-i32(term.y);let a=(k+1)%3;let b=(k+2)%3;
      let axis=shapes[id].vertices[k];let ca=abs(dot(n,shapes[id].vertices[a].xyz));
      let cb=abs(dot(n,shapes[id].vertices[b].xyz));
      pos=vec3f(dot(p-shapes[id].center.xyz,axis.xyz)/(axis.w+shapes[id].center.w),cb/max(ca+cb,1e-20),0.);
    }
    loop{
      let node=vec4i(expr[at]);if(node.z<0){return expr[at+1];}
      if(node.z==6){
        at=select(node.x,node.y,materialInterpolant(vec3i(expr[at+1].xyz),p,n));continue;
      }
      if(node.z==5){
        let k=i32(expr[at+1].x);let center=expr[k];let v=expr[k+1];
        let uv=(vec2f(pos[node.w%4],pos[node.w/4])-center.xy)*center.z;
        let test=center.w+uv.x*(v.x+v.z*uv.x+v.w*uv.y)+uv.y*(v.y+expr[k+2].x*uv.y);
        at=select(node.x,node.y,test>=0.);continue;
      }
      if(node.z>=3){
        // Evaluate the compiled continuous boundary in material coordinates.
        let k=i32(expr[at+1].x);let center=expr[k];let A=expr[k+1];let G=expr[k+2];
        let o=center.xyz-p;let D=dot(o,o);let up=o.y*o.y<.64*D;
        let E=select(o.x,o.y,up);let k0=select(k+3,k+5,up);
        let f=expr[k0];let g=expr[k0+1];let a=dot(o,A.xyz);
        let v=sqrt(max(0.,D-E*E));let h=sqrt(max(0.,D-center.w*center.w));
        var u=dot(o,f.xyz);var w=D*g.w-E*a;
        var test=center.w*0.99144486137*(D+a)*v-h*(A.w*sqrt(D)*u+G.w*w);
        if(node.z==4){
          u+=E*dot(o,G.xyz)-D*f.w;w+=D*dot(o,g.xyz);
          test=h*a*v+center.w*(A.w*sqrt(D)*u+G.w*w);
        }
        at=select(node.x,node.y,test>=0.);continue;
      }
      let line=expr[at+1].xyz;
      at=select(node.x,node.y,dot(line.xy,vec2f(pos[node.z],pos[node.w]))+line.z>=0.);
    }
    return term;
  }
  // Conservative hardware coverage only schedules candidates. Evaluate the
  // original three continuous edge functions before publishing a region ID.
  // The bevel bounds the expansion at a narrow or nearly collinear corner.
  @vertex fn coverageVertex(@location(0) a:vec4f,@location(1) b:vec4f,@location(2) c:vec4f,
                           @builtin(vertex_index) index:u32)->CoverageVertex{
    let sample=index/12u;let scale=.5*vec2f(view.size.xy);
    let pts=array<vec2f,3>(a.xy,b.xy,c.xy);let turn=sign(duv(b.xy-a.xy,c.xy-a.xy));
    let fan=array<u32,12>(0,1,2,0,2,3,0,3,4,0,4,5);
    let v=fan[index%12u];let k=v/2u;let e=(k+select(2u,0u,(v%2u)==1u))%3u;
    let edge=(pts[(e+1u)%3u]-pts[e])*scale;
    let n=turn*vec2f(edge.y,-edge.x)/max(length(edge),1e-20);
    let point=pts[k]+(.25*n-sampleOffset(sample))/scale;
    return CoverageVertex(viewportPoint(point,sample),u32(a.z)+1u,a.xy,b.xy,c.xy,sample);
  }
  @fragment fn coverageID(v:CoverageVertex)->@location(0) vec4u{
    let uv=filmCoordinate(v.pos.xy+sampleOffset(v.sample));
    let ab=v.b-v.a;let bc=v.c-v.b;let ca=v.a-v.c;
    let h=vec3f(duv(ab,uv-v.a),duv(bc,uv-v.b),duv(ca,uv-v.c));
    if(!(all(h>=vec3f(0)) || all(h<=vec3f(0))) || duv(ab,v.c-v.a)==0.){discard;}
    return vec4u(v.id);
  }
  fn supportLine(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->vec3f{
    let row=expr[at];let f=vec4i(row);
    if(f.x==0){return row.yzw;}
    if(f.x==1){return line(l,cross(expr[f.y].xyz-p,expr[f.z].xyz-p),p);}
    if(f.x==2){return line(l,n,p);}
    if(f.x==6){return vec3f(dot(k.n,k.A*l.u),dot(k.n,k.A*l.v),dot(k.n,k.A*(l.c-p)));}
    if(f.x==9){let face=expr[f.y];var c=l.c;var u=l.u;var v=l.v;
      if(f.z>=0){let m=shapes[f.z];c=m.center.xyz+reflect(c-m.center.xyz,m.normal.xyz);
        u=reflect(u,m.normal.xyz);v=reflect(v,m.normal.xyz);}
      return vec3f(-dot(face.xyz,u),-dot(face.xyz,v),face.w-dot(face.xyz,c));}
    if(f.x==8){return line(l,expr[f.y].xyz,p);}
    if(f.x==3){return line(l,expr[f.y].xyz,expr[f.z].xyz);}
    let s=shapes[f.y];var center=s.center.xyz;
    let mirror=select(f.w,f.z,f.x==5 || f.x==7);
    if(mirror>=0){let m=shapes[mirror];center=m.center.xyz+reflect(center-m.center.xyz,m.normal.xyz);}
    let delta=center-p;let d2=max(dot(delta,delta),1e-20);let a=normalize(delta);
    if(f.x==7){return line(l,delta,p);}
    let factor=1.-s.center.w*s.center.w/d2;let c=p+delta*factor;
    if(f.x==5){return line(l,a,c);}
    let u=normalize(cross(select(vec3f(1,0,0),vec3f(0,1,0),abs(a.y)<.8),a));let v=cross(a,u);
    let r=s.center.w*sqrt(max(0.,factor));let t=f32(f.z)*pi/12.;let h=f32((f.z+1)%24)*pi/12.;
    let A=c+r*(u*cos(t)+v*sin(t));let B=c+r*(u*cos(h)+v*sin(h));
    return line(l,cross(A-p,B-p),p);
  }
  fn namedCorner(a:vec3f,b:vec3f)->vec2f{
    let p=cross(a,b);if(abs(p.z)<1e-18){return vec2f(0);}
    return clamp(p.xy/p.z,vec2f(-1),vec2f(1));
  }
  fn supportedFlux(sum:f32,base:f32)->f32{
    let power=sum*sign(base);let bound=abs(base);let guard=1e-9+2e-6*bound;
    if(power < -guard || power>bound+guard){return clamp(power,0.,bound);}
    return abs(sum);
  }
  ${apertureArithmeticShader}
  fn projectedWorldCorner(side:i32,p:vec3f)->vec2f{
    let at=-2-side;let ray=expr[at].xyz-p;let h=dot(expr[at+3].xyz,ray);
    if(h==0.){return vec2f(0);}
    return clamp(vec2f(dot(expr[at+1].xyz,ray),dot(expr[at+2].xyz,ray))/h,vec2f(-1),vec2f(1));
  }
  fn unionCorner(axis:vec3f,side:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->vec2f{
    if(side>=0){return namedCorner(axis,supportLine(side,l,p,n,k));}
    return projectedWorldCorner(side,p);
  }
  fn unionEndpoint(addr:i32,boundary:vec3f,a:vec2f,b:vec2f,l:Light,p:vec3f,n:vec3f,k:Kernel)->vec2f{
    let e=vec3i(expr[addr].xyz);let axis=supportLine(e.x,l,p,n,k);
    let x=unionCorner(axis,e.y,l,p,n,k);let y=unionCorner(axis,e.z,l,p,n,k);
    return segmentEndpoint(boundary,a,b,axis,x,y);
  }
  fn segmentEndpoint(boundary:vec3f,a:vec2f,b:vec2f,axis:vec3f,x:vec2f,y:vec2f)->vec2f{
    let d=y-x;let left=duv(d,a-x);let right=duv(d,b-x);
    let direct=namedCorner(boundary,axis);
    if(left==right){return direct;}
    let numerical=mix(a,b,clamp(left/(left-right),0.,1.));
    // Nearly coincident supports can round a zero-length mask edge to either
    // side. Both representations name the same vertex. Keep the projected
    // intersection if the interpolation strays beyond its float32 envelope.
    return select(direct,numerical,all(abs(direct-numerical)<=vec2f(.000002)));
  }
  fn segmentUnion(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel)->f32{
    var axes:array<vec3f,8>;var points:array<vec4f,8>;var sum=0.;var base=0.;
    for(var i=0;i<i32(expr[at].x);i++){
      let op=vec4i(expr[i32(expr[at+1+i/4][i%4])]);
      if(op.x>=0){
        let axis=supportLine(op.y,l,p,n,k);axes[op.x]=axis;
        let a=unionCorner(axis,op.z,l,p,n,k);
        let b=unionCorner(axis,op.w,l,p,n,k);points[op.x]=vec4f(a,b);continue;
      }
      let slot=-1-op.x;let segment=points[slot];var a=segment.xy;var b=segment.zw;
      if(op.y>=0){let clip=points[op.y];a=segmentEndpoint(axes[slot],segment.xy,segment.zw,axes[op.y],clip.xy,clip.zw);}
      if(op.z>=0){let clip=points[op.z];b=segmentEndpoint(axes[slot],segment.xy,segment.zw,axes[op.z],clip.xy,clip.zw);}
      let flux=edge(l,p,k,a,b);if(op.w>0){sum+=flux;base+=flux;}else{sum-=flux;}
    }
    return supportedFlux(sum,base)*k.amp/(2*pi);
  }
  fn receiverChartPoint(id:i32,p:vec3f)->vec3f{
    let s=shapes[id];if(s.center.w!=0.){return p;}
    let normal=s.normal.xyz;let w=abs(normal);
    let k=select(select(2,1,w.y>=w.z),0,w.x>=max(w.y,w.z));
    let a=(k+1)%3;let b=(k+2)%3;var q=p;
    q[k]=s.center[k]-(normal[a]*(p[a]-s.center[a])+normal[b]*(p[b]-s.center[b]))/normal[k];
    return q;
  }
  fn regionAperture(at:i32,l:Light,p:vec3f,n:vec3f,k:Kernel,id:i32)->f32{
    if(at<0){return 0.;}if(expr[at].y== -8.){
      windowGlossy=shapes[id].normal.w==2.;
      if(windowGlossy){windowKernel=k.A;windowOrientation=sign(determinant(k.A));}
      let value=windowIntegral(at,p,n,id);windowGlossy=false;return value*k.amp;
    }if(expr[at].y== -4.){return segmentUnion(at,l,p,n,k);}
    if(expr[at].y== -1.){return arithmeticAperture(at,l,p,n,k);}
    if(expr[at].y== -3.){
      let q=receiverChartPoint(id,p);var total=0.;var base=0.;
      for(var j=0;j<i32(expr[at].x);j++){
        let addr=i32(expr[at+1+j/4][j%4]);let term=vec2i(expr[addr].xy);
        let count=i32(expr[term.x].x);
        let firstEdge=vec3i(expr[i32(expr[term.x+1].x)].xyz);
        var axis=supportLine(firstEdge.x,l,q,n,k);
        let first=namedCorner(supportLine(firstEdge.y,l,q,n,k),axis);
        var a=first;var area=0.;
        for(var i=0;i<count;i++){
          var b=first;
          if(i+1<count){
            let edgeAddr=i32(expr[term.x+1+i/4][i%4]);let next=supportLine(i32(expr[edgeAddr].z),l,q,n,k);
            b=namedCorner(axis,next);axis=next;
          }
          // Consecutive edges have one common corner even when the two
          // homogeneous supports are nearly parallel in float32.
          area+=edge(l,p,k,a,b);a=b;
        }
        if(j==0){base=area;}total+=f32(term.y)*area;
      }
      return supportedFlux(total,base)*k.amp/(2*pi);
    }
    var sum=0.;var unblocked=0.;var previous=vec2f(0);
    let grouped=expr[at].y== -6.;let blocks=select(1,i32(expr[at].x),grouped);
    for(var block=0;block<blocks;block++){
      var piece=at;
      if(grouped){
        let run=vec4i(expr[i32(expr[at+1+block/4][block%4])]);piece=run.x;
        if(run.y==1){piece=i32(materialRegionDrawing(vec4f(f32(-2-run.x),-1,0,0),p,n,id).x);}
        if(run.y==2){piece=silhouetteRun(run.x,run.w,p,n);}
      }
      for(var i=0;i<i32(expr[piece].x);i++){
        let addr=i32(expr[piece+1+i/4][i%4]);let e=vec4i(expr[addr]);
        if(e.x== -5){
          sum=arithmeticAccumulation(e.y,l,p,n,k,-1,sum,f32(e.w));
          if(e.w>0){unblocked=sum;}continue;
        }
        if(e.x< -2){
          let sign=f32(select(-1,1,e.x== -4));
          for(var j=1;j<4;j++){
            if(e[j]==0){break;}
            let stop=projectedWorldCorner(e[j],p);
            let flux=edge(l,p,k,previous,stop);previous=stop;
            sum+=sign*flux;if(e.x== -4){unblocked+=flux;}
          }
          continue;
        }
        if(e.x<0){
          var start=previous;if(e.x== -1){start=projectedWorldCorner(e.y,p);}
          previous=projectedWorldCorner(e.z,p);
          let flux=edge(l,p,k,start,previous);
          sum+=f32(e.w)*flux;if(e.w>0){unblocked+=flux;}continue;
        }
        let axis=supportLine(e.x,l,p,n,k);
        let a=unionCorner(axis,e.y,l,p,n,k);let b=unionCorner(axis,e.z,l,p,n,k);
        if(e.w>= -1){let flux=edge(l,p,k,a,b);sum+=f32(e.w)*flux;if(e.w>0){unblocked+=flux;}}
        else{let ends=vec2i(expr[-2-e.w].xy);var start=a;var stop=b;
          if(ends.x>=0){start=unionEndpoint(ends.x,axis,a,b,l,p,n,k);}
          if(ends.y>=0){stop=unionEndpoint(ends.y,axis,a,b,l,p,n,k);}
          sum-=edge(l,p,k,start,stop);
        }
      }
    }return supportedFlux(sum,unblocked)*k.amp/(2*pi);
  }
  ${emitterProjectionShader}
  var<private> filterEmitter:bool;
  var<private> drawFilmPoint:vec2f;
  struct DrawRay{p:vec3f,d:vec3f,w:vec3f,owner:i32,incidence:vec4f,chordLoss:vec3f}
  fn filmAir(at:i32,p:vec3f,d:vec3f,end:f32)->i32{
    var branch=-2-at;
    donorPage=0;
    if(branch>=0 && expr[branch].w==36.){
      let row=vec2i(expr[branch].xy);donorPage=256*i32(expr[row.y].x);branch=row.x;
    }
    loop{
      if(branch<0){break;}
      let line=expr[donorPage+branch].xyz;let children=vec2i(expr[donorPage+branch+1].xy);
      var side=dot(line.xy,drawFilmPoint)+line.z;
      if(expr[donorPage + branch].w==35.){
        let h=expr[donorPage + i32(line.x)];let a=expr[donorPage + i32(line.x)+1];let q=p+end*d;
        let u=(q[i32(line.y)]-h.x)*h.z;let v=(q[i32(line.z)]-h.y)*h.z;
        side=h.w+u*(a.x+u*a.z+v*a.w)+v*(a.y+v*expr[donorPage + i32(line.x)+2].x);
      }else if(expr[donorPage + branch].w==34.){
        let delta=p+end*d-shapes[i32(line.x)].center.xyz;let axis=expr[donorPage + i32(line.y)].xyz;
        side=dot(d,delta)*dot(axis,delta)-dot(d,axis)*dot(delta,delta);
      }else if(expr[donorPage + branch].w>=2.){
        let k=(i32(expr[donorPage + branch].w)-2)%16;let q=select(p+end*d,p,expr[donorPage + branch].w>=18.);
        side=dot(line.xy,vec2f(q[k%4],q[k/4]))+line.z;
      }
      if(expr[donorPage + branch].w==1.){
        let f=vec3i(line);let off=p-bank[f.x].xyz;
        let a=bank[f.x+1+f.y].xyz;let z=dot(a,off)+f32(f.y==0);let g=dot(a,d);
        side=z;
        if(f.z==5){side=z+end*g;}
        if(f.z<4){let b=bank[f.x+1+f.z].xyz;side=z*dot(b,d)-g*(dot(b,off)+f32(f.z==0));}
      }
      branch=select(children.x,children.y,side>=0.);
    }
    return -2-branch;
  }
  fn sheetDrawing(at:i32,uv:vec2f,origin:vec3f,d:vec3f)->i32{
    let header=vec4i(expr[at]);if(header.x>=0){return at;}
    var sheet=-1;var covered=true;var inside=-1;var outside=header.z;
    for(var j=0;j<header.w;j++){
      let selector=vec4i(expr[at+1+2*j]);let line=expr[at+2+2*j];
      if(abs(dot(line.xy,uv)+line.z)>line.w){continue;}
      if(sheet!=selector.x){
        if(inside>=0 && covered){return inside;}
        sheet=selector.x;inside=selector.w;covered=true;
      }
      let s=shapes[selector.x];let t=dot(s.normal.xyz,s.center.xyz-origin)/dot(s.normal.xyz,d);
      let point=origin+d*t;let side=bank[i32(s.indices.z)+selector.y].xyz;
      let onSheet=dot(point-s.vertices[selector.y].xyz,side)>=-2e-7;
      if(!onSheet){covered=false;outside=selector.z;}
    }
    return select(outside,inside,inside>=0 && covered);
  }
  // Both sides of a ruled grazing boundary have complete terminal programs.
  // Evaluate its named cylindrical quadratic in the same local coordinates
  // and from the same entry plane as the authored rounded surface.
  fn limbDrawing(directory:i32,p:vec3f,d:vec3f)->i32{
    let header=vec2i(expr[directory].xy);
    for(var j=0;j<header.x;j++){
      let line=expr[directory+1+2*j];
      if(abs(dot(line.xy,drawFilmPoint)+line.z)>line.w){continue;}
      let pair=vec2i(expr[directory+2+2*j].xy);let front=vec2i(expr[pair.x].xy);
      let s=shapes[front.x];let face=front.y;
      let axes=mat3x3f(s.vertices[0].xyz,s.vertices[1].xyz,s.vertices[2].xyz);
      let extent=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w);let core=extent+s.center.w;
      let o=transpose(axes)*(p-s.center.xyz);let v=transpose(axes)*d;
      let plane=(face/128)%16;var start=1e-10;
      if(plane>0){let k=((plane-1)%6)/2;let bound=select(extent[k],core[k],plane>6);
        start=(select(-bound,bound,plane%2==0)-o[k])/v[k];}
      let mask=(vec3u(u32(face))&vec3u(1,2,4))!=vec3u(0);
      let signs=select(vec3f(1),vec3f(-1),(vec3u(u32(face))&vec3u(8,16,32))!=vec3u(0));
      let dir=select(vec3f(0),v,mask);let q=select(vec3f(0),(o-signs*core)+v*start,mask);
      let a=dot(dir,dir);let b=dot(q,dir);let c=dot(q,q)-s.center.w*s.center.w;
      let disc=b*b-a*c;
      if(disc<0. || a==0.){return pair.y;}
      let rad=sqrt(disc);let root=-b-select(-rad,rad,b>=0.);
      let x=root/a;var y=x;if(root!=0.){y=c/root;}
      let dt=select(min(x,y),max(x,y),(face&64)!=0);
      let local=o+v*(start+dt);
      let onArc=all(select(abs(local)<=core,signs*local>=core,mask));
      return select(pair.y,pair.x,dt>=0. && start+dt>2e-6 && onArc);
    }
    return header.y;
  }
  ${source.includes('fn bodyNormal(')?exteriorDrawingWGSL:'fn exteriorValue(at:i32,p:vec3f,d:vec3f,chart:i32,launch:vec3f)->vec4f{return vec4f(0,0,0,-1);}'}
  ${spherePairShader}
  fn stackMember(at:i32,p:vec3f,d:vec3f)->vec4i{
    let stack=vec4i(expr[at]);var surface=vec4i(0);var depth=0.;
        for(var member=0;member<stack.x;member++){
          surface=vec4i(expr[at+1+member]);let sheet=shapes[surface.x];
          depth=dot(sheet.normal.xyz,sheet.center.xyz-p)/dot(sheet.normal.xyz,d);
          if(member+1==stack.x){break;}
          let q=p+depth*d;var covered=true;
          for(var edge=0;edge<4;edge++){
            if(dot(bank[i32(sheet.indices.z)+edge].xyz,q-sheet.vertices[edge].xyz)< -2e-7){covered=false;break;}
          }
          if(covered){break;}
        }
    return surface;
  }
  fn drawRegion(baseProgram:i32,origin:vec3f,dir:vec3f,dust:vec4i)->vec3f{
    let pair=i32(expr[0].w);
    if(pair>0 && expr[pair].w==1.){
      let value=pairValue(pair,origin,dir);if(value.w>0.){return value.xyz;}
    }
    let program=sheetDrawing(baseProgram,drawFilmPoint,origin,dir);
    var rays:array<DrawRay,20>;rays[0]=DrawRay(origin,dir,vec3f(1),-1,vec4f(0),vec3f(1));var out=vec3f(0);var direct=vec3f(0);
    for(var j=0;j<i32(expr[program].x);j++){
      var instruction=i32(expr[program+1+j/4][j%4]);var h=vec4i(expr[instruction]);let ray=rays[h.z%32];
      var stackMaterial=vec2i(-1);
      if(h.y== -9){
        if(max(ray.w.x,max(ray.w.y,ray.w.z))<1e-5){continue;}
        let stack=vec4i(expr[h.w]);let surface=stackMember(h.w,ray.p,ray.d);
        stackMaterial=surface.yz;h=vec4i(surface.x,-1,h.z,stack.y);
      }
      if(h.y== -8){
        if(max(ray.w.x,max(ray.w.y,ray.w.z))<1e-5){continue;}
        let exterior=exteriorValue(h.w,ray.p,ray.d,i32(expr[instruction+1].y),dir);
        if(exterior.w>0.){out+=ray.w*exterior.xyz;continue;}
        instruction=i32(expr[instruction+1].x);h=vec4i(expr[instruction]);
      }
      if(h.y== -7){instruction=limbDrawing(h.w,ray.p,ray.d);let layerSlot=h.z;h=vec4i(expr[instruction]);h.z=layerSlot;}
      var children=vec4i(expr[instruction+1]);
      if(stackMaterial.y>=0){children=vec4i(-1,-1,stackMaterial);}
      if(max(ray.w.x,max(ray.w.y,ray.w.z))<1e-5){j+=children.z/2;continue;}children.z=children.z%2;
      let d=ray.d;let p=ray.p;var t=inf;var normal=vec3f(0);
      if(h.x>=0){
        var support=h.x;var face=h.y;
        if(face== -6){face=-1;}
        if(face<= -16){let link=vec2i(expr[-16-face].xy);support=link.x;face=link.y;}
        let s=shapes[support];normal=s.normal.xyz;
        if(face>=0){
          let axes=mat3x3f(s.vertices[0].xyz,s.vertices[1].xyz,s.vertices[2].xyz);
          let extent=vec3f(s.vertices[0].w,s.vertices[1].w,s.vertices[2].w);let core=extent+s.center.w;
          let o=transpose(axes)*(p-s.center.xyz);let v=transpose(axes)*d;
          let plane=(face/128)%16;var start=1e-10;
          if(plane>0){let k=((plane-1)%6)/2;let bound=select(extent[k],core[k],plane>6);
            let value=select(-bound,bound,plane%2==0);start=(value-o[k])/v[k];}
          let mask=(vec3u(u32(face))&vec3u(1,2,4))!=vec3u(0);
          let negative=(vec3u(u32(face))&vec3u(8,16,32))!=vec3u(0);
          let signs=select(vec3f(1),vec3f(-1),negative);
          t=start;
          if((face&2048)==0){
            let dir=select(vec3f(0),v,mask);
            let q=select(vec3f(0),(o-signs*core)+v*start,mask);
            let a=dot(dir,dir);let b=dot(q,dir);let c=dot(q,q)-s.center.w*s.center.w;
            let rad=sqrt(max(0.,b*b-a*c));let root=-b-select(-rad,rad,b>=0.);
            let x=root/max(a,1e-20);var y=x;if(root!=0.){y=c/root;}
            t=start+select(min(x,y),max(x,y),(face&64)!=0);
          }
          let local=transpose(axes)*(p+d*t-s.center.xyz);
          let g=axes*(sign(local)*max(abs(local)-core,vec3f(0)));
          let fallback=axes*select(vec3f(0),signs,mask);
          normal=normalize(select(fallback,g,dot(g,g)>1e-18));}
        else if(face== -5){t=0.;if(s.center.w>0.){normal=normalize(p-s.center.xyz);}}
        else if(face<= -2){let off=p-s.center.xyz;
          if(face== -4){t=-2.*dot(off,d);}else{let v=cross(off,d);t=-dot(off,d)+
            select(1.,-1.,face== -2)*sqrt(max(0.,s.center.w*s.center.w-dot(v,v)));}
          normal=normalize(p+d*t-s.center.xyz);}
        else{t=dot(normal,s.center.xyz-p)/dot(normal,d);}
        if(support!=h.x){let actual=shapes[h.x];normal=actual.normal.xyz;
          if(actual.center.w>0.){normal=normalize(p+d*t-actual.center.xyz);}}
        t=clamp(t,0.,inf);
      }
      var air=h.w;
      let layer=h.z/32;
      if(air < -1){
        air=filmAir(air,p,d,t);
      }else if(layer!=3){
        let addr=dust[min(layer,3)];
        if(addr>=0){
          let row=vec4i(expr[addr]);
          if(row.y==h.x && (layer==0 || select(row.z==ray.owner && (row.w < 0),row.w==layer-4,(layer>=4)))){air=row.x;}
        }
      }
      var w=ray.w;
      if(h.y== -4 && ray.incidence.w==1. && ray.owner==h.x){w*=ray.chordLoss;}
      else{let path=regionAir(air,p,d,t);out+=ray.w*path.S;w*=path.T;}
      if(h.x<0){continue;}let q=p+d*t;let s=shapes[h.x];
      if(j==0 && filterEmitter && children.z==0){direct=w*bank[i32(s.u.w)].xyz;}
      if(h.y== -6){
        let rim=vec4i(expr[-2-children.w]);let sheet=shapes[rim.z];
        let side=bank[i32(sheet.indices.z)+rim.w].xyz;
        let inside=dot(q-sheet.vertices[rim.w].xyz,side)>=-2e-7;
        if(inside==(rim.z==rim.x)){
          out+=w*settled(rim.x,q,children.z,-d,rim.y,normal);
          j+=i32(expr[instruction+1].z)/2;continue;
        }
      }
      if(children.w>=0){out+=w*settled(h.x,q,children.z,-d,children.w,normal);continue;}
      let mat=bank[i32(s.v.w)];let kind=i32(s.normal.w);
      if(s.center.w==0.){normal=normalize(normal);}
      let n=normal*f32(1-2*children.z);let reflected=reflect(d,n);
      var wr=mat.xyz;var wt=vec3f(0);var through=d;var throughWeight=vec3f(0);
      if(kind==4){let T=paneTransmission(dot(n,d),mat.w);wr=vec3f(1.-T);throughWeight=(w*T)*mat.xyz;}
      var entering=vec4f(0);var chordLoss=vec3f(1);
      let pairBall=pair>0 && kind==3 && (h.x==i32(expr[pair].x) || h.x==i32(expr[pair].y));
      if(pairBall){
        let eta=select(1./mat.w,mat.w,children.z!=0);
        var c=clamp(-dot(n,d),0.,1.);var ct=0.;var R=0.;
        if(children.z!=0 && ray.owner==h.x && ray.incidence.w==1.){
          c=ray.incidence.y;ct=ray.incidence.x;R=ray.incidence.z;
        }else if(children.z==0){
          let at=i32(expr[pair+3][u32(h.x==i32(expr[pair].y))]);
          let law=pairLaw(at,c);ct=law.ct;R=law.R;chordLoss=law.loss;entering=vec4f(c,ct,R,1.);
        }else{
          let st=eta*eta*(1.-c*c);R=1.;
          if(st<1.){ct=sqrt(1.-st);let rs=(eta*c-ct)/(eta*c+ct);let rp=(c-eta*ct)/(c+eta*ct);R=.5*(rs*rs+rp*rp);}
        }
        wr=vec3f(R);through=eta*d+(eta*c-ct)*n;throughWeight=w*(eta*eta*(1.-R));
      }else if(kind==3 && h.y== -4 && ray.owner==h.x && ray.incidence.w==2.){
        let eta=mat.w;let R=ray.incidence.z;
        wr=vec3f(R);through=eta*d+(eta*ray.incidence.y-ray.incidence.x)*n;
        throughWeight=w*(eta*eta*(1.-R));
      }else if(kind==3){
        let c=clamp(-dot(n,d),0.,1.);let eta=select(1./mat.w,mat.w,children.z!=0);
        let sin2=eta*eta*(1.-c*c);wr=vec3f(1);
        if(sin2<1.){let ct=sqrt(1.-sin2);let rs=(eta*c-ct)/(eta*c+ct);let rp=(c-eta*ct)/(c+eta*ct);
          let R=.5*(rs*rs+rp*rp);wr=vec3f(R);wt=vec3f(eta*eta*(1.-R));through=eta*d+(eta*c-ct)*n;throughWeight=w*wt;
          if(h.y== -2 && s.center.w>0. && children.z==0){entering=vec4f(c,ct,R,2.);}}
      }
      if(children.x>=0){rays[children.x]=DrawRay(q,reflected,w*wr,h.x,select(vec4f(0),ray.incidence,h.y== -4 && children.z!=0 && ray.owner==h.x),ray.chordLoss);}
      if(children.y>=0){rays[children.y]=DrawRay(q,through,throughWeight,h.x,entering,chordLoss);}
    }return out-direct;
  }
  @compute @workgroup_size(8,8) fn prepareFootprint(@builtin(global_invocation_id) gid:vec3u){
    let pixel=gid.xy+evaluationOrigin.xy;if(any(pixel>=view.size.xy)){return;}
    let regular=textureNumLayers(ids)-1u;var samples=regular;
    let pair=i32(expr[0].w);
    let paired=pair>0 && expr[pair].w==1.;
    let pixelAngle=2.*max(length(view.right.xyz),length(view.up.xyz));
    let fineLight=${footprint[1]};
    if(paired && !pairPixelTouches(pair,filmCoordinate(vec2f(pixel)),filmCoordinate(vec2f(pixel)+1.))){samples=1u;}
    if(!paired && (!fineLight || expr[0].z>=0.)){
      var owner=-2;var uniformOwner=true;
      for(var k=0u;k<4u;k++){
        let offset=vec2u(k%2u,k/2u);let site=pixel+offset;
        let program=textureLoad(cornerIDs,vec2i(site),0).x;
        let addr=i32(expr[i32(expr[0].x)+i32(program)-1].x);var hit=i32(expr[addr].y);
        if(expr[addr].x<0.){
          let uv=vec2f(pixel)+.5-.5*vec2f(view.size.xy);
          let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
          let off=vec2f(offset)-.5;let ray=normalize(center+view.right.xyz*off.x-view.up.xyz*off.y);
          let sub=sheetDrawing(addr,filmCoordinate(vec2f(site)),view.eye.xyz,ray);
          hit=i32(expr[sub].y);
        }
        if(k==0u){owner=hit;}uniformOwner=uniformOwner && hit==owner && program!=0u;
      }
      filterEmitter=emitterPixelCoverage(pixel,!uniformOwner);
      if(!fineLight && uniformOwner && (owner<0 || shapes[max(owner,0)].normal.w==0.)){samples=1u;}
    }
    let uv=vec2f(pixel)+.5-vec2f(view.size.xy)*.5;
    let center=view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y;
    let table=i32(expr[0].x);
    for(var i=0u;i<regular;i++){
      let index=(evaluationOrigin.z*regular+i)*16384u+gid.y*128u+gid.x;
      if(i>=samples){sampleValues[index]=vec4f(0);continue;}
      let layer=select(i,regular,samples==1u);let idsHere=textureLoad(ids,vec2i(pixel),i32(layer),0);
      let program=idsHere.x;
      if(program==0u){sampleValues[index]=vec4f(0,0,0,-1);continue;}
      let off=sampleOffset(layer);let uvSite=filmCoordinate(vec2f(pixel)+.5+off);
      let ray=normalize(center+view.right.xyz*off.x-view.up.xyz*off.y);
      let addr=i32(expr[table+i32(program)-1].x);
      let selected=sheetDrawing(addr,uvSite,view.eye.xyz,ray);
      // A normal float32 can carry the program's 24-bit address and both
      // sample flags exactly as bits. Avoid subnormal or NaN payloads.
      let code=0x30000000u|u32(selected)|select(0u,0x01000000u,samples==1u)|select(0u,0x02000000u,filterEmitter)|
        select(0u,0x04000000u,!paired && expr[selected].w==1.);
      sampleValues[index]=vec4f(ray,bitcast<f32>(code));
    }
  }
  @compute @workgroup_size(8,8) fn evaluateSheetSamples(@builtin(global_invocation_id) gid:vec3u){
    let pixel=gid.xy+evaluationOrigin.xy;if(any(pixel>=view.size.xy)){return;}
    let regular=textureNumLayers(ids)-1u;let i=gid.z;
    let index=(evaluationOrigin.z*regular+i)*16384u+gid.y*128u+gid.x;
    let sample=sampleValues[index];let code=bitcast<u32>(sample.w);
    if((code&0x04000000u)==0u || sample.w<=0.){return;}
    let addr=i32(code&0x00ffffffu);let single=(code&0x01000000u)!=0u;
    filterEmitter=(code&0x02000000u)!=0u;
    let layer=select(i,regular,single);let samples=select(regular,1u,single);
    drawFilmPoint=filmCoordinate(vec2f(pixel)+.5+sampleOffset(layer));
    let instruction=i32(expr[addr+1].x);let h=vec4i(expr[instruction]);let children=vec4i(expr[instruction+1]);
    let s=shapes[h.x];let p=view.eye.xyz;let d=sample.xyz;let normal=s.normal.xyz;
    let t=clamp(dot(normal,s.center.xyz-p)/dot(normal,d),0.,inf);
    var air=h.w;
    if(air< -1){air=filmAir(air,p,d,t);}else{
      let cell=textureLoad(dustIDs,vec2i(pixel),i32(layer),0).x;
      if(cell>0u){let row=vec2i(expr[i32(expr[i32(expr[0].x)+i32(cell)-1].y)].xy);if(row.y==h.x){air=row.x;}}
    }
    let path=regionAir(air,p,d,t);
    var out=path.S+path.T*settledDiffuseSheet(h.x,p+d*t,children.z,-d,children.w,normal);
    if(filterEmitter && children.z==0){out-=path.T*bank[i32(s.u.w)].xyz;}
    out/=f32(samples);
    sampleValues[index]=vec4f(out,select(1.,2.,filterEmitter));
  }
  @compute @workgroup_size(8,8) fn evaluateRegions(@builtin(global_invocation_id) gid:vec3u){
    let pixel=gid.xy+evaluationOrigin.xy;if(any(pixel>=view.size.xy)){return;}
    let regular=textureNumLayers(ids)-1u;let i=gid.z;
    let index=(evaluationOrigin.z*regular+i)*16384u+gid.y*128u+gid.x;
    let sample=sampleValues[index];if(sample.w==0.){sampleValues[index]=vec4f(0,0,0,1);return;}
    if(sample.w<0. || sample.w>=1.){return;}
    let code=bitcast<u32>(sample.w);let addr=i32(code&0x00ffffffu);let single=(code&0x01000000u)!=0u;
    filterEmitter=(code&0x02000000u)!=0u;
    let layer=select(i,regular,single);let samples=select(regular,1u,single);
    drawFilmPoint=filmCoordinate(vec2f(pixel)+.5+sampleOffset(layer));
    let d=sample.xyz;let table=i32(expr[0].x);var dust=vec4i(-1);
    var out=vec3f(0);
    {
      let needed=u32(expr[addr].z);if(needed!=0u){
      let medium=textureLoad(dustIDs,vec2i(pixel),i32(layer),0);
      for(var k=0u;k<3u;k++){if((needed&(1u<<k))!=0u && medium[k]>0u){dust[k]=i32(expr[table+i32(medium[k])-1][k+1u]);}}
      if((needed&8u)!=0u && expr[0].y>=0.){
        let index=i32(medium.w)-1;
        if(index>=0){dust.w=i32(expr[i32(expr[0].y)+index/4][index%4]);}
      }}
      let pair=i32(expr[0].w);var value=vec4f(0,0,0,-1);
      if(pair>0 && expr[pair].w==1.){
        if(single){value=vec4f(bank[i32(shapes[i32(expr[pair].z)].u.w)].xyz,1);}
        else{value=pairFootprint(pair,pixel,i,regular);}
      }
      if(value.w<0.){value=vec4f(drawRegion(addr,view.eye.xyz,d,dust),1);}
      out+=value.xyz/f32(samples);
    }
    sampleValues[index]=vec4f(out,select(1.,2.,filterEmitter));
  }
  @compute @workgroup_size(8,8) fn resolveRegions(@builtin(global_invocation_id) gid:vec3u){
    let pixel=gid.xy+evaluationOrigin.xy;if(any(pixel>=view.size.xy)){return;}
    let regular=textureNumLayers(ids)-1u;var out=vec3f(0);var complete=true;
    for(var i=0u;i<regular;i++){
      let index=(evaluationOrigin.z*regular+i)*16384u+gid.y*128u+gid.x;
      let s=sampleValues[index];out+=s.xyz;complete=complete && s.w>=1.;
      if(i==0u){filterEmitter=s.w==2.;}
    }
    if(complete && filterEmitter){let uv=vec2f(pixel)+.5-vec2f(view.size.xy)*.5;
      out+=finiteEmitterSupply(pixel,normalize(view.forward.xyz+view.right.xyz*uv.x-view.up.xyz*uv.y));}
    let pair=i32(expr[0].w);
    if(complete && pair>0 && expr[pair].w==1.){out=quantizeToF16(out);}
    if(complete){textureStore(image,pixel,vec4f(out,1.));}
    else{textureStore(image,pixel,vec4f(0));}
  }`;
  const checked=audited?auditWholeView(program):program;
  const installed=residentMaterial?residentMaterialShader(checked):checked;
  // This entry point consumes a planar Lambertian program all of whose
  // source terms belong to the settled material field. Keep the packet's
  // ordered arithmetic and expose the constant kernel to the GPU compiler.
  const startSheet=installed.indexOf('fn settled(');
  let endSheet=installed.indexOf('{',startSheet)+1,depth=1;
  while(depth){const c=installed[endSheet++];if(c==='{')depth++;else if(c==='}')depth--;}
  const sheet=installed.slice(startSheet,endSheet).replace('fn settled(','fn settledDiffuseSheet(')
    .replace('let nd=i32(basis.z);','let nd=1;')
    .replaceAll('installedAperture(fromField,','fieldRegionAperture(')
    .replaceAll('installedTransmission(fromField,','fieldRegionTransmission(');
  return installed+'\n'+sheet;
}
