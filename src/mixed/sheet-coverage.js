// Only the projection depends on the eye. Include both physical and unfolded
// edges so that a reflected silhouette crossing a pixel receives its area.
export function sheetEdges(field){
  const mirror=field.faces.find(s=>s.kind===1 || s.kind===4),keys=new Set(),rows=[];
  function edge(a,b){
    const key=[a.join(),b.join()].sort().join('/');if(keys.has(key))return;
    keys.add(key);rows.push(...a,0,...b,0);
  }
  for(const s of field.faces)for(let i=0;i<4;i++){
    const a=s.v[i],b=s.v[(i+1)%4];edge(a,b);
    if(mirror && s.z!==mirror.z){
      const fold=p=>p.map((v,k)=>k===field.axis?2*mirror.z-v:v);edge(fold(a),fold(b));
    }
  }
  return new Float32Array(rows);
}
export const projectSheetEdges=`
  @group(0) @binding(0) var<storage,read> edges:array<vec4f>;
  struct CoverageCamera {view:array<vec4f,11>,eye:vec4f,right:vec4f,down:vec4f,forward:vec4f}
  @group(0) @binding(1) var<uniform> camera:CoverageCamera;
  @group(0) @binding(2) var<storage,read_write> coverage:array<vec4f>;
  fn clipPoint(p:vec3f)->vec3f{
    let q=p-camera.eye.xyz;return vec3f(dot(q,camera.right.xyz),dot(q,camera.down.xyz),dot(q,camera.forward.xyz));
  }
  @compute @workgroup_size(64) fn projectEdges(@builtin(global_invocation_id) i:vec3u){
    if(i.x>=arrayLength(&coverage)){return;}
    let a=clipPoint(edges[2u*i.x].xyz);let b=clipPoint(edges[2u*i.x+1u].xyz);
    var l=0.;var h=1.;
    for(var k=0;k<4;k++){
      let sign=select(-1.,1.,k%2==1);let u=a.z+sign*a[k/2];let v=b.z+sign*b[k/2];
      if(u<0. && v<0.){h= -1.;break;}
      if(u<0.){l=max(l,u/(u-v));}else if(v<0.){h=min(h,u/(u-v));}
    }
    if(l>=h){coverage[i.x]=vec4f(-4);return;}
    let q=mix(a,b,l);let r=mix(a,b,h);
    coverage[i.x]=vec4f(q.xy/max(q.z,1e-20),r.xy/max(r.z,1e-20));
  }`;

// Within a pixel all hard boundaries are straight. Between consecutive
// boundary intersections, vertical order is fixed and strip height is affine.
// Its midpoint gives the exact area weight, even for a subpixel sliver.
export function sheetFootprint(charge,audited){return `
  @group(0) @binding(6) var<storage,read> projected:array<vec4f>;
  var<workgroup> nearby:array<u32,128>;var<workgroup> total:atomic<u32>;
  fn sampleField(pixel:vec2f)->vec3f{
    let film=pixel-vec2f(view.size.xy)*.5;
    return fieldRay(view.eye.xyz,normalize(view.forward.xyz+film.x*view.right.xyz-film.y*view.up.xyz));
  }
  fn average(p:vec2f)->vec3f{
    // The remaining diffuse response is smooth within the footprint. Use
    // four-point quadrature on small films and midpoint on submilliradian pixels.
    if(max(length(view.right.xyz),length(view.up.xyz))<.001){return sampleField(p+.5);}
    return .25*(sampleField(p+vec2f(.25))+sampleField(p+vec2f(.75,.25))+sampleField(p+vec2f(.25,.75))+sampleField(p+vec2f(.75)));
  }
  fn integrate(p:vec2f,count:u32)->vec3f{
    var lines:array<vec3f,8>;var n=0u;let size=vec2f(view.size.xy);
    for(var j=0u;j<count;j++){
      let i=select(j,nearby[min(j,127u)],count<=128u);let edge=projected[i];
      let a=(edge.xy+1.)*(.5*size)-p;let b=(edge.zw+1.)*(.5*size)-p;
      if(any(max(a,b)<=vec2f(0)) || any(min(a,b)>=vec2f(1))){continue;}
      let d=b-a;let scale=max(abs(d.x),abs(d.y));if(scale<=1e-9){continue;}
      var l=vec3f(-d.y,d.x,d.y*a.x-d.x*a.y)/scale;
      if(l.x<0. || (l.x==0. && l.y<0.)){l= -l;}
      let low=l.z+min(l.x,0.)+min(l.y,0.);let high=l.z+max(l.x,0.)+max(l.y,0.);
      if(low>=0. || high<=0.){continue;}
      var duplicate=false;for(var h=0u;h<n;h++){duplicate=duplicate || all(abs(l-lines[h])<vec3f(.000001));}
      if(duplicate){continue;}
      if(n==8u){
        ${charge('coverageFallbacks')}var sum=vec3f(0);
        for(var h=0u;h<64u;h++){sum+=sampleField(p+(vec2f(f32(h%8u),f32(h/8u))+.5)/8.);}return sum/64.;
      }lines[n]=l;n++;
    }
    if(n==0u){return average(p);}
    var xs:array<f32,46>;var nx=2u;xs[1]=1.;
    for(var i=0u;i<n;i++){
      let l=lines[i];if(l.x!=0.){for(var h=0;h<=1;h++){
        let x= -(l.z+f32(h)*l.y)/l.x;if(x>0. && x<1.){xs[nx]=x;nx++;}
      }}
      for(var j=0u;j<i;j++){
        let a=lines[j];let det=l.x*a.y-l.y*a.x;if(det==0.){continue;}
        let q=vec2f(l.y*a.z-l.z*a.y,l.z*a.x-l.x*a.z)/det;
        if(all(q>vec2f(0)) && all(q<vec2f(1))){xs[nx]=q.x;nx++;}
      }
    }
    for(var i=1u;i<nx;i++){let x=xs[i];var j=i;while(j>0 && xs[j-1u]>x){xs[j]=xs[j-1u];j--;}xs[j]=x;}
    var sum=vec3f(0);
    for(var i=1u;i<nx;i++){
      let dx=xs[i]-xs[i-1u];if(dx<=0.){continue;}
      let x=.5*(xs[i]+xs[i-1u]);var ys:array<f32,10>;var ny=1u;
      for(var j=0u;j<n;j++){
        let l=lines[j];if(l.y==0.){continue;}let y= -(l.z+l.x*x)/l.y;
        if(y<=0. || y>=1.){continue;}var h=ny;while(h>0 && ys[h-1u]>y){ys[h]=ys[h-1u];h--;}ys[h]=y;ny++;
      }ys[ny]=1.;
      for(var j=1u;j<=ny;j++){
        let dy=ys[j]-ys[j-1u];if(dy<=0.){continue;}
        ${charge('coverageStrips')}sum+=dx*dy*sampleField(p+vec2f(x,.5*(ys[j]+ys[j-1u])));
      }
    }return sum;
  }
  @compute @workgroup_size(8,8) fn draw(@builtin(global_invocation_id) at:vec3u,@builtin(local_invocation_index) local:u32,
    @builtin(workgroup_id) tile:vec3u){
    if(local==0){atomicStore(&total,0u);}workgroupBarrier();
    let size=vec2f(view.size.xy);let lo=2.*vec2f(tile.xy*8u)/size-1.;let hi=lo+16./size;
    for(var i=local;i<arrayLength(&projected);i+=64u){
      let e=projected[i];
      if(all(min(e.xy,e.zw)<=hi) && all(max(e.xy,e.zw)>=lo)){
        let k=atomicAdd(&total,1u);if(k<128u){nearby[k]=i;}
      }
    }
    workgroupBarrier();
    let n=atomicLoad(&total);
    if(local==0u && n<=128u){
      // Stable order for coincident projected edges and floating-point sums.
      for(var i=1u;i<n;i++){let v=nearby[i];var j=i;
        while(j>0u && nearby[j-1u]>v){nearby[j]=nearby[j-1u];j--;}nearby[j]=v;
      }
    }
    workgroupBarrier();if(any(at.xy>=view.size.xy)){return;}
    ${audited?'bucket=(at.y*view.size.x+at.x)%256u;':''}
    let k=atomicLoad(&total);let count=select(arrayLength(&projected),k,k<=128u);
    textureStore(image,at.xy,vec4f(quantizeToF16(integrate(vec2f(at.xy),count)),1.));
  }`;}
