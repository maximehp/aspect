// Terminal radiance beyond a transmitting face. Every source and every
// lateral material chart is addressed by the same operand on all lens images.
// A ray at a finite end keeps its original drawing.
import {bundleInExterior,lateralCoverage} from './sphere-pencil-bounds.js';
import {support} from './exterior-source-field.js';
import {dot,minus,plus,times,unit} from './region-geometry.js';

export function exteriorDrawings(transport,shapes,store,apertures,material,work){
  const programs=new Map();
  for(const alternatives of transport.regions.values())for(const region of alternatives){
    if(!region.vacuum || !region.separate || apertures.terms.some(t=>t.light.mirror))continue;
    if(region.groups.some(g=>g.ids.some(id=>shapes[id].nd!==1)))continue;
    const sections=region.groups.flatMap(g=>g.ids.map(id=>{
      const s=shapes[id],k=s.half.indexOf(Math.max(...s.half));
      return {s,k,depth:support(s,region.n,region.gate.c)};
    }));
    // A pair of depth planes bounds each complete rounded core. When their
    // crossings lie between its longitudinal ends, one terminal field owns
    // every intervening slat, source and gap irrespective of their order.
    const bands=[];
    for(const {s,k,depth} of sections){
      const axis=s.v[k],c=dot(axis,s.c),half=s.half[k]+s.r;
      let band=bands.find(b=>b.axis.every((x,j)=>x===axis[j]));
      if(!band){band={axis,tangent:true,scale:1,lo:-Infinity,hi:Infinity,near:Infinity,far:-Infinity};bands.push(band);}
      const along=axis.findIndex(v=>Math.abs(v)===1);
      band.tangent &&= along>=0 && region.n[along]===0 && axis.every((v,i)=>i===along || v===0) &&
        s.v.slice(0,3).every((v,j)=>j===k || v[along]===0);
      band.scale=Math.max(band.scale,...s.c.map(Math.abs),...s.half,...region.gate.c.map(Math.abs));
      band.lo=Math.max(band.lo,c-half);band.hi=Math.min(band.hi,c+half);
      band.near=Math.min(band.near,depth[0]);band.far=Math.max(band.far,depth[1]);
    }
    programs.set(region,{region,bands,sections,central(p,d){
      const v=dot(region.n,d),h=dot(region.n,minus(p,region.gate.c));
      if(!(v>1e-5))return false;
      if(bands.every(b=>{
        const x=dot(b.axis,p),slope=dot(b.axis,d)/v;
        const a=x+(b.near-h)*slope,z=x+(b.far-h)*slope;
        return Math.min(a,z)>b.lo+1e-4 && Math.max(a,z)<b.hi-1e-4;
      }))return true;
      const bundle={p:p.map(x=>[x,x]),d:d.map(x=>[x,x])};
      return bands.every(b=>b.tangent) && sections.every(s=>lateralCoverage(bundle,s));
    },address(){
      if(this.at!==undefined)return this.at;
      const groups=region.groups.map(g=>{
        const s=shapes[g.ids[0]],k=s.half.indexOf(Math.max(...s.half)),u=(k+1)%3,v=(k+2)%3;
        const rows=g.ids.map((id,j)=>{
          const b=shapes[id],laws=[];
          const make=(ax,ay)=>{
            const face=(ax?(1<<u)+(ax<0?8<<u:0):0)+(ay?(1<<v)+(ay<0?8<<v:0):0);
            // All illuminated/front-facing points of this patch have an
            // outward normal in its two-axis cone. Reject only if the entire
            // finite gate lies behind both supporting core planes.
            const visible=region.gate.v.some(p=>{
              const off=minus(p,b.c);
              return (ax && ax*dot(b.v[u],off)>=b.half[u]+b.r-1e-5) ||
                (ay && ay*dot(b.v[v],off)>=b.half[v]+b.r-1e-5);
            });
            if(!visible){work.exteriorHiddenCharts=(work.exteriorHiddenCharts??0)+1;return -1;}
            const n=unit(plus(times(b.v[u],ax),times(b.v[v],ay)));
            // Packed terms for these flat/cylindrical charts depend only on
            // body, feature and source. Their reader takes the true point.
            return material(b,b.c,n,times(n,-1),face);
          };
          for(const [a,c] of [[-1,0],[1,0],[0,-1],[0,1],[-1,-1],[1,-1],[-1,1],[1,1]])laws.push(make(a,c));
          const at=store.intern([laws.slice(0,4),laws.slice(4)]);
          return [g.offsets[j],id,at,0];
        });
        return [store.intern(rows),rows.length,k,g.axis];
      });
      const lights=store.intern(region.lights.map(l=>[l.id,region.sign,0,0]));
      this.at=store.intern([[lights,region.lights.length,groups.length,region.gate.i],...groups]);
      work.exteriorDrawingPrograms=(work.exteriorDrawingPrograms??0)+1;
      return this.at;
    }});
  }
  const spans=new Map();
  return {programs,spans(ball){
    if(!spans.has(ball.i)){
      const ranges=new Map();
      for(const field of transport.responses.get(ball.i)??[]){
        if(programs.has(field.region))for(const [id,span] of field.spans)ranges.set(id,span);
      }
      spans.set(ball.i,ranges);
    }
    return spans.get(ball.i);
  },covers(gate,bundle){
    return (transport.regions.get(gate.i)??[]).some(r=>{
      const program=programs.get(r);return program && bundleInExterior(bundle,r,program.bands,program.sections);
    });
  },terminal(owner,p,d){
    for(const r of transport.regions.get(owner)??[]){
      if(r.accepts(p,d) && programs.get(r)?.central(p,d))return -2-r.gate.i;
    }
  },from(owner,p,d){
    for(const r of transport.regions.get(owner)??[])if(r.accepts(p,d))return programs.get(r);
  }};
}
export const exteriorDrawingWGSL=`
  fn exteriorLimit(base:i32,count:i32,value:f32,after:bool)->i32{
    var lo=0;var hi=count;
    while(lo<hi){let i=(lo+hi)/2;let x=expr[base+i].x;
      if(x<value || (after && x==value)){lo=i+1;}else{hi=i;}}
    return lo;
  }
  fn exteriorGap(chart:i32,id:i32,launch:vec3f)->vec3f{
    if(chart<0){return vec3f(0,0,-1);}
    let center=expr[chart];let delta=launch-center.xyz;
    if(any(abs(delta)>expr[chart+1].xyz)){return vec3f(0,0,-1);}
    for(var j=0;j<i32(center.w);j++){
      let at=chart+2+4*j;let feature=expr[at];
      if(i32(feature.x)!=id){continue;}
      let q=expr[at+1];let e=expr[at+2];let g=q.x+dot(delta,q.yzw);
      let h=expr[at+3];let size=dot(abs(delta),vec3f(1));
      let remainder=min(dot(abs(delta),e.yzw),dot(abs(delta),h.yzw)+h.x*size*size);
      let err=e.x+1.00001*remainder+1e-6*(abs(q.x)+dot(abs(delta),abs(q.yzw)));
      if(abs(g)>err){return vec3f(g,err,feature.y);}
    }
    return vec3f(0,0,-1);
  }
  fn exteriorValue(at:i32,p:vec3f,d:vec3f,chart:i32,launch:vec3f)->vec4f{
    let info=vec4i(expr[at]);let gate=shapes[info.w];
    if(dot(gate.normal.xyz,d)*expr[info.x].y<=1e-8){return vec4f(0,0,0,-1);}
    var light=-1;var best=inf;
    for(var i=0;i<info.y;i++){
      let id=i32(expr[info.x+i].x);let s=shapes[id];let den=dot(s.normal.xyz,d);
      if(abs(den)<1e-9){continue;}let t=dot(s.normal.xyz,s.center.xyz-p)/den;
      if(t<=2e-6 || t>=best){continue;}
      let q=p+t*d;var inside=true;
      for(var j=0;j<4;j++){
        if(dot(q-s.vertices[j].xyz,bank[i32(s.indices.z)+j].xyz)< -2e-7){inside=false;break;}
      }
      if(inside){best=t;light=select(-1,id,den<0.);}
    }
    var body=-1;var material=-1;
    for(var g=0;g<info.z;g++){
      let row=vec4i(expr[at+1+g]);let s=shapes[i32(expr[row.x].y)];
      let k=row.z;let u=(k+1)%3;let v=(k+2)%3;
      let A=s.vertices[u];let B=s.vertices[v];let L=s.vertices[k];
      let o=p-s.center.xyz;let origin=vec2f(dot(A.xyz,o),dot(B.xyz,o));
      let dir=vec2f(dot(A.xyz,d),dot(B.xyz,d));let ds=dot(dir,dir);
      let r=-s.center.w;let core=vec2f(A.w,B.w)-vec2f(r);
      let axis=vec2f(A[row.w],B[row.w]);
      let step=axis.x*dir.y-axis.y*dir.x;
      let moment=origin.x*dir.y-origin.y*dir.x;
      let width=dot(core,abs(dir.yx))+r*sqrt(ds);
      let last=expr[row.x+row.y-1].x;
      let pad=8e-6*(1.+length(o)+last);
      var first=0;var end=row.y;
      if(abs(moment)>width+pad+abs(step)*last){continue;}
      if(row.y>1 && abs(step)>1e-12){
        let m=moment/step;let h=(width+pad)/abs(step);
        first=exteriorLimit(row.x,row.y,m-h,false);end=exteriorLimit(row.x,row.y,m+h,true);
      }
      for(var i=first;i<end;i++){
        let item=expr[row.x+i];let relative=p-shapes[i32(item.y)].center.xyz;
        let xy=vec2f(dot(A.xyz,relative),dot(B.xyz,relative));
        let coord=abs(moment-step*item.x);
        if(coord>width+pad){continue;}
        var tangentGap=vec3f(0,0,-1);
        if(chart>=0 && abs(coord-width)<=pad){
          tangentGap=exteriorGap(chart,i32(item.y),launch);
          if(tangentGap.z>=0. && tangentGap.x>0.){continue;}
        }
        // A longitudinal ray can reach a finite end before this section.
        if(ds<1e-12){return vec4f(0,0,0,-1);}
        let iz=select(1,0,abs(dir.x)>abs(dir.y));
        let mid=-xy[iz]/dir[iz];let span=(core[iz]+r)/abs(dir[iz]);
        var start=mid-span;var stop=mid+span;let jz=1-iz;
        if(dir[jz]!=0.){let m=-xy[jz]/dir[jz];let h=(core[jz]+r)/abs(dir[jz]);
          start=max(start,m-h);stop=min(stop,m+h);}
        else if(abs(xy[jz])>core[jz]+r){continue;}
        if(stop<start-pad || stop<=0.){continue;}
        let vz=dot(L.xyz,d);let z=dot(L.xyz,relative)+(.5*(stop+start))*vz;
        if(abs(z)-.5*(stop-start)*abs(vz)>L.w+pad){continue;}
        if(start<=0.){return vec4f(0,0,0,-1);}
        var t=inf;var law=-1;
        for(var b=0;b<2;b++){
          if(abs(dir[b])<1e-12){continue;}let signB=select(1.,-1.,dir[b]>0.);
          let h=(signB*(core[b]+r)-xy[b])/dir[b];
          if(h>0. && h<t && abs(xy[1-b]+h*dir[1-b])<=core[1-b]){
            law=2*b+i32(signB>0.);t=h;}
        }
        if(law<0){
          for(var j=0;j<4;j++){
            let signs=vec2f(select(-1.,1.,(j&1)!=0),select(-1.,1.,(j&2)!=0));
            // Rebase at the entry to the enclosing transverse rectangle.
            // Only a circular arc of this known section can remain. The
            // small local offset preserves the near-tangent discriminant.
            let a=(xy-signs*core)+dir*start;
            let proj=dot(a,dir);let c=dot(a,a)-r*r;var disc=proj*proj-ds*c;
            if(tangentGap.z==f32(j)){disc= -tangentGap.x*(2.*r*sqrt(ds)+tangentGap.x);}
            if(disc<0.){continue;}
            let root=-proj-select(-sqrt(disc),sqrt(disc),proj>=0.);
            var dt=root/ds;if(tangentGap.z==f32(j)){dt=(-proj-sqrt(disc))/ds;}else if(root!=0.){dt=min(dt,c/root);}
            let h=start+dt;let delta=a+dt*dir;
            if(h>0. && h<t && all(delta*signs>=vec2f(0))){law=4+j;t=h;}
          }
        }
        if(law<0){continue;}
        // The finite rounded box is contained in this extrusion. Its first
        // transverse hit is the finite hit whenever it lies in the core.
        // A later crossing of the end plane cannot precede that hit.
        if(abs(dot(L.xyz,relative)+t*vz)>=L.w-r-pad){return vec4f(0,0,0,-1);}
        let id=i32(item.y);
        if(t<best || (t==best && id<body)){
          best=t;body=id;material=i32(expr[i32(item.z)+law/4][law%4]);
        }
      }
    }
    if(body>=0 && material<0){return vec4f(0,0,0,-1);}
    if(body>=0){let q=p+best*d;return vec4f(settled(body,q,0,-d,material,bodyNormal(shapes[body],q)),1.);}
    if(light>=0){return vec4f(bank[i32(shapes[light].u.w)].xyz,1.);}
    return vec4f(0,0,0,1);
  }`;
