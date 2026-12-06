// Filter a prepared visible emitter image by a pixel-sized box. The optical
// boundaries, their winding and extinction operands are fixed by the pose.
import {minus,dot,cross,times} from './region-geometry.js';

export function emitterProjection(regions,paths,shapes,basis,store,work){
  const patches=[],{read,put}=store;
  const direct=new Set(paths.filter(p=>!p.mirror && !p.gate).map(p=>p.lamp.i));
  let emitted=false;
  for(const r of regions){
    const owner=read(r.program,1);if(!shapes[owner]?.emissive)continue;
    const base=read(r.program,0)<0?read(r.program,2):r.program,root=read(base+1,0);
    if((read(root+1,2)%2)!==0)continue;
    emitted=true;
    if(!direct.has(owner))continue;
    const poly=r.poly,lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];let area=0;
    for(let i=0;i<poly.length;i++){
      const p=poly[i],q=poly[(i+1)%poly.length];area+=p[0]*q[1]-p[1]*q[0];
      for(let k=0;k<2;k++){lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);}
    }
    if(area===0)continue;
    patches.push({poly:area>0?poly:poly.slice().reverse(),owner,air:read(root,3),lo,hi});
  }
  if(!emitted)return -1;
  const supports=[];
  for(const lamp of new Set(paths.filter(p=>!p.mirror).map(p=>p.lamp))){
    if(dot(lamp.n,minus(basis.p,lamp.c))<=0)continue;
    supports.push(lamp.v.map((a,k)=>{
      const plane=times(cross(minus(a,basis.p),minus(lamp.v[(k+1)%4],basis.p)),-1);
      return [dot(plane,basis.r),dot(plane,basis.v),dot(plane,basis.d),0];
    }));
  }
  if(!supports.length)return -1;
  const bounds=put(supports.length,0,0,0);
  for(const lamp of supports)for(const s of lamp)put(...s);
  const tree=[];
  function add(items){
    if(!items.length)return;
    const lo=[Infinity,Infinity],hi=[-Infinity,-Infinity];
    for(const p of items)for(let k=0;k<2;k++){lo[k]=Math.min(lo[k],p.lo[k]);hi[k]=Math.max(hi[k],p.hi[k]);}
    const node={lo,hi,patch:items.length===1?items[0]:null};tree.push(node);
    if(!node.patch){
      const k=Number(hi[1]-lo[1]>hi[0]-lo[0]);
      items.sort((a,b)=>(a.lo[k]+a.hi[k])-(b.lo[k]+b.hi[k]));
      const mid=items.length>>1;add(items.slice(0,mid));add(items.slice(mid));
    }
    node.end=tree.length;
  }
  add(patches);
  const address=put(bounds,tree.length,0,0);
  const nodes=tree.map(node=>{put(...node.lo,...node.hi);return put(node.end,-1,0,0);});
  for(let i=0;i<tree.length;i++){
    const p=tree[i].patch;if(!p)continue;
    const at=put(p.owner,p.air,p.poly.length,0);
    for(let j=0;j<p.poly.length;j++)put(...p.poly[j],...p.poly[(j+1)%p.poly.length]);
    store.data[4*nodes[i]+1]=at;
  }
  work.primaryEmitterPatches=patches.length;work.finiteSourceFootprints=supports.length;
  return address;
}

export const emitterProjectionShader=`
  fn emitterPixelCoverage(pixel:vec2u,mixedOwner:bool)->bool{
    let at=i32(expr[0].z);if(at<0){return false;}
    let bounds=i32(expr[at].x);let step=1./vec2f(view.size.xy);
    let center=(2.*vec2f(pixel)+1.)*step-1.;
    for(var i=0;i<i32(expr[bounds].x);i++){
      var full=true;var outside=false;
      for(var j=0;j<4;j++){
        let line=expr[bounds+1+4*i+j].xyz;
        let z=dot(line.xy,center)+line.z;let h=dot(abs(line.xy),step);
        outside=outside || z+h<0.;full=full && z-h>=0.;
      }
      if(!outside && (!full || mixedOwner)){return true;}
    }return false;
  }
  // Integral of clamp(x,0,1) along an edge, restricted to the vertical
  // extent of the pixel. The closed oriented boundary gives its exact area.
  fn pixelEdge(a:vec2f,b:vec2f)->f32{
    let d=b-a;if(d.y==0.){return 0.;}
    let t=clamp(vec2f(-a.y,1.-a.y)/d.y,vec2f(0),vec2f(1));
    let l=min(t.x,t.y);let h=max(t.x,t.y);
    if(l>=h){return 0.;}
    let u=a.x+d.x*l;let v=a.x+d.x*h;let lo=min(u,v);let hi=max(u,v);
    var avg=clamp(.5*(u+v),0.,1.);
    if(lo<1. && hi>0. && hi-lo>1e-6){
      let x=clamp(lo,0.,1.);let y=clamp(hi,0.,1.);
      avg=(.5*(y-x)*(y+x)+max(0.,hi-max(1.,lo)))/(hi-lo);
    }
    return (h-l)*d.y*avg;
  }
  fn finiteEmitterSupply(pixel:vec2u,d:vec3f)->vec3f{
    let at=i32(expr[0].z);let scale=.5*vec2f(view.size.xy);let origin=vec2f(pixel);
    var result=vec3f(0);
    for(var i=0;i<i32(expr[at].y);){
      let box=expr[at+1+2*i];let cell=vec2i(expr[at+2+2*i].xy);
      if(any((box.zw+1.)*scale<origin) || any((box.xy+1.)*scale>origin+1.)){i=cell.x;continue;}
      i++;if(cell.y<0){continue;}
      let h=vec3i(expr[cell.y].xyz);var area=0.;
      for(var j=0;j<h.z;j++){
        let edge=expr[cell.y+1+j];area+=pixelEdge((edge.xy+1.)*scale-origin,(edge.zw+1.)*scale-origin);
      }
      let lamp=shapes[h.x];let len=dot(lamp.normal.xyz,lamp.center.xyz-view.eye.xyz)/dot(lamp.normal.xyz,d);
      result+=clamp(area,0.,1.)*bank[i32(lamp.u.w)].xyz*regionTransmission(h.y,view.eye.xyz,d,max(len,0.));
    }return result;
  }`;
