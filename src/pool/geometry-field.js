// Threaded triangle BVHs serve camera, shadow and secondary rays. The diffuse
// transfer operator is assembled once in object space and settled for each sun.
import {buildTriangleTree} from '../mesh/triangle-tree.js';
import {poolGeometry,paddle,cork} from './scene.js';
import {waterSettings} from './settings.js';

const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const add=(a,b,t=1)=>a.map((v,i)=>v+t*b[i]);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>a.map(v=>v/(Math.hypot(...a)||1));
export const {sunlight,absorption,skyLow,skyHigh}=waterSettings.pool;
export function sunDirection(angle,height=waterSettings.pool.sunHeight) {
  const t=angle*Math.PI/180;
  return norm([Math.sin(t),height,Math.cos(t)]);
}
export function compilePoolGeometry(offset=0,directions=48,pourSetup='off',setting=waterSettings.pool) {
  const {materials,sunlight,absorption,skyLow,skyHigh}=setting;
  const sky=d=>skyLow.map((a,i)=>a+(skyHigh[i]-a)*Math.sqrt(Math.max(0,d[1])));
  const {triangles,tree,first,roots,trace}=buildTriangleTree(poolGeometry(offset,pourSetup,setting.surround));
  const work={transferIntegrations:0,equilibriumSolves:0};
  // Linear finite elements on each connected coplanar material face. Direct
  // light remains a point query. Register indirect supply on both sides, with
  // the identical three basis functions used for subsequent transport.
  const points=[],keys=new Map();
  triangles.forEach((t,i)=>{
    const group=i<first[1]?0:i<first[2]?1:2;
    const origin=[[0,0,0],paddle.origin,[cork.x,0,cork.z]][group];
    t.ids=[0,1].map(side=>{
      const n=t.normal.map(v=>side?-v:v);
      return [t.a,t.b,t.c].map(vertex=>{
        const key=[group,t.mat,...vertex,...n].map(v=>Math.round(v*1e6)).join('/');
        if(!keys.has(key)){
          keys.set(key,points.length);points.push({p:add(vertex,origin),n,mat:t.mat,inward:[0,0,0]});
        }
        const id=keys.get(key),delta=sub(t.center,vertex),point=points[id];
        // Move the registration point into its own face at strict contacts.
        // The angular directions are independent of triangulation and pixels.
        point.inward=add(point.inward,norm(delta),Math.min(.028,Math.hypot(...delta)/4));
        return id;
      });
    });
  });
  const count=points.length,skySupply=new Float32Array(count*3),rows=[];
  for(let i=0;i<count;i++){
    const {p,n,inward}=points[i],origin=add(add(p,inward),n,.0006);
    const u=norm(cross(n,Math.abs(n[1])<.9?[0,1,0]:[1,0,0])),v=cross(n,u);
    const row=new Map();
    for(let j=0;j<directions;j++){
      const r=Math.sqrt((j+.5)/directions),a=j*2.399963229728653;
      const d=n.map((s,k)=>s*Math.sqrt(1-r*r)+r*(Math.cos(a)*u[k]+Math.sin(a)*v[k]));
      const h=trace(origin,d);
      if(h.owner>=0){
        triangles[h.owner].ids[h.side].forEach((id,k)=>{
          row.set(id,(row.get(id)??0)+h.bary[k]/directions);
        });
      }else if(d[1]>0){
        const s=sky(d);for(let k=0;k<3;k++)skySupply[3*i+k]+=s[k]/directions;
      }
    }
    rows.push(Array.from(row));work.transferIntegrations+=directions;
  }
  const field=new Float32Array(3*count);
  function settle(sun) {
    const direct=new Float32Array(field.length),prev=new Float64Array(field.length);
    for(let i=0;i<count;i++){
      const {p:corner,n,inward}=points[i],p=add(corner,inward);
      const wet=p[1]<-.001 && p[0]>=0 && p[2]>=0 && p[0]<=paddle.length && p[2]<=paddle.width, d=wet?[sun[0]/1.333,Math.sqrt(1-(1-sun[1]**2)/1.333**2),sun[2]/1.333]:sun;
      const mu=Math.max(0,dot(n,d));
      if(mu && trace(add(p,n,.001),d).owner<0)for(let k=0;k<3;k++)
        direct[3*i+k]=sunlight[k]*mu*(wet?.975*Math.exp(p[1]*absorption[k]/d[1]):1);
    }
    let residual=Infinity,iterations=0;
    while(residual>2e-5 && iterations<100){
      residual=0;
      for(let i=0;i<count;i++){
        const index=3*i;
        for(let k=0;k<3;k++)field[index+k]=skySupply[index+k];
        for(const [other,weight] of rows[i])for(let k=0;k<3;k++)field[index+k]+=weight*prev[3*other+k];
      }
      for(let i=0;i<count;i++)for(let k=0;k<3;k++){
        const next=materials[points[i].mat].rgb[k]*(field[3*i+k]+direct[3*i+k]);
        residual=Math.max(residual,Math.abs(next-prev[3*i+k]));prev[3*i+k]=next;
      }
      iterations++;
    }
    work.equilibriumSolves++;
    return {iterations,residual,coordinates:count};
  }
  function pack(){
    const data=new Float32Array(36*triangles.length);
    triangles.forEach((t,i)=>{
      data.set([...t.a,t.mat,...t.e,0,...t.f,0],36*i);
      t.ids.flat().forEach((id,k)=>data.set(field.subarray(3*id,3*id+3),36*i+12+k*4));
    });
    return data;
  }
  return {tree,roots,triangles,field,pack,trace,settle,work};
}
