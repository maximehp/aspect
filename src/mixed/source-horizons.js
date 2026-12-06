// For a flat receiver with an axial material normal, both diffuse horizon
// cuts have fixed x,y coefficients. Only the float32 normal distance to
// the emitter can change. Compile the complete set of representable
// distances on a surface enclosure, including the almost coincident fifth
// vertex made by the second cut on some devices.
const word=new DataView(new ArrayBuffer(4));
function order(z){
  word.setFloat32(0,z);const v=word.getUint32(0);
  return (v&0x80000000) ? (~v>>>0) : ((v^0x80000000)>>>0);
}
function value(v){
  word.setUint32(0,v>=0x80000000 ? (v^0x80000000)>>>0 : ~v>>>0);
  return word.getFloat32(0);
}
export function compileSourceHorizons(shapes,paths,root,put,data) {
  const cache=new Map(),groups=[];
  const headers=shapes.flatMap(()=>paths.map(()=>put(-1,-1,0,0)));
  data[4*root+3]=headers[0];
  for(const r of shapes){
    const k=r.n.findIndex((v,i)=>Math.abs(v)===1&&r.n.every((x,j)=>i===j||x===0));
    if(r.r || r.nd!==1 || k<0 || r.lo[k]!==r.hi[k])continue;
    const guard=.00002*Math.max(1,Math.abs(r.c[k]));
    for(const [j,path]of paths.entries()){
      if(path.mirror>=0)continue;
      const lamp=shapes[path.lamp];
      for(let side=0;side<2;side++){
        const sign=(1-2*side)*r.n[k];
        const a=sign*Math.fround(lamp.v[1][k]-lamp.v[0][k])/2,b=sign*Math.fround(lamp.v[3][k]-lamp.v[0][k])/2;
        const span=Math.abs(a)+Math.abs(b);
        const z=[-guard,guard].map(t=>Math.fround(sign*(lamp.c[k]-Math.fround(r.c[k]+t)))).sort((x,y)=>x-y);
        const margin=1e-6*(1+span+Math.max(...z.map(Math.abs)));
        const mode=z[0]>span+margin?1:z[1]<-span-margin?0:-1;
        const start=order(z[0]),count=order(z[1])-start+1;
        if(mode<0 && (count>4096 || count<=0))continue;
        const key=[a,b,...z,mode].join();
        let at=cache.get(key);
        if(at===undefined){
          at=put(z[0],z[1],mode,-1);cache.set(key,at);
          if(mode<0)groups.push({at,start,count,a,b});
        }
        data[4*headers[r.i*paths.length+j]+side]=at;
      }
    }
  }
  const offset=data.length/4;
  for(const {at,start,count,a,b}of groups){
    data[4*at+3]=data.length/4;
    for(let i=0;i<count;i++){put(a,b,value(start+i),-1);for(let j=0;j<4;j++)put(0,0,0,0);}
  }
  return {groups:groups.length,descriptors:cache.size,offset,count:(data.length/4-offset)/5};
}
export function horizonLookup(root,paths){
  return `fn horizonOrder(z:f32)->u32{let v=bitcast<u32>(z);return select(~v,v^0x80000000u,(v&0x80000000u)==0u);}
  fn preparedHorizon(l:Light,p:vec3f,n:vec3f,owner:i32,path:i32,base:ptr<function,Poly>)->bool{
    if(owner<0 || path<0){return false;}let shape=shapes[owner];
    let header=i32(zones[${root}].w)+owner*${paths}+path;
    let at=i32(zones[header][i32(dot(n,shape.normal.xyz)<0.)]);if(at<0){return false;}
    let h=zones[at];let z=dot(n,l.c-p);if(z<h.x || z>h.y){return false;}
    if(h.z>=0.){if(h.z==0.){(*base).n=0;}return true;}
    let row=i32(h.w)+5*i32(horizonOrder(z)-horizonOrder(h.x));
    let coeff=zones[row];if(coeff.w<0. || coeff.z!=z){return false;}
    (*base).n=i32(coeff.w);
    for(var i=0;i<(*base).n;i++){let q=zones[row+1+i/2];(*base).p[i]=select(q.xy,q.zw,(i&1)!=0);}
    return true;
  }`;
}
export function prepareSourceHorizons(device,buffer,words,range,source){
  if(!range?.count)return Promise.resolve();
  const begin=source.indexOf('struct Poly {'),end=source.indexOf('struct Light',begin);
  if(begin<0 || end<0)throw Error('Missing source polygon arithmetic');
  const code=source.slice(begin,end)+`
    @group(0) @binding(0) var<storage,read_write> dst:array<vec4f>;
    @compute @workgroup_size(32) fn prepareHorizon(@builtin(global_invocation_id) id:vec3u){
      if(id.x>=${range.count}u){return;}
      let k=${range.offset}u+5u*id.x;let plane=dst[k].xyz;var poly=square();
      cut(&poly,plane);cut(&poly,plane);dst[k].w=f32(poly.n);
      for(var i=0;i<poly.n;i+=2){
        let a=poly.p[i];let b=poly.p[min(i+1,poly.n-1)];dst[k+1u+u32(i/2)]=vec4f(a,b);
      }
    }`;
  const pipeline=device.createComputePipeline({layout:'auto',compute:{module:device.createShaderModule({code}),entryPoint:'prepareHorizon'}});
  const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries:[{binding:0,resource:{buffer}}]});
  const size=range.count*5*16;
  const read=device.createBuffer({size,usage:GPUBufferUsage.COPY_DST|GPUBufferUsage.MAP_READ});
  const enc=device.createCommandEncoder(),pass=enc.beginComputePass();
  pass.setPipeline(pipeline);pass.setBindGroup(0,group);pass.dispatchWorkgroups(Math.ceil(range.count/32));pass.end();
  enc.copyBufferToBuffer(buffer,range.offset*16,read,0,size);device.queue.submit([enc.finish()]);
  return read.mapAsync(GPUMapMode.READ).then(()=>{
    words.set(new Float32Array(read.getMappedRange()),4*range.offset);
    read.unmap();
  }).finally(()=>read.destroy());
}
