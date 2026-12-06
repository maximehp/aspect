// Hash the authored expressions, including their dependencies. Different math
// libraries can round a generated trigonometric vertex one ULP apart.
const sharedSources=['./scene.js','./geometry-field.js','../mesh/triangle-tree.js','./pour.js','../../water-study/pool-stroke.js','../../water-study/flow-specimen.js','./settings.js'];
const scenerySources={snowmelt:'./snowmelt.js',harbour:'./signal-harbour.js',oculus:'./oculus-court.js'};
export async function packetKey(readSource,offset,angle,setup,setting='pool'){
  const sources=setting==='pool'?sharedSources:[...sharedSources,'./landscape-mesh.js',scenerySources[setting]];
  const contents=await Promise.all(sources.map(name=>readSource(new URL(name,import.meta.url))));
  const bytes=new TextEncoder().encode(JSON.stringify([contents,offset,angle,setup,48,setting]));
  const digest=await crypto.subtle.digest('SHA-256',bytes);
  return Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,'0')).join('');
}
export function unpack(buffer,key){
  const length=new DataView(buffer).getUint32(0,true);
  const info=JSON.parse(new TextDecoder().decode(new Uint8Array(buffer,4,length)));
  const start=4+Math.ceil(length/4)*4;
  if(info.key!==key||buffer.byteLength!==start+4*(info.treeWords+info.triangleWords))throw Error('Pool packet mismatch');
  const tree=new Float32Array(buffer,start,info.treeWords).slice();
  const triangles=new Float32Array(buffer,start+info.treeWords*4,info.triangleWords).slice();
  return {tree,triangles,roots:info.roots,equilibrium:info.equilibrium};
}
