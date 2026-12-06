import {compileLineSweep} from './dust-line-sweep.js';
import {compileEndpointRegions} from './dust-endpoint-regions.js';
// The oriented lines meeting a tetrahedron face form a convex cone in
// Plücker line coordinates. The six edge planes bound every cone. Their
// sign cells select the two physical faces or the empty drawing domain.
// Store the projection of these geometric regions once with the medium.
// An uncertain float32 edge or parallel ownership uses the packet law.
const cross=(a,b)=>a.map((_,k)=>a[(k+1)%3]*b[(k+2)%3]-a[(k+2)%3]*b[(k+1)%3]);
export function compileDustLineRegions(bank,layout,put,data) {
  const root=put(0,0,0,0);
  const heads=Array.from({length:layout?.mediumCount??0},()=>put(-1,0,0,0));
  if(!heads.some((_,j)=>bank[4*(bank[4*(layout.mediumBase+j)]+4)]>0))return root;
  const cases=[];
  for(let code=0;code<64;code++){
    const mask=[0,0,0,0];let k=0;
    for(let i=0;i<3;i++)for(let j=i+1;j<4;j++,k++)mask[(code>>k)&1?i:j]++;
    const entry=mask.indexOf(0),exit=mask.indexOf(3);
    cases.push(entry>=0&&exit>=0?entry+4*exit:-1);
  }
  data[4*root]=data.length/4;
  for(let i=0;i<64;i+=4)put(...cases.slice(i,i+4));
  // In the rounding band separate just the adjacent candidate faces.
  // Hash-cons the finite decision programs across all direction sectors
  // and sign cells. Original rounded depths agree at the common boundary.
  const partial=[],nodes=[],intern=new Map();
  function resolve(lower,upper){
    const low=lower.length>1,options=low?lower:upper;
    if(options.length<2)return 1+(lower[0]??-1)+5*(1+(upper[0]??-1));
    const [i,j,...rest]=options;
    const child=w=>low?resolve([w,...rest],upper):resolve(lower,[w,...rest]);
    const left=child(low?i:j),right=child(low?j:i);
    const key=[i,j,left,right].join();
    if(!intern.has(key)){intern.set(key,-1-nodes.length);nodes.push([i,j,left,right]);}
    return intern.get(key);
  }
  // Only faces with slopes of the same non-parallel sign compete for
  // the same endpoint. A sector with one such pair needs three entries.
  data[4*root+1]=data.length/4;
  const dirs=Array.from({length:81},()=>{const h=put(0,0,0,0);put(0,0,0,0);return h;});
  for(let sector=0;sector<dirs.length;sector++){
    let bits=sector;
    const g=[0,1,2,3].map(()=>{const sign=bits%3;bits=Math.floor(bits/3);return sign;});
    const powers=[];let length=1;
    for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
      const used=g[i]!==2 && g[i]===g[j];powers.push(used?length:0);if(used)length*=3;
    }
    const at=4*dirs[sector];data[at]=data.length/4;
    for(let k=0;k<6;k++)data[at+1+k]=powers[k];
    partial.length=0;
    for(let code=0;code<length;code++){
      const lower=g.map(s=>s===1),upper=g.map(s=>s===0);let k=0;
      for(let i=0;i<3;i++)for(let j=i+1;j<4;j++,k++){
        if(!powers[k])continue;const d=Math.floor(code/powers[k])%3;if(d===2)continue;
        if(g[i]===1)lower[d===1?i:j]=false;
        else upper[d===1?j:i]=false;
      }
      partial.push(resolve([0,1,2,3].filter(i=>lower[i]),[0,1,2,3].filter(i=>upper[i])));
    }
    for(let k=0;k<partial.length;k+=4)put(...[0,1,2,3].map(i=>partial[k+i]??0));
  }
  data[4*root+2]=data.length/4;
  for(const n of nodes)put(...n);
  for(let j=0;j<heads.length;j++){
    const base=bank[4*(layout.mediumBase+j)],count=bank[4*(base+4)],tree=bank[4*(base+4)+1];
    if(!count)continue;
    data[4*heads[j]+1]=compileEndpointRegions(bank,tree,count,put,data);
    data[4*heads[j]+2]=compileLineSweep(bank,tree,count,put,data);
    const addresses=Array.from({length:Math.ceil(count/4)},()=>put(-1,-1,-1,-1));
    data[4*heads[j]]=addresses[0];
    for(let k=0;k<count;k++){
      const node=tree+2*k,offset=bank[4*(node+1)+3];
      if(offset<0)continue;
      const grad=[1,2,3,4].map(n=>Array.from(bank.slice(4*(offset+n),4*(offset+n)+3)));
      const mag=grad.map(v=>v.reduce((s,x)=>s+Math.abs(x),0));
      const start=data.length/4;
      data[4*addresses[0]+k]=start;
      for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
        const row=cross(grad[i],grad[j]);
        put(...row,0.000006*(1+mag[i]*mag[j]+mag[i]+mag[j]));
      }
      put(...mag);
    }
  }
  return root;
}
export const dustLineShader=`
fn lineDustFaces(medium:i32,leaf:i32,tree:i32,offset:i32,p:vec3f,d:vec3f)->vec2i{
  let root=i32(viewRegions[0].w);
  let directory=i32(viewRegions[root+1+medium].x);let cell=(leaf-tree)/2;
  let addr=i32(viewRegions[directory+cell/4][cell%4]);
  let delta=p-bank[offset].xyz;let moment=cross(delta,d);
  let parallel=viewRegions[addr+6]*.0000006;
  var sector=0;var power=1;var tangent=false;var slope:vec4f;
  for(var j=0;j<4;j++){
    let v=bank[offset+1+j].xyz;let g=dot(v,d);slope[j]=g;var digit=i32(g>0.);
    if(abs(g)<=parallel[j]){
      let mag=max(abs(v.x),max(abs(v.y),abs(v.z)));
      if(abs(g)<1e-7*mag){
        let z=dot(v,delta)+f32(j==0);
        let leading=select(select(v.z,v.y,abs(v.y)>1e-6*mag),v.x,abs(v.x)>1e-6*mag);
        if(z< -2e-7*mag || (abs(z)<=2e-7*mag && leading<0.)){return vec2i(-4);}
        digit=2;tangent=true;
      }
    }
    sector+=power*digit;power*=3;
  }
  let dir=i32(viewRegions[root].y)+2*sector;let u=vec4i(viewRegions[dir]);let v=vec4i(viewRegions[dir+1]);
  let powers=array<i32,6>(u.y,u.z,u.w,v.x,v.y,v.z);
  var code=0;var ternary=0;var uncertain=false;let scale=1.+dot(abs(delta),vec3f(1));
  for(var k=0;k<6;k++){
    let edge=viewRegions[addr+k];var s=dot(edge.xyz,moment);
    if(k<3){s+=dot(bank[offset+2+k].xyz,d);}
    let close=abs(s)<=edge.w*scale;uncertain=uncertain || close;
    ternary+=powers[k]*select(i32(s>0.),2,close);
    code|=i32(s>0.)<<u32(k);
  }
  if(uncertain||tangent){
    let slot=ternary;let base=u.x;
    var pair=i32(viewRegions[base+slot/4][slot%4]);
    while(pair<0){
      let term=vec4i(viewRegions[i32(viewRegions[root].z)-1-pair]);
      let i=term.x;let j=term.y;
      let ti=-(dot(bank[offset+1+i].xyz,delta)+f32(i==0))/slope[i];
      let tj=-(dot(bank[offset+1+j].xyz,delta)+f32(j==0))/slope[j];
      pair=select(term.z,term.w,ti<=tj);
    }
    return vec2i(pair%5-1,pair/5-1);
  }
  let start=i32(viewRegions[root].x);let result=i32(viewRegions[start+code/4][code%4]);
  if(result<0){return vec2i(-4);}
  return vec2i(result%4,result/4);
}`;
