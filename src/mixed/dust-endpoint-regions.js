import {lineSweepShader} from './dust-line-sweep.js';
// Overlay the donors' coordinate intervals once in the medium's own frame.
// The six endpoints of a directed chord select six precomputed sets of donors.
// Their intersection excludes entire groups before any donor interval is read.
export function compileEndpointRegions(bank,tree,count,put,data) {
  const directory=Array.from({length:6},()=>put(0,0,0,0));
  const stride=Math.ceil(count/64),allSets=new Map();
  function save(bits){
    const key=bits.join(',');
    if(allSets.has(key))return allSets.get(key);
    const at=data.length/4;
    for(let j=0;j<bits.length;j+=4)put(bits[j],bits[j+1],bits[j+2],bits[j+3]);
    allSets.set(key,at);return at;
  }
  for(let i=0;i<6;i++){
    const axis=i%3,upper=i>=3,events=new Map();
    for(let n=0;n<count;n++){
      const node=tree+2*n;
      if(bank[4*(node+1)+3]<0)continue;
      const key=upper?-bank[4*(node+1)+axis]:bank[4*node+axis];
      if(!events.has(key))events.set(key,[]);
      events.get(key).push(n);
    }
    const ordered=[...events.keys()].sort((a,b)=>a-b);
    const bits=new Uint16Array(4*stride);
    const empty=save(bits),rows=ordered.map(key=>put(key,0,0,0));
    for(let j=0;j<ordered.length;j++){
      for(const n of events.get(ordered[j]))bits[n>>>4]|=1<<(n%16);
      data[4*rows[j]+1]=save(bits);
    }
    const at=4*directory[i];data[at]=rows[0]??-1;data[at+1]=rows.length;data[at+2]=empty;
  }
  const minimum=[Infinity,Infinity,Infinity],magnitude=[0,0,0];
  for(let i=0;i<count;i++){
    const off=4*(tree+2*i);if(bank[off+7]<0)continue;
    for(let k=0;k<3;k++){
      minimum[k]=Math.min(minimum[k],bank[off+4+k]-bank[off+k]);
      magnitude[k]=Math.max(magnitude[k],Math.abs(bank[off+k]),Math.abs(bank[off+4+k]));
    }
  }
  data[4*directory[0]+3]=data.length/4;put(...minimum,0);put(...magnitude,0);
  return directory[0];
}
// Keep the original optical accumulation order. A group word names exactly
// the rows present in this region. A selected bit's rank is its row offset.
export function storeDonorGroups(rows,tree,put) {
  let first=-1,start=0;
  while(start<rows.length){
    const group=Math.floor((rows[start][0]-tree)/32);
    let mask=0,end=start;
    while(end<rows.length){
      const donor=(rows[end][0]-tree)/2;
      if(Math.floor(donor/16)!==group)break;
      mask|=1<<(donor%16);end++;
    }
    const index=put(group,mask,start,end);
    if(first<0)first=index;
    start=end;
  }
  return first;
}
export const endpointShader=lineSweepShader+`
    struct DonorSets {low:vec3i,high:vec3i,innerLow:vec3i,innerHigh:vec3i,directory:i32,tiny:vec3u}
    fn selectDonorSet(index:i32,q:f32)->i32{
      let h=vec3i(viewRegions[index].xyz);var a=0;var b=h.y;
      while(a<b){let m=(a+b)/2;if(viewRegions[h.x+m].x<=q){a=m+1;}else{b=m;}}
      if(a==0){return h.z;}return i32(viewRegions[h.x+a-1].y);
    }
    fn chordDonors(medium:i32,p:vec3f,d:vec3f,sp:vec2f)->DonorSets{
      let base=i32(viewRegions[i32(viewRegions[0].w)+1+medium].y);
      let da=d*sp.x;let db=d*sp.y;
      // Enclose the source's subtract/divide slab arithmetic, including its
      // coordinate tolerance for a direction parallel to a box face.
      let errA=.000004*(1.+abs(p)+abs(da));let errB=.000004*(1.+abs(p)+abs(db));
      let parallel=abs(d)<vec3f(1e-8);
      let low=select(min(p+da-errA,p+db-errB),p-errA,parallel);
      let high=select(max(p+da+errA,p+db+errB),p+errA,parallel);
      let il=select(min(p+da+errA,p+db+errB),p+errA,parallel);
      let ih=select(max(p+da-errA,p+db-errB),p-errA,parallel);
      var sets:DonorSets;sets.directory=i32(viewRegions[i32(viewRegions[0].w)+1+medium].z);
      let widths=i32(viewRegions[base].w);
      sets.tiny=vec3u(viewRegions[widths].xyz<=.000002*(1.+abs(p)+viewRegions[widths+1].xyz));
      lineCoordinates(p,d);
      for(var k=0;k<3;k++){
        sets.low[k]=selectDonorSet(base+k,high[k]);
        sets.high[k]=selectDonorSet(base+3+k,-low[k]);
        sets.innerLow[k]=selectDonorSet(base+k,ih[k]);
        sets.innerHigh[k]=selectDonorSet(base+3+k,-il[k]);
      }return sets;
    }
    fn donorGroup(sets:DonorSets,group:i32)->vec2u{
      let k=group/4;let c=group%4;
      var word=vec2u(65535u);
      for(var axis=0;axis<3;axis++){
        let a=u32(viewRegions[sets.low[axis]+k][c]);let b=u32(viewRegions[sets.high[axis]+k][c]);
        let ia=u32(viewRegions[sets.innerLow[axis]+k][c]);let ib=u32(viewRegions[sets.innerHigh[axis]+k][c]);
        donorBoundary[axis]=a & ~ia;donorBoundary[axis+3]=b & ~ib;
        word.x&=a & b;word.y&=ia & ib;
      }if(any(sets.tiny!=vec3u(0))){word.y=0u;}return lineDonors(sets.directory,group,word);
    }
    fn namedBoxBoundary(low:vec3f,high:vec3f,p:vec3f,d:vec3f,sp:vec2f,bit:u32,tiny:vec3u)->bool{
      let near=select(high,low,d>vec3f(0));let far=select(low,high,d>vec3f(0));
      for(var k=0;k<3;k++){
        let fixed=abs(d[k])<1e-8;
        if(tiny[k]!=0u && !fixed && (near[k]-p[k])/d[k]>=(far[k]-p[k])/d[k]){return false;}
        if((donorBoundary[k]&bit)!=0u){
          if(fixed){if(p[k]<low[k]-1e-6){return false;}}
          else{let t=(low[k]-p[k])/d[k];if(select(t<=sp.x,t>=sp.y,d[k]>0.)){return false;}}
        }
        if((donorBoundary[3+k]&bit)!=0u){
          if(fixed){if(p[k]>high[k]+1e-6){return false;}}
          else{let t=(high[k]-p[k])/d[k];if(select(t>=sp.y,t<=sp.x,d[k]>0.)){return false;}}
        }
        for(var side=0;side<2;side++){
          if((donorBoundary[6+2*k+side]&bit)==0u){continue;}
          let xy=sweepAxes[k];let forward=(d[xy.y]>0.)==(side==0);
          let i=select(xy.x,xy.y,forward);let j=select(xy.y,xy.x,forward);
          if((near[i]-p[i])/d[i]>=(far[j]-p[j])/d[j]){return false;}
        }
      }return true;
    }`;
