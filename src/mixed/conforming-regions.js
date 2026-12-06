// Insert continuous T-junctions before rounding the mesh for the device.
// Looking for neighbors after rounding also welds physically distinct,
// nearly parallel slivers. Those can carry completely different drawings.
export function conformingMesh(regions,programs,key,work){
  const groups=new Map(),edges=[];
  for(const r of regions){
    const list=[];edges.push(list);
    for(let i=0;i<r.poly.length;i++){
      const a=r.poly[i],b=r.poly[(i+1)%r.poly.length],dx=b[0]-a[0],dy=b[1]-a[1];
      if(dx===0 && dy===0)continue;
      const k=Math.abs(dx)>=Math.abs(dy)?0:1,ratio=k?dx/dy:dy/dx,offset=a[1-k]-ratio*a[k];
      const name=[k,Math.round(ratio*1e5),Math.round(offset*1e6)].join('/');
      let line=groups.get(name);
      if(!line){line={points:new Set(),k};groups.set(name,line);}
      line.points.add(a);line.points.add(b);list.push({a,b,line,ratio});
    }
  }
  for(const group of groups.values()){
    group.sorted=[...group.points.values()].sort((a,b)=>a[group.k]-b[group.k]);
    group.points.clear();
  }
  let size=0;
  const rings=edges.map(list=>{
    const ring=[];
    for(const {a,b,line,ratio} of list){
      const {k,sorted}=line,lo=Math.min(a[k],b[k]),hi=Math.max(a[k],b[k]);
      let l=0,h=sorted.length;
      while(l<h){const m=(l+h)>>1;if(sorted[m][k]<=lo)l=m+1;else h=m;}
      const interior=[];
      let previous=a;
      while(l<sorted.length && sorted[l][k]<hi){
        const p=sorted[l++];
        if(Math.abs((p[1-k]-a[1-k])-ratio*(p[k]-a[k]))>2e-12)continue;
        if(Math.fround(p[0])===Math.fround(previous[0]) && Math.fround(p[1])===Math.fround(previous[1]))continue;
        if(Math.fround(p[0])===Math.fround(b[0]) && Math.fround(p[1])===Math.fround(b[1]))continue;
        previous=p;interior.push(p);
      }
      work.sharedEdgeVertices+=interior.length;
      ring.push(a,...(a[k]<b[k]?interior:interior.reverse()));
    }
    const compact=ring.filter((p,i)=>{
      const q=ring[(i+1)%ring.length];return Math.fround(q[0])!==Math.fround(p[0]) || Math.fround(q[1])!==Math.fround(p[1]);
    });
    if(compact.length>=3)size+=12*(compact.length<=4?compact.length-2:compact.length);
    return compact;
  });
  const mesh=new Float32Array(size);let offset=0;
  function triangle(a,b,c,id){
    for(const p of [a,b,c]){mesh[offset++]=p[0];mesh[offset++]=p[1];mesh[offset++]=id;offset++;}
  }
  for(const [i,ring] of rings.entries()){
    if(ring.length<3)continue;
    const r=regions[i],id=programs.get(key(r));
    if(ring.length<=4){
      for(let j=1;j+1<ring.length;j++)triangle(ring[0],ring[j],ring[j+1],id);
    }else{
      const center=r.poly.reduce((s,p)=>[s[0]+p[0]/r.poly.length,s[1]+p[1]/r.poly.length],[0,0]);
      for(let j=0;j<ring.length;j++)triangle(center,ring[j],ring[(j+1)%ring.length],id);
    }
  }
  return mesh;
}
