// Along either coordinate of a gate a target edge has slope (edge - p)/dz.
// Sorting these affine functions changes only where two cross. In each open
// strip store the mask of depth-ordered targets between consecutive slopes.
// Intersecting the x and y masks names the first receiver on a complete line.
export function sheetIncidence(gate,faces){
  const charts=[];
  for(const sign of [-1,1]){
    const targets=faces.filter(s=>sign*(s.z-gate.z)>0)
      .sort((a,b)=>Math.abs(a.z-gate.z)-Math.abs(b.z-gate.z) || a.i-b.i);
    // Masks are stored as exact integers in the packet's float32 rows.
    if(targets.length>23 || targets.some(s=>Math.abs(s.z-gate.z)<=2e-6))return;
    const axes=[];
    for(let k=0;k<2;k++){
      const lo=gate.rect[k],hi=gate.rect[k+2],cuts=new Set([lo,hi]),lines=[];
      for(const [i,s] of targets.entries()){
        const z=s.z-gate.z;
        for(const edge of [s.rect[k],s.rect[k+2]])lines.push({edge,z,bit:1<<i});
      }
      for(const [i,a] of lines.entries())for(const b of lines.slice(0,i)){
        if(a.z===b.z)continue;
        const p=(a.edge*b.z-b.edge*a.z)/(b.z-a.z);
        if(lo<p && p<hi)cuts.add(p);
      }
      const sorted=Array.from(cuts).sort((a,b)=>a-b),strips=[];
      if(sorted.length*(1+lines.length)>8192)return;
      for(let i=1;i<sorted.length;i++){
        const p=.5*(sorted[i-1]+sorted[i]),order=lines.toSorted((a,b)=>(a.edge-p)/a.z-(b.edge-p)/b.z);
        let mask=0;
        const spans=order.map(line=>{
          mask^=line.bit;
          return {...line,mask};
        });
        strips.push({upper:sorted[i],order:spans});
      }
      axes.push(strips);
    }
    charts.push({targets,axes});
  }
  return charts;
}
function firstAbove(list,p,test){
  let lo=0,hi=list.length;
  while(lo<hi){const m=(lo+hi)>>1;if(test(list[m])<=p)lo=m+1;else hi=m;}
  return lo;
}
export function incidentTarget(chart,p,slopes){
  let mask=(1<<chart.targets.length)-1;
  for(let k=0;k<2 && mask;k++){
    const strips=chart.axes[k],x=p[k];
    const s=strips[Math.min(strips.length-1,firstAbove(strips,x,r=>r.upper))];
    const d=slopes[k],at=l=>(l.edge-x)/l.z,i=firstAbove(s.order,d,at);
    if([s.order[i-1],s.order[i]].some(l=>l && Math.abs(d-at(l))<=1e-11*(1+Math.abs(d)+(Math.abs(x)+Math.abs(l.edge))/Math.abs(l.z))))
      return undefined;
    mask&=i?s.order[i-1].mask:0;
  }
  return mask?chart.targets[31-Math.clz32(mask & -mask)]:null;
}
export function packIncidence(charts,put,rows){
  const head=put(0,0,0,0);
  for(const [side,chart] of charts.entries()){
    const h=put(0,0,0,chart.targets.length);rows[head][side]=h;
    rows[h][2]=rows.length;
    for(const s of chart.targets)put(s.i,s.z,0,0);
    for(const [k,strips] of chart.axes.entries()){
      const dir=put(strips.length,0,0,0);rows[h][k]=dir;
      const addresses=strips.map(s=>put(s.upper,0,s.order.length,0));rows[dir][1]=addresses[0];
      for(const [i,s] of strips.entries()){
        rows[addresses[i]][1]=rows.length;
        for(const l of s.order)put(l.edge,1/l.z,l.mask,0);
      }
    }
  }
  return head;
}
export function sheetIncidenceShader(charge){return `
  fn edgeMask(head:i32,p:f32,d:f32)->i32{
    let dir=vec2i(field[head].xy);var a=0;var b=dir.x-1;
    while(a<b){
      ${charge('incidenceComparisons')}let m=(a+b)/2;if(p<field[dir.y+m].x){b=m;}else{a=m+1;}
    }
    let row=vec2i(field[dir.y+a].yz);a=0;b=row.y;
    while(a<b){
      ${charge('incidenceComparisons')}let m=(a+b)/2;let line=field[row.x+m];
      if((line.x-p)*line.y<=d){a=m+1;}else{b=m;}
    }
    for(var j=max(0,a-1);j<min(row.y,a+1);j++){
      let l=field[row.x+j];let val=(l.x-p)*l.y;
      if(abs(val-d)<2e-6*(1.+abs(d)+(abs(l.x)+abs(p))*abs(l.y))){return -1;}
    }
    if(a==0){return 0;}return i32(field[row.x+a-1].z);
  }
  fn incidence(head:i32,p:vec3f,d:vec3f,k:u32)->i32{
    let chart=vec4i(field[i32(field[head][u32(d[k]>0.)])]);
    let uv=xy(p,k);let slope=xy(d,k)/d[k];
    let x=edgeMask(chart.x,uv.x,slope.x);if(x==0){return -1;}
    let y=edgeMask(chart.y,uv.y,slope.y);if(y==0){return -1;}
    if(x<0 || y<0){
      ${charge('boundarySearches')}
      for(var i=0;i<chart.w;i++){
        ${charge('boundaryCandidates')}let s=field[chart.z+i];let t=(s.y-p[k])/d[k];
        let q=uv+t*xy(d,k);let r=field[2+3*i32(s.x)];
        if(all(q>=r.xy) && all(q<=r.zw)){return i32(s.x);}
      }return -1;
    }
    let mask=u32(x & y);if(mask==0u){return -1;}
    return i32(field[chart.z+i32(firstTrailingBit(mask))].x);
  }`;}
