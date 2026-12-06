// Whole-anchor supply. At each of its four corners a projected edge is
// affine on the receiver. A convex polygon satisfying the four inequalities
// therefore satisfies the edge everywhere on the finite anchor.
const square=[[0,0],[1,0],[1,1],[0,1]];
const val=(g,p)=>g[0]*p[0]+g[1]*p[1]+g[2];
const margin=2e-6;
function clip(poly,g){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length],a=val(g,p),b=val(g,q);
    if(a>=0)out.push(p);
    if((a<0)!==(b<0))out.push(p.map((x,j)=>x+(q[j]-x)*a/(a-b)));
  }
  return out;
}
export function supplyRegions(lines,outer,groups){
  const normalized=(g,floor=0)=>{
    const size=Math.max(floor,g.reduce((s,x)=>s+Math.abs(x),0));
    return size?g.map(x=>x/size):[0,0,0];
  };
  const rows=lines.map(({c,guards})=>({
    corners:square.map(q=>normalized([1,2,0].map(i=>val(c[i],q)),Math.max(...c.flat().map(Math.abs)))),guards:(guards??[]).map(g=>normalized(g))
  }));
  const opposite=g=>g.map(x=>-x);
  const proposals=new Map(),seeds=[[.5,.5]];
  for(const fixed of [.5,0,1])for(const axis of [0,1]){
    const crossings=[0,1];
    for(const row of rows)for(const g of [...row.corners,...row.guards]){
      const t=-(g[2]+fixed*g[1-axis])/g[axis];
      if(t>0 && t<1)crossings.push(t);
    }
    crossings.sort((a,b)=>a-b);
    for(let i=1;i<crossings.length;i++){
      if(crossings[i]-crossings[i-1]<4*margin)continue;
      const q=[fixed,fixed];q[axis]=(crossings[i-1]+crossings[i])*.5;seeds.push(q);
    }
  }
  function propose(dark,planes,seed){
    if(!planes.every(g=>val(g,seed)>4*margin))return;
    const unique=[...new Map(planes.map(g=>[g.join(','),g])).values()];
    const key=dark+'/'+unique.map(g=>g.join(',')).sort().join('/');
    if(proposals.has(key))return;
    let poly=square;
    for(const [a,b,c] of unique){
      poly=clip(poly,[a,b,c-4*margin]);if(poly.length<3)return;
    }
    // Store the supporting half-planes of the inner polygon. Verify its
    // vertices against *all* original inequalities before dropping any.
    if(!poly.every(p=>unique.every(g=>val(g,p)>3*margin)))return;
    const facets=[];
    let area=0;
    for(let i=0;i<poly.length;i++){
      const [x,y]=poly[i],[X,Y]=poly[(i+1)%poly.length],dx=X-x,dy=Y-y;
      area+=x*Y-y*X;
      if(dx===0 && dy===0)continue;
      const g=normalized([-dy,dx,dy*x-dx*y]);
      // Inward erosion exceeds error packing and evaluating three terms
      // on the unit chart, including at a receiver perimeter edge.
      facets.push([g[0],g[1],g[2]-margin]);
    }
    const hull=k=>poly.map(p=>p[k]);
    const box=[Math.min(...hull(0)),Math.min(...hull(1)),Math.max(...hull(0)),Math.max(...hull(1))];
    if(area>1e-7 && facets.length>=3)proposals.set(key,{dark,clear:!dark,box,facets,area:area/2,cost:dark?0:4,edges:[]});
  }
  const always=ids=>ids.flatMap(i=>rows[i].corners);
  const exterior=always(outer);
  for(const seed of seeds){
    if([...proposals.values()].some(r=>containsSupply(r,seed)))continue;
    const min=gs=>Math.min(...gs.map(g=>val(g,seed)));
    const separates=i=>[...rows[i].guards,...rows[i].corners.map(opposite)];
    for(const i of outer)if(min(separates(i))>4*margin)propose(true,separates(i),seed);
    const clear=exterior.slice();let open=min(clear)>4*margin;
    for(const group of groups){
      const inside=[];let best=-Infinity,separator;
      for(const i of group.ids){
        const row=rows[i],active=min(row.corners),inactive=row.guards.map(opposite);
        const off=inactive.find(g=>val(g,seed)>Math.max(4*margin,active));
        inside.push(...(off?[off]:row.corners));
        const separatesHere=separates(i),score=min(separatesHere);
        if(score>best){best=score;separator=separatesHere;}
      }
      if(min(inside)>4*margin)propose(true,inside,seed);
      if(best<=4*margin)open=false;
      else if(open)clear.push(...separator);
    }
    if(open)propose(false,clear,seed);
  }
  return [...proposals.values()].sort((a,b)=>b.area-a.area).slice(0,12);
}
export function containsSupply(rule,uv){
  return !rule.facets || rule.facets.every(g=>val(g,uv)>=0);
}
