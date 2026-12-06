// Group consecutive authored shapes so a traversal can skip empty ranges
// and retain the packet's depth tie and contact ordering at shared seams.
export function visibilityBounds(shapes){
  const nodes=[];
  function bounds(a,b){
    const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
    for(let i=a;i<b;i++)for(let k=0;k<3;k++){
      lo[k]=Math.min(lo[k],shapes[i].lo[k]);hi[k]=Math.max(hi[k],shapes[i].hi[k]);
    }
    const x=hi[0]-lo[0],y=hi[1]-lo[1],z=hi[2]-lo[2];
    return {lo,hi,area:x*y+y*z+z*x};
  }
  function build(a,b){
    const box=bounds(a,b),node={...box,a,b,next:0};nodes.push(node);
    let split=0,cost=(b-a-1)*box.area;
    if(b-a>2)for(let m=a+1;m<b;m++){
      const trial=bounds(a,m).area*(m-a)+bounds(m,b).area*(b-m);
      if(trial<cost){split=m;cost=trial;}
    }
    if(split){node.b=a;build(a,split);build(split,b);}
    node.next=nodes.length;
  }
  if(shapes.length)build(0,shapes.length);return nodes;
}
export function meetsRay(lo,hi,p,inv,t){
  let enter=0,exit=t;
  for(let k=0;k<3;k++){
    const a=lo[k]-2e-5-p[k],b=hi[k]+2e-5-p[k];
    if(inv[k]===0){if(a>0 || b<0)return false;continue;}
    const x=a*inv[k],y=b*inv[k];enter=Math.max(enter,Math.min(x,y));exit=Math.min(exit,Math.max(x,y));
    if(enter>exit)return false;
  }
  return true;
}

// A vector from an origin box to a candidate box lies in their Minkowski
// difference. Project that box into a dominant-axis direction chart. The
// sorted interval ends are induced by the actual shapes and each returned
// list keeps their authored order for depth ties.
export function directionDirectory(candidates,low,high,axis,sign,prepare){
  const u=(axis+1)%3,v=(axis+2)%3,rows=[],slack=1e-4;
  for(const shape of candidates){
    const lo=shape.lo.map((x,k)=>x-high[k]-slack),hi=shape.hi.map((x,k)=>x-low[k]+slack);
    const near=Math.max(0,sign>0?lo[axis]:-hi[axis]),far=sign>0?hi[axis]:-lo[axis];
    if(far<=0)continue;
    const bounds=[];
    for(const k of [u,v]){
      const left=lo[k]<0?(near?lo[k]/near:-Infinity):lo[k]/far;
      const right=hi[k]>0?(near?hi[k]/near:Infinity):hi[k]/far;
      bounds.push([left-1e-10,right+1e-10]);
    }
    if(bounds.every(b=>b[0]<=1 && b[1]>=-1))rows.push({shape,bounds});
  }
  const cuts=[0,1].map(k=>[...new Set(rows.flatMap(r=>r.bounds[k]).filter(x=>x>=-1 && x<=1))].sort((a,b)=>a-b));
  function interval(ends,x){
    let lo=0,hi=ends.length;
    while(lo<hi){const m=(lo+hi)>>1;if(ends[m]<=x)lo=m+1;else hi=m;}
    return lo;
  }
  const entries=new Map();
  return (d,work)=>{
    const den=Math.abs(d[axis]),x=interval(cuts[0],d[u]/den),y=interval(cuts[1],d[v]/den);
    const key=x+y*(cuts[0].length+1);
    if(!entries.has(key)){
      const left=[cuts[0][x-1]??-1,cuts[1][y-1]??-1],right=[cuts[0][x]??1,cuts[1][y]??1];
      const list=rows.filter(({bounds})=>bounds.every((b,k)=>b[1]>=left[k] && b[0]<=right[k])).map(r=>r.shape);
      entries.set(key,prepare?prepare(list,left,right,work):list.length?[{a:0,b:list.length,next:1,candidates:list,angular:true}]:[]);
    }
    return entries.get(key);
  };
}
