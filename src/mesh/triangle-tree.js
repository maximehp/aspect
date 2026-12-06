// Threaded triangle BVH shared by surface transport and camera projection.
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=a=>a.map(v=>v/(Math.hypot(...a)||1));
export function buildTriangleTree(groups){
  const triangles=[],nodes=[],roots=[],first=[];
  function branch(items) {
    const index=nodes.length, min=[Infinity,Infinity,Infinity],max=min.map(v=>-v);
    for(const t of items)for(const p of [t.a,t.b,t.c])for(let i=0;i<3;i++){
      min[i]=Math.min(min[i],p[i]);max[i]=Math.max(max[i],p[i]);
    }
    const node={min,max,first:0,count:0,end:0}; nodes.push(node);
    if(items.length<=5){
      node.first=triangles.length;node.count=items.length;
      triangles.push(...items);
    }else{
      // Minimize the expected ray traversal area. Long deck pieces and the
      // distant hills otherwise straddle many median splits in a camera ray.
      let cost=Infinity,bestAxis=-1,bestCut=0;
      for(let axis=0;axis<3;axis++){
        const bins=Array.from({length:12},()=>({lo:[Infinity,Infinity,Infinity],hi:[-Infinity,-Infinity,-Infinity],n:0}));
        if(max[axis]-min[axis]<1e-8)continue;
        const span=(max[axis]-min[axis])/bins.length;
        for(const t of items){
          const bin=bins[Math.min(bins.length-1,Math.max(0,Math.floor((t.center[axis]-min[axis])/span)))];bin.n++;
          for(let k=0;k<3;k++){bin.lo[k]=Math.min(bin.lo[k],t.min[k]);bin.hi[k]=Math.max(bin.hi[k],t.max[k]);}
        }
        function costs(ordered){
          let n=0;const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
          return ordered.map(bin=>{
            n+=bin.n;if(!n)return Infinity;
            for(let k=0;k<3;k++){lo[k]=Math.min(lo[k],bin.lo[k]);hi[k]=Math.max(hi[k],bin.hi[k]);}
            const [x,y,z]=sub(hi,lo);return n*(x*y+x*z+y*z);
          });
        }
        const left=costs(bins),right=costs(bins.reverse()).reverse();
        for(let i=1;i<bins.length;i++){
          const c=left[i-1]+right[i];
          if(c<cost){cost=c;bestAxis=axis;bestCut=min[axis]+i*span;}
        }
      }
      let a=[],b=[];
      if(bestAxis>=0)for(const t of items)(t.center[bestAxis]<bestCut?a:b).push(t);
      if(!a.length||!b.length){a=items.slice(0,items.length>>1);b=items.slice(items.length>>1);}
      branch(a);branch(b);
    }
    node.end=nodes.length; return index;
  }
  for(const group of groups){
    for(const t of group){
      t.min=t.a.map((v,k)=>Math.min(v,t.b[k],t.c[k]));t.max=t.a.map((v,k)=>Math.max(v,t.b[k],t.c[k]));
      t.e=sub(t.b,t.a);t.f=sub(t.c,t.a);t.normal=norm(cross(t.e,t.f));
      t.center=t.a.map((v,i)=>(v+t.b[i]+t.c[i])/3);
    }
    first.push(triangles.length);
    roots.push(branch(group.filter(t=>Math.hypot(...t.normal)>.5)));
  }
  function trace(o,d,root=roots[0],minDistance=.0003) {
    const inv=d.map(v=>1/(Math.abs(v)>1e-12?v:1e-12)); let best=1e6,owner=-1,side=0,bary=[0,0,0];
    for(let j=root;j<nodes[root].end;){
      const n=nodes[j];let lo=0,hi=best;
      for(let i=0;i<3;i++){
        const a=(n.min[i]-o[i])*inv[i],b=(n.max[i]-o[i])*inv[i];
        lo=Math.max(lo,Math.min(a,b));hi=Math.min(hi,Math.max(a,b));
      }
      if(hi<lo){j=n.end;continue;}
      for(let k=n.first;k<n.first+n.count;k++){
        const t=triangles[k],h=cross(d,t.f),det=dot(t.e,h);
        if(Math.abs(det)<1e-9)continue;
        const p=sub(o,t.a),u=dot(p,h)/det;if(u<0||u>1)continue;
        const q=cross(p,t.e),v=dot(d,q)/det;if(v<0||u+v>1)continue;
        const hit=dot(t.f,q)/det;
        if(hit>minDistance&&hit<best){best=hit;owner=k;side=det<0?1:0;bary=[1-u-v,u,v];}
      }
      j++;
    }
    return {owner,side,distance:best,bary};
  }
  const tree=new Float32Array(8*nodes.length);
  nodes.forEach((n,i)=>tree.set([...n.min.map(x=>x-2e-5),n.end,...n.max.map(x=>x+2e-5),n.count? n.first*8+n.count:-1],8*i));
  return {triangles,tree,first,roots,trace};
}
