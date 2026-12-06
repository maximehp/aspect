// The projector and pose compiler consume the same prepared medium cells.
// Index their triangles by continuous film bounds so subdividing an unrelated
// material or reflection never retraces the tetrahedra along an existing ray.
export function dustRegionLookup(layers){
  function index(mesh){
    const triangles=[];
    for(let i=0;i<mesh.length;i+=12){
      const a=mesh[i],b=mesh[i+1],x=mesh[i+4]-a,y=mesh[i+5]-b,u=mesh[i+8]-a,v=mesh[i+9]-b;
      const area=x*v-y*u;if(Math.abs(area)<1e-18)continue;
      triangles.push({i,a,b,x,y,u,v,area,lo:[a+Math.min(0,x,u),b+Math.min(0,y,v)],hi:[a+Math.max(0,x,u),b+Math.max(0,y,v)]});
    }
    function build(list){
      if(!list.length)return null;
      const low=[Infinity,Infinity],high=[-Infinity,-Infinity];
      for(const t of list)for(let j=0;j<2;j++){low[j]=Math.min(low[j],t.lo[j]);high[j]=Math.max(high[j],t.hi[j]);}
      if(list.length<12)return {low,high,list};
      const k=Number(high[1]-low[1]>high[0]-low[0]),middle=list.length>>1;
      list.sort((a,b)=>(a.lo[k]+a.hi[k])-(b.lo[k]+b.hi[k]));
      return {low,high,left:build(list.slice(0,middle)),right:build(list.slice(middle))};
    }
    const root=build(triangles);
    return (p)=>{
      let last=-1;
      function visit(node){
        if(!node || p[0]<node.low[0] || p[1]<node.low[1] || p[0]>node.high[0] || p[1]>node.high[1])return;
        if(!node.list){visit(node.left);visit(node.right);return;}
        for(const t of node.list){
          if(t.i<=last)continue;const a=p[0]-t.a,b=p[1]-t.b;
          const s=(a*t.v-b*t.u)/t.area,r=(t.x*b-t.y*a)/t.area;
          if(s>=0 && r>=0 && s+r<=1)last=t.i;
        }
      }
      visit(root);return last<0?-1:mesh[last+2];
    };
  }
  return layers.map(index);
}
