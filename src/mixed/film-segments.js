// Continuous bounds of projected edges, shared by camera and medium partitions.
const axis=[0,1];
export function filmBounds(poly){return axis.map(k=>[Math.min(...poly.map(p=>p[k])),Math.max(...poly.map(p=>p[k]))]);}
export const intersectsBounds=(a,b)=>a[0][1]>=b[0][0] && b[0][1]>=a[0][0] && a[1][1]>=b[1][0] && b[1][1]>=a[1][0];
export function segmentLookup(edges){
  function build(list){
    if(!list.length)return null;
    const box=[[Infinity,-Infinity],[Infinity,-Infinity]];
    for(const e of list)for(let k=0;k<2;k++){box[k][0]=Math.min(box[k][0],e.box[k][0]);box[k][1]=Math.max(box[k][1],e.box[k][1]);}
    if(list.length<=20)return {box,list};
    const k=Number(box[1][1]-box[1][0]>box[0][1]-box[0][0]),mid=list.length>>1;
    list.sort((a,b)=>(a.box[k][0]+a.box[k][1])-(b.box[k][0]+b.box[k][1]));
    return {box,left:build(list.slice(0,mid)),right:build(list.slice(mid))};
  }
  const root=build(edges);
  return box=>{
    const items=[];
    function visit(n){
      if(!n || !intersectsBounds(n.box,box))return;
      if(n.list){for(const e of n.list)if(intersectsBounds(e.box,box))items.push(e);}
      else{visit(n.left);visit(n.right);}
    }
    visit(root);return items;
  };
}
