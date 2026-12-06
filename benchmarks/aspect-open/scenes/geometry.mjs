export const sub=(a,b)=>a.map((v,i)=>v-b[i]), dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const add=(a,b,t=1)=>a.map((v,i)=>v+t*b[i]), unit=a=>a.map(x=>x/Math.hypot(...a))
const cross=([x,y,z],[u,v,w])=>[y*w-z*v,z*u-x*w,x*v-y*u]
const axes={x:[0,1,2],y:[1,0,2],z:[2,0,1]}
const black=[0,0,0], white=[1,1,1], mul=(a,b)=>a.map((x,i)=>x*b[i])
const eps=1e-9

// Sweep all actual u boundaries. Union v intervals in each slab, then extend
// identical runs across consecutive slabs. No snapping or area threshold.
export function union(boxes){
  const edges=[...new Set(boxes.flatMap(b=>b.slice(0,2)))].sort((a,b)=>a-b)
  let prev=new Map(), out=[]
  for(let i=1;i<edges.length;i++){
    const l=edges[i-1],r=edges[i], runs=[], next=new Map()
    for(const [,,a,b] of boxes.filter(b=>b[0]<=l&&b[1]>=r).sort((a,b)=>a[2]-b[2])){
      const last=runs.at(-1)
      if(last&&a<=last[1]) last[1]=Math.max(last[1],b)
      else runs.push([a,b])
    }
    for(const [a,b] of runs){
      const key=[a,b].join(), box=prev.get(key)??[l,r,a,b]
      if(!prev.has(key)) out.push(box)
      box[1]=r; next.set(key,box)
    }
    prev=next
  }
  return out
}
export function prepare(scene,f,dense,simplify){
  const mats={...scene.materials,...f.materials}, groups=new Map()
  let input=0
  for(const q of scene.rectangles){
    const [k,u,v]=axes[q.plane], angle=q.angle??0, c=Math.cos(angle),s=Math.sin(angle)
    const rgb=mats[q.mat], mirror=scene.mirrorMaterials.includes(q.mat)
    const key=JSON.stringify([k,q.at,angle,rgb,mirror])
    if(!groups.has(key)) groups.set(key,{key,k,u,v,c,s,h:q.at,rgb,mirror,boxes:[]})
    const [a,b,d,e]=q.box, n=dense&&q.tile?scene.subdivision:1
    // Unequal row counts force T junctions. Preserve authored outer endpoints.
    const edge=(a,b,i,n)=>i===n?b:a+(b-a)*i/n
    for(let i=0;i<n;i++){
      const m=n+(n>1?i%2:0)
      for(let j=0;j<m;j++){
        groups.get(key).boxes.push([edge(a,b,i,n)+(f[q.move]??0),edge(a,b,i+1,n)+(f[q.move]??0),edge(d,e,j,m),edge(d,e,j+1,m)])
        input++
      }
    }
  }
  const rects=[]
  for(const {boxes,...g} of [...groups.values()].sort((a,b)=>a.key<b.key?-1:1))
    for(const [a,b,d,e] of simplify?union(boxes):boxes) rects.push({...g,a,b,d,e})
  // Optional collective shadow test. Keep contact/material selection unchanged.
  const covers=scene.coverSpans||scene.edgeSpans ? new Map() : null
  if(covers)for(const r of rects){
    const key=JSON.stringify([r.k,r.h,r.c,r.s])
    if(!covers.has(key))covers.set(key,[])
    covers.get(key).push(r)
    r.coverKey=key
  }
  const eye=f.camera??scene.camera,F=unit(sub(scene.target,eye)),R=unit(cross(F,[0,1,0])),U=cross(R,F)
  const scale=Math.tan(scene.verticalDegrees*Math.PI/360), aspect=scene.width/scene.height
  return {rects,eye,F,R,U,scale,aspect}
}
