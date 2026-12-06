// Each silhouette edge supplies the same half-plane to every other segment
// in this aperture. Its endpoints, direction and tolerance depend only on
// the receiver. Ordered interval programs use the arithmetic of packedCover().
export function prepareUnionIntervals(masks,frames,packed=false){
  const owners=frames.owners??=[],round=packed?Math.fround:v=>v;
  for(let k=0;k<masks.length;k++){
    const poly=masks[k],size=5*poly.length;
    if(owners[k]===poly && frames[k].packed===packed)continue;
    owners[k]=poly;
    if(!frames[k] || frames[k].length<size)frames[k]=new Float64Array(size);
    const edges=frames[k];edges.packed=packed;
    for(let i=0;i<poly.length;i++){
      const a=poly[i].uv,b=poly[(i+1)%poly.length].uv,at=5*i;
      const x=round(round(b[0])-round(a[0])),y=round(round(b[1])-round(a[1]));
      edges[at]=round(a[0]);edges[at+1]=round(a[1]);edges[at+2]=x;edges[at+3]=y;edges[at+4]=round(round(1e-6)*round(Math.hypot(x,y)));
    }
  }
}
export function coveredMaskIntervals(masks,frames,j,a,b,work,packed=false,incidence){
  const round=packed?Math.fround:v=>v;
  const ax=round(a.uv[0]),ay=round(a.uv[1]),bx=round(b.uv[0]),by=round(b.uv[1]),x=round(bx-ax),y=round(by-ay);
  const left=Math.min(ax,bx),right=Math.max(ax,bx),bottom=Math.min(ay,by),top=Math.max(ay,by);
  let tests=0,clips=0;
  const intervals=[];
  for(let k=0;k<masks.length;k++){
    const other=masks[k];
    if(k===j || right<other.lo[0]-1e-6 || left>other.hi[0]+1e-6 ||
       top<other.lo[1]-1e-6 || bottom>other.hi[1]+1e-6)continue;
    clips++;
    const edges=frames[k],end=other.length*5;
    let lo=0,hi=1,begin=-1,finish=-1;
    for(let at=0;at<end && hi>lo;at+=5){
      tests++;
      const px=edges[at],py=edges[at+1],dx=edges[at+2],dy=edges[at+3],tol=edges[at+4];
      const f=round(dx*round(ay-py)-round(dy*round(ax-px))),g=round(dx*round(by-py)-round(dy*round(bx-px)));
      if(incidence)incidence(other,at/5,a,b,f,g);
      if(Math.max(f,g)<-tol){hi=-1;break;}
      if(Math.abs(f)<tol && Math.abs(g)<tol){if(round(round(x*dx)+y*dy)>0 && j<k)hi=-1;continue;}
      if(Math.max(f,g)<0){hi=-1;break;}
      const t=round(f/round(f-g));
      if(f<0 && t>lo){lo=t;begin=at;}
      else if(g<0 && t<hi){hi=t;finish=at;}
    }
    if(hi>lo){
      const endpoint=(at,fallback)=>{
        if(at<0)return fallback;
        const i=at/5,n=other.length;
        const value=[other[(i+1)%n].line,other[i].line,other[(i+2)%n].line,0];
        value.owner=other.owner;
        value.side={a:other[i],b:other[(i+1)%n],interval:true};
        return value;
      };
      intervals.push({lo,hi,first:endpoint(begin,a),last:endpoint(finish,b)});
    }
    if(lo===0 && hi===1)break;
  }
  work.shadowIntervalClips+=clips;
  work.shadowIntervalHalfPlaneTests=(work.shadowIntervalHalfPlaneTests??0)+tests;
  return intervals;
}
