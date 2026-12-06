import {packedMix,packedWedge} from './packed-aperture-math.js';

// Critical corners of an exposed footprint include its intersections with
// the other finite masks. A rotating support can pass these corners without
// passing a single vertex of its own omitted-edge polygon.
export function dualContourCorners(poly,masks,owner){
  if(poly.length<3)return poly;
  const points=[...poly],seen=new Set(points.map(p=>p.uv.join('/')));
  const lo=[0,1].map(k=>Math.min(...poly.map(p=>p.uv[k]))),hi=[0,1].map(k=>Math.max(...poly.map(p=>p.uv[k])));
  const diff=(a,b)=>[Math.fround(a[0]-b[0]),Math.fround(a[1]-b[1])];
  const insert=v=>{const key=v.uv.join('/');if(!seen.has(key)){seen.add(key);points.push(v);}};
  for(const other of masks){
    if(other.owner===owner || lo.some((v,k)=>other.hi[k]<v-1e-6 || other.lo[k]>hi[k]+1e-6))continue;
    for(let j=0;j<other.length;j++){
      const c=other[j],d=other[(j+1)%other.length],cd=diff(d.uv,c.uv);
      let inside=true;
      for(let i=0;i<poly.length;i++){
        const a=poly[i],b=poly[(i+1)%poly.length],ab=diff(b.uv,a.uv);
        const hc=packedWedge(ab,diff(c.uv,a.uv)),hd=packedWedge(ab,diff(d.uv,a.uv));
        if(hc<0)inside=false;
        const ha=packedWedge(cd,diff(a.uv,c.uv)),hb=packedWedge(cd,diff(b.uv,c.uv));
        if(hc*hd>=0 || ha*hb>=0)continue;
        const t=Math.fround(ha/Math.fround(ha-hb));
        insert({a,b,support:{a:c,b:d,interval:true},uv:a.uv.map((v,k)=>packedMix(v,b.uv[k],t))});
      }
      if(inside)insert(c);
    }
  }
  return points;
}

// In the dual plane a pair of finite corners defines the vertex of two
// sign boundaries. Visit its adjacent open sectors with the original
// interpolation operands. Other corners bound the admissible perturbation.
export function visitDualSectors(points,fixed,magnitude,record){
  const varying=points.filter((_,i)=>fixed[i]<0).map(p=>p.uv);
  for(let i=0;i<varying.length;i++)for(let j=0;j<i;j++){
    const a=varying[i],b=varying[j],dx=b[0]-a[0],dy=b[1]-a[1],n=Math.hypot(dx,dy);
    if(n<1e-8)continue;
    const x=dy/n,y=-dx/n,c=-(x*a[0]+y*a[1]);
    let step=.01*n;
    for(const {uv:q} of points){
      const h=Math.abs(x*q[0]+y*q[1]+c);
      if(h<2e-7)continue;
      const along=((q[0]-a[0])*dx+(q[1]-a[1])*dy)/(n*n);
      step=Math.min(step,.25*h/(1+2*Math.abs(along)));
    }
    for(const l of [-step,step])for(const r of [-step,step]){
      const u=x+(r-l)*dx/(n*n),v=y+(r-l)*dy/(n*n);
      const line=[u,v,l-u*a[0]-v*a[1]].map(h=>magnitude*h);
      record(line);record(line.map(h=>-h));
    }
  }
}
