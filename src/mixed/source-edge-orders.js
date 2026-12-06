// When three world edges project to one source point, the three planes
// through the receiver and each edge have a common line. Their determinant
// is quadratic on a planar receiver: the cubic term vanishes because all
// three leading normals are perpendicular to the receiver displacement.
import {along,cross,dot,minus} from './region-geometry.js';

export function gateEdgeOrders(base,masks,shapes){
  const orders=new Map();
  for(const gate of base.map(p=>p.line)){
    const ends=[];
    for(const mask of masks){
      for(let i=0;i<mask.length;i++){
        if(mask[(i+1)%mask.length].line!==gate)continue;
        for(const id of [mask[i].line,mask[(i+2)%mask.length].line])if(id!==gate)ends.push({owner:mask.owner,id});
      }
    }
    for(const a of ends){
      if(shapes[a.owner].r!==0)continue;
      for(const b of ends){
        if(shapes[b.owner].r>=0 || a.id===b.id)continue;
        const ids=[gate,a.id,b.id].sort((x,y)=>x-y);
        orders.set(ids.join('/'),ids);
      }
    }
  }
  return orders;
}

export function sourceEdgeOrders(s,store,work,light){
  const cache=new Map();
  const drop=s.n.map(Math.abs).indexOf(Math.max(...s.n.map(Math.abs))),x=(drop+1)%3,y=(drop+2)%3;
  const origin=s.c,unit=Math.max(s.hi[x]-s.lo[x],s.hi[y]-s.lo[y]);
  function polynomial(ids){
    if(!unit)return;
    const planes=ids.map(id=>{
      if(store.read(id,0)===0 && light){
        const u=store.read(id,1),v=store.read(id,2),h=store.read(id,3);
        if(u*u+v*v!==1)return;
        const center=along(along(light.c,light.u,-h*u),light.v,-h*v);
        const axis=v?light.u:light.v;
        return {a:along(center,axis,-1),d:axis.map(t=>2*t)};
      }
      if(store.read(id,0)!==1)return;
      const [a,b]=[1,2].map(i=>[0,1,2].map(k=>store.read(store.read(id,i),k)));
      return {a,d:minus(b,a)};
    });
    if(planes.some(e=>!e))return;
    function det(u,v){
      const p=[...origin];p[x]+=u*unit;p[y]+=v*unit;
      p[drop]-=unit*(u*s.n[x]+v*s.n[y])/s.n[drop];
      const [a,b,c]=planes.map(e=>cross(e.d,minus(p,e.a)));
      return dot(a,cross(b,c));
    }
    const f=det(0,0),l=det(1,0),r=det(-1,0),t=det(0,1),b=det(0,-1);
    const c=[f,(l-r)/2,(t-b)/2,(l+r)/2-f,det(1,1)-l-t+f,(t+b)/2-f];
    const mag=Math.max(...c.map(Math.abs));
    if(!(mag>1e-12*planes.reduce((z,e)=>z*Math.hypot(...e.d),1)))return;
    const [k,a,e,xx,xy,yy]=c.map(v=>v/mag);
    const form=(u,v)=>k+u*(a+xx*u+xy*v)+v*(e+yy*v);
    return {rows:[[origin[x],origin[y],1/unit,k],[a,e,xx,xy],[yy,0,0,0]],
      value:p=>form((p[0]-origin[x])/unit,(p[1]-origin[y])/unit)};
  }
  return function partition(poly,orders,initial,compile){
    const active=[];
    for(const [key,ids] of orders){
      if(!cache.has(key))cache.set(key,polynomial(ids));
      const e=cache.get(key);if(e)active.push(e);
    }
    function visit(points,events,current){
      let best=null,guard=1e-12;
      const next=[];
      for(const event of events){
        const hs=points.map(event.value),width=Math.min(Math.max(...hs),-Math.min(...hs));
        if(width<=1e-12)continue;
        next.push(event);
        if(width>guard){guard=width;best={event,hs};}
      }
      if(!best)return current??compile(points);
      const {event,hs}=best,parts=[[],[]];
      for(let i=0;i<points.length;i++){
        const j=(i+1)%points.length,a=points[i],b=points[j],h=hs[i];
        if(h<=0)parts[0].push(a);if(h>=0)parts[1].push(a);
        if(h*hs[j]>=0)continue;
        let lo=0,hi=1;const d=minus(b,a);
        for(let k=0;k<24;k++){
          const t=(lo+hi)/2;if((event.value(along(a,d,t))<0)===(h<0))lo=t;else hi=t;
        }
        const p=along(a,d,(lo+hi)/2);parts[0].push(p);parts[1].push(p);
      }
      if(parts.some(p=>p.length<3))return current??compile(points);
      work.receiverApertureSplits++;
      work.tripleEdgeSections=(work.tripleEdgeSections??0)+1;
      const rest=next.filter(e=>e!==event);
      const [a,b]=parts.map(p=>visit(p,rest));
      if(a===b)return a;
      event.address??=store.intern(event.rows);
      return store.intern([[a,b,5,x+4*y],[event.address,0,0,0]]);
    }
    return visit(poly,active,initial);
  };
}
