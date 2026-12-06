// Every exterior ray between a spherical dielectric and a material point Q
// lies in the plane of Q, the sphere centre and the virtual eye. Sweep the
// signed impact parameter in that plane. A donor boundary is either a line
// through a tetrahedron edge or a sphere departure on one of its faces.
// The resulting leaves name complete ordered integrals, shared by all returns.
import {along,cross,dot,minus,plus,times,unit} from './region-geometry.js';
import {meridianVertexSections} from './meridian-vertex-sections.js';
import {meridionalSectionOrder} from './meridional-section-order.js';
import {meridianOrderRegions} from './meridian-order-regions.js';
import {meridianIntervalCheck} from './meridian-intervals.js';
import {meridianPupilRims,pupilRimSectors} from './meridian-pupil-rims.js';
import {meridianEdgeIndex} from './meridian-edge-index.js';
import {partitionReceiver} from './receiver-partition.js';

export function meridionalDonorField(basis,ball,target,volume,store,work,incidence,range=[0,ball.r]){
  const C=ball.c,axis=unit(minus(C,basis.p)),r=ball.r;
  const donors=volume.visibleDonors(ball,target);
  const axisAddress=store.intern([[...axis,0]]);
  const pole=[ball.i,axisAddress,0,34];
  const signedPole=path=>{
    const point=along(path.p,path.d,path.end),delta=minus(point,C);
    return dot(path.d,delta)*dot(delta,axis)-dot(path.d,axis)*dot(delta,delta);
  };
  const vertices=new Map(),edges=new Map(),contacts=[];
  const vertex=q=>{
    const key=q.map(v=>Math.round(v*1e7)).join('/');
    if(!vertices.has(key))vertices.set(key,{q,index:vertices.size});
    return vertices.get(key);
  };
  for(const tet of donors){
    const v=tet.map(vertex);
    for(let i=0;i<4;i++){
      const n=volume.bank.subarray(4*(tet.offset+1+i),4*(tet.offset+1+i)+3);
      const h=dot(n,minus(C,tet[0]))+Number(i===0),length=Math.hypot(...n);
      if(Math.abs(h)<=length*r && [0,1,2].every(k=>
        tet.some(p=>p[k]>=C[k]-r-1e-6) && tet.some(p=>p[k]<=C[k]+r+1e-6)))contacts.push({n,h,test:[tet.offset,i,4]});
      for(let j=i+1;j<4;j++){
        const key=[v[i].index,v[j].index].sort((a,b)=>a-b).join('/');
        if(edges.has(key))continue;
        const faces=[0,1,2,3].filter(k=>k!==i && k!==j);
        edges.set(key,{a:v[i],b:v[j],test:[tet.offset,...faces]});
      }
    }
  }
  const worldVertices=[...vertices.values()],worldEdges=[...edges.values()];
  const edgeFor=new Map(worldEdges.map((edge,id)=>{edge.id=id;return [edge.test,edge];}));
  const edgesAt=meridianEdgeIndex(axis,C,worldEdges);
  const offset=q=>minus(q,C);
  const negative=(test,path)=>incidence.side(...test,path.p,path.d,path.end)<0;
  function sweep(q,detail=false){
    const delta=offset(q),dist=Math.hypot(...delta),e=unit(delta);
    if(dist<=r)return -1;
    const normal=cross(axis,e),mag=Math.hypot(...normal);
    const meridian=mag>1e-12?times(normal,1/mag):unit(cross(e,Math.abs(e[0])<.8?[1,0,0]:[0,1,0]));
    const tangent=cross(meridian,e),active=mag>1e-12?edgesAt(e):worldEdges;
    const events=[];
    function enter(point,test){
      const away=minus(q,point),s=dot(away,tangent),a=dot(away,e);
      if(a<=0)return;
      const length=Math.hypot(a,s),impact=dist*s/length;
      if(Math.abs(impact)>=r)return;
      const end=a/length*dist-Math.sqrt(Math.max(0,r*r-impact*impact));
      if(length>end+1e-6)return;
      events.push({impact,test});
    }
    for(const {a,b,test} of active){
      const h=dot(meridian,offset(a.q)),g=dot(meridian,offset(b.q));
      if(h*g>=0)continue;
      enter(along(a.q,minus(b.q,a.q),h/(h-g)),test);
    }
    for(const {n,h,test} of contacts){
      const a=dot(n,e),b=dot(n,tangent),l=a*a+b*b;
      if(l<1e-20 || h*h>=r*r*l)continue;
      const k=Math.sqrt(r*r*l-h*h)/l;
      for(const sign of [-1,1]){
        const x=-a*h/l-sign*b*k,y=-b*h/l+sign*a*k;
        enter(along(along(C,e,x),tangent,y),test);
      }
    }
    events.sort((a,b)=>a.impact-b.impact);
    const distinct=[];
    for(const ev of events)if(!distinct.length || ev.impact-distinct.at(-1).impact>1e-8)distinct.push(ev);
    const sectors=[],bounds=[],witnesses=[];
    const [near,far]=range;
    if(near>0 || far<r){
      const trimmed=distinct.filter(e=>Math.abs(e.impact)>near && Math.abs(e.impact)<far);
      if(near>0)trimmed.push({impact:-near,test:pole},{impact:near,test:pole});
      trimmed.sort((a,b)=>a.impact-b.impact);
      distinct.splice(0,distinct.length,...trimmed);
    }
    function rayAt(b){
      const s=b/dist,c=Math.sqrt(1-s*s),d=along(times(e,c),tangent,s),end=c*dist-Math.sqrt(Math.max(0,r*r-b*b));
      const p=along(q,d,-end);
      return {p,d,end,impact:b};
    }
    const bands=[];
    for(let i=0;i<=distinct.length;i++){
      const lo=distinct[i-1]?.impact??-far,hi=distinct[i]?.impact??far,b=(lo+hi)*.5;
      if(Math.abs(b)<near)continue;
      const {p,d,end}=rayAt(b);
      const program=-2-volume.outgoing(ball,p,d,end,target);
      const path={p,d,end,program};
      if(detail){
        if(bands.length && bands.at(-1).program===program && lo===bands.at(-1).hi)bands.at(-1).hi=hi;
        else bands.push({lo,hi,program});
      }
      if(sectors.length && sectors.at(-1).program===program){witnesses.at(-1).push(path);continue;}
      witnesses.push([path]);
      if(i){
        const {test,impact}=distinct[i-1];
        let left=true,right=false;
        if(test!==pole){left=negative(test,sectors.at(-1));right=negative(test,path);}
        if(test!==pole && test[2]<4){
          // With a common endpoint Q the edge incidence is linear in d.
          // Its derivative orients the cut even if two independently
          // rounded simplices leave a sub-ulp interval between their edges.
          const derivative=along(tangent,e,-impact/Math.sqrt(dist*dist-impact*impact));
          left=incidence.side(...test,q,derivative,0)>0;right=!left;
        }
        bounds.push({test,left,right});
      }
      sectors.push(path);
    }
    function build(lo,hi){
      if(lo===hi)return sectors[lo].program;
      const center=(lo+hi)>>1;
      let m=center;
      // An origin-face incidence on the sphere can have two zeros. Use
      // it after the other physical boundaries have isolated its arc.
      // Edge incidence through Q has a single zero on the outgoing cone.
      for(let n=0;n<hi-lo;n++){
        const k=center+(n%2?-(n+1)/2:n/2);
        if(k<lo || k>=hi)continue;
        const {test,left,right}=bounds[k];
        if(left===right)continue;
        if(test[2]===4 && witnesses.slice(lo,hi+1).some((rows,j)=>
          rows.some(path=>negative(test,path)!==(lo+j<=k?left:right))))continue;
        m=k;break;
      }
      const {test,left}=bounds[m],a=build(lo,m),b=build(m+1,hi);
      if(a===b)return a;
      return store.intern([test===pole?pole:[...test,1],left?[a,b,0,0]:[b,a,0,0]]);
    }
    work.dustPathReconstructions+=active.length+contacts.length;
    work.meridionalSweeps=(work.meridionalSweeps??0)+1;
    work.meridionalIntervals=(work.meridionalIntervals??0)+sectors.length;
    const root=build(0,sectors.length-1);
    if(!detail)return root;
    const check=meridianIntervalCheck(q,C,r,e,tangent,dist,volume.bank,incidence,rayAt,store);
    return {q,root,witnesses,bounds,missed:law=>check(law,bands)};
  }
  const points=worldVertices.map(v=>v.q);
  for(const {a,b} of worldEdges){
    const d=minus(b.q,a.q),o=offset(a.q),den=dot(d,d);
    const center=-dot(o,d),disc=center*center-den*(dot(o,o)-r*r);
    if(disc<=0 || den===0)continue;
    for(const t of [(center-Math.sqrt(disc))/den,(center+Math.sqrt(disc))/den])
      if(t>0 && t<1)points.push(along(a.q,d,t));
  }
  const sections=meridianVertexSections(axis,ball,target,points,work);
  const rims=meridianPupilRims(axis,ball,target,worldEdges,range,work);
  const rimSectors=pupilRimSectors(target,rims);
  const partition=partitionReceiver(target,[...volume.receiverSections(target),...sections]);
  function matches(root,path){
    while(root>=0){
      const a=store.read(root,0),b=store.read(root,1),c=store.read(root,2);
      const h=store.read(root,3)===34?signedPole(path):incidence.side(a,b,c,path.p,path.d,path.end);root=store.read(root+1,Number(h>=0));
    }
    return root===path.program;
  }
  const root=partition.prepare(work,sites=>{
    const rimSites=rimSectors(sites);
    work.sampledPupilSectors=(work.sampledPupilSectors??0)+rimSites.length;
    const samples=[...sites,...rimSites].map(q=>sweep(q,true)).filter(r=>typeof r==='object');if(!samples.length)return -1;
    let root=samples[0].root;
    const covered=(sweep,at)=>sweep.witnesses.every(rows=>rows.every(r=>matches(at,r)));
    if(samples.slice(1).every(s=>covered(s,root)))return root;
    root=meridionalSectionOrder(samples,store,incidence,work,signedPole);
    const extra=sites.slice(1).map((q,i)=>sweep(times(plus(q,sites[1+(i+1)%(sites.length-1)]),.5),true))
      .filter(s=>typeof s==='object' && !covered(s,root));
    work.compiledMeridionalOrders=(work.compiledMeridionalOrders??0)+1;
    const measured=[...samples,...extra];
    const combine=rows=>rows.length===samples.length && rows.every((s,i)=>s===samples[i])?root:
      meridionalSectionOrder(rows,store,incidence,work,signedPole);
    const joint=combine(measured),ruled=meridianOrderRegions(measured,edgeFor,axis,ball,target,store,matches,combine,work);
    const checks=sites.slice(1).map(q=>sweep(along(q,minus(sites[0],q),.375),true)).filter(s=>typeof s==='object');
    const errors=law=>checks.reduce((sum,s)=>sum+s.missed(law).length,0);
    let best=joint;
    if(ruled!==joint && errors(ruled)<errors(joint))best=ruled;
    for(let pass=0;pass<2;pass++){
      const extra=measured.flatMap(s=>s.missed(best));
      if(!extra.length)break;
      const examples=extra.map(ray=>[ray]);
      measured.push({witnesses:examples,bounds:[],missed:()=>[]});
      const corrected=meridionalSectionOrder(measured,store,incidence,work,signedPole);
      if(corrected===best || errors(corrected)>=errors(best))break;
      work.verifiedMeridianCorrections=(work.verifiedMeridianCorrections??0)+examples.length;
      best=corrected;
    }
    return best;
  },
    (e,x,y,a,b)=>store.intern([[e.u,e.v,e.c,2+x+4*y],[a,b,0,0]]));
  work.meridionalDonorFields=(work.meridionalDonorFields??0)+1;
  return root<0?store.intern([[0,0,0,0],[root,root,0,0]]):root;
}
