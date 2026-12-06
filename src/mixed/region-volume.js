import {donorPartition} from './donor-partition.js';
import {sphereContactDonors} from './sphere-contact-donors.js';
import {donorReceiverSections,preparedDonorGeometry,sphereReceiverDonors} from './donor-receiver-sections.js';
// Store the named entry and exit supports of occupied media and the settled
// tetrahedral donors on a directed path. Film evaluation only projects these
// supports and evaluates the packet's exponential and polynomial moments.
import {minus,dot,cross} from './region-geometry.js';
import {outsideEnvelope} from './pencil-envelope.js';
export function volumeCompiler(shapes,bank,layout,store,work,displaced,fieldCache={},cameraIndex=false){
  const row=i=>Array.from(bank.subarray(4*i,4*i+4)),v3=i=>row(i).slice(0,3);
  const media=Array.from({length:layout.mediumCount},(_,i)=>{
    const base=bank[4*(layout.mediumBase+i)],rc=row(base),h=row(base+1),sigma=row(base+2),tree=row(base+4);
    let faces=[];
    if(rc[3]<0){
      faces=sigma[3]>0?Array.from({length:sigma[3]},(_,j)=>{
        const s=shapes[bank[4*(h[3]+j)]];return [...s.n,dot(s.n,s.c)];
      }):[0,1,2].flatMap(k=>[-1,1].map(sign=>{
        const n=[0,0,0];n[k]=sign;return [...n,sign*rc[k]+h[k]];
      }));
    }
    const bounds=rc[3]>=0?[shapes[rc[3]].lo,shapes[rc[3]].hi]:sigma[3]>0?
      Array.from({length:sigma[3]},(_,j)=>shapes[bank[4*(h[3]+j)]]).flatMap(s=>[s.lo,s.hi]):
      [-1,1].map(sign=>rc.slice(0,3).map((v,k)=>v+sign*h[k]));
    return {base,id:rc[3],bounds,faces:faces.map((f,k)=>({n:f.slice(0,3),h:f[3],shape:sigma[3]>0?bank[4*(h[3]+k)]:-1,addr:sigma[3]>0?
      store.intern([[4,bank[4*(h[3]+k)],0,0]]):store.intern([[3,base,k>>1,k%2?1:-1]])})),tree};
  });
  function planeSpan(faces,p,d,len){
    let a={t:0,id:-1},b={t:len,id:-2},nearestStart=-Infinity;
    for(const f of faces){
      const den=dot(d,f.n),h=f.h-dot(f.n,p);
      if(Math.abs(den)<1e-12){if(h<0)return null;continue;}
      const t=h/den;
      if(den<0 && t>a.t)a={t,id:f.addr};
      else if(den<0 && a.t===0 && t>nearestStart && t>=-8*2**-24){
        // The device evaluates the named near face before capping it at
        // zero. A sheet on a box wall can round a few ulps inside the span.
        nearestStart=t;a={t:0,id:f.addr};
      }
      if(den>0 && t<b.t)b={t,id:f.addr};
      else if(den>0 && b.id===-2 && t-len<=8*2**-24*(1+len)){
        // The terminal and this medium face share a rounded depth. Keep the
        // named face so the device can apply the packet's endpoint cap.
        b={t:len,id:f.addr};
      }
      if(a.t>=b.t)return null;
    }
    return [a,b];
  }
  function spans(m,p,d,len){
    work.mediumIntervalConstructions++;
    if(m.id<0)return planeSpan(m.faces,p,d,len);
    const s=shapes[m.id],off=minus(p,s.c),v=cross(off,d),disc=s.r*s.r-dot(v,v);
    if(disc<=0)return null;
    const b=-dot(off,d),r=Math.sqrt(disc),a=b-r,z=b+r;
    if(z<=0 || a>=len)return null;
    return [{t:Math.max(0,a),id:a>0?store.intern([[1,s.i,-1,0]]):-1},
      {t:Math.min(z,len),id:z<len?store.intern([[1,s.i,1,0]]):-2}];
  }
  const donors=[],indices=fieldCache.donorPartitions??=new Map();
  const sourceTerms=fieldCache.dustSourceTerms??=new Map();
  function sourceBits(offset){
    if(!sourceTerms.has(offset)){
      let bits=0;
      if(bank[4*offset+3]>0)for(let i=0;i<10;i++){
        const at=4*(offset+5+i);
        if(bank[at]!==0 || bank[at+1]!==0 || bank[at+2]!==0)bits|=1<<i;
      }
      sourceTerms.set(offset,bits);
    }
    return 64*sourceTerms.get(offset);
  }
  function cells(m,p,d,a,b){
    const items=[];
    if(!indices.has(m.base))indices.set(m.base,donorPartition(bank,m.tree,work));
    const index=indices.get(m.base);
    const cameraFaces=cameraIndex && index.offsets?(m.cameraFaces??=new Array(index.offsets.length)):undefined;
    const byId=cameraFaces??donors;
    for(const id of index(p,d,a.t,b.t,work,cameraFaces)){
      const offset=cameraFaces?index.offsets[id]:id;
      work.dustTetrahedronTests++;
      let planes=byId[id];
      if(!planes){
        planes=new Float64Array(cameraIndex?30:29);
        if(cameraIndex)work.donorSeparatorBytes=(work.donorSeparatorBytes??0)+8;
        for(let i=0;i<4;i++){
          const n=v3(offset+1+i).map(v=>-v),h=dot(n,v3(offset))+Number(i===0);
          const mag=Math.max(...n.map(Math.abs)),leading=-n.find(v=>Math.abs(v)>1e-6*mag);
          planes.set([...n,h,store.intern([[2,offset,i,0]]),mag,leading],7*i);
        }
        planes[28]=sourceBits(offset);byId[id]=planes;
      }
      let lo=-Infinity,hi=Infinity,enter=-1,leave=-2,firstFace=0,lastFace=0;
      for(let i=0;i<28;i+=7){
        const x=planes[i],y=planes[i+1],z=planes[i+2];
        const den=x*d[0]+y*d[1]+z*d[2],h=planes[i+3]-(x*p[0]+y*p[1]+z*p[2]);
        const mag=planes[i+5];
        if(Math.abs(den)<1e-7*mag){
          work.dustTangentClassifications=(work.dustTangentClassifications??0)+1;
          if(h< -2e-7*mag || (Math.abs(h)<=2e-7*mag && planes[i+6]<0)){hi=lo;break;}
          continue;
        }
        const t=h/den;
        if(den<0 && t>lo){lo=t;enter=planes[i+4];firstFace=1+i/7;}
        if(den>0 && t<hi){hi=t;leave=planes[i+4];lastFace=1+i/7;}
        if(lo>=hi || lo>=b.t || hi<=a.t)break;
      }
      if(Math.min(hi,b.t)<=Math.max(lo,a.t)){
        if(cameraIndex)planes[29]=lo>=b.t?firstFace:hi<=a.t?8*lastFace:firstFace+8*lastFace;
        continue;
      }
      if(cameraIndex)planes[29]=0;
      // A terminal on a simplex face can round to either side on the GPU.
      // Keep that face in the interval expression and cap its evaluated
      // depth by the occupied span. The packet applies exactly this cap.
      const entryFace=lo>=a.t-8*2**-24*(1+Math.abs(a.t));
      const exitFace=hi<=b.t+8*2**-24*(1+Math.abs(b.t));
      items.push([offset,entryFace?enter:a.id,exitFace?leave:b.id,
        (entryFace?firstFace:0)+8*(exitFace?lastFace:0)+planes[28]]);
    }
    return items.length?store.references(items):-1;
  }
  const byBase=new Map(media.map((m,i)=>[m.base,i]));
  function extinction(hits){
    const spans=[];
    for(let i=0;i<media.length;i++){
      if(!hits[i])continue;
      const cuts=[];
      for(const base of displaced.get(i)??[]){
        const cut=hits[byBase.get(base)];if(cut)cuts.push([cut[0].id,cut[1].id,0,0]);
      }
      const c=cuts.length?store.intern([[cuts.length,0,0,0],...cuts]):-1;
      spans.push([media[i].base,hits[i][0].id,hits[i][1].id,c]);
    }
    return spans.length?store.intern([[spans.length,0,0,0],...spans]):-1;
  }
  function compile(p,d,len,scatter,outgoing,excluded,chord){
    compile.transmission=[1,1,1];
    work.dustPathReconstructions++;
    const hits=media.map((m,i)=>{
      if(excluded?.has(i))return null;
      switch(chord?.media[i]){
        case 1:return null; // separated from the entire convex shell
        case 2:return [{t:0,id:-1},{t:len,id:-2}];
        case 3:return planeSpan(chord.ends,p,d,len);
        default:return spans(m,p,d,len);
      }
    }),out=[];
    if(outgoing){
      // The pencil starts on the exterior of this absorbing sphere. Its
      // forward root and zero are coincident in real arithmetic. Keep the
      // named far root even for a zero-length span so the GPU's rounded
      // crossing selects its own continuous depth on either side of zero.
      const index=byBase.get(outgoing.base),exit=hits[index]?.[1].t??0;
      const span=[{t:0,id:-1},{t:exit,id:outgoing.far}];span.atOrigin=true;
      hits[index]=span;
    }
    for(let i=0;i<media.length;i++){
      if(!hits[i])continue;
      let intervals=[hits[i]],occ=hits[i][1].t-hits[i][0].t;
      for(const base of displaced.get(i)??[]){
        const cut=hits[byBase.get(base)];if(!cut)continue;
        occ-=Math.max(0,Math.min(hits[i][1].t,cut[1].t)-Math.max(hits[i][0].t,cut[0].t));
        intervals=intervals.flatMap(([a,b])=>{
          if(cut.atOrigin && a.t===0 && cut[1].t===0)return [[cut[1],b]];
          if(cut[1].t<=a.t||cut[0].t>=b.t)return [[a,b]];
          return [...(cut[0].t>a.t?[[a,cut[0]]]:[]),...(cut[1].t<b.t?[[cut[1],b]]:[])];
        });
      }
      const sigma=v3(media[i].base+2);
      compile.transmission=compile.transmission.map((v,k)=>v*Math.exp(-sigma[k]*Math.max(0,occ)));
      for(let [a,b] of intervals){
        // The packed field skips a displaced interval when its length is
        // too short to change the occupied length of the enclosing medium.
        // Preserve that rounding at departure, using the already named
        // two ends of the host and the end of its one displacing interval.
        if(scatter && media[i].tree[0] && intervals.length===1 && a!==hits[i][0] && b===hits[i][1] &&
           (displaced.get(i)??[]).filter(base=>hits[byBase.get(base)]).length===1){
          a={t:a.t,id:store.intern([[5,a.id,hits[i][0].id,b.id]])};
          work.displacedDonorEndpointLaws=(work.displacedDonorEndpointLaws??0)+1;
        }
        out.push({t:a.t,row:[media[i].base,a.id,b.id,scatter?cells(media[i],p,d,a,b):-1]});
      }
    }
    return out.length?store.intern([[out.length,extinction(hits),0,0],...out.map(s=>s.row)]):-1;
  }
  const chordPairs=new Map();
  compile.facetChord=(entry,exit,p,d,len,chart)=>{
    let pairs=chordPairs.get(entry);
    if(!pairs)chordPairs.set(entry,pairs=new Map());
    if(!pairs.has(exit)){
      const m=media[chart.media.indexOf(3)];
      const ends=m.faces.filter(f=>f.shape===entry || f.shape===exit);
      if(ends.length!==2)throw Error('Incomplete certified convex chord');
      pairs.set(exit,{ends,media:chart.media});
    }
    work.worldFacetVolumeReads=(work.worldFacetVolumeReads??0)+1;
    return compile(p,d,len,true,undefined,undefined,pairs.get(exit));
  };
  // A complete chord of a purely absorbing sphere has one expression
  // wherever every other medium either misses the ball or contains it
  // and is displaced by it. Certify that relationship in scene space.
  const interiors=new Map();
  for(const m of media){
    if(m.id<0 || m.tree[0] || displaced.get(byBase.get(m.base))?.length)continue;
    const s=shapes[m.id],hits=Array(media.length),span=[{id:-1},{id:-2}];
    hits[byBase.get(m.base)]=span;
    let certified=true;
    for(const [j,other] of media.entries()){
      if(other===m)continue;
      if(other.id>=0){
        const b=shapes[other.id];
        if(Math.hypot(...minus(b.c,s.c))>b.r+s.r+1e-6)continue;
      }else{
        const heights=other.faces.map(f=>f.h-dot(f.n,s.c));
        const reaches=other.faces.map(f=>s.r*Math.hypot(...f.n));
        if(heights.some((h,k)=>h < -reaches[k]-1e-6))continue;
        if(heights.every((h,k)=>h>reaches[k]+1e-6) && displaced.get(j)?.includes(m.base)){
          hits[j]=span;continue;
        }
      }
      certified=false;break;
    }
    if(certified){
      const around=media.filter((other,j)=>other!==m && hits[j]);
      interiors.set(m.id,{hits,around,base:m.base,sigma:v3(m.base+2)});
    }
  }
  compile.interior=(s,p,d,len)=>{
    const law=interiors.get(s.i);if(!law)return;
    work.dustPathReconstructions++;work.mediumIntervalConstructions++;
    work.absorbingChordTests=(work.absorbingChordTests??0)+1;
    const off=minus(p,s.c),perp=cross(off,d),disc=s.r*s.r-dot(perp,perp);
    if(disc<=0)return;
    const center=-dot(off,d),radius=Math.sqrt(disc);
    if(center-radius>0 || center+radius<len){
      // Only the two endpoint intervals can contain surrounding material.
      // Their donors and barycentric endpoint laws keep the original order.
      const lo=Math.max(0,center-radius),hi=Math.min(len,center+radius);
      if(hi<=lo || lo>4e-7 || len-hi>4e-7 || law.around.length>1)return;
      const start={id:-1,t:0},end={id:-2,t:len};
      law.near??=store.intern([[1,s.i,-1,0]]);law.far??=store.intern([[1,s.i,1,0]]);
      const a=lo>0?{id:law.near,t:lo}:start,b=hi<len?{id:law.far,t:hi}:end;
      const outside=law.around[0];
      let first=-2,last=-2,T=law.sigma.map(v=>Math.exp(-v*(hi-lo)));
      if(outside){
        const contacts=fieldCache.sphereContactDonors??=new Map();
        if(!contacts.has(s.i))contacts.set(s.i,sphereContactDonors(bank,outside.tree,s));
        law.endpointPrograms??=new WeakMap();
        function endpoint(left,right){
          const ids=contacts.get(s.i)(p.map((v,k)=>v+left.t*d[k]),work);
          if(!ids)return cells(outside,p,d,left,right);
          work.certifiedChordEndpoints=(work.certifiedChordEndpoints??0)+1;
          if(!ids.length)return -1;
          let pair=law.endpointPrograms.get(ids);
          if(!pair){pair=[];law.endpointPrograms.set(ids,pair);}
          const k=Number(left.id!==-1);
          return pair[k]??=store.references(ids.map(id=>[id,left.id,right.id,sourceBits(id)]));
        }
        if(lo>0)first=endpoint(start,a);
        if(hi<len)last=endpoint(b,end);
        const external=law.outsideSigma??=v3(outside.base+2);
        const length=Math.max(0,len-(hi-lo));
        T=T.map((v,k)=>v*Math.exp(-external[k]*length));
      }
      compile.transmission=T;
      work.absorbingChordEndpointRegions=(work.absorbingChordEndpointRegions??0)+1;
      // Two endpoint donor lists and the two named sphere supports
      // determine the whole chord, including its displacement profile.
      // Keep absence distinct from an occupied span with no emission.
      const key=4*(first+2)+Number(lo>0)+2*Number(hi<len);
      law.chords??=new Map();
      let endings=law.chords.get(key);
      if(!endings){endings=new Map();law.chords.set(key,endings);}
      if(endings.has(last)){
        work.reusedChordPrograms=(work.reusedChordPrograms??0)+1;
        return endings.get(last);
      }
      const hits=law.hits.slice();hits[byBase.get(law.base)]=[a,b];
      const pure=[law.base,a.id,b.id,-1],rows=[];
      if(first!==-2)rows.push([outside.base,start.id,a.id,first]);
      if(last!==-2)rows.push([outside.base,b.id,end.id,last]);
      if(outside && byBase.get(outside.base)<byBase.get(law.base))rows.push(pure);
      else rows.unshift(pure);
      const at=store.intern([[rows.length,extinction(hits),0,0],...rows]);
      endings.set(last,at);return at;
    }
    work.absorbingChordEvaluations=(work.absorbingChordEvaluations??0)+1;
    law.program??=store.intern([[1,extinction(law.hits),0,0],[law.base,-1,-2,-1]]);
    compile.transmission=law.sigma.map(v=>Math.exp(-v*len));return law.program;
  };
  compile.outgoing=(ball,p,d,len,target)=>{
    const law=interiors.get(ball.i);
    const excluded=target?visiblePencil(ball,target).excluded:undefined;
    if(!law || dot(minus(p,ball.c),d)<0)return compile(p,d,len,true,undefined,excluded);
    law.far??=store.intern([[1,ball.i,1,0]]);
    return compile(p,d,len,true,law,excluded);
  };
  compile.farFrom=ball=>1+ball.r+Math.max(0,...media.map(m=>Math.hypot(
    ...ball.c.map((v,k)=>Math.max(...m.bounds.map(q=>Math.abs(q[k]-v)))))));
  compile.worldDonors=()=>preparedDonorGeometry(bank,layout,fieldCache);
  compile.receiverSections=target=>donorReceiverSections(bank,layout,fieldCache,target,work);
  // A segment ending at the first visible surface cannot traverse a closed
  // dielectric whose complete boundary participates in that same visibility
  // test. A chart witness behind the dielectric can cross it even though the
  // drawing is only used on its visible side. Condition the donor expression
  // on the already established first hit. Keep endpoint media for their
  // rounded boundary intervals and free-standing volumes for their donors.
  const enclosed=media.map((m,i)=>{
    const count=bank[4*(m.base+2)+3],list=bank[4*(m.base+1)+3];
    const boundary=m.id>=0?[shapes[m.id]]:Array.from({length:count},(_,j)=>shapes[bank[4*(list+j)]]);
    if(!boundary.length || boundary.some(s=>s?.kind!==3 || s.mediumIndex!==i))return;
    return {boundary,lo:[0,1,2].map(k=>Math.min(...m.bounds.map(q=>q[k]))),
      hi:[0,1,2].map(k=>Math.max(...m.bounds.map(q=>q[k])))};
  });
  compile.interiorDonors=i=>{
    const solid=enclosed[i],base=media[i].base;
    return compile.worldDonors().filter(tet=>!(displaced.get(tet.mediumIndex)??[]).includes(base) &&
      (!solid || !solid.lo.some((v,k)=>tet.every(p=>p[k]<v-1e-6) || tet.every(p=>p[k]>solid.hi[k]+1e-6))));
  };
  function excludedMedia(lo,hi,target){
    const excluded=new Set();
    for(const [i,solid] of enclosed.entries()){
      if(!solid || solid.boundary.includes(target))continue;
      if(lo.some((v,k)=>v>solid.hi[k]+1e-6 || hi[k]<solid.lo[k]-1e-6))excluded.add(i);
    }
    return excluded;
  }
  const visiblePencils=fieldCache.visibleDonorPencils??=new Map();
  function visiblePencil(ball,target){
    const key=ball.i*shapes.length+target.i;
    if(!visiblePencils.has(key)){
      const excluded=excludedMedia(ball.lo,ball.hi,target);
      const all=compile.worldDonors(),donors=sphereReceiverDonors(ball,target,all,excluded);
      work.excludedLensDonors=(work.excludedLensDonors??0)+all.length-donors.length;
      visiblePencils.set(key,{excluded,donors});
    }
    return visiblePencils.get(key);
  }
  compile.visibleDonors=(ball,target)=>visiblePencil(ball,target).donors;
  compile.fork=target=>volumeCompiler(shapes,bank,layout,target,work,displaced,fieldCache,cameraIndex);
  compile.bank=bank;
  // The cone contains the whole exterior leg, from any outward departure
  // to any of the finite receiving sheets. Each retained density has its
  // own polynomial and barycentric halfspaces in the authenticated bank.
  function stackMedium({ball,back,envelope}){
    let host;
    for(const m of media){
      if(m.id===ball.i)continue; // An outward ray cannot re-enter this convex ball.
      const lo=[0,1,2].map(k=>Math.min(...m.bounds.map(p=>p[k]))),hi=[0,1,2].map(k=>Math.max(...m.bounds.map(p=>p[k])));
      if(outsideEnvelope({lo,hi},envelope))continue;
      if(host || m.id>=0 || !m.faces.every(({n,h})=>Math.max(dot(n,ball.c)+ball.r*Math.hypot(...n),
        ...back.v.map(q=>dot(n,q)))<=h-2e-5))return;
      host=m;
    }
    if(!host)return {base:-1,rows:[]};
    const rows=[];
    for(let i=0;i<host.tree[0];i++){
      const at=4*(host.tree[1]+2*i),offset=bank[at+7];
      if(offset<0)continue;
      const bits=sourceBits(offset);
      if(!bits && [0,1,2,3].every(j=>{
        const row=4*bank[4*(offset+j+1)+3];
        return bank[row]===0 && bank[row+1]===0 && bank[row+2]===0;
      }))continue;
      const lo=Array.from(bank.subarray(at,at+3)),hi=Array.from(bank.subarray(at+4,at+7));
      work.stackDonorBounds=(work.stackDonorBounds??0)+1;
      if(outsideEnvelope({lo,hi},envelope))continue;
      const root=v3(offset);let mask=0,empty=false;
      for(let j=0;j<4;j++){
        const n=v3(offset+1+j),h=Number(j===0)-dot(n,root),mid=dot(n,ball.c)+h,extent=ball.r*Math.hypot(...n);
        const ends=back.v.map(q=>dot(n,q)+h),guard=2e-5*(1+Math.hypot(...n));
        work.stackDonorSupports=(work.stackDonorSupports??0)+1;
        if(Math.max(mid+extent,...ends)<-guard){empty=true;break;}
        if(Math.min(mid-extent,...ends)<=guard)mask|=1<<j;
      }
      if(!empty)rows.push([offset,-16-mask,-2,bits]);
    }
    work.stackDonorTerms=(work.stackDonorTerms??0)+rows.length;
    return {base:host.base,rows};
  }
  compile.stackChord=stack=>{
    if(!('medium' in stack))stack.medium=stackMedium(stack);
    const medium=stack.medium;if(!medium)return;
    const {base,rows}=medium;if(base<0)return -1;
    const list=rows.length?store.references(rows):-1;
    const ext=store.intern([[1,0,0,0],[base,-1,-2,-1]]);
    return store.intern([[1,ext,0,0],[base,-1,-2,list]]);
  };
  // A short straight bundle can be entirely inside one homogeneous medium.
  // Its indexed tetrahedra already carry all four affine barycentric laws.
  // Keep only halfspaces that can change sign between these endpoints.
  // These rows apply to arbitrary chords satisfying the same inequalities.
  compile.boundedChord=points=>{
    const lo=[0,1,2].map(k=>Math.min(...points.map(p=>p[k])));
    const hi=[0,1,2].map(k=>Math.max(...points.map(p=>p[k])));
    let host;
    for(const m of media){
      const apart=lo.some((x,k)=>m.bounds.every(q=>q[k]<x-2e-5) ||
        m.bounds.every(q=>q[k]>hi[k]+2e-5));
      if(apart)continue;
      if(host || m.id>=0 || !m.faces.every(f=>points.every(p=>dot(f.n,p)<f.h-2e-5)))return;
      host=m;
    }
    if(!host)return -1;
    const candidates=indices.get(host.base)?.box?.(lo,hi,work);if(!candidates)return;
    const rows=[];
    for(const donor of candidates){
      let mask=0,excluded=false;
      for(const [j,[x,y,z,h]] of donor.planes.entries()){
        const distance=points.map(p=>x*p[0]+y*p[1]+z*p[2]+h);
        const guard=2e-5*(1+Math.abs(x)+Math.abs(y)+Math.abs(z));
        work.chordSupportBounds=(work.chordSupportBounds??0)+1;
        if(Math.max(...distance)<-guard){excluded=true;break;}
        if(Math.min(...distance)<=guard)mask|=1<<j;
      }
      if(!excluded)rows.push([donor.offset,-16-mask,-2,sourceBits(donor.offset)]);
      if(rows.length>8)return;
    }
    work.chordDonors=(work.chordDonors??0)+rows.length;
    const list=rows.length?store.references(rows):-1;
    const term=[host.base,-1,-2,-1],ext=store.intern([[1,0,0,0],term]);
    return store.intern([[1,ext,0,0],[host.base,-1,-2,list]]);
  };
  compile.visibleSegment=(origin,eye,target)=>{
    const excluded=excludedMedia(origin?.lo??eye,origin?.hi??eye,target);
    if(!excluded.size)return (p,d,t)=>compile(p,d,t,true);
    work.exteriorDonorPencils=(work.exteriorDonorPencils??0)+1;
    return (p,d,t)=>{
      work.excludedSolidSpans=(work.excludedSolidSpans??0)+excluded.size;
      return compile(p,d,t,true,undefined,excluded);
    };
  };
  const read=store.read;
  function depth(at,p,d,len){
    if(at<0)return at===-1?0:len;
    const kind=read(at,0),id=read(at,1),k=read(at,2),sign=read(at,3);
    if(kind===3)return (bank[4*id+k]-p[k])/d[k]+sign*bank[4*(id+1)+k]/d[k];
    if(kind===4){const s=shapes[id];return dot(s.n,minus(s.c,p))/dot(s.n,d);}
    if(kind===1){const s=shapes[id],off=minus(p,s.c),v=cross(off,d);
      return -dot(off,d)+k*Math.sqrt(Math.max(0,s.r*s.r-dot(v,v)));}
    throw Error('Unexpected extinction support '+kind);
  }
  compile.transmitPrepared=(at,p,d,len)=>{
    const T=[1,1,1];if(at<0)return T;const ex=read(at,1);
    for(let i=0;i<read(ex,0);i++){
      const row=ex+1+i,base=read(row,0),lo=Math.max(0,depth(read(row,1),p,d,len)),
        hi=Math.min(len,depth(read(row,2),p,d,len)),cut=read(row,3);
      let occ=Math.max(0,hi-lo);
      if(cut>=0)for(let j=0;j<read(cut,0);j++){
        const c=cut+1+j;occ-=Math.max(0,Math.min(hi,depth(read(c,1),p,d,len))-Math.max(lo,depth(read(c,0),p,d,len)));
      }
      for(let k=0;k<3;k++)T[k]*=Math.exp(-bank[4*(base+2)+k]*Math.max(0,occ));
    }
    return T;
  };
  return compile;
}
export function volumeExpressionShader(source){
  const start=source.indexOf('let len=hi-lo;let x=k*len;'),end=source.indexOf('var upstream=',start);
  if(start<0||end<0)throw Error('Unknown settled volume moments');
  // Retain the ordered sum of the field's nonzero polynomial terms. The
  // coefficient mask belongs to the settled tetrahedron and is reusable at
  // every endpoint, including on the other side of a glass interface.
  const moment=source.slice(start,end).replace(/\s*}\s*$/,'')
    .replace('if(bank[offset].w>0.){scatter+=','if((sourceBits&(1u<<u32(i)))!=0u){scatter+=')
    .replace('if(bank[offset].w>0.){','if((sourceBits>>4u)!=0u){')
    .replace('let u=z[i]+g[i]*lo;let v=z[j]+g[j]*lo;',
      'if((sourceBits&(16u<<u32(pair)))==0u){pair++;continue;}let u=z[i]+g[i]*lo;let v=z[j]+g[j]*lo;');
  return `
  var<private> donorPage:i32;
  fn boundaryDepth(at:i32,p:vec3f,d:vec3f,end:f32)->f32{
    if(at<0){return select(end,0.,at== -1);}let f=vec4i(expr[at]);
    if(f.x==0){let q=expr[at+1];return (q.w-dot(q.xyz,p))/dot(q.xyz,d);}
    if(f.x==3){let along=(bank[f.y][f.z]-p[f.z])/d[f.z];let h=abs(bank[f.y+1][f.z]/d[f.z]);
      return select(along-h,along+h,(f.w>0)==(d[f.z]>0.));}
    if(f.x==4){let s=shapes[f.y];return dot(s.center.xyz-p,s.normal.xyz)/dot(d,s.normal.xyz);}
    if(f.x==1){let s=shapes[f.y];let off=p-s.center.xyz;let v=cross(off,d);
      return -dot(off,d)+f32(f.z)*sqrt(max(0.,s.center.w*s.center.w-dot(v,v)));}
    let v=bank[f.y+1+f.z].xyz;return -(dot(v,p-bank[f.y].xyz)+f32(f.z==0))/dot(v,d);
  }
  fn scatteringDepth(at:i32,p:vec3f,d:vec3f,end:f32)->f32{
    if(at<0 || expr[at].x!=5.){return boundaryDepth(at,p,d,end);}
    let law=vec4i(expr[at]);let start=max(0.,boundaryDepth(law.z,p,d,end));
    let stop=min(end,boundaryDepth(law.w,p,d,end));
    let cut=clamp(boundaryDepth(law.y,p,d,end),start,max(start,stop));
    let length=max(0.,stop-start);let occupied=length-(cut-start);
    return select(start,cut,bitcast<u32>(occupied)<bitcast<u32>(length));
  }
  fn preparedTransmission(at:i32,p:vec3f,d:vec3f,end:f32,prefix:f32)->vec3f{
    var T=vec3f(1);if(at<0){return T;}
    for(var i=0;i<i32(expr[at].x);i++){
      let row=vec4i(expr[at+1+i]);
      let lo=max(0.,boundaryDepth(row.y,p,d,end));let hi=min(prefix,boundaryDepth(row.z,p,d,end));
      var length=max(0.,hi-lo);
      if(row.w>=0){for(var j=0;j<i32(expr[row.w].x);j++){
        let cut=vec2i(expr[row.w+1+j].xy);
        length-=max(0.,min(hi,boundaryDepth(cut.y,p,d,end))-max(lo,boundaryDepth(cut.x,p,d,end)));
      }}
      T*=exp(-bank[row.x+2].xyz*max(0.,length));
    }
    return T;
  }
  fn regionTransmission(at:i32,p:vec3f,d:vec3f,end:f32)->vec3f{
    if(at<0){return vec3f(1);}if(expr[at].y== -8.){return windowTransmission(at,p,d,end);}return preparedTransmission(i32(expr[at].y),p,d,end,end);
  }
  fn regionAir(at:i32,p:vec3f,d:vec3f,end:f32)->Segment{
    var result=Segment(vec3f(1),vec3f(0));if(at<0){donorPage=0;return result;}
    let extinction=i32(expr[at].y);
    ${source.includes('fn closedRay(')?'if(closedRay(p,d)){result.T=preparedTransmission(extinction,p,d,end,end);donorPage=0;return result;}':''}
    for(var j=0;j<i32(expr[at].x);j++){
      let s=vec4i(expr[at+1+j]);let base=s.x;
      let sp=clamp(vec2f(scatteringDepth(s.y,p,d,end),boundaryDepth(s.z,p,d,end)),vec2f(0),vec2f(end));
      let k=bank[base+2].xyz;let alb=bank[base+3];var scatter=vec3f(0);
      if(s.w>=0 && sp.y>sp.x){for(var h=0;h<i32(expr[s.w].x);h++){
        let donorAddress=i32(expr[s.w+1+h/4][h%4]);let donor=vec4i(expr[donorAddress]);let offset=donor.x;
        var z:vec4f;var g:vec4f;let off=p-bank[offset].xyz;
        for(var i=0;i<4;i++){let v=bank[offset+1+i].xyz;z[i]=dot(v,off)+f32(i==0);g[i]=dot(v,d);}
        // A tetrahedron's own named bounding planes are its barycentric
        // zeros. Reuse those affine values in the exponential moments.
        let sourceBits=u32(donor.w)>>6u;
        let entry=donor.w%8;let exit=(donor.w/8)%8;var lo=sp.x;var hi=sp.y;
        if(donor.y<= -16){
          let mask=u32(-16-donor.y);
          for(var i=0;i<4;i++){if((mask&(1u<<u32(i)))==0u){continue;}
            let first=z[i];let last=z[i]+end*g[i];
            if(first<0. && last<0.){hi=lo;break;}
            if(first<0.){lo=max(lo,-first/g[i]);}
            if(last<0.){hi=min(hi,-first/g[i]);}
            if(first==0. && last==0.){
              let normal=bank[offset+1+i].xyz;
              let m=max(max(abs(normal.x),abs(normal.y)),abs(normal.z))*1e-6;
              let leading=select(select(normal.z,normal.y,abs(normal.y)>m),normal.x,abs(normal.x)>m);
              if(leading<0.){hi=lo;break;}
            }
          }
        }else if(entry!=0){lo=clamp(-z[entry-1]/g[entry-1],sp.x,sp.y);}
        else if(donor.y!=s.y){lo=clamp(scatteringDepth(donor.y,p,d,end),sp.x,sp.y);}
        if(exit!=0){hi=clamp(-z[exit-1]/g[exit-1],sp.x,sp.y);}
        else if(donor.z!=s.z){hi=clamp(boundaryDepth(donor.z,p,d,end),sp.x,sp.y);}
        if(hi<=lo){continue;}
        // Extend the settled polynomial from the material simplex when a
        // region crosses a donor event. Its two endpoint coordinates stay
        // barycentric. The expression uses the two preselected depth faces.
        var atLow:vec4f;var atHigh:vec4f;
        for(var i=0;i<4;i++){atLow[i]=z[i]+g[i]*lo;atHigh[i]=z[i]+g[i]*hi;}
        if(min(min(atLow.x,atLow.y),min(atLow.z,atLow.w))<-.0001 ||
           min(min(atHigh.x,atHigh.y),min(atHigh.z,atHigh.w))<-.0001){
        atLow=max(atLow,vec4f(0));atLow/=max(1e-20,dot(atLow,vec4f(1)));
        atHigh=max(atHigh,vec4f(0));atHigh/=max(1e-20,dot(atHigh,vec4f(1)));
        let change=atHigh-atLow;
        for(var i=0;i<4;i++){g[i]=change[i]/(hi-lo);z[i]=atLow[i]-g[i]*lo;}
        }
        ${moment}
      }}
      if(s.w>=0){result.S+=preparedTransmission(extinction,p,d,end,sp.x)*scatter;}
    }result.T=preparedTransmission(extinction,p,d,end,end);donorPage=0;return result;
  }`.replaceAll('expr[','expr[donorPage + ');
}
