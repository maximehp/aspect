// A segment with endpoints in boxes A and B lies in (1-t)A+tB, 0<=t<=1.
// Clip the parameter interval of the *entire family* against a donor node.
// The same test works after a lens, a mirror, or any composition of them.
function reaches(a,b,box){
  let start=0,stop=1;
  for(let k=0;k<3;k++){
    let x=a[k]-box[k+3],y=b[k]-box[k+3];
    if(x>0 && y>0)return false;
    if(x>0)start=Math.max(start,x/(x-y));
    if(y>0)stop=Math.min(stop,x/(x-y));
    x=box[k]-a[k+3];y=box[k]-b[k+3];
    if(x>0 && y>0)return false;
    if(x>0)start=Math.max(start,x/(x-y));
    if(y>0)stop=Math.min(stop,x/(x-y));
  }
  return start<=stop;
}

function endpointBox(points){
  const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
  for(const p of points)for(let k=0;k<3;k++){
    lo[k]=Math.min(lo[k],p[k]);hi[k]=Math.max(hi[k],p[k]);
  }
  // Include the readback endpoint p+d*t, depth rounding at grazing
  // incidence, and the parallel-face convention of the packed traversal.
  return [...lo,...hi].map((v,k)=>Math.fround(v+(k<3?-1:1)*.00012*(1+Math.abs(v))));
}

function signs(cell,box){
  let positive=0,negative=0;
  for(let i=0;i<4;i++){
    const f=cell.faces[i];let low=f[3],high=f[3];
    for(let k=0;k<3;k++){
      const l=f[k]*box[k],h=f[k]*box[k+3];
      low+=Math.min(l,h);high+=Math.max(l,h);
    }
    if(low>f[4])positive|=1<<i;
    if(high< -f[4])negative|=1<<i;
  }
  return positive+16*negative;
}

export function pencilMedia(bank,layout){
  return Array.from({length:layout.mediumCount},(_,i)=>{
    const base=bank[4*(layout.mediumBase+i)],count=bank[4*(base+4)],tree=bank[4*(base+4)+1];
    return Array.from({length:count},(_,j)=>{
      const at=4*(tree+2*j),offset=bank[at+7],next=bank[at+3],box=[];
      for(const v of [...bank.subarray(at,at+3),...bank.subarray(at+4,at+7)])box.push(v);
      for(let k=0;k<6;k++)box[k]+=(k<3?-1:1)*.00016*(1+Math.abs(box[k]));
      const faces=offset<0?null:Array.from({length:4},(_,k)=>{
        const o=4*offset,n=Array.from(bank.subarray(o+4*(k+1),o+4*(k+1)+3));
        const h=Number(k===0)-n.reduce((s,v,i)=>s+v*bank[o+i],0);
        const scale=n.reduce((s,v,i)=>s+Math.abs(v)*(1+Math.abs(bank[o+i])+Math.max(Math.abs(box[i]),Math.abs(box[i+3]))),0);
        return [...n,h,.00015*(1+scale)];
      });
      return {box,next,faces,index:j};
    });
  });
}

export function compileSegmentPencils(shapes,media,put,data,stats,eye){
  const start=performance.now(),camera=Boolean(eye),n=shapes.length;
  const origins=camera?[{i:-1,vertices:[eye]}]:shapes.filter(s=>s.kind===1 || s.kind===3 || s.kind===4);
  const root=put(-1,n,media.length,0),directory=data.length/4;
  for(let j=0;j<(camera?1:n);j++)put(-1,0,0,0);
  data[4*root]=directory;
  let programs=0,rows=0,full=0,empty=0,rejected=0,faceTerms=0,boxTests=0;
  const cache=new Map();
  const bool=media.map(m=>m.length>0);
  for(const origin of origins){
    const box=endpointBox(origin.vertices),o=put(...box.slice(0,3),0);put(...box.slice(3),0);
    data[4*(directory+(camera?0:origin.i))]=o;
    const targets=data.length/4;for(let j=0;j<n;j++)put(-1,0,0,0);
    data[4*o+3]=targets;
    for(const target of shapes){
      const bound=endpointBox(target.vertices);
      // The packed box test treats |d[k]| < 1e-8 as parallel, and its
      // barycentric test treats |dot(n,d)| < 1e-7 max|n| as parallel.
      // In either case it can keep a chord after its geometric exit. Also
      // allow subtraction/product rounding when p+d*t rounds into the
      // receiver box. The shader enforces these ray bounds before lookup.
      const reach=Math.fround(1+2*Math.hypot(...[0,1,2].map(k=>
        Math.max(Math.abs(box[k]-bound[k+3]),Math.abs(box[k+3]-bound[k])))));
      const drift=16*2**-23*reach+2e-6;
      const padded=b=>b.map((v,k)=>v+(k<3?-drift:drift));
      const startBox=padded(box);
      const axes=[0,1,2].sort((i,j)=>(bound[j+3]-bound[j])-(bound[i+3]-bound[i]));
      // Bisect the two long receiver coordinates. Small sheets and curved
      // bodies use a single enclosure. Coordinates only select a law;
      // the original receiver and its exact physical intersection stay live.
      const divisions=axes.slice(0,2).map(k=>!target.r && bound[k+3]-bound[k]>1?4:1);
      const [x,y]=axes,[nx,ny]=divisions;
      const hdr=put(...bound.slice(0,3),x+4*y);put(...bound.slice(3),nx+16*ny);
      data[4*(targets+target.i)]=hdr;
      data[4*(targets+target.i)+1]=reach;
      const tiles=data.length/4;
      for(let t=0;t<nx*ny*media.length;t++)put(-1,0,0,0);
      for(let v=0;v<ny;v++)for(let u=0;u<nx;u++){
        const area=bound.slice();
        for(const [axis,step,count] of [[x,u,nx],[y,v,ny]]){
          const width=(bound[axis+3]-bound[axis])/count,pad=.00012*(1+Math.max(Math.abs(bound[axis]),Math.abs(bound[axis+3])));
          area[axis]=bound[axis]+width*step-pad;
          area[axis+3]=bound[axis]+width*(step+1)+pad;
        }
        const endBox=padded(area);
        for(let i=0;i<media.length;i++){
          if(!bool[i])continue;
          const m=media[i],words=[];
          if(m.length>2**20 || !Number.isFinite(reach)){full++;continue;}
          for(let j=0;j<m.length;){
            const c=m[j];boxTests++;
            if(!reaches(startBox,endBox,c.box)){j=c.next;continue;}
            j++;if(!c.faces)continue;
            const a=signs(c,startBox),b=signs(c,endBox);
            if((a&b)>>4){rejected++;continue;}
            // A positive barycentric coordinate at both endpoints is
            // positive everywhere on the segment. Its face cannot clip it.
            const mask=15&~(a&b);
            words.push(c.index*16+mask);faceTerms+=4-mask.toString(2).replaceAll('0','').length;
          }
          programs++;if(!words.length)empty++;
          // Retain the hierarchy on very broad enclosures. An exhaustive
          // flat list is a poor representation of this family.
          if(words.length>m.length/12){full++;continue;}
          const key=words.join(','),slot=4*(tiles+((v*nx+u)*media.length+i));
          let addr=cache.get(key);
          if(addr===undefined){
            addr=put(words.length,0,0,0);
            for(let k=0;k<words.length;k+=4)put(words[k],words[k+1]??0,words[k+2]??0,words[k+3]??0);
            rows+=words.length;cache.set(key,addr);
          }
          data[slot]=addr;
        }
      }
    }
  }
  stats[camera?'eyeSegmentPencils':'surfaceSegmentPencils']={programs,distinct:cache.size,rows,empty,full,rejected,faceTerms,boxTests,bytes:(data.length/4-root)*16,ms:performance.now()-start};
  return root;
}

// The bounds check selects the ordinary packet law outside either certified
// finite support, including a rounded contact redirected to a different face.
export function segmentPencilShader(source,shapeCount){
  const setup=(p,d,t,a,b)=>'selectSegmentPencil('+[p,d,t,a,b].join(',')+');';
  for(const [call,p,d,end,a,b] of [
    ['let path=segment(q.p,q.d,h.t,true);','q.p','q.d','h.t','q.owner','h.id'],
    ['let medium=segment(eye,d,hit.t,true);','eye','d','hit.t','-1','hit.id'],
    ['let initial=segment(eye,d,pane.t,true);','eye','d','pane.t','-1','pane.id'],
    ['let path=segment(p,ray,hit.t,true);','p','ray','hit.t','pane.id','hit.id'],
  ]){
    if(!source.includes(call))throw Error('Unknown optical segment call '+call);
    source=source.replaceAll(call,setup(p,d,end,a,b)+call);
  }
  return source
    .replace('let region=dustRegion(j);var last=tree.x;',`let region=dustRegion(j);var last=tree.x;
      var cellProgram=-1;if(segmentPencil>=0){cellProgram=i32(viewRegions[segmentPencil+j].x);}
      if(cellProgram>=0){last=i32(viewRegions[cellProgram].x);}`)
    .replace('var leaf=tree.y+2*t;var entering=',`var leaf=tree.y+2*t;var faceMask=15u;
      if(cellProgram>=0){
        let named=i32(viewRegions[cellProgram+1+t/4][t%4]);leaf=tree.y+2*(named/16);faceMask=u32(named%16);
      }var entering=`)
    .replace('t=select(i32(low.w),t+1,region>=0);','t=select(i32(low.w),t+1,region>=0 || cellProgram>=0);')
    .replace('if(entering>=-1){if(i==entering)', 'if((faceMask&(1u<<u32(i)))==0u){continue;}if(entering>=-1){if(i==entering)')+
    `
    var<private> segmentPencil:i32;
    fn selectSegmentPencil(p:vec3f,d:vec3f,end:f32,origin:i32,receiver:i32){
      segmentPencil=-1;if(receiver<0){return;}
      let tables=vec2i(viewRegions[${shapeCount+1}].xy);
      let root=select(tables.x,tables.y,origin<0);
      let header=vec3i(viewRegions[root].xyz);
      let src=i32(viewRegions[header.x+max(0,origin)].x);if(src<0){return;}
      let s=viewRegions[src];let stop=viewRegions[src+1].xyz;
      if(any(p<s.xyz) || any(p>stop)){return;}
      let entry=viewRegions[i32(s.w)+receiver];let target=i32(entry.x);
      if(target<0 || !(end>=0. && end<=entry.y && all(abs(d)<=vec3f(2)))){return;}
      let a=viewRegions[target];let b=viewRegions[target+1];let q=p+d*end;
      if(any(q<a.xyz) || any(q>b.xyz)){return;}
      let axes=vec2i(i32(a.w)%4,i32(a.w)/4);let divisions=vec2i(i32(b.w)%16,i32(b.w)/16);
      let fraction=(q-a.xyz)/(b.xyz-a.xyz);
      let at=clamp(vec2i(vec2f(fraction[axes.x],fraction[axes.y])*vec2f(divisions)),vec2i(0),divisions-1);
      segmentPencil=target+2+(at.y*divisions.x+at.x)*header.z;
    }`;
}
