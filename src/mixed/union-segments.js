// The ordered union sum often uses the same aperture edge as a clipper,
// then as a contributing boundary. Schedule each projected segment into a
// register and keep it until its last nearby use. The addition order stays
// the same, including when an edge has several disconnected visible parts.
import {along,cross,dot,minus,times} from './region-geometry.js';
import {exposedRunProgram} from './aperture-arithmetic.js';
const programs=new WeakMap(),projections=new WeakMap();

// Adjacent hull edges meet at a world vertex. Intersecting their two
// projected lines can lose the corner when they become collinear.
// From material point P the finite lamp projection of vertex Q is
// (U.(Q-P), V.(Q-P)) / (N.(Q-P)).
export function prepareUnionTerms(store,light,terms){
  let cached=projections.get(light);
  if(!cached){
    const n=cross(light.u,light.v),square=dot(n,n);
    if(!square)return;
    const u=times(cross(light.v,n),1/square),v=times(cross(n,light.u),1/square);
    const normal=times(n,1/Math.sqrt(square)),vertices=new Map();
    const project=id=>{
      if(!vertices.has(id)){
        const q=[0,1,2].map(k=>store.read(id,k)),offset=minus(q,light.c),depth=-dot(normal,offset);
        const U=along(times(normal,dot(u,offset)),u,depth),V=along(times(normal,dot(v,offset)),v,depth);
        vertices.set(id,-2-store.intern([[...q,0],[...U,0],[...V,0],[...normal,0]]));
      }
      return vertices.get(id);
    };
    cached={project,corners:new Map(),ends:new Map(),segments:new Map()};projections.set(light,cached);
  }
  function corner(axis,other){
    const key=axis*16777216+other;
    if(cached.corners.has(key))return cached.corners.get(key);
    if(store.read(axis,0)!==1 || store.read(other,0)!==1){cached.corners.set(key,other);return other;}
    const a=store.read(axis,1),b=store.read(axis,2),c=store.read(other,1),d=store.read(other,2);
    const point=a===c || a===d?cached.project(a):b===c || b===d?cached.project(b):other;
    cached.corners.set(key,point);return point;
  }
  function endpoint(at){
    if(at<0)return at;
    if(!cached.segments.has(at)){
      const axis=store.read(at,0),a=store.read(at,1),b=store.read(at,2);
      cached.segments.set(at,store.intern([[axis,corner(axis,a),corner(axis,b),0]]));
    }
    return cached.segments.get(at);
  }
  for(const term of terms){
    if(term.interval)continue;
    const axis=term[0];term[1]=corner(axis,term[1]);term[2]=corner(axis,term[2]);
    if(term[3]<-1){
      const addr=-2-term[3];
      if(!cached.ends.has(addr))cached.ends.set(addr,-2-store.intern([[endpoint(store.read(addr,0)),endpoint(store.read(addr,1)),0,0]]));
      term[3]=cached.ends.get(addr);
    }
  }
}
export function unionSegments(store,terms,work,contours,masks){
  if(terms.length && terms[0].interval){
    const blocks=[];let first=0;
    for(const [i,end] of [...contours,terms.length].entries()){
      if(first===end)continue;
      const sign=i?-1:1,owner=i?masks[i-1].owner:-1,ops=[];
      // Split the instruction schedule when its live named vertices exceed
      // the evaluator's register file. Carry the same running sum across
      // the split, in the source contour's original order.
      function schedule(a,b){
        const code=exposedRunProgram(store,terms.slice(a,b).map(term=>term.interval),work);
        if(code!==null){ops.push([-5,code,0,sign]);return;}
        if(b===a+1){
          ops.push(terms[a]);work.namedIntervalFallbacks=(work.namedIntervalFallbacks??0)+1;return;
        }
        const mid=(a+b)>>1;schedule(a,mid);schedule(mid,b);
      }
      schedule(first,end);blocks.push([store.references(ops,-2,end-first),0,owner,0]);first=end;
    }
    work.orderedSilhouetteSchedules=(work.orderedSilhouetteSchedules??0)+blocks.length;
    return store.references(blocks,-6,terms.length);
  }
  // Consecutive exposed edges of a convex silhouette generally share a
  // physical world vertex. Both projected endpoints then have a closed
  // form independent of the line supporting the edge.
  let previous=null;
  const grouped=terms.length>=32 && contours.length>3;
  const starts=grouped?new Set(contours):null;
  const stream=terms.map(([axis,a,b,ends],i)=>{
    if(starts?.has(i))previous=null;
    if(ends< -1 && store.read(-2-ends,0)<0 && store.read(-2-ends,1)<0)ends=-1;
    if(ends>=-1 && a<0 && b<0){
      const op=previous===a?-2:-1;previous=b;
      return [op,a,b,ends];
    }
    previous=null;return [axis,a,b,ends];
  });
  if(grouped){
    // A change in one mask leaves the runs of the other silhouettes
    // intact. Intern each ordered run independently so neighbouring
    // material leaves share its edge operands and instruction sequence.
    const blocks=[];let first=0;
    for(const [i,end] of [...contours,terms.length].entries()){
      if(end>first){
        const run=[];
        for(let i=first;i<end;){
          const row=stream[i++];
          if(row[0]!==-2 || i===end || stream[i][0]!==-2 || row[3]!==stream[i][3]){
            run.push(row);continue;
          }
          const packed=[row[3]===1?-4:-3,row[2],stream[i++][2],0];
          if(i<end && stream[i][0]===-2 && stream[i][3]===row[3])packed[3]=stream[i++][2];
          run.push(packed);
          work.packedWorldCornerEdges=(work.packedWorldCornerEdges??0)+(packed[3]?3:2);
        }
        blocks.push([store.references(run,-2,end-first),0,i?masks[i-1].owner:-1,0]);
      }
      first=end;
    }
    work.factoredSilhouetteUnions=(work.factoredSilhouetteUnions??0)+1;
    return store.references(blocks,-6,terms.length);
  }
  const raw=store.references(stream,-2,terms.length);
  let cache=programs.get(store);if(!cache){cache=new Map();programs.set(store,cache);}
  if(!cache.has(raw))cache.set(raw,scheduleSegments(store,terms,work,raw));
  return cache.get(raw);
}
function scheduleSegments(store,terms,work,raw){
  const refs=new Map(),segments=[],schedule=[];
  function edge(a,b,c){
    const key=a+'/'+b+'/'+c;
    let i=refs.get(key);
    if(i===undefined){i=segments.length;refs.set(key,i);segments.push([a,b,c]);}
    return i;
  }
  const read=addr=>edge(store.read(addr,0),store.read(addr,1),store.read(addr,2));
  let uses=0;
  for(const [axis,left,right,ends] of terms){
    const row=[edge(axis,left,right),-1,-1,ends>=0?1:-1];uses++;
    if(ends< -1)for(let k=0;k<2;k++){
      const addr=store.read(-2-ends,k);if(addr>=0){row[1+k]=read(addr);uses++;}
    }
    schedule.push(row);
  }
  if(uses-segments.length<4)return raw;
  const next=new Int32Array(segments.length).fill(schedule.length),future=new Array(schedule.length);
  for(let i=schedule.length-1;i>=0;i--){
    const args=schedule[i];future[i]=args.slice(0,3).map(id=>id>=0?next[id]:-1);
    for(let j=0;j<3;j++)if(args[j]>=0)next[args[j]]=i;
  }
  const slots=[],resident=new Map(),ops=[];let loads=0;
  for(let i=0;i<schedule.length;i++){
    const args=schedule[i],use=[0,-1,-1,args[3]];
    for(let j=0;j<3;j++){
      const id=args[j];if(id<0)continue;
      let slot=resident.get(id);
      if(slot===undefined){
        if(slots.length<8)slot=slots.length;
        else{
          let far=-1;
          for(let k=0;k<slots.length;k++){
            const other=slots[k];
            if(other!==args[0] && other!==args[1] && other!==args[2] && next[other]>far){far=next[other];slot=k;}
          }
          resident.delete(slots[slot]);
        }
        slots[slot]=id;resident.set(id,slot);loads++;
        ops.push([slot,...segments[id]]);
      }
      use[j]=slot;next[id]=future[i][j];
    }
    use[0]=-1-use[0];ops.push(use);
  }
  if(loads*10>uses*8)return raw;
  work.reusedUnionSegments=(work.reusedUnionSegments??0)+uses-loads;
  return store.references(ops,-4,terms.length);
}
