// Keep only the reachable donor laws of a lens section in the pose. Trial
// subdivisions include many valid ray programs that no final leaf selects.
// All references below are typed by the corresponding GPU instruction.
import {expressionStore} from './region-geometry.js';
import {donorIncidences} from './donor-incidence.js';
import {donorExtinction} from './donor-extinction.js';

function copyDonorField(from,to){
  const faces=new Map(),cuts=new Map(),profiles=new Map(),lists=new Map(),paths=new Map(),branches=new Map();
  const row=at=>[0,1,2,3].map(k=>from.read(at,k));
  function copy(at,cache,make){
    if(at<0)return at;
    if(!cache.has(at))cache.set(at,make(at));
    return cache.get(at);
  }
  const face=at=>copy(at,faces,i=>{
    const r=row(i);
    if(r[0]===5)for(let k=1;k<4;k++)r[k]=face(r[k]);
    return to.intern(r[0]===0?[r,row(i+1)]:[r]);
  });
  const separated=at=>copy(at,cuts,i=>{
    const words=[row(i)];
    for(let j=0;j<words[0][0];j++){
      const r=row(i+1+j);words.push([face(r[0]),face(r[1]),0,0]);
    }
    return to.intern(words);
  });
  const extinction=at=>copy(at,profiles,i=>{
    const words=[row(i)];
    for(let j=0;j<words[0][0];j++){
      const r=row(i+1+j);words.push([r[0],face(r[1]),face(r[2]),separated(r[3])]);
    }
    return to.intern(words);
  });
  const donors=at=>copy(at,lists,i=>{
    const words=[];
    for(let j=0;j<from.read(i,0);j++){
      const r=row(from.read(i+1+(j>>2),j%4));words.push([r[0],face(r[1]),face(r[2]),r[3]]);
    }
    return to.references(words);
  });
  const path=at=>copy(at,paths,i=>{
    const h=row(i);h[1]=extinction(h[1]);const words=[h];
    for(let j=0;j<h[0];j++){
      const r=row(i+1+j);words.push([r[0],face(r[1]),face(r[2]),donors(r[3])]);
    }
    return to.intern(words);
  });
  function branch(at){
    if(at<0)return -2-path(-2-at);
    return copy(at,branches,i=>{
      const line=row(i),r=row(i+1);if(line[3]===34)line[1]=to.intern([row(line[1])]);
      if(line[3]===35)line[0]=to.intern([row(line[0]),row(line[0]+1),row(line[0]+2)]);
      return to.intern([line,[branch(r[0]),branch(r[1]),r[2],r[3]]]);
    });
  }
  return branch;
}

// A pose directory names a page and a local root. Every pointer inside
// the reachable donor DAG is still an exact float32 integer. Only the
// small directory row is fixed up when all pose expressions are known.
export function donorPages(main,source,work){
  const pages=[],roots=new Map();
  function install(from,root){
    let page=pages.at(-1);
    if(!page || page.store.data.byteLength+from.data.byteLength>240*1024*1024){
      if(page){page.store.seal();page.copies=null;}
      const store=expressionStore();
      page={store,volume:source.fork(store),common:donorExtinction(store,work),
        table:main.put(0,0,0,0),copies:new WeakMap()};pages.push(page);
    }
    if(!page.copies.has(from))page.copies.set(from,copyDonorField(from,page.store));
    const before=page.store.data.byteLength,at=page.copies.get(from)(root);
    work.retainedLensBytes=(work.retainedLensBytes??0)+page.store.data.byteLength-before;
    const wrapper=main.intern([[at,page.table,0,36]]);
    if(!roots.has(wrapper))roots.set(wrapper,{store:page.store,volume:page.volume,common:page.common,at});
    return wrapper;
  }
  function pack(){
    let rows=main.data.length/4;
    for(const page of pages){
      const base=Math.ceil(rows/256);main.data[4*page.table]=base;
      rows=base*256+page.store.data.length/4;
    }
    const segments=[{offset:0,words:main.seal()}];
    for(const page of pages)segments.push({offset:4096*main.read(page.table,0),words:page.store.seal()});
    work.donorPages=pages.length;work.poseDirectoryBytes=main.data.byteLength;
    return {segments,bytes:16*rows};
  }
  return {install,pack,roots};
}

export function donorWorkspace(volume,bank,installed,work,pages){
  let arena;
  return ()=>{
    if(!arena || arena.store.data.byteLength>16*1024*1024){
      const store=expressionStore(),relocate=pages?undefined:copyDonorField(store,installed);
      arena={store,volume:volume.fork(store),incidence:donorIncidences(store,bank,work),
        signatures:new Map(),install:root=>{
          work.peakLensWitnessBytes=Math.max(work.peakLensWitnessBytes??0,store.data.byteLength);
          if(pages)return pages.install(store,root);
          const start=installed.data.byteLength,at=relocate(root);
          work.retainedLensBytes=(work.retainedLensBytes??0)+installed.data.byteLength-start;
          return at;
        }};
      work.lensWitnessArenas=(work.lensWitnessArenas??0)+1;
    }
    return arena;
  };
}
