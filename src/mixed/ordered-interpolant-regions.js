import {interpolantProgram} from './aperture-arithmetic.js';
import {along,minus} from './region-geometry.js';

// Select the complete, already compiled contour by incidence of a named
// interpolated corner and a named supporting plane. Independent corners
// can exchange their clipping ancestry in the same receiver polygon.
export function orderedInterpolantRegions(store,lamp,readEvents,witness,work){
  function events(r){return r.events??=readEvents(r.p);}
  function tree(rows){
    const labels=new Set(rows.map(r=>r.program));
    if(labels.size===1)return rows[0];
    let best,balance=0;
    for(const [key,event] of events(rows[0])){
      const sets=[new Set(),new Set()],parts=[[],[]];
      for(const r of rows){
        const e=events(r).get(key);if(!e)break;
        sets[e.sign].add(r.program);parts[e.sign].push(r);
      }
      if(parts[0].length+parts[1].length!==rows.length)continue;
      const gain=labels.size-Math.max(sets[0].size,sets[1].size);
      const score=gain*Math.min(parts[0].length,parts[1].length);
      if(score>balance){balance=score;best={key,event,parts};}
    }
    if(!best)return;
    const children=best.parts.map(tree);
    if(children.every(Boolean))return {...best,children};
  }
  function matches(node,r){
    while(node?.children)node=node.children[events(r).get(node.key)?.sign];
    return node?.program===r.program;
  }
  function emit(node){
    if(!node.children)return node.program;
    const {axis,edge,vertex}=node.event,at=interpolantProgram(store,vertex,work,edge);
    if(at===null)return;
    const [a,b]=node.children.map(emit);if(a===undefined || b===undefined)return;
    work.preparedInterpolantRegions=(work.preparedInterpolantRegions??0)+1;
    return store.intern([[a,b,6,0],[at,axis,lamp.i,0]]);
  }
  return function classify(rows,extra){
    let root=tree(rows);const edge=extra();
    if(!root || !edge.every(r=>matches(root,r))){
      root=tree([...rows,...edge]);if(!root)return;
      for(const r of rows.slice(1)){
        const inside=witness(along(r.p,minus(rows[0].p,r.p),.5));
        if(!matches(root,inside))return;
      }
    }
    return emit(root);
  };
}
