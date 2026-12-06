// The order of two finite simplex boundaries can change along a receiver.
// Compile the joint signed arrangement of adjacent meridian sweeps. Its
// leaves retain the complete integral in the original donor order.
export function meridionalSectionOrder(sweeps,store,incidence,work,signedPole){
  const points=[],features=new Map();
  for(const sweep of sweeps){
    for(const rows of sweep.witnesses){
      points.push(rows[0]);
      if(rows.length>1)points.push(rows.at(-1));
    }
    for(const {test} of sweep.bounds)features.set(test.join('/'),test);
  }
  // A donor can enter the finite segment at either endpoint while two
  // otherwise identical edge orders persist. Keep origin- and terminal-
  // face predicates from the actual ordered integrals as candidate cuts.
  const unique=new Set(points.map(p=>p.program));
  for(const [key,test] of incidence.features([...unique].map(program=>({program,signature:program}))))features.set(key,test);
  const side=(test,r)=>Number((test[3]===34?signedPole(r):incidence.side(...test,r.p,r.d,r.end))>=0);
  const ordered=[...features.values()];
  const signs=ordered.map(test=>Uint8Array.from(points,p=>side(test,p)));
  function tree(rows,available){
    const labels=new Map();
    for(const i of rows)labels.set(points[i].program,1+(labels.get(points[i].program)??0));
    if(labels.size===1)return points[rows[0]].program;
    let score=-Infinity,best;
    for(const k of available){
      const values=signs[k],counts=new Map();let pos=0;
      for(const i of rows)if(values[i]){const id=points[i].program;counts.set(id,1+(counts.get(id)??0));pos++;}
      if(!pos || pos===rows.length)continue;
      let both=0;for(const [id,n] of counts)both+=Math.min(n,labels.get(id)-n);
      const gain=Math.min(pos,rows.length-pos)/(1+both);
      if(gain>score){score=gain;best=k;}
    }
    if(best===undefined){
      work.unresolvedMeridionalOrders=(work.unresolvedMeridionalOrders??0)+1;
      return [...labels].sort((a,b)=>b[1]-a[1])[0][0];
    }
    const children=[[],[]];for(const i of rows)children[signs[best][i]].push(i);
    const next=available.filter(k=>k!==best),[a,b]=children.map(child=>tree(child,next));
    return a===b?a:store.intern([ordered[best].length===4?ordered[best]:[...ordered[best],1],[a,b,0,0]]);
  }
  return tree(points.map((_,i)=>i),ordered.map((_,i)=>i));
}
