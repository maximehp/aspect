// At a change of simplex, the viewing ray passes through an edge or an
// endpoint passes through a face. In barycentric coordinates z + t*g the
// edge incidence is z[i]*g[j] - z[j]*g[i]. It remains a continuous boundary
// through a lens fold, where projecting the two edge vertices can fail.
export function meridianSide(store,ball,axis,p,d,end){
  const delta=[0,1,2].map(k=>p[k]+end*d[k]-ball.c[k]),a=[0,1,2].map(k=>store.read(axis,k));
  const dot=(v,w)=>v[0]*w[0]+v[1]*w[1]+v[2]*w[2];
  return dot(d,delta)*dot(a,delta)-dot(a,d)*dot(delta,delta);
}
export function meridianOrderSide(store,at,i,j,p,d,end){
  const u=(p[i]+end*d[i]-store.read(at,0))*store.read(at,2);
  const v=(p[j]+end*d[j]-store.read(at,1))*store.read(at,2);
  return store.read(at,3)+u*(store.read(at+1,0)+u*store.read(at+1,2)+v*store.read(at+1,3))+
    v*(store.read(at+1,1)+v*store.read(at+2,0));
}
export function donorIncidences(store,bank,work){
  const programs=new Map();
  function supports(program){
    if(programs.has(program))return programs.get(program);
    const at=-2-program,result=new Map();
    for(let i=0;at>=0 && i<store.read(at,0);i++){
      const list=store.read(at+1+i,3);
      for(let j=0;list>=0 && j<store.read(list,0);j++){
        const row=store.read(list+1+(j>>2),j%4);
        const id=store.read(row,0),flags=store.read(row,3);
        let entry=(flags&7)-1,exit=((flags>>3)&7)-1;
        if(entry<0 && store.read(row,1)===-1)entry=4;
        if(exit<0 && store.read(row,2)===-2)exit=5;
        result.set(id,[entry,exit]);
      }
    }
    programs.set(program,result);return result;
  }
  const coordinate=(id,k,p,off)=>{
    const v=4*(id+1+k),center=4*id;
    return bank[v]*(p[0]-(off?bank[center]:0))+
      bank[v+1]*(p[1]-(off?bank[center+1]:0))+
      bank[v+2]*(p[2]-(off?bank[center+2]:0))+Number(off && k===0);
  };
  function side(id,i,j,p,d,end){
    const a=coordinate(id,i,p,true),b=coordinate(id,i,d,false);
    if(j===4)return a;
    if(j===5)return a+b*end;
    return a*coordinate(id,j,d,false)-b*coordinate(id,j,p,true);
  }
  // If two complete regions name different faces at the same end of a
  // shared donor, their physical boundary is the equality of those two
  // named depths. This remains true along the continuation of a curved
  // edge away from its polygonal approximation.
  const common=new Map(),empty=new Map();
  function shared(program){
    if(program<0)return supports(program);
    if(common.has(program))return common.get(program);
    const left=shared(store.read(program+1,0)),right=left.size?shared(store.read(program+1,1)):empty;
    let result=empty;
    for(const [id,span] of right){
      const other=left.get(id);if(!other)continue;
      const a=span[0]===other[0]?span[0]:-1,b=span[1]===other[1]?span[1]:-1;
      if(a<0 && b<0)continue;
      if(result===empty)result=new Map();
      result.set(id,a===span[0] && b===span[1]?span:[a,b]);
    }
    common.set(program,result);return result;
  }
  function separate(a,b,A,B){
    for(const [id,span] of A){
      const other=B.get(id);if(!other)continue;
      for(let k=0;k<2;k++){
        const i=Math.min(span[k],other[k]),j=Math.max(span[k],other[k]);
        if(i===j || i<0 || i>3)continue;
        // At face i every other barycentric coordinate is nonnegative.
        // Substituting t=-z_i/g_i gives the sign of z_i*g_j-z_j*g_i
        // directly. An entering face has g_i>0, a leaving face g_i<0.
        // At a capped endpoint the face coordinate itself has this test.
        const negative=j>=4?span[k]===i:(span[k]===i)===(k===0);
        work.sharedDonorEndpointDecisions=(work.sharedDonorEndpointDecisions??0)+1;
        return store.intern([[id,i,j,1],negative?[a,b,0,0]:[b,a,0,0]]);
      }
    }
  }
  function terminalBoundary(a,b){
    if(a===b)return a;
    const A=shared(a),B=shared(b);if(!A || !B)return;
    const direct=separate(a,b,A,B);
    if(direct!==undefined || (a<0)===(b<0))return direct;
    // Adjacent continua need not have the same subdivisions. Distribute
    // a terminal across the neighbouring small tree only when every new
    // pair admits a real common-face separator.
    const pair=new Map(),leaf=a<0?a:b;
    function attach(node){
      if(node===leaf)return node;
      if(pair.has(node))return pair.get(node);
      if(pair.size>=16)return;
      let result;
      if(node<0)result=separate(leaf,node,supports(leaf),supports(node));
      else{
        const x=attach(store.read(node+1,0));if(x===undefined)return;
        const y=attach(store.read(node+1,1));if(y===undefined)return;
        result=x===y?x:store.intern([[0,1,2,3].map(k=>store.read(node,k)),[x,y,0,0]]);
      }
      pair.set(node,result);return result;
    }
    return attach(a<0?b:a);
  }
  function features(points){
    const labels=new Map(points.map(p=>[p.signature,p.program]));
    const tests=new Map(),entries=[...labels.values()].map(supports);
    function feature(id,i,j){
      if(i<0 || j<0 || i===j || Math.min(i,j)>3)return;
      const test=[id,Math.min(i,j),Math.max(i,j)];
      tests.set(test.join('/'),test);
    }
    const states=new Map();
    for(const entry of entries)for(const [id,span] of entry){
      let state=states.get(id);
      if(!state){state={count:0,spans:new Map()};states.set(id,state);}
      state.count++;state.spans.set(span[0]+8*span[1],span);
    }
    for(const [id,state] of states){
      const spans=[...state.spans.values()];
      for(let i=0;i<spans.length;i++){
        if(state.count<entries.length)feature(id,...spans[i]);
        for(let j=0;j<i;j++){feature(id,spans[i][0],spans[j][0]);feature(id,spans[i][1],spans[j][1]);}
      }
    }
    return tests;
  }
  function classify(points,extra,interior){
    if(points.some(a=>!a.ray))return;
    const labels=new Set(points.map(p=>p.signature));
    if(labels.size<2)return;
    let tests=features(points);
    function sign(test,value){
      if(!value.ray)return -1;
      const h=side(...test,value.ray.p,value.ray.d,value.end);
      return Number.isFinite(h) && Math.abs(h)>1e-12?Number(h>=0):-1;
    }
    // Partition entire donor programs at a named simplex incidence. Only
    // the resulting expression tree and its complete leaves reach the GPU.
    function partition(rows){
      if(rows.every(r=>r.signature===rows[0].signature))return rows[0];
      let best,score=0;
      for(const test of tests.values()){
        const sides=new Map(),parts=[[],[]];
        let valid=true;
        for(const r of rows){
          const k=sign(test,r);
          if(k<0 || (sides.has(r.signature) && sides.get(r.signature)!==k)){valid=false;break;}
          sides.set(r.signature,k);parts[k].push(r);
        }
        if(!valid)continue;
        const balance=Math.min(parts[0].length,parts[1].length);
        if(balance>score){score=balance;best={test,parts};}
      }
      if(!best)return;
      const children=best.parts.map(partition);
      if(children.every(Boolean))return {test:best.test,children};
    }
    function matches(tree,r){
      let node=tree;
      while(node?.test)node=node.children[sign(node.test,r)];
      return node?.signature===r.signature;
    }
    let tree=partition(points);
    if(!tree && !interior)return;
    const edge=extra();
    if(!tree || !edge.every(r=>matches(tree,r))){
      if(!interior || edge.some(r=>!r.ray))return;
      const all=[...points,...edge];tests=features(all);tree=partition(all);
      if(!tree || !interior().every(r=>matches(tree,r)))return;
    }
    function emit(node){
      if(!node.test)return node.program;
      work.donorIncidenceRegions=(work.donorIncidenceRegions??0)+1;
      const [a,b]=node.children.map(emit);
      const exact=terminalBoundary(a,b);if(exact!==undefined)return exact;
      return store.intern([[...node.test,1],[a,b,0,0]]);
    }
    if(labels.size>2)work.multiDonorRegions=(work.multiDonorRegions??0)+1;
    return emit(tree);
  }
  // Different donors can change independently. A cut may distinguish the
  // active faces of one simplex while several others change on both sides.
  // Continue compiling each half, retaining the actual incidence in the
  // installed drawing instead of approximating it by a straight chord.
  function cut(poly,points,rayAt,used){
    if(points.some(p=>!p.ray))return;
    const rays=poly.map(rayAt);if(rays.some(r=>!r))return;
    const get=(test,r)=>r?side(...test,r.ray.p,r.ray.d,r.end):NaN;
    let best,score=0;
    for(const [key,test] of features(points)){
      if(used.has(key))continue;
      const values=rays.map(r=>get(test,r)),signs=values.map(h=>h>=0);
      if(signs.filter((v,i)=>v!==signs[(i+1)%signs.length]).length!==2)continue;
      const groups=new Map(),counts=[0,0];
      for(const p of points){
        const state=supports(p.program).get(test[0])?.join('/')??'absent';
        const k=Number(get(test,p)>=0);
        const n=groups.get(state)??[0,0];n[k]++;counts[k]++;groups.set(state,n);
      }
      // Prefer a boundary which separates both sides of the named donor.
      const mixed=[...groups.values()].reduce((n,v)=>n+Math.min(...v),0);
      const gain=Math.min(...counts)-mixed;
      if(gain>score){score=gain;best={key,test,values};}
    }
    if(!best)return;
    const pieces=[[],[]],{key,test,values}=best;
    for(let i=0;i<poly.length;i++){
      const j=(i+1)%poly.length,a=poly[i],b=poly[j],h=values[i];
      if(h<=0)pieces[0].push(a);if(h>=0)pieces[1].push(a);
      if(h*values[j]>=0)continue;
      let lo=a,hi=b;
      for(let k=0;k<14;k++){
        const q=[(lo[0]+hi[0])*.5,(lo[1]+hi[1])*.5],value=get(test,rayAt(q));
        if(!Number.isFinite(value))return;
        if((value<0)===(h<0))lo=q;else hi=q;
      }
      const q=[(lo[0]+hi[0])*.5,(lo[1]+hi[1])*.5];pieces[0].push(q);pieces[1].push(q);
    }
    if(pieces.some(p=>p.length<3))return;
    work.donorBoundarySections=(work.donorBoundarySections??0)+1;
    return {pieces,key,join:(a,b)=>{
      const exact=terminalBoundary(a,b);if(exact!==undefined)return exact;
      return store.intern([[...test,1],[a,b,0,0]]);
    }};
  }
  return {classify,side,cut,terminalBoundary,features};
}
