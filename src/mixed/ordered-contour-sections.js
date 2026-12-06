// Align finite contour edges by their geometric support. A missing edge
// contributes an empty run. Each witness retains the packet's cyclic start
// and original addition order, including when a slot occurs more than once.
import {exposedRunProgram} from './aperture-arithmetic.js';

function align(slots,edges){
  const n=slots.length,m=edges.length;
  const lengths=Array.from({length:n+1},()=>new Uint16Array(m+1));
  for(let i=n-1;i>=0;i--)for(let j=m-1;j>=0;j--){
    lengths[i][j]=slots[i].axis===edges[j].axis?1+lengths[i+1][j+1]:
      Math.max(lengths[i+1][j],lengths[i][j+1]);
  }
  const row=[];let i=0,j=0;
  while(i<n || j<m){
    if(i<n && j<m && slots[i].axis===edges[j].axis){row.push([slots[i++],edges[j++]]);continue;}
    if(j===m || i<n && lengths[i+1][j]>=lengths[i][j+1])row.push([slots[i++],null]);
    else row.push([{axis:edges[j].axis,values:new Map()},edges[j++]]);
  }
  return row;
}

export function orderedContourSections(store,rows,owner,blank,keys,choose,work){
  let slots=[];
  for(const row of rows){
    const alignment=align(slots,row.contours?.get(owner)??[]);
    for(const [slot,edge] of alignment)if(edge){
      const program=exposedRunProgram(store,[edge.interval],work);
      if(program===null)return;
      slot.values.set(row,store.references([[-5,program,0,owner<0?1:-1]],-2,1));
    }
    slots=alignment.map(([slot])=>slot);
  }
  if(!slots.length)return;
  return slots.map(slot=>choose(rows.map(row=>({run:slot.values.get(row)??blank,events:row.events})),keys));
}
