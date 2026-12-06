// Choose additional modes using violations of the physical equation away from compile nodes.
// No display pixels or independent reference values are available to this stage.
import {divideQuad} from './contact-charts.mjs';
import {position,supply} from './charts.mjs';

// A fixed incident direction has a cosine response to a rotating material
// normal. Estimate the chord defect from the actual chart normals and its
// settled illumination. The selected charts receive quadratic functions in
// both material coordinates in the subsequent collective solve.
export function quadraticCurvedCharts(w, packet, pilot, fraction) {
 if (!(fraction > 0 && fraction <= 1)) throw Error('Invalid curved chart fraction');
 const scores=[];
 for (const [index,chart] of packet.charts.entries()) {
   if (chart.dead || chart.degree!==1 || !(chart.axes?.length>1)) continue;
   let sag=0, peak=0;
   for (const axis of [0,1]) {
     const ends=[-1,1].map(t=>position(w,chart,axis===0?t:0,axis===1?t:0)[1]);
     const midpointLength=Math.hypot(...ends[0].map((x,k)=>(x+ends[1][k])/2));
     sag=Math.max(sag,1-midpointLength);
   }
   for (const u of [-Math.SQRT1_2,Math.SQRT1_2]) for (const v of [-Math.SQRT1_2,Math.SQRT1_2]) {
     peak=Math.max(peak,...pilot.indirect(chart.owner,...position(w,chart,u,v)));
   }
   if (peak*sag>0) scores.push({index,score:peak*sag});
 }
 scores.sort((a,b)=>b.score-a.score);
 const chosen=new Set(scores.slice(0,Math.ceil(fraction*scores.length)).map(x=>x.index));
 return {charts:packet.charts.map((c,i)=>chosen.has(i)?{...c,degree:2}:c),
   raised:chosen.size,eligible:scores.length,criterion:'curved chart cosine chord defect times settled reflected radiance'};
}

export function enrich(w,base,prior,flight,budget,dirs,balancedDrive=null,coating=null) {
 const list=[];let probes=0;
 for(const [id,c] of base.charts.entries()){
  if(c.dead)continue;
  const vals=[],coords=[-.86,-.26,.32,.87];
  for(const [i,u] of coords.entries())for(const [j,v] of coords.entries()){
   const [p,n]=position(w,c,u,v),rho=w.shapes[c.owner].color,seed=133079+id*43+i*7+j;
   const rule=balancedDrive?.(c.owner,p,n,seed);
   const passive=coating && c.owner!==coating.owner;
   const component=passive?{owner:coating.owner,sum:[0,0,0]}:null;
   const total=rule?rule.area(component):[0,0,0],incident=component?component.sum:total;
   flight(w,prior.locate,p,n,c.owner,dirs,seed,(h,q,m,ch,weight)=>{
     const direct=supply(w,h,q,m),ind=prior.indirect(h,q,m),mass=rule?rule.angular(h,q,m):1;
     const black=passive?coating.black.indirect(h,q,m):null;
     for(let k=0;k<3;k++)incident[k]+=weight*((passive && h!==coating.owner?0:mass*direct[k])+ind[k]-(black?.[k]??0));},!rule);
   const curr=prior.indirect(c.owner,p,n);
   const black=passive?coating.black.indirect(c.owner,p,n):null;
   vals.push(curr.map((x,k)=>{
     const response=x-(black?.[k]??0);
     return (response-rho[k]*incident[k]/dirs)/((coating?.floor??.035)+Math.abs(response));
   }));
   probes++;
  }
  let du=0,dv=0;
  const norm=v=>Math.max(...v.map(Math.abs));
  for(let i=0;i<4;i++)for(let j=0;j<4;j++){
    const diff=(a,b)=>norm(a.map((x,k)=>x-b[k]));
    if(i)du+=diff(vals[4*i+j],vals[4*(i-1)+j]);
    if(j)dv+=diff(vals[4*i+j],vals[4*i+j-1]);
  }
  const z=vals.map(norm).sort((a,b)=>a-b);
  list.push({id,axis:du>dv?0:1,score:.5*(z[12]+z[15])});
 }
 const chosen=new Map(list.sort((a,b)=>b.score-a.score).slice(0,Math.ceil(list.length*budget)).map(v=>[v.id,v]));
 const charts=base.charts.flatMap((c,i)=>{
  if(!chosen.has(i))return [c];
  if(c.uvQuad)return divideQuad(c,chosen.get(i).axis);
  const k=chosen.get(i).axis*2,key=c.axes?'localBounds':'bounds';
  const a=(c[key]??[-1,1,-1,1]).slice(),b=a.slice();a[k+1]=b[k]=(a[k]+a[k+1])/2;
  return [{...c,[key]:a},{...c,[key]:b}];
 });
 return {charts,probes,splits:chosen.size,criterion:'relative reflected-field defect at 16 physical points per live chart'};
}
