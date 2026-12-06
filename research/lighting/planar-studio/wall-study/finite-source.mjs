// The leading finite-emitter term has a physical owner and a continuous
// receiver position. It is independent of how either surface is charted.
import {projectedDonors} from './donor-aperture.mjs';
export function bindFiniteSources(P){
 if(!P.finiteSources?.length)return null;const fields=new Map(P.finiteSources.map(d=>[2*d.owner+Number(d.sign<0),d]));
 return (owner,sign,p)=>{
  const s=fields.get(2*owner+Number(sign<0));if(!s)return null;
  const mass=projectedDonors(s,p,s.lightIds),out=[0,0,0];
  for(let i=0;i<mass.length;i++)for(let k=0;k<3;k++)out[k]+=mass[i]*s.color[i][k];return out;
 };
}
