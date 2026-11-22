// Current continuous velocity-field model with a finite, freely heaving cork.
import { writeFileSync } from 'node:fs';
import { createPaddlePool } from '../src/fluid/paddle-pool.js';
import { pool,offCenterCork,surfaceModes,strokePhases } from '../water-study/pool-stroke.js';

const [output,lengthArg='12',cutoffArg='2.5',control='driven']=process.argv.slice(2);
const length=Number(lengthArg), config={...pool,length,cork:offCenterCork,
  waveNumbers:surfaceModes(Number(cutoffArg),length,pool.width)};
const model=createPaddlePool(config);
const points=[[5.85,2.15],[5.2,4.45],[12,2.15],[8.4,3.65]];
const sites=points.map(([x,z])=>model.modes.map(w=>Math.cos(w.x*x)*Math.cos(w.z*z)));
const rows=['time,force_x,near,across,wall,cork_water,cork,force_y,torque'];
let s=model.initial();
const phases=[...strokePhases(control==='quiet').slice(0,4),{duration:10.08,drive:[0,0,0]}];
for(const {duration,drive} of phases){
  const count=Math.round(duration/.01),dt=duration/count;
  for(let j=0;j<count;j++){
    const before=s;s=model.step(s,dt,drive);
    const load=s.impulse.map((p,i)=>(p-before.impulse[i])/dt);
    const height=sites.map(site=>site.reduce((sum,v,i)=>sum+v*s.q[i],0));
    rows.push([s.time,load[0],...height,s.heave,load[1],load[2]].join(','));
  }
}
writeFileSync(output,rows.join('\n')+'\n');
