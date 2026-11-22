import {readFileSync,writeFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {createPoolEcho} from '../src/fluid/pool-echo.js';
import {createPoolRelease,releaseTime} from '../src/fluid/pool-release.js';
import {pool} from '../water-study/pool-stroke.js';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

export function measure({base,operator,dt=.01,quiet=false,wall=false,release=releaseTime}){
  function unpack(path){const b=gunzipSync(readFileSync(path));return b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength);}
  const model=createPoolRelease(createPoolEcho(unpack(base)),unpack(operator));
  const m=model.geometry.modes.length,n=m*2;
  const rows=['time,paddle_x,paddle_y,paddle_roll,cork_y,cork_x,cork_z,force_x,force_y,torque'];
  const count=Math.round(10.8/dt), states=wall?new Float64Array((count+1)*(m+7)):null;
  let s=model.initial(), peakImpulseError=0;
  for(let k=0;k<count;k++){
    const phase=Math.floor((k*dt+1e-9)/.18), free=k*dt>=release-1e-9;
    const drive=free?null:(phase<4 && !quiet?[1,-1,-1,1][phase]*.1/.18**2:0);
    const prev=s;s=model.step(s,dt,drive);
    const pose=s.data.subarray(n+2,n+5);
    rows.push([s.time,...pose,s.data[n],s.data[n+8],s.data[n+9],...s.load].join(','));
    if(free){
      for(const [i,dry] of [pool.bodyMass,pool.bodyMass,pool.inertia].entries())
        peakImpulseError=Math.max(peakImpulseError,Math.abs(dry*(s.v[i]-prev.v[i])-s.load[i]*dt));
    }
    if(states)states.set([s.travel,...pose,...s.v,...s.data.subarray(m,n)],(k+1)*(m+7));
  }
  return {csv:rows.join('\n')+'\n',states,peakImpulseError};
}
if(process.argv[1] && import.meta.url===pathToFileURL(resolve(process.argv[1])).href){
  const [out,wall='-',base='benchmarks/pool-wave-operator.bin.gz',operator='benchmarks/pool-release-operator.bin.gz',dt='.01',control='driven']=process.argv.slice(2);
  const result=measure({base,operator,wall:wall!=='-',dt:Number(dt),quiet:control==='quiet'});
  writeFileSync(out,result.csv);
  if(result.states)writeFileSync(wall,Buffer.from(result.states.buffer));
  console.log('Free-body momentum residual, N s or N m s',result.peakImpulseError);
}
