// Keep the registration cutter and its repeatable scratch arena in each
// compiler worker. A cell or mask outside its capacity uses the JS path.
import {readFileSync} from 'node:fs';
import {installSourceIntegral} from '../../src/mixed/aperture.js';
const bytes=readFileSync(new URL('./aperture-cells.wasm',import.meta.url));
const module=new WebAssembly.Module(bytes);
const kernel=new WebAssembly.Instance(module,{env:{atan2:Math.atan2}}).exports;
const input=new Float64Array(kernel.memory.buffer,kernel.inputs(),12288);
export function compiledIntegral(s,delta,n,aperture,masks,mutable){
  if(!masks.length)return null;
  let size=13+2*aperture.length;
  for(const poly of masks)size+=2+2*poly.length;
  if(size>input.length)return null;
  for(let k=0;k<3;k++){
    input[k]=delta[k];input[3+k]=s.axisU[k];input[6+k]=s.axisV[k];input[9+k]=n?.[k]??0;
  }
  let at=12;input[at++]=aperture.length;
  for(const v of aperture){input[at++]=v[0];input[at++]=v[1];}
  for(let i=0;i<masks.length;i++){
    const poly=masks[i];input[at++]=poly.length;input[at++]=mutable?.[i]??0;
    for(const v of poly){input[at++]=v[0];input[at++]=v[1];}
  }
  const fraction=kernel.integral(masks.length,Number(Boolean(n)));
  return fraction<0?null:{fraction,masked:kernel.maskBits()};
}
installSourceIntegral(compiledIntegral);
