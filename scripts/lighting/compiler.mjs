import { incidentBank } from '../../research/lighting/secret-validation/gpu/contact-incident-device.mjs';
// Compile whole-surface responses. Camera and display size are absent from this interface.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { planeProgram } from '../../research/lighting/secret-validation/gpu/plane-program.mjs';
import { geometry } from '../../research/lighting/secret-validation/gpu/geometry.mjs';
import { fieldShader } from '../../research/lighting/secret-validation/gpu/field-device.mjs';
import { sceneHash } from '../studio-response-file.mjs';
const root = new URL('../../research/lighting/secret-validation/gpu/', import.meta.url);
const sha = (b) => createHash('sha256').update(b).digest('hex');
const pieces = [
  'primary',
  'primary-predicates',
  'sheet-shadow',
  'plane',
  'side-laws',
  'screen',
  'solid',
  'rounded-mass',
  'opening-kernel',
  'contact-drive',
];
const library = pieces.map((name) => readFileSync(new URL(name + '.wgsl', root), 'utf8')).join('\n');
const emptyDrive = 'fn fixedOpeningPower(id:u32,p:vec3f,n:vec3f)->vec3f{return vec3f(0);}';
function roomShader() {
  let code = fieldShader;
  const sample = 'return Audit(vec4f(value,';
  if (!code.includes(sample)) throw Error('Missing public linear field read');
  // All three emitted/reflected channels scale together for a single-source intensity edit.
  code = code
    .replace(sample, 'value*=view.lamp.w;return Audit(vec4f(value,')
    .replace('vec4f(f.xyz,blocker)', 'vec4f(f.xyz*view.lamp.w,blocker)');
  return [library, emptyDrive, code].join('\n');
}
// A collectively settled authored matte packet uses the same material and
// projection equations without a registered scene or calibration archive.
export function matteDevice(packet, { preciseSheets = Boolean(packet.incident?.length) } = {}) {
  const state = {contact:{edges:[]}, signed_material:{empty_negative_trial:true}};
  if(packet.contactSupport){
    state.contact_selector={index:packet.contactSupport.index};
    state.footprint_edges={edges:packet.contactSupport.edges};
  }
  let shader = roomShader();
  if (packet.kind === 'positive-bernstein-matte') {
    const start = shader.indexOf('fn polynomial('), stop = shader.indexOf('fn fall(',start);
    if(start<0 || stop<0) throw Error('Missing modal polynomial evaluator');
    shader = shader.slice(0,start) + `
fn polynomial(i:u32,uv:vec2f,deg:u32)->vec3f{
  let t=clamp(.5*(1+uv),vec2f(0),vec2f(1));
  let a=bernstein(t.x,deg);let b=bernstein(t.y,deg);var rgb=vec3f(0);
  for(var j=0u;j<=deg;j++){for(var k=0u;k<=deg;k++){rgb+=a[j]*b[k]*bank[i+j*(deg+1)+k].xyz;}}
  return rgb;
}
` + shader.slice(stop);
  }
  const {incident,...bulk}=packet;
  let bank=planeProgram(bulk,state,{shareIndexLists:true,preciseSheets});
  if (preciseSheets) {
    // Keep sub-f32 material intervals evaluable with the low world-coordinate
    // words already carried by an arbitrary surface query or camera hit.
    shader = shader.replace('fn original(', `
fn sheetDelta(i:u32,p:vec3f,low:vec3f)->vec4f{
 let axes=vec2u(bank[i+3u].xy)-1u;
 let q=vec2f(p[axes.x],p[axes.y]);let d=vec2f(low[axes.x],low[axes.y]);
 return (q.xxyy-bank[i+4u])+(d.xxyy-bank[i+5u]);
}
fn sharedContains(i:u32,x:vec2f,p:vec3f,keys:PointKey)->bool{
 if(bank[i+3u].x==0){return inChart(i,x);}
 let box=bank[i];if(any(x<box.xz-1e-6)||any(x>box.yw+1e-6)){return false;}
 let axes=vec2u(bank[i+3u].xy)-1u;let a=keys.axis[axes.x];let b=keys.axis[axes.y];
 return !below(a,vec4u(bank[i+8u]))&&!below(vec4u(bank[i+9u]),a)&&
        !below(b,vec4u(bank[i+10u]))&&!below(vec4u(bank[i+11u]),b);
}
fn sharedDifference(a:vec4u,b:vec4u)->f32{
 let u=incidentDigits(a);let v=incidentDigits(b);let e=max(u.w,v.w);
 let d=u.xyz*exp2(max(-126.0,u.w-e))-v.xyz*exp2(max(-126.0,v.w-e));
 return (d.x+d.y/65536+d.z/4294967296)*exp2(e+32);
}
fn sharedValue(i:u32,x:vec2f,p:vec3f,low:vec3f,keys:PointKey)->vec3f{
 if(bank[i+3u].x==0){return patchValue(i,x);}
 let spec=bank[i+3u];let axes=vec2u(spec.xy)-1u;
 var delta=sheetDelta(i,p,low).xz;
 if(abs(spec.z)>10000){delta.x=sharedDifference(keys.axis[axes.x],vec4u(bank[i+6u]));}
 if(abs(spec.w)>10000){delta.y=sharedDifference(keys.axis[axes.y],vec4u(bank[i+7u]));}
 return polynomial(u32(bank[i+1u].x),delta*spec.zw-1,u32(bank[i+1u].y));
}
fn original(`).replaceAll('if(inChart(i,x)){c=i;', 'if(sharedContains(i,x,p,keys)){c=i;')
      .replace('rgb=patchValue(c,x);', 'rgb=sharedValue(c,x,p,pLow,keys);');
  }
  const incidentSource = (preciseSheets || incident?.length) && readFileSync(new URL('../../research/lighting/secret-validation/gpu/contact-incident.wgsl',import.meta.url),'utf8');
  if (preciseSheets && !incident?.length) shader = incidentSource.slice(0,incidentSource.indexOf('fn incidentCut(')) + shader;
  if(incident?.length){
    const count=packet.room.rectangles.length;
    const roots=new Float32Array(8*count);
    const parts=[bank];
    let words=bank.length;
    for(const law of incident){
      const segment=incidentBank(law);
      roots[4*(2*law.owner+Number(law.sign<0))]=words/4;
      parts.push(segment);
      words+=segment.length;
    }
    const table=words/4;
    parts.push(roots,Float32Array.of(table,0,0,0));
    bank=new Float32Array(words+roots.length+4);
    let offset=0;
    for(const part of parts){bank.set(part,offset);offset+=part.length;}
    shader=incidentSource+shader.replace(
      'fn poseReflected(',
      `fn poseReflected(id:i32,p:vec3f,n:vec3f,keys:PointKey,pLow:vec3f)->vec4f{
        if(shapes[id].center.w==0){
          let table=u32(bank[arrayLength(&bank)-1u].x);
          let root=u32(bank[table+2u*u32(id)+u32(dot(n,shapes[id].n.xyz)<0)].x);
          let incident=limitingIncident(root,u32(id),p,n,keys);
          if(incident.w>0){return incident;}
        }
        return bulkReflected(id,p,n,keys,pLow);
      }
      fn bulkReflected(`
    );
  }
  return {
    geo: geometry(packet.room),
    bank,
    shader,
    method: 'authored matte equilibrium',
  };
}
export { sceneHash, sha };
