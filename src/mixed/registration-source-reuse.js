// During stochastic registration, one sampled direction can terminate at one
// smooth surface. Retain that surface's exact source drive with the operands
// that would allow a translated opaque body to change it. Volume supply,
// specular transport and the donor reduction still use the edited scene.
import {changedMaskMayReach} from './aperture.js';

export function registrationSourceLayout(room,field) {
  const editable=field.g.shapes.filter(s=>s.fillet),boxes=room.roundedBoxes??[];
  if(!editable.length || editable.length>32 || field.paths.length>32)return;
  const indices=editable.map(s=>boxes.indexOf(s.box));
  if(indices.some(i=>i<0))return;
  return {indices,owners:editable.map(s=>s.index),
    // Freeze authored inputs before handing the field to another caller.
    room:JSON.stringify({...room,roundedBoxes:boxes.map((b,i)=>indices.includes(i)?{...b,center:null}:b)}),
    centers:indices.map(i=>boxes[i].center.slice()),charts:field.g.shapes.map(s=>JSON.stringify([s.ku,s.kv]))};
}

export function registrationSourceBuffers(room,field,samples,previous) {
  const layout=registrationSourceLayout(room,field);
  if(!layout)return;
  const length=field.rows.length*samples;
  const allocate=(T,count)=>new T(new SharedArrayBuffer(count*T.BYTES_PER_ELEMENT));
  const output={layout,samples,length,keys:allocate(Int32Array,length),dependencies:allocate(Uint32Array,2*length),
    sites:allocate(Float64Array,6*length),values:allocate(Float64Array,3*length)};
  let change=-1;
  if(previous && previous.samples===samples && previous.layout.room===layout.room &&
     JSON.stringify(previous.layout.owners)===JSON.stringify(layout.owners)){
    const moved=layout.centers.map((c,i)=>c.some((v,k)=>v!==previous.layout.centers[i][k])?i:-1).filter(i=>i>=0);
    if(moved.length===1)change=moved[0];
  }
  return {output,previous:change>=0?previous:undefined,change,counts:allocate(Uint32Array,field.rows.length)};
}

export function registrationSourceRecorder(field,buffers) {
  if(!buffers)return;
  const {output,previous,change,counts}=buffers,{layout,samples}=output;
  const bits=new Map(layout.owners.map((owner,i)=>[owner,1<<i]));
  const edited=field.g.shapes[layout.owners[change]];
  const unchanged=layout.charts.map((c,i)=>previous && c===previous.layout.charts[i]);
  let at=-1,end=0,row,critical=0,active=0;
  const recorder={
    begin(i){at=i*samples-1;end=at+samples;row=i;},
    direction(){if(++at>end)throw Error('Source registration exceeded its sampled directions');},
    blocker(id){return bits.get(id)??0;},
    hard(id){critical|=bits.get(id)??0;},
    exposed(path,masked){active|=1<<path;critical|=masked;},
    read(s,p,side,wo,n,lobe){
      critical=0;active=0;
      const key=(s.index+1)*(side?-1:1),k=6*at;
      if(!previous || at>=previous.length || !unchanged[s.index] || s===edited || previous.keys[at]!==key)return;
      for(let j=0;j<3;j++)if(previous.sites[k+j]!==p[j] || (s.profile && previous.sites[k+3+j]!==wo[j]))return;
      const deps=previous.dependencies[2*at],paths=previous.dependencies[2*at+1];
      if(deps&(1<<change))return;
      for(let j=0;j<field.paths.length;j++)if((paths&(1<<j)) && changedMaskMayReach(field.paths[j],s,p,n,lobe,edited))return;
      critical=deps;active=paths;counts[row]++;
      return previous.values.subarray(3*at,3*at+3);
    },
    store(s,p,side,wo,value){
      output.keys[at]=(s.index+1)*(side?-1:1);
      output.sites.set(p,6*at);
      if(s.profile)output.sites.set(wo,6*at+3);
      output.values.set(value,3*at);output.dependencies[2*at]=critical;output.dependencies[2*at+1]=active;
    }
  };
  return recorder;
}
