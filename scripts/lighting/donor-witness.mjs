// Validate the operands of the ordered donor reduction as fresh source light is
// registered. A finite emitter can change the RHS at an unchanged endpoint.
// The reduction depends on the endpoint/chord, its weight and material basis.
import {createHash} from 'node:crypto';
import {registerRow, packDonorTerms} from '../../src/mixed/transport.js';
import {surfaceWeights, volumeChord} from '../../src/mixed/basis.js';

const layouts = new WeakMap();
function layout(owner) {
  if (layouts.has(owner)) return layouts.get(owner);
  const hash = createHash('sha256');
  function vector(a) {
    const v = Float64Array.from(a);
    hash.update(Buffer.from(Uint32Array.of(v.length).buffer));
    hash.update(Buffer.from(v.buffer));
  }
  if (owner.tetra) {
    vector(owner.sigma); vector(owner.albedo);
    for (const n of owner.tree) {
      vector(n.low); vector(n.high); vector([n.end, Number(!!n.tet)]);
      if (!n.tet) continue;
      const t = n.tet;
      vector(t.center); vector(t.slopes.flat()); vector(t.slopeScale); vector(t.indices);
    }
  } else if (owner.fillet) {
    vector([owner.fillet]); vector(owner.center); vector(owner.axes.flat());
    vector(owner.halfSize); vector(owner.base);
  } else {
    vector([owner.nd]); vector(owner.base); vector(owner.vertices.flat());
    for (const v of [owner.n, owner.u, owner.v, ...owner.ku, ...owner.kv]) vector(v);
  }
  const id = hash.digest(); layouts.set(owner, id); return id;
}

function donorWitness(previous) {
  const hash=createHash('sha256'),touched=new Map(),owners=[];
  const words=new Float64Array(2048),bytes=Buffer.from(words.buffer);
  const checkpoints=[],expected=previous?.checkpoints,ownerKeys=[];
  let chunks=previous?[]:null,changed=false,live=false,length=0;
  const terms=new Map();
  function add(i,c,w){
    let entry=terms.get(i);
    if(!entry){entry=[0,0,0];terms.set(i,entry);}
    entry[c]+=w;
  }
  function reduce(chunk){
    for(let i=0;i<chunk.length;i+=12){
      const kind=chunk[i],p=chunk.subarray(i+1,i+4),d=chunk.subarray(i+4,i+7),w=chunk.subarray(i+7,i+10);
      const a=chunk[i+10],b=chunk[i+11];
      if(kind<0)volumeChord(owners[-1-kind],p,d,a,b,(k,c,v)=>add(k,c,w[c]*v),false);
      else surfaceWeights(owners[kind],a,p,d,(k,v)=>{for(let c=0;c<3;c++)add(k,c,w[c]*v);});
    }
  }
  function flush() {
    if(!length)return;
    hash.update(bytes.subarray(0,8*length));
    if(length===2040){
      // A mismatch proves that this row needs a new reduction. A match
      // still requires comparison of every later event and owner layout.
      const fingerprint=hash.copy().digest().readUInt32LE(0),i=checkpoints.length;
      if(expected && (i>=expected.length || expected[i]!==fingerprint))changed=true;
      checkpoints.push(fingerprint);
    }
    if(chunks)chunks.push(words.slice(0,length));
    length=0;
  }
  function event(owner,kind,p,d,w,a,b){
    if(length+12>words.length)flush();
    let i=touched.get(owner);
    if(i===undefined){
      i=owners.length;owners.push(owner);touched.set(owner,i);
      const key=layout(owner).readUInt32LE(0);
      if(previous?.ownerKeys && previous.ownerKeys[i]!==key)changed=true;
      ownerKeys.push(key);
    }
    words[length++]=kind===0?i:-1-i;
    words.set(p,length);length+=3;words.set(d,length);length+=3;words.set(w,length);length+=3;
    words[length++]=a;words[length++]=b;
  }
  return {
    surface(s,p,side,wo,w){event(s,0,p,wo,w,side,0);},
    volume(r,p,d,a,b,w){event(r,1,p,d,w,a,b);},
    get live(){return live;},
    get checkpoints(){return Uint32Array.from(checkpoints);},
    get ownerKeys(){return Uint32Array.from(ownerKeys);},
    depositForDirection(){
      if(changed && !live){
        // Finish the preceding directions in order. The partial hash buffer
        // remains intact so future checkpoints stay on the same event.
        for(const chunk of chunks)reduce(chunk);
        reduce(words.subarray(0,length));
        chunks=null;live=true;
      }
      return live?add:null;
    },
    reduce(){
      if(chunks)for(const chunk of chunks)reduce(chunk);
      return packDonorTerms([...terms]);
    },
    digest(){
      flush();
      const roster=createHash('sha256');
      for(const s of owners)roster.update(layout(s));
      return hash.update(roster.digest()).digest('hex');
    }
  };
}

export function certifiedRegistration(field,i,samples,seed,previous,supply){
  const witness=donorWitness(previous);
  const row=registerRow(field,i,samples,seed,{witness,sourceOnly:!!previous,supply});
  const certificate=witness.digest(),inputs={certificate,checkpoints:witness.checkpoints,ownerKeys:witness.ownerKeys};
  if(!previous)return {...row,...inputs};
  if((previous.certificate??previous)===certificate)return {source:row.source,...inputs,reused:true};
  return {...witness.reduce(),source:row.source,...inputs,reduced:true,streamed:witness.live};
}
