import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {buildRoom} from '../src/room.js';
import {sceneGeometry} from '../src/cpu-geometry.js';
import {exact} from '../src/authored-scalar.js';
import {angularLossGeometry} from '../research/lighting/adjoint-loss.js';
import {independentSheets} from '../research/lighting/independent-sheets.js';
import {reducedImbalance} from '../research/lighting/reduced-imbalance.js';
import {studioStudies,sceneHash} from './studio-response-file.mjs';
const read=f=>JSON.parse(readFileSync(f));
const all=read(process.argv[2]),data=read('benchmarks/studio-loss.json').studies,star=read('benchmarks/sheet-exchange.json').globalSubsolution;
const name=process.argv[3]??'studio',graph=all.find(g=>g.name===name),room=buildRoom(studioStudies.find(([n])=>n===name)[1]),pose=sceneGeometry(room),g=angularLossGeometry(pose),s=data.find(g=>g.study===name);
assert.equal(sceneHash(room),graph.sceneHash);assert.equal(s.sceneHash,graph.sceneHash);
const fs=g.faces.map(f=>[pose.shapes[f.owner].id,f.side===0?1:-1]);
const output=[];
for(const peer of [undefined,...pose.shapes.filter(s=>s.axes).map(s=>s.id)]){
 const J=independentSheets(graph.traces,peer).eliminated;
 const flags=fs.map(([id,side])=>id===peer||J.some(t=>t.receiver===id&&t.side===side));
 const channels=s.perChannel.map((d,k)=>{
    const T=d.traces;
    assert(T.every((v,i)=>v.id===fs[i][0]&&v.side===g.faces[i].side));
    const H=fs.map(v=>{const j=star.study===name?star.ports.findIndex(([id,side])=>id===v[0]&&side===v[1]):-1;return exact(j>=0?star.channels[k].scatteredMassByPortLower[j]:0);});
    return reducedImbalance(g,flags,g.faces.map(f=>exact(pose.shapes[f.owner].color[k])),T.map(t=>exact(t.suppliedMassUpper)),H,T.map(t=>exact(t.exactWeight)));
 });
 output.push({nativeEliminated:peer??null,retained:flags.filter(v=>!v).length,channels});
}
console.log(JSON.stringify({study:name,sceneHash:s.sceneHash,scope:'Research certificates for the fully reconstructed Schur trial; no physical values are published.',output},null,2));
