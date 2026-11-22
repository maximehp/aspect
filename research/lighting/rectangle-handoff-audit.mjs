// A dependency test for the untruncated rectangle-moment program. The second
// process loads the frozen operand and never invokes a field approximation.
import fs from "node:fs";
import { createHash } from "node:crypto";
import assert from "node:assert/strict";

const hash = (data) => createHash("sha256").update(data).digest("hex");
const [command, path, ...args] = process.argv.slice(2);
if (command === "freeze") {
  assert.equal(args.length, 0);
  const { buildRoom } = await import("../../src/room.js");
  const { sceneGeometry } = await import("../../src/cpu-geometry.js");
  const { compileIncidence } = await import("../../src/optical-incidence.js");
  const { lampAreaDomains } = await import("./lamp-area.js");
  const { sceneHash } = await import("../../scripts/studio-response-file.mjs");
  const room = buildRoom({ slats: 1, angle: 24 * Math.PI / 180 });
  const pose = sceneGeometry(room);
  const geometry = compileIncidence(pose.shapes);
  const owner = (id) => pose.shapes.findIndex((s) => s.id === id);
  const p = owner("print-paper"), w = owner("north-wall");
  const sheet = (i) => {
    const {center,axisU,axisV,color} = pose.shapes[i];
    return {owner:i,center,axisU,axisV,color};
  };
  const wallLamp = lampAreaDomains(geometry, pose.lightPosition)(
    pose.shapes[p].center, [0,0,-1], p)[w];
  const data = {
    scene: sceneHash(room), paper:sheet(p), wall:sheet(w),
    lamp:{position:pose.lightPosition, intensity:room.lampRGB, wallLamp, firstHitForms:geometry},
    momentProgram:"product of two divided exponential differences",
    sourceProgram:"oriented conic moments and direct first hit",
    responseProgram:"untruncated radial and gain telescope with alternating aperture contractions",
    cameraProgram:"direct visible drive plus projection moments of the scattered response",
    // Previously established physical supply inequality used only by this audit.
    litWitness:{box:[-.631,-.611,.98,1.00],redLower:.25},
  };
  const raw = JSON.stringify(data,(_,v)=>typeof v==="bigint"?v.toString():v);
  fs.writeFileSync(path, raw, {flag:"wx"});
  console.log("frozen bytes, sha256, scene",Buffer.byteLength(raw),hash(raw),data.scene);
} else if (command === "attach") {
  assert.equal(args.length, 4);
  const raw = fs.readFileSync(path);
  const old = JSON.parse(raw);
  const [left,right,bottom,top] = args.map(Number);
  const pLeft = old.paper.center[0]-old.paper.axisU[0];
  assert(right<pLeft && left<right-.03 && bottom+.03<top);
  assert.deepEqual([left,right,bottom,top],[-.81,-.65,2.07,2.23]); // documented umbral fixture only
  const h = Math.abs(old.paper.center[2]-old.wall.center[2]);
  const gainP = old.paper.color[0], gainW = old.wall.color[0];
  const y = bottom+.01;
  const C = [pLeft+.003,pLeft+.023,y,y+.02];
  const B = [pLeft-.03,pLeft-.01,y,y+.02];
  const J = [right-.03,right-.01,y,y+.02];
  const mass = (dst,src) => {
    const dx = Math.max(Math.abs(dst[0]-src[1]),Math.abs(dst[1]-src[0]));
    const dy = Math.max(Math.abs(dst[2]-src[3]),Math.abs(dst[3]-src[2]));
    return (src[1]-src[0])*(src[3]-src[2])*h*h/((22/7)*(h*h+dx*dx+dy*dy)**2);
  };
  // Bounds directly from the physical integrand on open boxes, not field samples.
  for (const gainJ of [0,.35,.70]) {
    const j0 = gainJ*old.litWitness.redLower*mass(J,old.litWitness.box);
    const toWall = gainW*mass(B,J);
    const wallToPaper = gainP*mass(C,B), paperToWall = gainW*mass(B,C);
    const wallToJ = gainJ*mass(J,B);
    const oldVisit = toWall*wallToPaper*paperToWall;
    const loop = oldVisit*wallToJ;
    const extraJ = j0*loop/(1-loop);
    const extraWall = j0*oldVisit/(1-loop);
    const extraPaper = extraWall*wallToPaper;
    const depthMax = .02*Math.sqrt(1-.005**2)+.005*(C[1]-.25);
    const clip = (C[1]-C[0])*(C[3]-C[2])*(.02/depthMax)**3*extraPaper;
    console.log("gain, old-mediated return at J, wall, hidden paper, projected contribution",
      gainJ,extraJ,extraWall,extraPaper,clip);
    if (gainJ>0) assert(extraJ>0 && extraWall>0 && extraPaper>0 && clip>0);
  }
  assert.equal(hash(fs.readFileSync(path)),hash(raw));
  console.log("unchanged frozen sha256",hash(raw));
} else {
  throw new Error("Use freeze FILE, or attach FILE LEFT RIGHT BOTTOM TOP.");
}
