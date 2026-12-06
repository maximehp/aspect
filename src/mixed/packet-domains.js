// Read the immutable field's geometric exclusions. Unknown statement forms
// retain general construction; the scene packet supplies every operand.
export function packetDomains(shader){
  const body=shader.slice(shader.indexOf('fn aperture('),shader.indexOf('var base=square();',shader.indexOf('fn aperture(')));
  const folded=new Set(),boxes=new Map();
  const group=body.match(/if\(((?:\(lamp==\d+ && mirror==\d+\)(?: \|\| )?)+)\)\{return 0\.;\}/);
  if(group)for(const m of group[1].matchAll(/lamp==(\d+) && mirror==(\d+)/g))folded.add(m[1]+'/'+m[2]);
  for(const m of body.matchAll(/if\(lamp==(\d+) && enclosedPoint\(p,n,owner,vec3f\(([^()]*)\),vec3f\(([^()]*)\),(\d+)u,(\d+)u\)\)\{return 0\.;\}/g)){
    const id=Number(m[1]);if(!boxes.has(id))boxes.set(id,[]);
    boxes.get(id).push({lo:m[2].split(',').map(Number),hi:m[3].split(',').map(Number),low:Number(m[4]),high:Number(m[5])});
  }
  return {folded,boxes};
}

export function displacedMedia(shader){
  const body=shader.slice(shader.indexOf('fn occupiedLength('),shader.indexOf('fn nextMediumInterval('));
  const groups=new Map();
  for(const m of body.matchAll(/if\(j==(\d+)\)\{([^]*?)(?=if\(j==|return max)/g))
    groups.set(Number(m[1]),[...m[2].matchAll(/regionSpan\((\d+),/g)].map(v=>Number(v[1])));
  return groups;
}
