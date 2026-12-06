// Adjacent material contours frequently share stretches of the same
// interpolation schedule. A directory of four-instruction blocks preserves
// the original register order while allowing any chart to share a block.
export function contourInstructions(store,rows){
  if(rows.length<8)return store.references(rows);
  const directory=[[rows.length,0,0,4]];
  for(let i=0;i<rows.length;i+=16){
    const pointers=[0,0,0,0];
    for(let j=0;j<4 && i+4*j<rows.length;j++){
      const group=[0,0,0,0];
      for(let k=0;k<4 && i+4*j+k<rows.length;k++)group[k]=store.intern([rows[i+4*j+k]]);
      pointers[j]=store.intern([group]);
    }
    directory.push(pointers);
  }
  return store.intern(directory);
}
export function contourInstruction(read,program,i){
  if(read(program,3)!==4)return read(program+1+(i>>2),i%4);
  const block=read(program+1+(i>>4),(i>>2)%4);
  return read(block,i%4);
}
