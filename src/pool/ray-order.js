// Re-thread the same binary hierarchy for the eight ray octants. Triangle
// identities and bounds are shared conceptually; only visit order changes.
// Keeping bounds adjacent to each jump avoids a dependent texture fetch.
export function orderedTrees(tree,roots,maxWords){
  const stride=tree.length/8;
  // Jump indices are packed as exact floats, and the bank must fit a texture.
  if(8*tree.length>maxWords || 8*stride>=2**24)return {bank:tree,stride:0};
  const axes=new Int8Array(stride);
  for(let i=0;i<stride;i++){
    if(tree[8*i+7]>=0)continue;
    const l=8*(i+1),r=8*tree[l+3];
    let gap=0;
    for(let k=0;k<3;k++){
      const diff=(tree[r+k]+tree[r+4+k])-(tree[l+k]+tree[l+4+k]);
      if(Math.abs(diff)>gap){gap=Math.abs(diff);axes[i]=(k+1)*Math.sign(diff);}
    }
  }
  const bank=new Float32Array(8*tree.length);
  for(let octant=0;octant<8;octant++){
    let next=octant*stride;
    function visit(i){
      const at=8*next++;
      for(let k=0;k<8;k++)bank[at+k]=tree[8*i+k];
      if(tree[8*i+7]<0){
        const l=i+1,r=tree[8*l+3],axis=axes[i],negative=(octant & (1<<(Math.abs(axis)-1)))!==0;
        const reverse=axis!==0 && (negative !== (axis<0));
        visit(reverse?r:l);visit(reverse?l:r);
      }
      bank[at+3]=next;
    }
    for(const root of roots)visit(root);
  }
  return {bank,stride};
}
