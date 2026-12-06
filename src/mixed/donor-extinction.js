// Scattering varies when a ray crosses an internal donor edge. Absorption
// only varies when its medium spans change. A drawing's throughput can use
// any descendant of a donor region with an identical extinction program.
export function donorExtinction(store,work){
  const pages=[];
  const profile=at=>at<0?-1:store.read(at,1);
  function common(at){
    if(at<0)return -2-at;
    const page=pages[at>>>14]??=new Int32Array(16384),i=at&16383;
    if(page[i])return page[i]===-1?undefined:page[i]-3;
    const a=common(store.read(at+1,0));
    let result;
    if(a!==undefined){
      const b=common(store.read(at+1,1));
      if(b!==undefined && profile(a)===profile(b))result=a;
    }
    page[i]=result===undefined?-1:result+3;
    work.donorExtinctionProofNodes=(work.donorExtinctionProofNodes??0)+1;
    return result;
  }
  return common;
}
