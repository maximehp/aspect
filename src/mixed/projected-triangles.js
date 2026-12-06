// Bounds in output sample coordinates. The prepared triangles and program
// addresses stay in continuous view coordinates across changes of resolution.
export function projectedTriangles(words,width,height,primary) {
  const n=height<=180?4:2,scale=2*n;
  const xs=width*scale/2,ys=height*scale/2;
  // Include the four subpixel crack-repair translations on the primary mesh,
  // fixed-point vertex rounding, and float32 viewport evaluation.
  const margin=scale*((primary?1/32:0)+1/128+Math.max(width,height)*2**-21);
  const selected=new Float32Array(words.length);
  let end=0,start=0;
  for(let i=0;i<words.length;i+=12){
    const ax=(1+words[i])*xs,ay=(1+words[i+1])*ys;
    const bx=(1+words[i+4])*xs,by=(1+words[i+5])*ys;
    const cx=(1+words[i+8])*xs,cy=(1+words[i+9])*ys;
    const x0=Math.ceil(Math.min(ax,bx,cx)-margin),x1=Math.floor(Math.max(ax,bx,cx)+margin);
    const y0=Math.ceil(Math.min(ay,by,cy)-margin),y1=Math.floor(Math.max(ay,by,cy)+margin);
    let keep=false;
    if(x1>=x0 && y1>=y0){
      // Even a very narrow diagonal can have a large bounding box. Let the
      // hardware rasterizer handle those triangles directly.
      keep=(x1-x0+1)*(y1-y0+1)>40;
      const abx=bx-ax,aby=by-ay,bcx=cx-bx,bcy=cy-by,cax=ax-cx,cay=ay-cy;
      const sign=abx*(cy-ay)-aby*(cx-ax)<0?-1:1;
      const ta=-margin*(Math.abs(abx)+Math.abs(aby)),tb=-margin*(Math.abs(bcx)+Math.abs(bcy)),tc=-margin*(Math.abs(cax)+Math.abs(cay));
      for(let y=y0;y<=y1 && !keep;y++){
        // Regular subsamples have two odd coordinates. Centers and corners
        // lie on separate integer-pixel lattices.
        let stride=scale,offset=y&(scale-1);
        if(y&1){stride=2;offset=1;}else if(offset!==0 && offset!==n)continue;
        for(let x=x0+((offset-x0)&(stride-1));x<=x1;x+=stride){
          if(sign*(abx*(y-ay)-aby*(x-ax))>=ta && sign*(bcx*(y-by)-bcy*(x-bx))>=tb &&
             sign*(cax*(y-cy)-cay*(x-cx))>=tc){keep=true;break;}
        }
      }
    }
    if(!keep){
      if(i>start){selected.set(words.subarray(start,i),end);end+=i-start;}
      start=i+12;
    }
  }
  if(start===0)return words;
  selected.set(words.subarray(start),end);
  return selected.subarray(0,end+words.length-start);
}
