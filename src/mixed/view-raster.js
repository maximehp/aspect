// Walk the prepared visibility BSP once in continuous film coordinates.
// Outward-rounded predicates include both possible owners at a numerical
// boundary. Project these convex polygons to dispatch tiles at display time.
const film=[[-1,-1],[1,-1],[1,1],[-1,1]];
function restrict(poly,a,b,c){
  const out=[];
  for(let i=0;i<poly.length;i++){
    const p=poly[i],q=poly[(i+1)%poly.length];
    const u=a*p[0]+b*p[1]+c,v=a*q[0]+b*q[1]+c;
    if(u>=0)out.push(p);
    if(u*v<0){const t=u/(u-v);out.push([p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])]);}
  }
  return out;
}
export function prepareViewRaster(regions,programs,root,shapes) {
  const polygons=[];
  const routes=regions[4*root+2];
  function visit(node,poly,pane=-1){
    if(!poly.length)return;
    if(node<0){polygons.push({poly,id:pane,mask:2,pair:-1});return;}
    const at=4*node,a=regions[at],b=regions[at+1],c=regions[at+2],right=regions[at+3];
    if(right<0){
      if(pane>=0){
        polygons.push({poly,id:pane,mask:c>0?4:2,pair:c>0?node:-1});return;
      }
      const owner=programs[4*a],solid=programs[4*a+1];
      if(owner>=0 && solid===-1 && shapes[owner].kind===4 && !shapes[owner].contacts && routes>=0){
        visit(regions[4*(routes+owner)+2],poly,a);return;
      }
      const kind=programs[4*a+2];
      polygons.push({poly,id:a,mask:kind<0?7:kind>0?1:2,pair:-1});return;
    }
    const guard=.000002*(1+Math.abs(a)+Math.abs(b)+Math.abs(c));
    visit(regions[at+4],restrict(poly,-a,-b,-c+guard),pane);
    visit(pane>=0?regions[at+5]:right,restrict(poly,a,b,c+guard),pane);
  }
  visit(regions[4*root],film);
  return polygons;
}

export function projectViewRaster(polygons,width,height,side) {
  const cols=Math.ceil(width/side),rows=Math.ceil(height/side);
  const mask=new Uint8Array(cols*rows),id=new Int32Array(mask.length).fill(-2);
  const pair=new Int32Array(mask.length).fill(-2);
  let strips=0;
  for(const region of polygons){
    const points=region.poly.map(([u,v])=>[(u+1)*width/(2*side),(v+1)*height/(2*side)]);
    const ys=points.map(p=>p[1]);
    const ymin=Math.max(0,Math.floor(Math.min(...ys)-.00001));
    const ymax=Math.min(rows-1,Math.floor(Math.max(...ys)+.00001));
    for(let y=ymin;y<=ymax;y++){
      const bottom=y-.00001,top=y+1.00001;
      let lo=Infinity,hi=-Infinity;
      for(let j=0;j<points.length;j++){
        const [x,v]=points[j],[X,V]=points[(j+1)%points.length];
        if(v>=bottom && v<=top){lo=Math.min(lo,x);hi=Math.max(hi,x);}
        if(v===V)continue;
        for(const limit of [bottom,top]){
          if((limit-v)*(limit-V)>0)continue;
          const t=(limit-v)/(V-v),edge=x+(X-x)*t;
          lo=Math.min(lo,edge);hi=Math.max(hi,edge);
        }
      }
      strips++;
      const first=Math.max(0,Math.floor(lo-.00001)),last=Math.min(cols-1,Math.floor(hi+.00001));
      for(let x=first;x<=last;x++){
        const i=y*cols+x;
        mask[i]|=region.mask;
        if(pair[i]===-2)pair[i]=region.pair;else if(pair[i]!==region.pair)pair[i]=-1;
        if(id[i]===-2)id[i]=region.id;else if(id[i]!==region.id)id[i]=-1;
      }
    }
  }
  return {id,mask,pair,cols,strips};
}

// Include every continuous vertex, expression reference and dispatch class in
// the identity. Width, height and projected strip spans enter only afterward.
export function rasterGeometryWords(polygons) {
  const size=polygons.reduce((count,r)=>count+4+2*r.poly.length,0);
  const words=new Float64Array(size);
  let index=0;
  for(const {id,pair,mask,poly} of polygons){
    words.set([id,pair,mask,poly.length],index);index+=4;
    for(const p of poly){words.set(p,index);index+=2;}
  }
  return words;
}

// Overlay the actual BSP leaves of observable continuation charts. In an
// uncertain primary region both possible interfaces contribute their cuts.
// This mesh is rasterized directly, so adjoining polygons share an edge.
export function wholeViewRaster(regions,programs,primary,shapes,continuations=true){
  const result=[];
  function leaves(node,poly,visit){
    if(poly.length<3)return;
    if(node<0 || regions[4*node+3]<0){visit(node<0?-1:regions[4*node],poly);return;}
    const i=4*node,a=regions[i],b=regions[i+1],c=regions[i+2];
    const distance=poly.map(p=>a*p[0]+b*p[1]+c);
    if(Math.max(...distance)<=0){leaves(regions[i+4],poly,visit);return;}
    if(Math.min(...distance)>=0){leaves(regions[i+3],poly,visit);return;}
    leaves(regions[i+4],restrict(poly,-a,-b,-c),visit);leaves(regions[i+3],restrict(poly,a,b,c),visit);
  }
  function overlay(chart,poly,history,emit){
    if(chart<0 || history.includes(chart)){emit(poly,[]);return;}
    const routes=regions[4*chart+2],next=[...history,chart];
    leaves(regions[4*chart],poly,(id,cell)=>{
      const children=[];
      if(continuations && id>=0 && routes>=0){
        for(const owner of new Set([programs[4*id],programs[4*id+1]])){
          if(owner<0 || ![1,3,4].includes(shapes[owner].kind))continue;
          for(const k of [0,1]){
            const child=regions[4*(routes+owner)+k];
            if(child>=0 && !children.includes(child))children.push(child);
          }
        }
      }
      function compose(i,patch,keys){
        if(i===children.length){emit(patch,keys);return;}
        overlay(children[i],patch,next,(p,branch)=>compose(i+1,p,keys.concat(branch)));
      }
      compose(0,cell,[id]);
    });
  }
  const tags=new Map();
  overlay(primary,film,[],(poly,keys)=>{
    const key=keys.join('/');if(!tags.has(key))tags.set(key,tags.size);
    const root=keys[0],owner=root>=0 && programs[4*root+1]===-1?programs[4*root]:-2;
    result.push({poly,id:root,pair:tags.get(key),mask:1,fixedOwner:owner});
  });
  return result;
}
