import {spout,tray} from './pour.js';
import { pool, offCenterCork } from '../../water-study/pool-stroke.js';

export const POOL_CAMERA = {position:[13.40,1.74,6.11], yaw:-1.04, pitch:-.165};
export const DIVE_CAMERA = {position:[7.85,-1.24,3.86], yaw:-.99, pitch:.49};
export const POOL_BOUNDS = {minX:-1.9,maxX:14.4,minZ:-1.45,maxZ:7.6};
export const {length, width, depth} = pool;
export const cork = offCenterCork;
export const paddle = pool;

// Linear diffuse reflectances, pattern pitch in metres and joint width.
export const materials = [
  {rgb:[.79,.65,.48],tile:[1.13,.61],joint:.009,finish:1}, // honed limestone
  {rgb:[.32,.67,.59],tile:[.148,.148],joint:.005}, // glazed basin
  {rgb:[.026,.16,.21],tile:[.148,.148],joint:.005}, // inlaid ceramic
  {rgb:[.83,.405,.207],finish:1}, // rose limewash
  {rgb:[.85,.71,.51],finish:1}, // architrave
  {rgb:[.24,.115,.050]}, // timber
  {rgb:[.055,.28,.25]}, // painted diving board
  {rgb:[.65,.38,.15]}, // bronze
  {rgb:[.071,.165,.063],finish:2}, // foliage
  {rgb:[.39,.18,.105]}, // fired clay
  {rgb:[.80,.57,.28]}, // cork
  {rgb:[.42,.50,.49]}, // distant ridgeline
  {rgb:[.28,.37,.29]}, // nearer hills
  {rgb:[.33,.32,.19]}, // dry hillside
  {rgb:[.105,.185,.089],finish:2}, // cypress tips
  {rgb:[.62,.235,.108]}, // canopy stripe
  {rgb:[.89,.82,.64]}, // canopy canvas
];
export function poolGeometry(screenOffset=0, pourSetup='off', landscape=null) {
  const groups=[[],[],[]]; let group=groups[0];
  const tri=(a,b,c,mat)=>group.push({a,b,c,mat});
  const quad=(a,b,c,d,mat)=>{tri(a,b,c,mat);tri(a,c,d,mat);};
  function box(x,y,z,X,Y,Z,mat) {
    const a=[x,y,z],b=[X,y,z],c=[X,y,Z],d=[x,y,Z],A=[x,Y,z],B=[X,Y,z],C=[X,Y,Z],D=[x,Y,Z];
    quad(A,D,C,B,mat); quad(a,b,c,d,mat); quad(a,A,B,b,mat);quad(c,C,D,d,mat);quad(d,D,A,a,mat);quad(b,B,C,c,mat);
  }
  function ring(x,y,z,levels,mat,sides=16,jitter=0) {
    let previous;
    levels.forEach(([dy,r],h)=>{
      const next=Array.from({length:sides},(_,i)=>{
        const t=2*Math.PI*i/sides, radius=r*(1+jitter*Math.cos(3*t+h)*Math.sin(7*t+h));
        return [x+radius*Math.cos(t),y+dy,z+radius*Math.sin(t)];
      });
      if(previous)for(let i=0;i<sides;i++)quad(previous[i],next[i],next[(i+1)%sides],previous[(i+1)%sides],mat);
      previous=next;
    });
  }
  // Masonry surrounds the open water, including the waterline and bottom.
  // Subdivide the long coping exactly at the basin mouths. An irradiance
  // coordinate at the buried end of the deck cannot describe the open edge.
  function deck(x,z,X,Z){
    const nx=Math.ceil((X-x)/1.5),nz=Math.ceil((Z-z)/1.5);
    for(let j=0;j<nx;j++)for(let k=0;k<nz;k++){
      const a=x+(X-x)*j/nx,b=x+(X-x)*(j+1)/nx,c=z+(Z-z)*k/nz,d=z+(Z-z)*(k+1)/nz;
      quad([a,.15,c],[a,.15,d],[b,.15,d],[b,.15,c],0);
      if(k===0)quad([a,-.15,c],[a,.15,c],[b,.15,c],[b,-.15,c],0);
      if(k===nz-1)quad([a,-.15,d],[b,-.15,d],[b,.15,d],[a,.15,d],0);
      if(j===0)quad([a,-.15,c],[a,-.15,d],[a,.15,d],[a,.15,c],0);
      if(j===nx-1)quad([b,-.15,c],[b,.15,c],[b,.15,d],[b,-.15,d],0);
    }
  }
  for(const [x,X] of [[-3,0],[0,length],[length,15]]){deck(x,-3,X,0);deck(x,width,X,8);}
  deck(-3,0,0,width);deck(length,0,15,width);
  quad([0,-depth,0],[0,-depth,width],[length,-depth,width],[length,-depth,0],1);
  for(const [a,b] of [[[0,0],[length,0]],[[length,0],[length,width]],[[length,width],[0,width]],[[0,width],[0,0]]]){
    for(const [lo,hi,mat] of [[-depth,-.31,1],[-.31,-.16,2],[-.16,-.15,1]]){
      quad([a[0],lo,a[1]],[b[0],lo,b[1]],[b[0],hi,b[1]],[a[0],hi,a[1]],mat);
    }
  }
  function addPour(){
    if(pourSetup==='off')return;
    const [x,y,z]=spout;
    ring(x,.15,5.38,[[0,.065],[1.12,.065],[1.12,0]],7);
    box(x-.057,1.16,z-.053,x+.057,1.27,5.4,7);
    ring(x,y,z,[[0,.049],[.16,.049]],7);
    const X=tray.x+(pourSetup==='catch'?0:.58),Z=tray.z,h=tray.half,b=tray.floor;
    box(X-h-.018,b-.027,Z-h-.018,X+h+.018,b,Z+h+.018,6);
    for(const a of [-1,1]){
      box(X-h-.018,b,Z+a*h-.009,X+h+.018,b+.09,Z+a*h+.009,6);
      box(X+a*h-.009,b,Z-h,X+a*h+.009,b+.09,Z+h,6);
    }
    box(X-.039,b-.06,Z+.19,X+.039,b-.015,5.43,7);
    box(X-.046,.15,5.36,X+.046,b,5.44,7);
  }
  function arcade(){
    // Glazed lap markers sit flush with the basin tiles.
    for(const z of [1.25,3.75]){
      const strip=(x,Z,X,Q)=>quad([x,-depth+.0008,Z],[x,-depth+.0008,Q],[X,-depth+.0008,Q],[X,-depth+.0008,Z],2);
      strip(.85,z-.045,length-.85,z+.045);
      for(const x of [.85,length-.94])strip(x,z-.26,x+.09,z+.26);
    }
    // A roofed arcade. Each arch has a real opening, a reveal and a raised band.
    const z=-1.64, base=.15, spring=1.74, span=2.48, radius=1.035, top=3.20;
    for(let i=0;i<6;i++){
      const x=-2.5+span*(i+.5), left=x-span/2, right=x+span/2;
      box(left,base,z-.37,x-radius,spring,z,3);box(x+radius,base,z-.37,right,spring,z,3);
      for (const side of [-1,1]){
        const edge=x+side*radius, end=x+side*span/2;
        box(Math.min(end,edge)-.027,spring-.10,z-.40,Math.max(end,edge)+.027,spring+.012,z+.029,4);
        box(Math.min(edge, end),spring,z-.37,Math.max(edge,end),top,z,3);
      }
      for(let j=0;j<20;j++){
        const a=j*Math.PI/20,b=(j+1)*Math.PI/20;
        const pt=(t,r,h)=>[x+r*Math.cos(t),spring+r*Math.sin(t),h];
        const u=pt(a,radius,z),v=pt(b,radius,z),U=pt(a,radius,z-.37),V=pt(b,radius,z-.37);
        if (Math.abs(u[0]-v[0])>.00001) {
          quad(v,u,[u[0],top,z],[v[0],top,z],3);
          quad(U,V,[V[0],top,z-.37],[U[0],top,z-.37],3);
        }
        quad(u,v,V,U,4);
        quad(pt(a,radius,z+.018),pt(a,radius+.12,z+.018),pt(b,radius+.12,z+.018),pt(b,radius,z+.018),4);
      }
    }
    box(-2.5,top,-3.75,12.38,top+.14,z+.12,4);
    box(-2.5,top+.14,-3.75,12.38,top+.24,z+.055,3);
    box(-2.52,.12,-4.05,12.45,.15,-3,0);
    // Low end wall and terraced plaster seating.
    box(-2.48,.15,-2.0,-2.25,1.05,6.85,3);
    box(-2.54,1.05,-2.0,-2.21,1.13,6.88,4);
    box(-2.25,.15,-.9,-1.70,.45,4.95,4);
    box(-2.25,.45,-.9,-2.02,.69,4.95,3);
    // Springboard at the far end. Its legs and top cast separate shadows.
    box(-1.53,.15,2.64,-1.38,.54,3.19,7);box(-.65,.15,2.64,-.50,.54,3.19,7);
    box(-1.62,.54,2.62,1.22,.625,3.21,6);
    for(const x of [-1.5,-1.3,-1.1,-.9])box(x,.625,2.62,x+.026,.628,3.21,4);
    for(const x of [2.1,6.7,11.2]){
      box(x-.59,.54,-2.84,x+.59,.61,-2.45,5);
      for(const d of [-.44,.44])box(x+d-.04,.15,-2.78,x+d+.04,.54,-2.50,7);
    }
    addPour();
    // An adjustable louvred screen throws a striped shadow across the deck.
    const sx=8.55+screenOffset;
    for(const dx of [-.61,.61])box(sx+dx-.035,.15,-.82,sx+dx+.035,1.85,-.74,5);
    for(let j=0;j<12;j++)box(sx-.65,.45+j*.115,-.83,sx+.65,.507+j*.115,-.73,5);
    for(const [x,z,s] of [[-1.60,5.58,.83],[-1.26,-.50,.62],[3.72,-2.39,.44],[11.8,-2.34,.52]]){
      ring(x,.15,z,[[0,.22*s],[.09*s,.26*s],[.64*s,.40*s],[.70*s,.42*s],[.75*s,.39*s],[.75*s,0]],9);
      ring(x,.89*s+.12,z,[[0,.03*s],[.42*s,.19*s],[.78*s,.25*s],[1.19*s,.22*s],[1.49*s,.15*s],[1.88*s,.014*s]],8,13,.16);
    }
    // A planted gravel terrace continues beyond the coping.
    for(const [x,z,X,Z] of [[-47,-47,47,-3],[-47,8,47,47],[-47,-3,-3,8],[15,-3,47,8]])
      quad([x,-.21,z],[x,-.21,Z],[X,-.21,Z],[X,-.21,z],13);
    for(const [x,z,s] of [[-4.8,6.6,1.21],[-5.8,5.93,.86],[-5.6,-.6,1.05],[-5.0,-2.0,.85],
      [-1.9,-6.8,1.10],[.3,-8.1,.87],[4.9,-6.9,1.14],[5.9,-7.4,.87],[9.4,-8.2,1.06],[11.4,-7.3,.76]]){
      ring(x,-.21,z,[[0,.105*s],[.63*s,.105*s]],5,8);
      ring(x,-.21,z,[[.47*s,.075*s],[.70*s,.32*s],[1.34*s,.47*s],[2.15*s,.42*s],[2.70*s,.30*s],[3.25*s,.16*s],[3.63*s,.008*s]],8,13,.17);
    }
    // Poolside sling chairs. Woven stripes follow the seat up the angled back.
    for(const [x,z] of [[7.40,6.49],[4.44,6.54]]){
      for(const side of [-.31,.31]){
        box(x-.87,.41,z+side-.032,x+.86,.47,z+side+.032,5);
        for(const dx of [-.72,.69])box(x+dx-.044,.15,z+side-.028,x+dx+.044,.425,z+side+.028,5);
      }
      for(let band=0;band<9;band++){
        const l=z-.29+band*.58/9,r=l+.58/9,mat=band%2?16:15;
        quad([x-.86,.47,l],[x-.86,.47,r],[x+.23,.47,r],[x+.23,.47,l],mat);
        quad([x+.23,.47,l],[x+.23,.47,r],[x+.84,.88,r],[x+.84,.88,l],mat);
      }
      box(x+.80,.85,z-.34,x+.86,.90,z+.34,5);
    }
    // A sheltered changing pavilion occupies two bays behind the arcade.
    box(3.10,.15,-4.38,8.42,2.98,-4.16,3);
    box(3.03,2.98,-4.45,8.48,3.07,-4.04,4);
    for(const x of [4.42,7.08]){
      box(x-.53,.15,-4.16,x+.53,2.36,-4.09,4);
      box(x-.44,.15,-4.09,x+.44,2.25,-4.05,6);
      for(let j=0;j<12;j++)box(x-.393,.72+j*.118,-4.05,x+.393,.754+j*.118,-4.023,6);
      box(x+.30,.98,-4.02,x+.335,1.14,-3.99,7);
    }
    // A striped canvas parasol and a pair of oak recliners on the far terrace.
    const px=-1.49,pz=4.70;
    ring(px,.15,pz,[[0,.041],[2.10,.041]],5,10);
    for(let j=0;j<16;j++){
      const t=j*Math.PI/8,u=(j+1)*Math.PI/8, point=(r,y,a)=>[px+r*Math.cos(a),y,pz+r*Math.sin(a)];
      tri([px,2.34,pz],point(1.08,1.99,t),point(1.08,1.99,u),j%2?15:16);
      quad(point(1.08,1.99,t),point(1.08,1.99,u),point(1.08,1.91,u),point(1.08,1.91,t),j%2?15:16);
    }
    for(const z of [5.42,6.24]){
      box(-1.89,.29,z,-.34,.36,z+.52,5);
      for(const x of [-1.71,-.51])box(x,.15,z+.06,x+.065,.29,z+.46,7);
      box(-1.38,.36,z+.015,-.34,.405,z+.505,16);
      quad([-1.88,.665,z+.015],[-1.88,.665,z+.505],[-1.38,.405,z+.505],[-1.38,.405,z+.015],15);
    }
    // Landscape silhouettes are geometry seen through the arcade and in water.
    for(let band=0;band<2;band++){
      const radius=band?52:75, mat=band?12:11;
      let last;
      for(let i=0;i<=168;i++){
        const t=i*2*Math.PI/168, y=(band?2.1:5.1)+2.1*Math.sin(t*5+.6*band)+1.4*Math.cos(t*9+band)+.58*Math.sin(17*t)+.25*Math.cos(39*t+band);
        const p=[5+radius*Math.cos(t),y,2+radius*Math.sin(t)];
        if(last)quad(last,p,[p[0],-5,p[2]],[last[0],-5,last[2]],mat);
        last=p;
      }
    }
  }
  if(landscape){
    landscape({box,quad,tri,ring});
    addPour();
  }else arcade();
  // Intersect the actual concave research blade and cork in their local frames.
  group=groups[1];
  const outline=pool.outline;
  const at=(i,z)=>[...outline[i],z];
  for(let i=0;i<outline.length;i++){
    const j=(i+1)%outline.length;
    quad(at(i,-pool.span/2),at(j,-pool.span/2),at(j,pool.span/2),at(i,pool.span/2),5);
  }
  // Ear removal for the manufactured blade's concave end caps.
  let ids=outline.map((_,i)=>i);
  const cross=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
  while(ids.length>2){
    const ear=ids.findIndex((b,k)=>{
      const a=ids[(k+ids.length-1)%ids.length],c=ids[(k+1)%ids.length];
      return cross(outline[a],outline[b],outline[c])>0 && !ids.some(i=>i!==a&&i!==b&&i!==c &&
        [[a,b],[b,c],[c,a]].every(([u,v])=>cross(outline[u],outline[v],outline[i])>=0));
    });
    if(ear<0)throw Error('Invalid paddle outline');
    const a=ids[(ear+ids.length-1)%ids.length],b=ids[ear],c=ids[(ear+1)%ids.length];
    for(const z of [-pool.span/2,pool.span/2])tri(at(a,z),at(b,z),at(c,z),5);
    ids.splice(ear,1);
  }
  group=groups[2];
  const h=cork.side/2;
  box(-h,-cork.draft,-h,h,cork.side-cork.draft,h,10);
  return groups;
}
