import {beam,ground,lookAt,sequence,stone} from './landscape-mesh.js';

const granite={rgb:[.27,.30,.30],tile:[1.19,.53],joint:.016,finish:1};
export const harbour={
  title:'Signal harbour',camera:lookAt([8.85,1.59,5.67],[.02,2.01,.32]),angle:55,sunHeight:.72,
  sunlight:[2.75,2.13,1.50],skyLow:[.54,.82,1.09],skyHigh:[.042,.205,.50],absorption:[.58,.19,.10],
  caption:'An ochre-sailed cutter rests on the slip below a red-banded harbour light. Mooring bollards mark the edge of the granite dock.',
  deck:granite,basin:{rgb:[.09,.24,.245],finish:1},rim:{rgb:[.10,.16,.15]},
  finishes:{chalk:{rgb:[.87,.84,.70],finish:1},red:{rgb:[.61,.045,.024],finish:1},iron:{rgb:[.047,.077,.08]},
    lens:{rgb:[.37,.73,.68]},brass:{rgb:[.58,.32,.095]},ochre:{rgb:[.77,.305,.052]},linen:{rgb:[.89,.73,.46]},
    hull:{rgb:[.045,.145,.17]},plank:{rgb:[.27,.145,.076]},rope:{rgb:[.43,.32,.17]},rock:{rgb:[.19,.215,.22],finish:1},
    shore:{rgb:[.30,.35,.29],finish:2},sand:{rgb:[.42,.40,.31],finish:1},kelp:{rgb:[.19,.21,.07]},crate:{rgb:[.30,.19,.096]},slate:{rgb:[.11,.16,.18],tile:[.31,.17],joint:.006}},
  build(mesh,m){
    const {box,ring,quad,tri}=mesh,rand=sequence(4812);
    ground(mesh,m.sand,-.21);
    // Tapered, banded masonry, offset gallery and glazed lantern.
    const x=-3.1,z=1.36;
    ring(x,-.2,z,[[0,1.27],[.56,1.27],[.68,1.02]],m.rock,32);
    const levels=[[.46,.98],[1.84,.88],[2.65,.82],[3.89,.72],[4.56,.67],[5.25,.605]];
    for(let i=1;i<levels.length;i++)ring(x,0,z,[levels[i-1],levels[i]],i%2?m.chalk:m.red,36);
    ring(x,0,z,[[5.19,.61],[5.28,.71],[5.35,.83],[5.41,.89],[5.48,.89]],m.chalk,36);
    ring(x,0,z,[[5.46,.90],[5.52,.90],[5.52,0]],m.iron,36);
    for(let i=0;i<20;i++){
      const a=2*Math.PI*i/20;
      ring(x+.86*Math.cos(a),5.51,z+.86*Math.sin(a),[[0,.016],[.35,.016]],m.iron,5);
      const b=a+Math.PI/10;
      for(const y of [5.69,5.86])beam(mesh,[x+.86*Math.cos(a),y,z+.86*Math.sin(a)],[x+.86*Math.cos(b),y,z+.86*Math.sin(b)],.022,.022,m.iron);
    }
    ring(x,0,z,[[5.51,.52],[5.66,.54],[5.7,.49]],m.iron,12);
    ring(x,0,z,[[5.70,.485],[6.25,.485]],m.lens,12);
    for(let i=0;i<12;i++){
      const a=i*Math.PI/6;
      ring(x+.487*Math.cos(a),5.67,z+.487*Math.sin(a),[[0,.021],[.61,.021]],m.iron,6);
    }
    ring(x,0,z,[[6.23,.50],[6.29,.65],[6.36,.65],[6.66,.22],[6.75,.095],[6.89,.035],[6.97,.002]],m.red,24);
    for(const [y,r] of [[1.19,.93],[3.02,.80],[4.43,.70]]){
      const w=.19;
      box(x+r-.03,y,z-w,x+r+.025,y+.41,z+w,m.chalk);
      box(x+r+.025,y+.05,z-w+.04,x+r+.035,y+.37,z+w-.04,m.iron);
      box(x+r+.035,y+.19,z-w+.04,x+r+.042,y+.21,z+w-.04,m.chalk);
    }
    function hut(x,z,l,d,h,wall,roof){
      const y=.17;
      box(x,y,z,x+l,h,z+d,wall);
      for(const face of [x,x+l])tri([face,h,z],[face,h+.61,z+d*.5],[face,h,z+d],wall);
      for(const end of [z-.14,z+d+.14])quad([x-.19,h+.05,end],[x-.19,h+.7,z+d*.5],[x+l+.19,h+.7,z+d*.5],[x+l+.19,h+.05,end],roof);
      for(let j=0;j<2;j++){
        const a=x+.33+j*l*.49;
        box(a,.32,z+d,a+.64,h-.18,z+d+.055,m.chalk);
        box(a+.06,.38,z+d+.055,a+.58,h-.25,z+d+.075,m.hull);
      }
    }
    hut(-5.35,-2.50,2.8,1.84,1.75,m.chalk,m.red);
    const cottageEnd=-2.55;
    box(cottageEnd,1.12,-2.01,cottageEnd+.04,1.57,-1.45,m.rock);
    for(const zz of [-1.98,-1.72])box(cottageEnd+.04,1.16,zz,cottageEnd+.071,1.52,zz+.22,m.lens);
    box(cottageEnd+.07,1.12,-2.04,cottageEnd+.14,1.16,-1.42,m.chalk);
    box(-4.63,2.05,-2.13,-4.30,2.64,-1.83,m.chalk);
    box(-4.66,2.63,-2.16,-4.27,2.71,-1.80,m.red);
    // A cutter hauled up onto two cradles. Hull stations narrow to a stem
    // and stern; the sail panels bulge between their sewn seams.
    const cx=4.05,cz=-1.85;
    const station=[[-2.35,.025,.86],[-1.58,.44,.71],[-.68,.66,.67],[.55,.72,.66],[1.45,.50,.72],[2.55,.015,.99]];
    function plank([dx,w,h],side,f){return [cx+dx,.39+f*h,cz+side*w*(.28+.72*Math.sin(f*1.6))];}
    for(let i=1;i<station.length;i++){
      const a=station[i-1],b=station[i];
      for(const side of [-1,1])for(const [lo,hi,mat] of [[0,.41,m.red],[.41,.80,m.hull],[.80,.85,m.linen],[.85,1,m.hull]])
        quad(plank(a,side,lo),plank(b,side,lo),plank(b,side,hi),plank(a,side,hi),mat);
      quad(plank(a,-1,1),plank(a,1,1),plank(b,1,1),plank(b,-1,1),m.plank);
    }
    for(const dx of [-1.15,.98]){
      box(cx+dx-.10,.15,cz-.76,cx+dx+.10,.29,cz+.76,m.plank);
      for(const side of [-1,1])beam(mesh,[cx+dx,.24,cz+side*.70],[cx+dx,.70,cz+side*.48],.10,.10,m.plank);
    }
    const mast=cx+.57;
    ring(mast,1.02,cz,[[0,.055],[3.70,.032]],m.plank,10);
    function sail(head,tack,clew,color){
      const point=(u,v)=>head.map((n,i)=>n+(tack[i]-n)*v+(clew[i]-tack[i])*u*v+(i===2?.23*Math.sin(Math.PI*u)*Math.sin(v*2.4):0));
      for(let j=0;j<9;j++)for(let i=0;i<4;i++){
        const a=i/4,b=(i+1)/4,v=j/9,V=(j+1)/9;
        quad(point(a,v),point(a,V),point(b,V),point(b,v),color);
      }
    }
    const head=[mast-.06,4.54,cz],tack=[mast-.06,1.34,cz],clew=[cx-1.83,1.61,cz+.16];
    sail(head,tack,clew,m.ochre);
    sail([mast+.14,4.28,cz],[cx+2.3,1.47,cz],[mast+.31,1.85,cz+.18],m.linen);
    beam(mesh,tack,clew,.052,.055,m.plank);
    for(const dx of [-2.08,2.52])beam(mesh,[mast,4.63,cz],[cx+dx,1.24,cz],.014,.014,m.rope);
    tri([mast,4.73,cz],[mast,4.43,cz],[mast-.58,4.55,cz+.09],m.red);
    box(cx-.35,1.02,cz-.31,cx+.49,1.26,cz+.31,m.hull);
    box(cx-.40,1.26,cz-.36,cx+.54,1.315,cz+.36,m.chalk);
    for(const u of [cx-.18,cx+.17])box(u,1.10,cz+.31,u+.17,1.21,cz+.32,m.lens);
    for(const dx of [-1.8,-1.38,-.95]){
      beam(mesh,[mast,3.83,cz],[cx+dx,1.03,cz+.45],.012,.012,m.rope);
    }
    // The working end of the quay has a timber net loft and an open wharf.
    const wx=-4.65,wz=5.32,W=9.27;
    box(wx,.19,wz,wx+2.3,1.97,W,m.hull);
    for(let j=0;j<16;j++)box(wx+2.3,.21+j*.107,wz,wx+2.326,.233+j*.107,W,m.hull);
    for(const u of [wx-.14,wx+2.46])quad([u,1.98,wz-.2],[wx+1.15,2.72,wz-.2],[wx+1.15,2.72,W+.2],[u,1.98,W+.2],m.slate);
    for(const zz of [wz,W])tri([wx,1.97,zz],[wx+1.15,2.68,zz],[wx+2.3,1.97,zz],m.chalk);
    for(const v of [5.82,7.38]){
      box(wx+2.325,.21,v,wx+2.36,1.79,v+1.12,m.chalk);
      box(wx+2.36,.22,v+.07,wx+2.39,1.72,v+1.05,m.red);
      beam(mesh,[wx+2.40,.39,v+.10],[wx+2.40,1.52,v+1.02],.055,.066,m.chalk);
    }
    // A painted life ring stands proud of the siding between the two doors.
    const hook=[wx+2.41,1.36,7.12],N=28;
    for(let i=0;i<N;i++){
      const t=i*2*Math.PI/N,T=(i+1)*2*Math.PI/N;
      for(let j=0;j<8;j++){
        const rim=(a,b)=>[hook[0]+.053*Math.sin(b),hook[1]+(.206+.053*Math.cos(b))*Math.sin(a),hook[2]+(.206+.053*Math.cos(b))*Math.cos(a)];
        const b=j*Math.PI/4,B=b+Math.PI/4;
        quad(rim(t,b),rim(T,b),rim(T,B),rim(t,B),i%7<2?m.chalk:m.red);
      }
    }
    for(let i=0;i<17;i++)box(-3.54,.18,4.97+i*.23,-1.12,.29,5.187+i*.23,m.plank);
    for(const u of [-3.32,-1.34])for(const v of [5.15,6.91,8.47])ring(u,-.21,v,[[0,.083],[.92,.083],[.92,0]],m.plank,10);
    // Hooped lobster pots, slatted bait crates and marker floats.
    function pot(x,z){
      const at=(u,t)=>[x+u,.17+.34*Math.sin(t),z+.25*Math.cos(t)];
      box(x-.49,.15,z-.26,x+.49,.20,z+.26,m.plank);
      for(let j=0;j<9;j++){
        const u=-.47+j*.118;
        for(let k=0;k<8;k++)beam(mesh,at(u,k*Math.PI/8),at(u,(k+1)*Math.PI/8),.020,.021,m.crate);
      }
      for(let k=0;k<=8;k++)beam(mesh,at(-.48,k*Math.PI/8),at(.48,k*Math.PI/8),.019,.021,m.rope);
    }
    pot(6.14,5.77);pot(5.64,6.38);
    for(const [a,b,y] of [[4.84,5.87,.15],[5.04,6.48,.15],[4.97,6.43,.52]]){
      box(a-.27,y,b-.19,a+.27,y+.035,b+.19,m.plank);
      for(const dx of [-.24,.24])for(const dz of [-.162,.162])box(a+dx-.02,y,b+dz-.02,a+dx+.02,y+.37,b+dz+.02,m.plank);
      for(let j=0;j<3;j++)for(const side of [-1,1]){
        box(a-.27,y+.035+.112*j,b+side*.19-.016,a+.27,y+.121+.112*j,b+side*.19+.016,m.crate);
        box(a+side*.27-.016,y+.035+.112*j,b-.19,a+side*.27+.016,y+.121+.112*j,b+.19,m.crate);
      }
    }
    for(const [a,b] of [[5.5,5.5],[5.38,5.61]]){
      ring(a,.15,b,[[0,.065],[.15,.10],[.22,.095]],m.chalk,12);
      ring(a,.37,b,[[0,.095],[.14,.043],[.18,.018]],m.red,12);
    }
    // The quay's iron bollards and a coiled rope are large enough to read from the water.
    for(const [a,b] of [[1.25,5.30],[6.1,5.34],[10.4,5.34],[10.65,-.37],[1.4,-.32]]){
      ring(a,.15,b,[[0,.15],[.045,.15],[.06,.084],[.25,.085],[.28,.12],[.34,.12],[.34,.001]],m.iron,14);
      for(let i=0;i<27;i++){
        const t=i*.55,u=(i+1)*.55,point=v=>[a+.28+(.10+.005*v)*Math.cos(v),.17+.001*v,b+.035+(.09+.005*v)*Math.sin(v)];
        beam(mesh,point(t),point(u),.023,.022,m.rope);
      }
    }
    for(let i=0;i<42;i++){
      const a=-1.8+i*.25,r=.55+.4*rand();stone(mesh,-5.9-rand(),-.14,a,[r,r*.84,r*.95],m.rock,rand);
    }
    // Salt grasses and layered shingle soften the exposed edge of the quay.
    for(let j=0;j<68;j++){
      const a=-5.2-4*rand(),b=-5+17*rand();
      for(let k=0;k<5;k++){
        const t=rand()*6.28,h=.23+.30*rand(),dx=.24*Math.cos(t),dz=.24*Math.sin(t);
        tri([a-.065,-.17,b],[a+.065,-.17,b+.025],[a+dx,h,b+dz],m.kelp);
      }
    }
    for(const [a,y,b,w] of [[-11,5.8,4.67,.83],[-9,6.6,5.9,.77],[-15,6.33,3.6,.64]]){
      for(const side of [-1,1]){
        tri([a,y,b],[a+side*.40*w,y+.16*w,b+.06],[a+side*.42*w,y+.13*w,b-.11],m.chalk);
        tri([a+side*.40*w,y+.16*w,b+.06],[a+side*.85*w,y+.08*w,b-.14],[a+side*.42*w,y+.13*w,b-.11],m.iron);
      }
    }
    // The headland beyond the lighthouse descends to a low tidal flat.
    let prev;
    for(let i=0;i<=130;i++){
      const t=i*2*Math.PI/130,r=36+4*Math.sin(5*t),h=.9+1.0*Math.sin(3*t)+.43*Math.cos(11*t)+.08*rand();
      const p=[4+r*Math.cos(t),h,2+r*Math.sin(t)];
      if(prev)quad(prev,p,[p[0],-.3,p[2]],[prev[0],-.3,prev[2]],m.shore);
      prev=p;
    }
    for(const [a,b,s] of [[-13,-9,.95],[-15,-11,.82],[-17,-13,.96],[-19,-12,.75]])hut(a,b,2.3*s,1.48*s,1.52*s,m.chalk,m.rock);
  }
};
