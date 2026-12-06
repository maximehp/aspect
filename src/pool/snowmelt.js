import {beam,ground,lookAt,sequence,stone} from './landscape-mesh.js';

const snow={rgb:[.82,.88,.96],finish:1}, slate={rgb:[.10,.126,.14],finish:1};
export const snowmelt={
  title:'Snowmelt bath',camera:lookAt([9.0,1.48,5.67],[2.47,1.30,-1.76]),angle:42,sunHeight:.65,
  sunlight:[2.00,1.59,1.20],skyLow:[.70,.90,1.12],skyHigh:[.10,.28,.55],absorption:[.56,.13,.12],
  caption:'A cedar bathhouse shelters the edge of a mountain spring. Snow catches on the eaves and on the stone lantern beside the water.',
  deck:{rgb:[.135,.15,.15],tile:[.94,.45],joint:.014,finish:1},
  basin:{rgb:[.12,.245,.21],tile:[.29,.15],joint:.006},rim:slate,
  finishes:{snow,slate,cedar:{rgb:[.39,.189,.074]},char:{rgb:[.075,.054,.040]},paper:{rgb:[.95,.72,.39]},
    pine:{rgb:[.045,.115,.086],finish:2},twig:{rgb:[.105,.138,.133]},peak:{rgb:[.165,.20,.25],finish:1},indigo:{rgb:[.025,.060,.12]},lantern:{rgb:[.72,.106,.051]},rib:{rgb:[.33,.064,.038]}},
  build(mesh,m){
    const {box,quad,ring,tri}=mesh,rand=sequence(2073);
    ground(mesh,m.snow,-.19);
    // A mountain range with several overlapping ridges. Each triangular face
    // keeps its own aspect; steep outcrops expose the rock beneath the snow.
    for(let layer=0;layer<2;layer++){
      const radius=layer?42:69,rows=[];
      for(let j=0;j<5;j++){
        const q=j/4,row=[];
        for(let i=0;i<132;i++){
          const t=i*2*Math.PI/132;
          const ridge=layer?2.4+1.3*Math.sin(t*7)+.75*Math.cos(t*11):15+7*Math.cos(t*7+.2)+4.6*Math.sin(t*13)+3.9*Math.sin(t*22+.8);
          const d=radius+q*(layer?9:12)+(layer?1:5)*(1-q*.65)*Math.sin(30*t+q)+1.3*rand();
          row.push([5+d*Math.cos(t),-.7+q*(ridge+1.1*rand()),2+d*Math.sin(t)]);
        }
        if(j)for(let i=0;i<row.length;i++){
          const k=(i+1)%row.length,prev=rows[j-1];
          for(const face of [[prev[i],row[i],row[k]],[prev[i],row[k],prev[k]]]){
            const [a,b,c]=face,u=b.map((v,k)=>v-a[k]),v=c.map((n,k)=>n-a[k]);
            const n=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
            const slope=Math.abs(n[1])/Math.hypot(...n);
            tri(...face,layer?(j>=3&&rand()>.78?m.snow:m.twig):((slope>.63||j===4&&slope>.40)?m.snow:m.peak));
          }
        }
        rows.push(row);
      }
    }
    function fir(x,z,h){
      ring(x,-.18,z,[[0,h*.023],[h*.86,h*.012]],m.char,7);
      // Whorls of drooping boughs expose dark undersides below the snow.
      for(let tier=0;tier<7;tier++){
        const level=(.12+.126*tier)*h,r=(1-.138*tier)*h*.29;
        const count=tier<4?8:6,twist=rand()*6;
        ring(x,level-.09*h,z,[[0,.06*r],[.06*h,.71*r],[.20*h,.05*r]],m.pine,8,.14);
        for(let i=0;i<count;i++){
          const a=twist+i*2*Math.PI/count,c=Math.cos(a),s=Math.sin(a);
          const reach=r*(.84+.34*rand()),width=reach*(.33+.10*rand());
          const tuft=(t,y,w)=>[x+c*reach*t-s*w,level+y+h*-.035+Math.max(0,t-1)*.6,z+s*reach*t+c*w];
          const root=tuft(.04,r*.74,0),tip=tuft(1.06,r*.04,0),spine=tuft(.57,.36*r,0);
          const l=tuft(.56,-.065*r,width),rr=tuft(.64,-.1*r,-width),under=tuft(.45,-.13*r,0);
          const cap=rand()>.16?m.snow:m.pine;
          tri(root,spine,l,cap);tri(root,rr,spine,cap);
          tri(spine,tip,l,m.pine);tri(spine,rr,tip,cap);tri(under,l,tip,m.pine);tri(under,tip,rr,m.pine);
        }
      }
    }
    for(let i=0;i<27;i++){
      const a=(i+.43*rand())*Math.PI*2/27,r=11+11*rand();
      fir(5+r*Math.cos(a),2+r*Math.sin(a),2.8+rand()*4.4);
    }
    for(const [x,z,h] of [[-2.6,1.7,5],[-3.6,-.4,3.6],[11.6,-3.15,4.9]])fir(x,z,h);
    // The joinery, shoji screens, veranda and snow roof are freestanding geometry.
    const x=-1.6,X=6.0,z=-4.5,Z=-1.6;
    box(x-.25,.14,z-.1,X+.30,.49,Z+.74,m.char);
    for(let i=0;i<19;i++)box(x-.22+i*.424,.49,z,X-.14-(18-i)*.424,.55,Z+.74,m.cedar);
    box(x,.55,z,X,2.63,z+.15,m.char);
    for(const a of [x,x+2.53,x+5.06,X])box(a-.075,.55,Z-.1,a+.075,2.7,Z+.08,m.char);
    for(let panel=0;panel<3;panel++){
      const a=x+.095+panel*2.53,b=a+2.34;
      box(a,.57,Z-.22,b,2.47,Z-.15,m.paper);
      for(let j=0;j<=6;j++)box(a+j*.385,.57,Z-.15,a+j*.385+.030,2.47,Z-.12,m.cedar);
      for(let j=0;j<=5;j++)box(a,.57+j*.365,Z-.115,b,.60+j*.365,Z-.09,m.cedar);
      box(a,.57,Z-.085,b,.84,Z-.03,m.cedar);
    }
    for(const [a,b] of [[z-.62,-3.15],[-3.15,Z+.85]]){
      const roof=(p,thick)=>[p===-3.15?3.42+thick:2.64+thick,p];
      const [ya]=roof(a,0),[yb]=roof(b,0);
      quad([x-.57,ya,a],[x-.57,yb,b],[X+.55,yb,b],[X+.55,ya,a],m.char);
      quad([x-.62,ya+.13,a],[x-.62,yb+.13,b],[X+.6,yb+.13,b],[X+.6,ya+.13,a],m.snow);
      beam(mesh,[x-.58,yb,b],[X+.56,yb,b],.13,.12,m.char);
      for(const u of [x-.57,X+.55])beam(mesh,[u,ya,a],[u,yb,b],.13,.14,m.cedar);
    }
    for(const gable of [x,X]){
      tri([gable,2.60,z-.53],[gable,3.39,-3.15],[gable,2.60,Z+.78],m.cedar);
      box(gable-.045,.55,z,gable+.045,2.61,Z-.22,m.char);
    }
    for(let j=0;j<22;j++){
      const u=x-.39+.385*j;
      beam(mesh,[u,2.52,Z-.16],[u,2.47,Z+.81],.080,.087,m.cedar);
    }
    // A split indigo curtain moves slightly away from the middle doorway.
    for(let j=0;j<6;j++){
      const u=1.41+j*.244,z=-1.47+.036*Math.sin(j*1.7);
      quad([u,2.37,-1.49],[u+.23,2.37,-1.49],[u+.23,1.70+.035*Math.cos(j),z],[u,1.72,z],m.indigo);
    }
    beam(mesh,[1.30,2.42,-1.47],[2.94,2.42,-1.47],.045,.045,m.cedar);
    // Ribbed paper lanterns hang from the fascia under the snow line.
    for(const u of [-.96,5.37]){
      const z=Z+.51;
      ring(u,2.10,z,[[0,.009],[.41,.009]],m.char,6);
      ring(u,1.60,z,[[0,.084],[.03,.120],[.10,.170],[.24,.187],[.38,.173],[.46,.122],[.49,.085]],m.lantern,22);
      for(const [dy,r] of [[.032,.126],[.105,.173],[.175,.184],[.245,.189],[.315,.183],[.384,.173],[.450,.13]])
        ring(u,1.60+dy,z,[[0,r],[.009,r]],m.rib,22);
      for(const y of [1.57,2.085])ring(u,y,z,[[0,.096],[.032,.096],[.032,0]],m.char,16);
    }
    {
      const gable=X+.053;
      // Cedar battens face the water on the otherwise sheltered gable end.
      for(let j=0;j<19;j++)box(gable,.56,z+.055+j*.147,gable+.035,2.6,z+.112+j*.147,m.cedar);
    }
    box(x-.16,.15,Z+.74,X+.16,.29,Z+1.11,m.char);
    box(x-.16,.29,Z+.74,X+.16,.32,Z+1.11,m.cedar);
    for(const [a,b,s] of [[-.49,.4,.7],[-.72,1.35,1.13],[-.36,2.23,.49],[-.52,4.6,.85],[-.28,4.03,.41],
      [7.01,-.45,.65],[7.76,-.78,.98],[8.43,-.25,.40],[10.3,-.65,.69],[11.22,-.60,.50],[11.74,-.94,1.12]]){
      stone(mesh,a,.15,b,[s,.45+s*.26,s*.70],m.slate,rand,m.snow);
    }
    for(const [a,b,s] of [[6.74,5.58,1],[4.96,5.71,.83]]){
      box(a-.26,.34,b-.14,a+.26,.39,b+.14,m.cedar);
      for(const dx of [-.18,.18])box(a+dx-.028,.15,b-.10,a+dx+.028,.34,b+.10,m.char);
      const bx=a-.52,bz=b+.06;
      ring(bx,.15,bz,[[0,.13*s],[.21*s,.16*s],[.21*s,.144*s],[.025*s,.12*s]],m.cedar,19);
      for(const dy of [.04,.155])ring(bx,.15+dy*s,bz,[[0,(.135+dy*.145)*s],[.018*s,(.139+dy*.145)*s]],m.char,19);
      box(a-.185,.39,b-.13,a+.04,.427,b+.137,m.indigo);
    }
    // A yukimi lantern with a hollow chamber and broad snow-capped hood.
    const lx=8.3,lz=-.77;
    for(const dx of [-.19,.19])for(const dz of [-.17,.17])box(lx+dx-.055,.15,lz+dz-.05,lx+dx+.055,.53,lz+dz+.05,m.slate);
    ring(lx,.45,lz,[[0,.30],[.13,.43],[.21,.29]],m.slate,8);
    for(const dx of [-.15,.15])for(const dz of [-.15,.15])box(lx+dx-.035,.64,lz+dz-.035,lx+dx+.035,1.01,lz+dz+.035,m.slate);
    ring(lx,.97,lz,[[0,.31],[.09,.51],[.17,.46],[.30,.19]],m.slate,8);
    ring(lx,1.10,lz,[[0,.50],[.17,.19],[.21,.10],[.29,.105],[.39,.018]],m.snow,8);
  }
};
