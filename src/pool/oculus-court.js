import {beam,ground,lookAt,sequence} from './landscape-mesh.js';

const travertine={rgb:[.70,.49,.29],tile:[1.42,.71],joint:.009,finish:1};
export const oculus={
  title:'Oculus court',camera:lookAt([7.35,1.49,5.68],[-1.25,1.91,2.05]),angle:54,sunHeight:.56,
  sunlight:[3.10,1.83,.99],skyLow:[1.12,.83,.68],skyHigh:[.16,.35,.59],absorption:[.47,.105,.082],
  caption:'A circular passage cuts through a wall of rammed earth. The reflecting court opens onto dunes, date palms and a shaded stair.',
  deck:travertine,basin:{rgb:[.10,.32,.29],tile:[.20,.20],joint:.005},rim:{rgb:[.30,.49,.38]},
  finishes:{earth:{rgb:[.54,.154,.084],finish:1},red:{rgb:[.405,.078,.047],finish:1},sand:{rgb:[.78,.54,.30],finish:1},
    ochre:{rgb:[.82,.40,.124],finish:1},rose:{rgb:[.80,.385,.232],finish:1},chalk:{rgb:[.84,.69,.47],finish:1},
    brass:{rgb:[.33,.194,.078]},trunk:{rgb:[.24,.15,.078],finish:1},palm:{rgb:[.135,.215,.085],finish:2},
    palmLight:{rgb:[.25,.30,.105],finish:2},clay:{rgb:[.43,.15,.084],finish:1},layer:{rgb:[.50,.142,.080],finish:1},jade:{rgb:[.095,.245,.184]},leaf:{rgb:[.16,.30,.23]},sage:{rgb:[.31,.44,.31]}},
  build(mesh,m){
    const {box,ring,quad,tri}=mesh,rnd=sequence(817);
    ground(mesh,m.sand,-.20);
    // A continuous, thick rectangular slab with a circular hole. The reveal
    // connects both faces and the outer ring terminates at the slab boundary.
    const face=-1.40,back=-2.33,cy=2.70,cz=2.62,r=1.51,top=5.24,left=-1.26,right=6.40;
    const angles=Array.from({length:88},(_,i)=>i*2*Math.PI/88);
    for(const y of [.15,top])for(const z of [left,right])angles.push((Math.atan2(y-cy,z-cz)+2*Math.PI)%(2*Math.PI));
    angles.sort((a,b)=>a-b);
    function point(x,t,rad){return [x,cy+rad*Math.sin(t),cz+rad*Math.cos(t)];}
    function outer(x,t){
      const s=Math.sin(t),c=Math.cos(t);
      const d=Math.min(Math.abs(s)<1e-12?Infinity:(s>0?top-cy:.15-cy)/s,Math.abs(c)<1e-12?Infinity:(c>0?right-cz:left-cz)/c);
      return point(x,t,d);
    }
    for(let i=0;i<angles.length;i++){
      const a=angles[i],b=angles[(i+1)%angles.length];
      for(const x of [back,face]){
        const polygon=[point(x,a,r),point(x,b,r),outer(x,b),outer(x,a)];
        // Horizontal lifts of compacted earth continue cleanly around the opening.
        function clip(verts,y,above){
          const out=[];
          for(let i=0;i<verts.length;i++){
            const p=verts[i],q=verts[(i+1)%verts.length],inside=above?p[1]>=y:p[1]<=y;
            if(inside)out.push(p);
            if(inside!==(above?q[1]>=y:q[1]<=y)){
              const t=(y-p[1])/(q[1]-p[1]);out.push([x,y,p[2]+t*(q[2]-p[2])]);
            }
          }
          return out;
        }
        const cuts=[0,.66,.84,1.39,1.67,2.36,2.51,3.1,3.41,4.11,4.28,4.86,5.30];
        for(let j=0;j<cuts.length-1;j++){
          const cell=clip(clip(polygon,cuts[j],true),cuts[j+1],false);
          for(let k=2;k<cell.length;k++)tri(cell[0],cell[k-1],cell[k],j%2?m.layer:m.earth);
        }
      }
      quad(point(face,a,r),point(back,a,r),point(back,b,r),point(face,b,r),m.rose);
      quad(outer(face,a),outer(back,a),outer(back,b),outer(face,b),m.earth);
      // A narrow brass arris runs just inside the mouth of the reveal.
      quad(point(face-.048,a,r-.002),point(face-.072,a,r-.002),point(face-.072,b,r-.002),point(face-.048,b,r-.002),m.brass);
    }
    // Two descending wings sit on separate planes, framing the open stair.
    box(-4.88,.14,-4.15,-1.46,3.21,-1.31,m.ochre);
    box(-2.65,.15,6.43,-1.68,3.10,9.1,m.red);
    for(let j=0;j<9;j++){
      const z=-3.45+j*.375,y=.15+(.192*(9-j));
      box(-1.28,.15,z,1.70,y,z+.375,m.ochre);
    }
    // A long colonnade, with a real slatted ceiling and a shaded red back wall.
    box(1.6,.15,-3.50,10.35,2.51,-3.23,m.red);
    box(1.5,2.45,-3.59,10.42,2.62,-3.20,m.earth);
    for(let j=0;j<6;j++){
      const x=1.72+1.64*j;
      box(x,.15,-1.53,x+.20,2.60,-1.34,m.ochre);
    }
    box(1.53,2.57,-1.56,10.37,2.72,-1.31,m.ochre);
    for(let j=0;j<32;j++){
      const x=1.54+.282*j;
      box(x,2.67,-3.62,x+.107,2.82,-1.16,m.trunk);
    }
    box(2.19,.48,-3.17,9.86,.63,-2.68,m.rose);
    for(const x of [2.6,5.7,9.3])box(x-.08,.15,-3.13,x+.08,.48,-2.77,m.red);
    // Three hand-thrown amphorae with open mouths and loop handles.
    function jar(x,z,s,mat){
      ring(x,.15,z,[[0,.23*s],[.13*s,.32*s],[.49*s,.46*s],[.76*s,.39*s],[.91*s,.20*s],[1.06*s,.17*s],[1.09*s,.22*s],[1.14*s,.22*s],[1.14*s,.155*s],[1.02*s,.155*s]],mat,28);
      for(const side of [-1,1]){
        let prev;
        for(let i=0;i<=12;i++){
          const t=i/12*Math.PI,p=[x+side*s*(.17+.19*Math.sin(t)+.15*i/12),.15+s*(.99-.38*i/12),z];
          if(prev)beam(mesh,prev,p,s*.059,s*.064,mat);
          prev=p;
        }
      }
    }
    jar(2.06,-1.96,1.05,m.clay);jar(2.78,-1.78,.61,m.rose);jar(-.62,5.73,.86,m.clay);
    function palm(x,z,h,lean){
      const at=t=>[x+lean*t*t,-.20+h*t,z+.21*t*t];
      for(let j=0;j<9;j++){
        const p=at(j/9),q=at((j+1)/9);
        ring(p[0],p[1],p[2],[[0,h*(.034-.009*j/9)],[(q[1]-p[1])*.85,h*.026],[q[1]-p[1]+.02,h*.031]],m.trunk,10);
      }
      const crown=at(1);
      for(let i=0;i<16;i++){
        const a=i*2.4+rnd()*.12,s=Math.sin(a),c=Math.cos(a),l=h*(.33+.25*rnd()),rise=.7+.35*rnd();
        const p=t=>[crown[0]+c*t*l,crown[1]+l*(rise*t-1.12*t*t),crown[2]+s*t*l];
        for(let j=0;j<11;j++){
          const t=j/11,T=(j+1)/11,u=p(t),v=p(T);
          beam(mesh,u,v,.028,.021,m.palm);
          for(const side of [-1,1]){
            const spread=l*.207*Math.sin((.13+.86*t)*Math.PI);
            const tip=[v[0]+c*.13*l-side*s*spread,v[1]-.63*spread,v[2]+s*.13*l+side*c*spread];
            const heel=[u[0]-side*s*spread*.43,u[1]-.20*spread,u[2]+side*c*spread*.43];
            quad(u,v,tip,heel,(i+j)%4?m.palm:m.palmLight);
          }
        }
      }
    }
    palm(-6.3,.57,3.98,.31);palm(3.70,7.90,6.13,-.34);palm(-8.4,8.5,6.45,-.33);palm(10.3,-5.6,5.25,.35);
    // A glazed border takes the eye along the edge to the stair.
    for(const z of [-.23,5.23]){
      box(.04,.15,z-.069,11.96,.154,z+.069,m.jade);
      for(let k=0;k<55;k++){
        const x=.14+k*.214;
        quad([x-.071,.155,z],[x,.155,z+.054],[x+.071,.155,z],[x,.155,z-.054],m.chalk);
      }
    }
    function agave(x,z,s){
      const base=[x,.32,z];
      for(let j=0;j<26;j++){
        const angle=j*2.40,dx=Math.cos(angle),dz=Math.sin(angle),l=s*(.88-.017*j);
        const bent=(d,y,w)=>[x+l*dx*d-s*w*dz,.32+s*y,z+l*dz*d+s*w*dx];
        const mid=bent(.45,.18+j*.008,0),tip=bent(1,.28+j*.026,0);
        const lft=bent(.40,.23+j*.009,-.083),rt=bent(.40,.23+j*.009,.083);
        quad(base,lft,tip,mid,m.leaf);quad(base,mid,tip,rt,m.sage);
      }
      ring(x,.15,z,[[0,.21*s],[.09,.27*s],[.20,.32*s],[.21,.27*s]],m.clay,22);
    }
    agave(4.55,6.23,.81);agave(3.71,6.45,.44);agave(.81,-2.75,.75);
    // Swept ridges have a gentle windward slope and a steeper slip face.
    for(let band=0;band<3;band++){
      const radius=20+band*15,n=84,rows=[];
      for(const [offset,height] of [[-4,-.19],[0,.3],[4,1.0],[7,.56],[12,-.18]]){
        const row=[];
        for(let i=0;i<n;i++){
          const a=i*2*Math.PI/n,rad=radius+offset+1.9*Math.sin(a*4+band+.12*offset);
          const crest=(2.2+band*1.7)+1.6*Math.sin(3*a+band)+1.03*Math.cos(7*a+.8*band);
          row.push([5+rad*Math.cos(a),height<0?height:height*crest,2+rad*Math.sin(a)]);
        }
        if(rows.length)for(let i=0;i<n;i++){const j=(i+1)%n,p=rows.at(-1);quad(p[i],row[i],row[j],p[j],band%2?m.rose:m.sand);}
        rows.push(row);
      }
    }
  }
};
