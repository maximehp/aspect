// Enclose a finite source over a rectangle on a physical receiver. The
// emitter and aperture supports are scene-space inputs. All subdivision
// here is temporary cubature in the finite source's coordinates.
import {along,cross,dot,minus,times,unit} from './region-geometry.js';
const norm=v=>Math.hypot(...v);
const eps=2e-11;
export function innerRoundedHull(s){
  if(!(s.r<0))return s;
  const {center,axes,half,radius}=s.roundedBody,core=half.map(x=>x-radius);
  let scale=1;
  for(const p of s.vertices){
    const coords=axes.map(n=>Math.abs(dot(n,minus(p,center))));
    let lo=0,hi=scale;
    for(let i=0;i<38;i++){
      const t=(lo+hi)/2,dist=Math.hypot(...coords.map((v,k)=>Math.max(0,t*v-core[k])));
      if(dist<radius-2e-7)lo=t;else hi=t;
    }
    scale=lo;
  }
  const shrink=p=>along(center,minus(p,center),scale);
  return {...s,vertices:s.vertices.map(shrink),faces:s.faces.map(f=>[...f.slice(0,3),scale*f[3]+(1-scale)*dot(f.slice(0,3),center)]),
    edges:s.edges.map(e=>({...e,a:shrink(e.a),b:shrink(e.b)}))};
}
function ballStatus(ball,points,qs){
  const pc=points[0],q=qs[0],v=minus(q,pc),o=minus(ball.c,pc),dist=norm(v);
  const pr=Math.max(...points.map(p=>norm(minus(p,pc)))),qr=Math.max(...qs.map(p=>norm(minus(p,q))));
  if(!(dist>pr+qr))return 0;
  const d=times(v,1/dist),dr=Math.min(2,2*(pr+qr)/dist),spread=pr+norm(o)*dr+1e-6;
  const h=norm(cross(o,d)),t=dot(o,d);
  if(h-spread>ball.r || t+spread<0)return -1;
  return t>spread && h+spread<ball.r*Math.cos(Math.PI/24)?1:0;
}
function constraints(window){
  return (window.convex??[]).map(ids=>{
    const ball=ids.map(id=>window.lines[id].ball).find(Boolean);
    return {ball,lines:ids.map(id=>window.lines[id])};
  });
}
function visible(base,holes){
  if(!base || base[1]<=base[0])return [];
  let from=base[0];const ranges=[];
  for(const [l,h] of holes.sort((a,b)=>a[0]-b[0])){
    if(l>from)ranges.push([from,Math.min(l,base[1])]);
    from=Math.max(from,h);if(from>=base[1])return ranges;
  }
  ranges.push([from,base[1]]);return ranges;
}
function cut(range,c,b){
  if(b>0)range[0]=Math.max(range[0],-c/b);
  else if(b<0)range[1]=Math.min(range[1],-c/b);
  else if(c<0)range[1]=-1;
}
function covered(group,P,qs,x0,x1,swap,sufficient,stats){
  const r=[0,1];
  if(group.ball){
    stats.ballTests++;const v=ballStatus(group.ball,P,qs);
    return (sufficient?v>0:v>=0)?r:null;
  }
  for(const line of group.lines){
    stats.supportTests++;
    const rows=line.corners??[line.c[0]];
    if(sufficient){
      for(const row of rows){
        const a=row[swap?1:0],b=row[swap?0:1],c=row[2];
        cut(r,c+Math.min(a*x0,a*x1)-eps,b);
      }
    }else if(!line.guards?.length){
      let f=-Infinity,g=-Infinity;
      for(const row of rows){
        const a=row[swap?1:0],b=row[swap?0:1],c=row[2];
        f=Math.max(f,c+a*x0,c+a*x1);g=Math.max(g,b);
      }
      cut(r,f+eps,g);
    }
    if(r[0]>=r[1])return null;
  }
  return r;
}
export function encloseWindow(outer,inner,level=7){
  const stats={strips:0,densityBounds:0,supportTests:0,ballTests:0};
  if(!outer || !inner)return;
  if(!inner.edges.length)return {lower:0,upper:0,visibleArea:[0,0],stats};
  if(outer.anchor.i!==inner.anchor.i)return;
  const s=outer.anchor,P=outer.receiver.v,n=outer.n;
  const U=minus(s.v[1],s.v[0]),V=minus(s.v[3],s.v[0]),A=norm(cross(U,V)),N=unit(cross(U,V));
  const groups=constraints(outer),inside=constraints(inner);
  if(!groups.length || !inside.length)return;
  const gradient=[0,0];
  for(const group of groups.slice(1))for(const l of group.lines)if(l.c)for(let k=0;k<2;k++)gradient[k]+=Math.abs(l.c[0][k]);
  const swap=gradient[0]>gradient[1],su=swap?V:U,sv=swap?U:V;
  const at=(x,y)=>along(along(s.v[0],su,x),sv,y);
  const height=P.map(p=>Math.abs(dot(N,minus(s.v[0],p))));
  const pLo=n.map((_,k)=>Math.min(...P.map(p=>p[k]))),pHi=n.map((_,k)=>Math.max(...P.map(p=>p[k])));
  const nh=P.map(p=>dot(n,p)),nhLo=Math.min(...nh),nhHi=Math.max(...nh);
  const lamp=outer.lamp,normal=unit(lamp.n),lampHeight=P.map(p=>Math.abs(dot(normal,minus(lamp.c,p))));
  const lampArea=norm(cross(minus(lamp.v[1],lamp.v[0]),minus(lamp.v[3],lamp.v[0])));
  const area=[0,0],fraction=[0,0],strips=2**level;
  for(let j=0;j<strips;j++){
    const x0=j/strips,x1=(j+1)/strips,qs=[at(x0,0),at(x1,0),at(x1,1),at(x0,1)];
    stats.strips++;
    for(const side of [0,1]){
      const source=side?inside:groups,base=covered(source[0],P,qs,x0,x1,swap,!side,stats);
      if(!base)continue;
      const holes=source.slice(1).map(g=>covered(g,P,qs,x0,x1,swap,!!side,stats)).filter(Boolean);
      for(const [l,h] of visible(base,holes)){
        const pieces=Math.max(1,Math.ceil(8*(h-l)));
        for(let k=0;k<pieces;k++){
          const y0=l+(h-l)*k/pieces,y1=l+(h-l)*(k+1)/pieces;
          const corners=[at(x0,y0),at(x0,y1),at(x1,y0),at(x1,y1)],da=(x1-x0)*(y1-y0)*A;
          const den=n.map((_,k)=>{
            const min=Math.min(...corners.map(q=>q[k]))-pHi[k],max=Math.max(...corners.map(q=>q[k]))-pLo[k];
            return side?Math.max(0,min,-max):Math.max(Math.abs(min),Math.abs(max));
          });
          const cos=corners.map(q=>dot(n,q)),num=side?(Math.max(...height)+eps)*Math.max(0,Math.max(...cos)-nhLo+eps):
            Math.max(0,Math.min(...height)-eps)*Math.max(0,Math.min(...cos)-nhHi-eps);
          const distance=side?Math.max(0,norm(den)-eps):norm(den)+eps;
          // Convert area on the gate to actual emitter area. Perspective
          // along Q-P has Jacobian H_lamp² H_gate / |n_lamp·(Q-P)|³.
          let jacobian=1;
          if(s!==lamp){
            const z=P.flatMap(p=>corners.map(q=>dot(normal,minus(q,p))));
            const far=Math.max(...z.map(Math.abs))+eps,near=Math.max(0,Math.min(...z),-Math.max(...z))-eps;
            jacobian=side?(near>0?(Math.max(...lampHeight)+eps)**2*(Math.max(...height)+eps)/near**3:Infinity):
              Math.max(0,Math.min(...lampHeight)-eps)**2*Math.max(0,Math.min(...height)-eps)/far**3;
          }
          area[side]+=da*jacobian;fraction[side]+=distance?da*num/(Math.PI*distance**4):1;stats.densityBounds++;
        }
      }
    }
  }
  return {lower:Math.max(0,fraction[0]*(1-1e-9)),upper:Math.min(1,fraction[1]*(1+1e-9)),visibleArea:[Math.max(0,area[0]*(1-1e-9)),Math.min(lampArea*(1+1e-9),area[1]*(1+1e-9))],anchor:s.i,stats};
}

// The model evaluates extinction and pane transmission on the centroid ray.
// Enclose its possible and common intervals against each medium. The air
// lower length excludes every possibly occupied solid interval.
export function centroidTransmission(P,lamp,gate,media){
  const center=P[0].map((_,k)=>P.reduce((v,p)=>v+p[k],0)/P.length),off=minus(lamp.c,center),len=norm(off),d=unit(off);
  const pr=Math.max(...P.map(p=>norm(minus(p,center)))),dr=Math.min(2,2*pr/len+eps);
  function restrict(r,f,g){
    if(g>0)r[0]=Math.max(r[0],-f/g);else if(g<0)r[1]=Math.min(r[1],-f/g);else if(f<0)r[1]=-1;
  }
  const lengths=media.map(m=>{
    const outer=[0,len+pr+eps],common=[0,len-pr-eps];
    for(let k=0;k<3;k++)for(const sign of [-1,1]){
      const f=P.map(p=>sign*(p[k]-(sign>0?m.lo[k]:m.hi[k]))),g=sign*d[k];
      restrict(outer,Math.max(...f)+eps,g+dr);restrict(common,Math.min(...f)-eps,g-dr);
    }
    return [Math.max(0,common[1]-common[0]),Math.max(0,outer[1]-outer[0])];
  });
  const small=[0,0,0],large=[0,0,0];
  for(const [i,m] of media.entries()){
    const low=m.ambient?Math.max(0,lengths[i][0]-lengths.reduce((sum,v,j)=>sum+(j!==i?v[1]:0),0)):0;
    for(let k=0;k<3;k++){small[k]+=low*m.sigma[k];large[k]+=lengths[i][1]*m.sigma[k];}
  }
  let T=1;
  if(gate && gate.mat[3]!==1){
    const eta=1/gate.mat[3],c=Math.abs(dot(d,gate.n)),lo=Math.max(0,c-dr),hi=Math.min(1,c+dr);
    const ct=Math.sqrt(1-eta*eta*(1-lo*lo)),ctHi=Math.sqrt(1-eta*eta*(1-hi*hi));
    const amp=(a,b,c,d)=>Math.max(Math.abs((a-d)/(a+d)),Math.abs((b-c)/(b+c)))**2;
    const R=Math.min(1,.5*(amp(eta*lo,eta*hi,ct,ctHi)+amp(lo,hi,eta*ct,eta*ctHi))+eps);
    T=(1-R)/(1+R);
  }
  return {lower:large.map((v,k)=>T*(gate?.mat[k]??1)*Math.exp(-v)),upper:small.map((v,k)=>(gate?.mat[k]??1)*Math.exp(-v))};
}
