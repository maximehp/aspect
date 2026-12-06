// Strict positive-length transport at the open edge of an unlit orthogonal chamber.
import {planeExtrema} from '../../../src/shape-support.js';
import {compileIncidence,sheetForms} from '../../../src/optical-incidence.js';
import {dot as exactDot} from '../../../src/projective-geometry.js';
import {exact,roundedNumber,subQ} from '../../../src/authored-scalar.js';
import {opticalTopology} from '../../../src/optical-topology.js';
import {dot} from '../../../src/cpu-geometry.js';

function cartesian(h) {
  return h.slice(0,3).map(x=>{
    const q=exact({n:x,d:h[3]}),v=roundedNumber(q);
    if(subQ(q,exact(v)).n)throw Error('Nonrepresentable contact coordinate');
    return v;
  });
}
export function strictEdgeGeometry(P,F,sides,topology=opticalTopology(F.w.shapes,P.room.lightPosition)) {
  const sheets=P.room.rectangles.map(sheetForms),geometry=compileIncidence(F.w.shapes);
  const edges=[];
  for(const {id,sign} of sides){
    const support=sheets[id].support.slice(0,3);
    for(const region of topology.traces[id]){
      const chamber=sign>0?region.front:region.back;
      if(P.live.includes(chamber))continue;
      for(const [j,a] of region.polygon.entries()){
        const b=region.polygon[(j+1)%region.polygon.length];
        const A=cartesian(a),B=cartesian(b);
        const axes=[0,1,2].filter(k=>A[k]!==B[k]);
        if(axes.length!==1)throw Error('Non-axial contact needs a homogeneous trace reader');
        const axis=axes[0],matches=[];
        for(const [donor,wall] of sheets.entries()){
          if(donor===id||exactDot(wall.support,a)||exactDot(wall.support,b)||exactDot(support,wall.support.slice(0,3)))continue;
          if(wall.sides.some(v=>exactDot(v,a)<0n||exactDot(v,b)<0n))continue;
          if(!wall.sides.some(v=>!exactDot(v,a)&&!exactDot(v,b)))continue;
          for(const orientation of [1,-1]){
            if(!topology.traces[donor].every(t=>chamber===(orientation>0?t.back:t.front)&&P.live.includes(orientation>0?t.front:t.back)))continue;
            matches.push({donor,orientation});
          }
        }
        if(matches.length!==1)throw Error('Ambiguous perpendicular chamber wall');
        const {donor,orientation}=matches[0],wallNormal=sheets[donor].support.slice(0,3);
        const lateral=wallNormal.findIndex(x=>x!==0n),vertical=support.findIndex(x=>x!==0n);
        if(lateral<0||vertical<0||wallNormal.filter(x=>x!==0n).length!==1||support.filter(x=>x!==0n).length!==1)throw Error('Non-axial wall normal');
        const exterior=orientation*Math.sign(Number(wallNormal[lateral])),up=sign*Math.sign(Number(support[vertical]));
        if(region.polygon.some(v=>exactDot(sheets[donor].support,v)*BigInt(orientation)>0n))throw Error('Inconsistent orientation of chamber');
        const reaches=exactDot(sheets[id].support,topology.traces[donor][0].polygon.find(v=>exactDot(sheets[id].support,v))??a)*BigInt(sign);
        if(reaches<=0n||topology.traces[donor].some(t=>t.polygon.some(v=>exactDot(sheets[id].support,v)*BigInt(sign)<0n)))throw Error('Wall outside receiving half-space');
        // An endpoint may be shared by other walls. No other owner may meet the open edge.
        const openOneSide=(x,y)=>x*y>=0n&&(x!==0n||y!==0n);
        for(const [other,obj] of geometry.entries()){
          if(other===id||other===donor)continue;
          if(obj.sheet){
            const [x,y]=[a,b].map(v=>exactDot(obj.sheet.support,v));
            if(openOneSide(x,y))continue;
            if(obj.sheet.sides.some(s=>{const x=exactDot(s,a),y=exactDot(s,b);return x<=0n&&y<=0n&&(x<0n||y<0n)}))continue;
          }else{
            const faces=[a,b].flatMap(v=>[0,1,2].map(k=>{
              const row=[0n,0n,0n,-v[k]];row[k]=v[3];return row;
            }));
            if(faces.some(row=>{const [lo,hi]=planeExtrema(obj.support,row),x=exactDot(row,a),y=exactDot(row,b);
              return (lo>0&&x<=0n&&y<=0n)||(hi<0&&x>=0n&&y>=0n);
            }))continue;
          }
          throw Error('A third surface lacks strict clearance along the footprint edge');
        }
        edges.push({id,sign,donor,orientation,axis,lateral,vertical,exterior,up,start:A[axis],end:B[axis],level:A[vertical],cut:A[lateral],chamber});
      }
    }
  }
  return edges;
}

export function bindStrictEdges(w,edges){
  const owners=new Map();
  for(const [index,e] of edges.entries()){
    if(!owners.has(e.id))owners.set(e.id,[[],[]]);
    const groups=owners.get(e.id)[Number(e.sign<0)];
    let group=groups.find(g=>g.axis===e.lateral);
    if(!group){group={axis:e.lateral,cuts:new Map()};groups.push(group);}
    if(!group.cuts.has(e.cut))group.cuts.set(e.cut,[]);
    group.cuts.get(e.cut).push({...e,index,lo:Math.min(e.start,e.end),hi:Math.max(e.start,e.end),
      normal:w.faces[e.donor].normal.map(x=>x*e.orientation)});
  }
  return (i,p,n)=>{
    const sides=owners.get(i);
    if(!sides)return null;
    for(const group of sides[Number(dot(n,w.faces[i].normal)<0)]){
      const candidates=group.cuts.get(p[group.axis]);
      if(candidates)for(const e of candidates)if(p[e.vertical]===e.level&&e.lo<p[e.axis]&&p[e.axis]<e.hi)return e;
    }
    return null;
  };
}

export function strictEdgeRead(select,w,indirect,outgoing,gains,polynomial){
  return (i,p,n)=>{
    const edge=select(i,p,n);
    if(!edge)return indirect(i,p,n);
    if(polynomial){
      const t=(p[edge.axis]-edge.start)/(edge.end-edge.start),a=1-t;
      return polynomial[edge.index].map(c=>c.length===2?a*c[0]+t*c[1]:a*(a*c[0]+t*c[1])+t*(a*c[1]+t*c[2]));
    }
    const rgb=indirect(i,p,n);
    const wall=outgoing(edge.donor,p,edge.normal);
    const trace=rgb.map((x,k)=>Math.max(0,x-w.shapes[i].color[k]*wall[k]/2));
    if(!gains)return trace;
    const t=(p[edge.axis]-edge.start)/(edge.end-edge.start);
    return trace.map((x,k)=>x*((1-t)*(1+gains[edge.index][k][0])+t*(1+gains[edge.index][k][1])));
  };
}
