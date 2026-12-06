// A line meets a box precisely when its three coordinate intervals overlap
// pairwise. In each coordinate projection the line y = v*x + h passes a
// rectangle between two corner functions h = y_i - v*x_i. Sweep their
// intersections before drawing. Each cell gives the set of intersected
// rectangles for a whole group of donors.
export function compileLineSweep(bank,tree,count,put,data) {
  const size=16,groups=Math.ceil(count/size);
  const directory=Array.from({length:groups*3},()=>put(-1,-1,-1,-1));
  const slices=new Map();
  for(let group=0;group<groups;group++){
    for(let pair=0;pair<3;pair++)for(let swap=0;swap<2;swap++)for(let neg=0;neg<2;neg++){
      const x=swap?(pair+1)%3:pair,y=swap?pair:(pair+1)%3,sign=neg?-1:1;
      const corners=new Map();
      for(let j=0;j<size && group*size+j<count;j++){
        const at=4*(tree+2*(group*size+j));
        if(bank[at+7]<0)continue;
        for(let high=0;high<2;high++){
          const u=bank[at+4*(neg?high:1-high)+x],v=bank[at+4*high+y],key=[u,v].join();
          if(!corners.has(key))corners.set(key,{x:u,y:v,start:0,end:0});
          corners.get(key)[high?'end':'start']|=1<<j;
        }
      }
      if(!corners.size)continue;
      const lines=[...corners.values()],cuts=new Set([0,1]);
      let magnitude=0;
      for(let j=0;j<lines.length;j++){
        const a=lines[j];magnitude=Math.max(magnitude,Math.abs(a.x)+Math.abs(a.y));
        for(let k=0;k<j;k++){
          const b=lines[k],v=sign*(a.y-b.y)/(a.x-b.x);
          if(v>0 && v<1)cuts.add(v);
        }
      }
      const knots=[...cuts].sort((a,b)=>a-b);
      const h=put(knots.length-1,lines.length,magnitude,0);
      const regions=knots.slice(1).map(v=>put(v,0,0,0));
      for(let j=0;j<regions.length;j++){
        const v=sign*(knots[j]+knots[j+1])/2;
        const sorted=lines.slice().sort((a,b)=>(a.y-v*a.x)-(b.y-v*b.x));
        const key=sorted.map(s=>[s.x,s.y,s.start,s.end].join()).join('/');
        if(!slices.has(key)){
          slices.set(key,data.length/4);
          let start=0,end=0;
          for(const line of sorted){start|=line.start;end|=line.end;put(line.x,line.y,start,end);}
        }
        data[4*regions[j]+1]=slices.get(key);
      }
      data[4*directory[3*group+pair]+2*swap+neg]=h;
    }
  }
  return directory[0];
}

export const lineSweepShader=`
    var<private> sweepSector:vec3i;var<private> sweepSlope:vec3f;var<private> sweepIntercept:vec3f;
    var<private> sweepError:vec3f;var<private> donorBoundary:array<u32,12>;
    var<private> sweepAxes:array<vec2i,3>;
    fn lineCoordinates(p:vec3f,d:vec3f){
      for(var k=0;k<3;k++){
        let j=(k+1)%3;let swap=abs(d[k])<abs(d[j]);
        let x=select(k,j,swap);let y=select(j,k,swap);sweepAxes[k]=vec2i(x,y);
        sweepSector[k]=-1;
        if(abs(d[x])<1e-8 || abs(d[y])<1e-8){continue;}
        let slope=d[y]/d[x];
        sweepSector[k]=2*i32(swap)+i32(slope<0.);
        sweepSlope[k]=slope;sweepIntercept[k]=p[y]-slope*p[x];
        sweepError[k]=.000008*(1.+abs(p[x])+abs(p[y]));
      }
    }
    fn sweepRank(start:i32,count:i32,v:f32,h:f32)->vec2u{
      var a=0;var b=count;
      while(a<b){let m=(a+b)/2;let q=viewRegions[start+m];if(q.y-v*q.x<=h){a=m+1;}else{b=m;}}
      if(a==0){return vec2u(0);}return vec2u(viewRegions[start+a-1].zw);
    }
    fn lineDonors(directory:i32,group:i32,candidates:vec2u)->vec2u{
      var mask=candidates;
      for(var k=0;k<3 && mask.x!=0u;k++){
        let sector=sweepSector[k];donorBoundary[6+2*k]=0u;donorBoundary[7+2*k]=0u;if(sector<0){continue;}
        let i=i32(viewRegions[directory+group*3+k][sector]);let h=viewRegions[i];let v=sweepSlope[k];
        var a=0;var b=i32(h.x)-1;
        while(a<b){let m=(a+b)/2;if(abs(v)<viewRegions[i+1+m].x){b=m;}else{a=m+1;}}
        let slab=i32(viewRegions[i+1+a].y);let eps=sweepError[k]+.000008*h.z;
        let below=sweepRank(slab,i32(h.y),v,sweepIntercept[k]-eps);
        let above=sweepRank(slab,i32(h.y),v,sweepIntercept[k]+eps);
        donorBoundary[6+2*k]=above.x & ~below.x;
        donorBoundary[7+2*k]=above.y & ~below.y;
        mask.x&=above.x & ~below.y;mask.y&=below.x & ~above.y;
      }
      return mask;
    }`;
