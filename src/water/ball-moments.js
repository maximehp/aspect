// Moments of a unit ball restricted to a Cartesian box in displacement
// space. Reflect into positive orthants, then use inclusion-exclusion on
// lower coordinate bounds. A shared cache covers adjacent polynomial cells.
const zero=a=>a.every(x=>x===0);
const product=a=>a.reduce((v,x)=>v*x,1);
const unit=x=>Math.max(0,Math.min(1,x));
const sum=a=>a.reduce((v,x)=>v+x,0);

function intervalMoment(lo,hi,power) {
  // (hi^(k+1)-lo^(k+1))/(k+1), factored for close endpoints.
  let value=0;
  for(let k=0;k<=power;k++) value+=lo**k*hi**(power-k);
  return (hi-lo)*value/(power+1);
}

function sphericalWedge(a,r) {
  if(a.length===1) return r-a[0];
  // The arc angle between (b,sqrt(R²-b²)) and (sqrt(R²-c²),c).
  // Rationalizing its sine avoids a subtraction at tangency.
  function angle(R,b,c) {
    const x=Math.sqrt(Math.max(0,(R-b)*(R+b))), y=Math.sqrt(Math.max(0,(R-c)*(R+c)));
    const denominator=x*y+b*c;
    if(!denominator) return 0;
    const sine=unit((R*R-b*b-c*c)/denominator);
    return Math.atan2(sine,(b*y+c*x)/(R*R));
  }
  if(a.length===2) {
    const [x,y]=a;
    const side=t=>Math.sqrt(Math.max(0,(r-t)*(r+t)));
    return Math.max(0,(r*r*angle(r,x,y)-x*(side(x)-y)-y*(side(y)-x))/2);
  }
  // Gauss–Bonnet on the spherical triangle x_i >= a_i/r. Small-circle
  // edges contribute their geodesic curvature; the three corners supply
  // their exterior angles. Divergence of x converts its area to volume.
  const u=a.map(x=>x/r), radii=u.map(x=>Math.sqrt((1-x)*(1+x)));
  let solidAngle=Math.PI/2, planeTerm=0;
  for(let i=0;i<3;i++) {
    const j=(i+1)%3,k=(i+2)%3;
    solidAngle-=Math.asin(unit(u[i]*u[j]/(radii[i]*radii[j])));
    solidAngle-=u[i]*angle(radii[i],u[j],u[k]);
    if(a[i]) planeTerm+=a[i]*sphericalWedge([a[j],a[k]],r*radii[i]);
  }
  return Math.max(0,(r**3*solidAngle-planeTerm)/3);
}

function lowerMoments(lower,radius) {
  const dimension=lower.length, cache=new Map(), faces=new Map();
  const empty=!(radius>Math.hypot(...lower));
  function face(i) {
    if(!faces.has(i)) faces.set(i,lowerMoments(lower.filter((_,j)=>j!==i),
      Math.sqrt(Math.max(0,(radius-lower[i])*(radius+lower[i])))));
    return faces.get(i);
  }
  function moment(powers,j=0) {
    if(empty) return 0;
    const key=powers.join(',')+'/'+j;
    if(cache.has(key)) return cache.get(key);
    let result;
    if(dimension===1) {
      // Expand x=a+t and (R²-x²)^j=(L-t)^j(R+a+t)^j. All
      // contributions are nonnegative. Integrate the beta monomials.
      const a=lower[0], L=radius-a, p=powers[0];
      let total=0, chooseP=1;
      for(let m=0;m<=p;m++) {
        let chooseJ=1;
        for(let k=0;k<=j;k++) {
          const d=m+k;
          let beta=1/(d+1);
          for(let h=1;h<=j;h++) beta*=h/(d+1+h);
          total+=chooseP*a**(p-m)*chooseJ*(radius+a)**(j-k)*L**(d+j+1)*beta;
          chooseJ*= (j-k)/(k+1);
        }
        chooseP*=(p-m)/(m+1);
      }
      result=total;
    } else if(zero(powers)) {
      if(!j) result=sphericalWedge(lower,radius);
      else {
        let flux=0;
        for(let i=0;i<dimension;i++) if(lower[i]) flux+=lower[i]*face(i)(powers.slice(1),j);
        result=(2*j*radius**2*moment(powers,j-1)-flux)/(dimension+2*j);
      }
    } else {
      const i=powers.findIndex(k=>k>0), k=powers[i], rest=powers.filter((_,axis)=>axis!==i);
      const edge=lower[i]**(k-1)*face(i)(rest,j+1);
      const reduced=[...powers]; reduced[i]-=2;
      result=(edge+(k>1 ? (k-1)*moment(reduced,j+1) : 0))/(2*(j+1));
    }
    result=Math.max(0,result);
    cache.set(key,result);
    return result;
  }
  return moment;
}

export function cartesianMoments(lo,hi) {
  return p=>product(p.map((k,i)=>intervalMoment(lo[i],hi[i],k)));
}

export function ballMomentCache() {
  const wedges=new Map();
  return function clippedBox(lo,hi) {
    const nearest=lo.map((x,i)=>Math.max(0,x,-hi[i]));
    if(Math.hypot(...nearest)>=1 || lo.some((x,i)=>x>=hi[i])) return ()=>0;
    if(Math.hypot(...lo.map((x,i)=>Math.max(Math.abs(x),Math.abs(hi[i]))))<=1)
      return cartesianMoments(lo,hi);
    const orthants=[];
    function append(axis,lower,upper,sign) {
      if(axis<3) {
        if(hi[axis]>0) append(axis+1,[...lower,Math.max(0,lo[axis])],[...upper,hi[axis]],[...sign,1]);
        if(lo[axis]<0) append(axis+1,[...lower,Math.max(0,-hi[axis])],[...upper,-lo[axis]],[...sign,-1]);
        return;
      }
      if(Math.hypot(...lower)>=1) return;
      const corners=[];
      for(let bits=0;bits<8;bits++) {
        const a=lower.map((v,i)=>bits&(1<<i) ? upper[i] : v);
        if(Math.hypot(...a)>=1) continue;
        const key=a.join(',');
        if(!wedges.has(key)) wedges.set(key,lowerMoments(a,1));
        corners.push([bits===0 || bits===3 || bits===5 || bits===6 ? 1 : -1,wedges.get(key)]);
      }
      orthants.push({corners,sign,boxVolume:product(upper.map((v,i)=>v-lower[i]))});
    }
    append(0,[],[],[]);
    const memo=new Map();
    const moment=p=>{
      const key=p.join(',');
      if(!memo.has(key)) memo.set(key,sum(orthants.map(({corners,sign})=>
        product(sign.map((s,i)=>s**p[i]))*Math.max(0,sum(corners.map(([s,m])=>s*m(p)))))));
      return memo.get(key);
    };
    // A clipped sliver can disappear when several O(1) angular/volume
    // primitives cancel. Such a cell keeps a positive full-box upper bound
    // in the caller. Do not declare its unknown energy integrated as zero.
    moment.illConditioned=orthants.some(({corners,boxVolume})=>{
      const zeroPower=[0,0,0], volume=sum(corners.map(([s,m])=>s*m(zeroPower)));
      return !(volume>4096*Number.EPSILON && volume<=boxVolume*(1+4096*Number.EPSILON));
    });
    return moment;
  };
}
