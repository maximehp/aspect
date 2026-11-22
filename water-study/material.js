// Prototype units are metres, seconds and unit liquid density.
export const basin = { x: 2.28, z: 1.49, height: 3.65 };
const spacing = 0.19, volume = spacing ** 3, support = 0.365, support2 = support ** 2;
const capacity = 1700;
const clamp = (x, lo, hi) => Math.min(hi, Math.max(lo, x));

function wallFraction(distance) {
  const t=clamp(distance/support,0,1),u=t*t;
  return t===1 ? 0 : .5-(315/256)*t*(1+u*(-4/3+u*(6/5+u*(-4/7+u/9))));
}
function wallSlope(distance) {
  const t=clamp(distance/support,0,1),v=1-t*t;
  return -(315/256)/support*v*v*v*v;
}

export class Field {
  constructor() {
    this.step = 0.155;
    this.nx = 37; this.ny = 30; this.nz = 27;
    this.origin = [-2.79, -0.57, -2.015];
    this.slice = this.nx * this.ny;
    this.size = this.slice * this.nz;
    this.density = new Float32Array(this.size);
    this.fill = new Float32Array(this.size);
    this.derivative = new Float32Array(this.size);
    this.potential = new Float32Array(this.size);
    this.base = new Int32Array(capacity);
    this.weights = new Float32Array(capacity * 9);
    this.slopes = new Float32Array(capacity * 9);
  }
  deposit(liquid) {
    const { nx, slice, origin, step, weights, slopes, density } = this;
    density.fill(0);
    for (let i = 0; i < liquid.count; i++) {
      const coords = [liquid.x[i], liquid.y[i], liquid.z[i]];
      let start = 0;
      for (let axis = 0; axis < 3; axis++) {
        const g = (coords[axis] - origin[axis]) / step, center = Math.floor(g + 0.5);
        const t = g - center, off = i * 9 + axis * 3;
        start += (center - 1) * [1, nx, slice][axis];
        weights[off] = 0.5 * (0.5 - t) ** 2;
        weights[off + 1] = 0.75 - t * t;
        weights[off + 2] = 0.5 * (0.5 + t) ** 2;
        slopes[off] = t - 0.5; slopes[off + 1] = -2 * t; slopes[off + 2] = t + 0.5;
      }
      this.base[i] = start;
      const off = i * 9;
      for (let z = 0; z < 3; z++) for (let y = 0; y < 3; y++) {
        const row = start + z * slice + y * nx;
        const scale = volume / step ** 3 * weights[off + 6 + z] * weights[off + 3 + y];
        for (let x = 0; x < 3; x++) density[row + x] += scale * weights[off + x];
      }
    }
    // Saturating the interior keeps the geometric energy on the exposed interface.
    for (let j = 0; j < this.size; j++) {
      const u = clamp((density[j] - 0.025) / 0.83, 0, 1);
      this.fill[j] = u * u * (3 - 2 * u);
      this.derivative[j] = 6 * u * (1 - u) / 0.83;
    }
  }
  accelerate(liquid, sigma, dt) {
    if (!sigma) return;
    const { fill, potential, nx, slice, size, weights, slopes, step } = this;
    potential.fill(0);
    // A = sum(cell volume * |grad(fill)|). Differentiate the same discrete
    // area first with respect to fill, then with respect to parcel positions.
    for (let j = slice + nx + 1; j < size - slice - nx - 1; j++) {
      const dx = fill[j + 1] - fill[j - 1], dy = fill[j + nx] - fill[j - nx], dz = fill[j + slice] - fill[j - slice];
      if (!dx && !dy && !dz) continue;
      const inv = 0.5 / Math.sqrt(dx * dx + dy * dy + dz * dz + 0.0025);
      potential[j + 1] += inv * dx; potential[j - 1] -= inv * dx;
      potential[j + nx] += inv * dy; potential[j - nx] -= inv * dy;
      potential[j + slice] += inv * dz; potential[j - slice] -= inv * dz;
    }
    for (let j = 0; j < size; j++) potential[j] *= this.derivative[j];
    const factor = -sigma * dt / (step * step);
    for (let i = 0; i < liquid.count; i++) {
      const start = this.base[i], off = i * 9;
      let ax = 0, ay = 0, az = 0;
      for (let z = 0; z < 3; z++) for (let y = 0; y < 3; y++) {
        const row = start + z * slice + y * nx;
        const wy = weights[off + 3 + y], wz = weights[off + 6 + z];
        for (let x = 0; x < 3; x++) {
          const p = potential[row + x], wx = weights[off + x];
          ax += p * slopes[off + x] * wy * wz;
          ay += p * wx * slopes[off + y + 3] * wz;
          az += p * wx * wy * slopes[off + z + 6];
        }
      }
      liquid.vx[i] += factor * ax; liquid.vy[i] += factor * ay; liquid.vz[i] += factor * az;
    }
  }
}

export class Liquid {
  constructor() {
    for (const name of ['x','y','z','vx','vy','vz','ox','oy','oz','dx','dy','dz','rho','den','lambda','wallX','wallY','wallZ'])
      this[name] = new Float32Array(capacity);
    this.head = new Int32Array(18 * 14 * 14);
    this.link = new Int32Array(capacity);
    this.pa = new Uint16Array(capacity * 62); this.pb = new Uint16Array(this.pa.length);
    this.gradient = new Float32Array(this.pa.length);
    this.field = new Field();
    this.sigma = 0.012; this.gravity = 9.81;
    let rho = 0;
    for (let a=-2;a<=2;a++) for (let b=-2;b<=2;b++) for (let c=-2;c<=2;c++)
      rho += Math.max(0, 1 - spacing ** 2 * (a*a+b*b+c*c)/support2) ** 3;
    this.rest = rho;
    this.paddle = {x: -0.78, z: 0.28, tx: -0.78, tz: 0.28, angle: -0.48};
    this.reset();
  }
  parcel(x,y,z,vx=0,vy=0,vz=0) {
    if (this.count >= capacity) return;
    const i = this.count++;
    this.x[i]=x; this.y[i]=y; this.z[i]=z; this.vx[i]=vx; this.vy[i]=vy; this.vz[i]=vz;
  }
  reset(shape = "basin") {
    this.count=0; this.corks=[]; this.pending=0; this.drip=0; this.emitted=0; this.corkSerial=0;
    Object.assign(this.paddle,{x:-0.78,z:0.28,tx:-0.78,tz:0.28});
    if(shape === "drop") {
      this.paddle.x=this.paddle.tx=-1.82;
      for(let i=-8;i<=8;i++) for(let j=-3;j<=3;j++) for(let k=-3;k<=3;k++) {
        const x=i*spacing,y=j*spacing,z=k*spacing;
        if((x/1.35)**2+(y/.45)**2+(z/.45)**2<=1) this.parcel(x,1.36+y,z);
      }
      this.pairs();this.field.deposit(this);
      return;
    }
    for(let a=0;a<24;a++) for(let b=0;b<16;b++) {
      const x=(a-11.5)*spacing, z=(b-7.5)*.184;
      const lx=.887*(x-this.paddle.x)+.462*(z-this.paddle.z),lz=-.462*(x-this.paddle.x)+.887*(z-this.paddle.z);
      if(Math.abs(lx)<.13 && Math.abs(lz)<.50) continue;
      const layers=3 + Number(x < -0.55 && Math.abs(z)<1.0);
      for(let c=0;c<layers;c++) this.parcel(x+0.025*Math.sin(2.2*b+c),.11+c*spacing,z+.022*Math.cos(3*a+c));
    }
    this.dropCork(0.86,-0.08,0.82);
    this.pairs();
    this.field.deposit(this);
  }
  pour() {
    const available=capacity-this.count-this.pending;
    this.pending+=Math.min(140,available);
    return available>0;
  }
  dropCork(x,z,y=2.05) {
    const id=this.corkSerial++;
    if(this.corks.length>=8) this.corks.shift();
    this.corks.push({id,x:x ?? (.55+.65*Math.sin(id*2.4)),y,z:z ?? (.55*Math.cos(id*1.8)),vx:0,vy:0,vz:0,r:.215});
  }
  pairs() {
    const side=support+.052;
    this.head.fill(-1); let n=0;
    for(let i=0;i<this.count;i++) {
      const a=Math.floor((this.x[i]+3.1)/side), b=Math.floor((this.y[i]+.6)/side), c=Math.floor((this.z[i]+2.2)/side);
      const cell=a+18*(b+14*c);
      for(let z=-1;z<=1;z++) for(let y=-1;y<=1;y++) for(let x=-1;x<=1;x++) {
        for(let j=this.head[cell+x+18*(y+14*z)];j>=0;j=this.link[j]) {
          const dx=this.x[i]-this.x[j],dy=this.y[i]-this.y[j],dz=this.z[i]-this.z[j];
          if(dx*dx+dy*dy+dz*dz<side*side && n<this.pa.length) {this.pa[n]=i;this.pb[n++]=j;}
        }
      }
      this.link[i]=this.head[cell];this.head[cell]=i;
    }
    this.pairCount=n;
  }
  squeeze() {
    const N=this.count, grad=-6/(support2*this.rest);
    this.rho.fill(1,0,N);this.den.fill(0,0,N);
    this.dx.fill(0,0,N);this.dy.fill(0,0,N);this.dz.fill(0,0,N);
    for(let k=0;k<this.pairCount;k++) {
      const i=this.pa[k],j=this.pb[k],x=this.x[i]-this.x[j],y=this.y[i]-this.y[j],z=this.z[i]-this.z[j],r2=x*x+y*y+z*z;
      const u=Math.max(0,1-r2/support2),v=u*u*u,g=grad*u*u;
      this.gradient[k]=g;this.rho[i]+=v;this.rho[j]+=v;
      const m=g*g*r2;this.den[i]+=m;this.den[j]+=m;
      this.dx[i]+=g*x;this.dx[j]-=g*x;this.dy[i]+=g*y;this.dy[j]-=g*y;this.dz[i]+=g*z;this.dz[j]-=g*z;
    }
    // The part of the compact density kernel inside a solid supplies its
    // boundary contribution. Without this, parcels pack into the floor.
    for(let i=0;i<N;i++) {
      const sideX=basin.x-Math.abs(this.x[i]), sideZ=basin.z-Math.abs(this.z[i]);
      const ax=wallFraction(sideX),ay=wallFraction(this.y[i]),az=wallFraction(sideZ);
      const bx=1-ax,by=1-ay,bz=1-az;
      this.rho[i]+=this.rest*(1-bx*by*bz);
      const gx=this.wallX[i]=wallSlope(sideX)*-Math.sign(this.x[i])*by*bz;
      const gy=this.wallY[i]=wallSlope(this.y[i])*bx*bz;
      const gz=this.wallZ[i]=wallSlope(sideZ)*-Math.sign(this.z[i])*bx*by;
      const sx=this.dx[i]+gx,sy=this.dy[i]+gy,sz=this.dz[i]+gz;
      this.lambda[i]=-Math.max(0,this.rho[i]/this.rest-1)/(this.den[i]+sx*sx+sy*sy+sz*sz+2);
      this.dx[i]=this.lambda[i]*gx;this.dy[i]=this.lambda[i]*gy;this.dz[i]=this.lambda[i]*gz;
    }
    for(let k=0;k<this.pairCount;k++) {
      const i=this.pa[k],j=this.pb[k],s=(this.lambda[i]+this.lambda[j])*this.gradient[k];
      if(!s) continue;
      const x=(this.x[i]-this.x[j])*s,y=(this.y[i]-this.y[j])*s,z=(this.z[i]-this.z[j])*s;
      this.dx[i]+=x;this.dx[j]-=x;this.dy[i]+=y;this.dy[j]-=y;this.dz[i]+=z;this.dz[j]-=z;
    }
    for(let i=0;i<N;i++){this.x[i]+=this.dx[i];this.y[i]+=this.dy[i];this.z[i]+=this.dz[i];}
  }
  collide() {
    const p=this.paddle,co=Math.cos(p.angle),si=Math.sin(p.angle);
    for(let i=0;i<this.count;i++) {
      let x=this.x[i],y=this.y[i],z=this.z[i];
      const dx=x-p.x,dz=z-p.z,lx=co*dx-si*dz,lz=si*dx+co*dz;
      const px=.15-Math.abs(lx),pz=.52-Math.abs(lz),py=.47-Math.abs(y-.55);
      if(Math.min(px,pz,py)>0) {
        if(py<px && py<pz) y+=Math.sign(y-.55 || 1)*py;
        else if(px<pz){const d=Math.sign(lx || 1)*px;x+=co*d;z-=si*d;}
        else{const d=Math.sign(lz || 1)*pz;x+=si*d;z+=co*d;}
      }
      for(const b of this.corks) {
        const a=x-b.x,c=y-b.y,d=z-b.z,r=b.r+.079,r2=a*a+c*c+d*d;
        if(r2>=r*r || r2<1e-12) continue;
        const s=r/Math.sqrt(r2)-1, w=.72;
        x+=w*s*a;y+=w*s*c;z+=w*s*d;
        b.x-=(1-w)*s*a;b.y-=(1-w)*s*c;b.z-=(1-w)*s*d;
      }
      this.x[i]=clamp(x,.074-basin.x,basin.x-.074);this.y[i]=clamp(y,.082,basin.height);this.z[i]=clamp(z,.074-basin.z,basin.z-.074);
    }
    for(let i=0;i<this.corks.length;i++) {
      const b=this.corks[i];
      for(let j=0;j<i;j++){
        const q=this.corks[j],dx=b.x-q.x,dy=b.y-q.y,dz=b.z-q.z,r=Math.hypot(dx,dy,dz);
        if(r>1e-7 && r<b.r+q.r){const k=.5*((b.r+q.r)/r-1);b.x+=k*dx;b.y+=k*dy;b.z+=k*dz;q.x-=k*dx;q.y-=k*dy;q.z-=k*dz;}
      }
      b.x=clamp(b.x,b.r-basin.x,basin.x-b.r);b.z=clamp(b.z,b.r-basin.z,basin.z-b.r);b.y=clamp(b.y,b.r,basin.height);
    }
  }
  step(dt) {
    if(this.pending) {
      // A nozzle emits spaced sections at a rate consistent with its
      // exit speed. Overlapping new parcels would create a pressure burst.
      this.drip+=dt*18;
      while(this.drip>=1 && this.pending>0) {
        const ring=this.emitted++,batch=Math.min(3,this.pending);
        for(let k=0;k<batch;k++){
          const angle=k*2*Math.PI/3+(ring%2)*Math.PI/3;
          this.parcel(1.55+.114*Math.cos(angle),1.72,-.93+.114*Math.sin(angle),-.36,-2.75,.28);
        }
        this.pending-=batch;this.drip--;
      }
    } else this.drip=0;
    const p=this.paddle, dx=p.tx-p.x,dz=p.tz-p.z,rate=Math.min(1,dt*6/(Math.hypot(dx,dz)||1));
    p.x+=dx*rate;p.z+=dz*rate;
    this.field.accelerate(this,this.sigma,dt);
    for(let i=0;i<this.count;i++) {
      this.ox[i]=this.x[i];this.oy[i]=this.y[i];this.oz[i]=this.z[i];
      this.vy[i]-=this.gravity*dt;this.x[i]+=this.vx[i]*dt;this.y[i]+=this.vy[i]*dt;this.z[i]+=this.vz[i]*dt;
    }
    for(const b of this.corks){b.ox=b.x;b.oy=b.y;b.oz=b.z;b.vy-=this.gravity*dt;b.x+=b.vx*dt;b.y+=b.vy*dt;b.z+=b.vz*dt;}
    this.pairs();
    for(let j=0;j<3;j++){this.squeeze();this.collide();}
    const drag=.9992;
    for(let i=0;i<this.count;i++){this.vx[i]=drag*(this.x[i]-this.ox[i])/dt;this.vy[i]=drag*(this.y[i]-this.oy[i])/dt;this.vz[i]=drag*(this.z[i]-this.oz[i])/dt;}
    for(let k=0;k<this.pairCount;k++){
      const i=this.pa[k],j=this.pb[k],w=-.00012*this.gradient[k];
      const x=w*(this.vx[j]-this.vx[i]),y=w*(this.vy[j]-this.vy[i]),z=w*(this.vz[j]-this.vz[i]);
      this.vx[i]+=x;this.vx[j]-=x;this.vy[i]+=y;this.vy[j]-=y;this.vz[i]+=z;this.vz[j]-=z;
    }
    for(const b of this.corks){b.vx=.998*(b.x-b.ox)/dt;b.vy=.998*(b.y-b.oy)/dt;b.vz=.998*(b.z-b.oz)/dt;}
    this.field.deposit(this);
  }
}
