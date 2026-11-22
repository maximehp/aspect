// Visual density has a wider, smooth kernel sampled on a separate fine grid.
// The liquid solver continues to carry the original parcel positions and velocities.
import {basin} from './material.js';
export class Reconstruction {
  constructor(capacity) {
    this.step=.072;
    this.nx=75;this.ny=59;this.nz=53;this.slice=this.nx*this.ny;this.size=this.slice*this.nz;
    this.origin=[-2.664,-.36,-1.872];
    this.density=new Float32Array(this.size);
    for(const n of ['sx','sy','sz','weight']) this[n]=new Float32Array(capacity);
    this.iso=.39;
    this.limitY=this.ny-2;
  }
  rebuild(sim) {
    const {nx,ny,nz,slice,step,origin,density,sx,sy,sz,weight}=this;
    const count=sim.count;
    density.fill(0);sx.fill(0,0,count);sy.fill(0,0,count);sz.fill(0,0,count);weight.fill(1,0,count);
    for(let k=0;k<sim.pairCount;k++){
      const i=sim.pa[k],j=sim.pb[k],x=sim.x[j]-sim.x[i],y=sim.y[j]-sim.y[i],z=sim.z[j]-sim.z[i];
      const t=Math.max(0,1-(x*x+y*y+z*z)/(.39*.39)),w=t*t;
      sx[i]+=w*x;sx[j]-=w*x;sy[i]+=w*y;sy[j]-=w*y;sz[i]+=w*z;sz[j]-=w*z;weight[i]+=w;weight[j]+=w;
    }
    let high=0;
    for(let i=0;i<count;i++){
      const alpha=.35/weight[i], x=sim.x[i]+sx[i]*alpha,y=sim.y[i]+sy[i]*alpha,z=sim.z[i]+sz[i]*alpha;
      const radius=.188+.19*Math.min(1,(weight[i]-1)/2.7),invR2=1/(radius*radius);
      const strength=.19**3*315/(64*Math.PI*radius**3);
      high=Math.max(high,y+radius);
      // Mirror optical samples at glass and floor so a wetted wall has a
      // continuous waterline instead of rounded, visible individual parcels.
      const mirrorX=basin.x-Math.abs(x)<radius,mirrorZ=basin.z-Math.abs(z)<radius,mirrorY=y<radius;
      for(let iz=0;iz<1+mirrorZ;iz++) for(let iy=0;iy<1+mirrorY;iy++) for(let ix=0;ix<1+mirrorX;ix++) {
        const cx=ix?2*Math.sign(x)*basin.x-x:x,cy=iy?-y:y,cz=iz?2*Math.sign(z)*basin.z-z:z;
        const x0=Math.max(1,Math.ceil((cx-radius-origin[0])/step)),x1=Math.min(nx-2,Math.floor((cx+radius-origin[0])/step));
        const y0=Math.max(1,Math.ceil((cy-radius-origin[1])/step)),y1=Math.min(ny-2,Math.floor((cy+radius-origin[1])/step));
        const z0=Math.max(1,Math.ceil((cz-radius-origin[2])/step)),z1=Math.min(nz-2,Math.floor((cz+radius-origin[2])/step));
        for(let gz=z0;gz<=z1;gz++){
          const dz=origin[2]+gz*step-cz,tz=1-dz*dz*invR2;
          for(let gy=y0;gy<=y1;gy++){
            const dy=origin[1]+gy*step-cy,t=tz-dy*dy*invR2;
            if(t<=0)continue;
            let id=x0+gy*nx+gz*slice,dx=origin[0]+x0*step-cx;
            for(let gx=x0;gx<=x1;gx++,id++,dx+=step){
              const u=t-dx*dx*invR2;
              if(u>0)density[id]+=strength*u*u*u;
            }
          }
        }
      }
    }
    this.limitY=Math.min(ny-2,Math.ceil((high-origin[1])/step)+1);
    // Intersect the continuous optical field with the actual solid boundaries.
    for(let z=1;z<nz-1;z++) {
      const wallZ=basin.z-Math.abs(origin[2]+z*step);
      for(let y=1;y<=this.limitY;y++){
        const ymin=Math.min(wallZ,origin[1]+y*step), start=z*slice+y*nx;
        for(let x=1;x<nx-1;x++){
          const j=start+x;
          if(density[j]>0) density[j]=Math.min(density[j],Math.max(0,this.iso+5*Math.min(ymin,basin.x-Math.abs(origin[0]+x*step))));
        }
      }
    }
  }
}
