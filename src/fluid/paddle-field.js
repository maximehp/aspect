// Right-handed x,y,z coordinates with y up. The finite blade is an extrusion
// of a counterclockwise outline. Outside the collar the rectangular pool modes
// are analytic. A curl blends their vector potentials at the moving boundary.
export function paddleField({length,width,depth,origin,outline,span,collar,waveNumbers}) {
  const half = span/2;
  const edges = outline.map(([x,y],i) => {
    const [a,b] = outline[(i+1)%outline.length], dx=a-x, dy=b-y, l=Math.hypot(dx,dy);
    return {x,y,dx,dy,l,tx:dx/l,ty:dy/l};
  });
  const modes = waveNumbers.map(([m,n]) => {
    const x=m*Math.PI/length, z=n*Math.PI/width, k=Math.hypot(x,z);
    return {x,z,k,den:Math.sinh(k*depth),area:length*width/(m?2:1)/(n?2:1)};
  });
  const count=modes.length+3;
  function mask(x,y,z) {
    let f=1,gx=0,gy=0,gz=0, inside=false, nearest=Infinity, nearX=0,nearY=0;
    const dz=z-Math.max(-half,Math.min(half,z));
    function face(dx,dy,dz,nx,ny,nz) {
      const d=Math.hypot(dx,dy,dz);
      if (d>=collar) return;
      const t=d/collar, factor=t*(2-t), slope=2*(1-t)/collar;
      const scale=f*slope;
      gx=gx*factor+scale*(d ? dx/d : nx);
      gy=gy*factor+scale*(d ? dy/d : ny);
      gz=gz*factor+scale*(d ? dz/d : nz);
      f*=factor;
    }
    for (const e of edges) {
      const px=x-e.x, py=y-e.y;
      if ((e.y>y)!==(e.y+e.dy>y) && px<py*e.dx/e.dy) inside=!inside;
      const s=Math.min(e.l,Math.max(0,px*e.tx+py*e.ty));
      let dx=px-s*e.tx, dy=py-s*e.ty;
      const ds=dx*dx+dy*dy;
      if(ds<nearest){nearest=ds;nearX=dx;nearY=dy;}
      if(ds+dz*dz < 1e-26) {dx=0;dy=0;}
      face(dx,dy,dz,e.ty,-e.tx,0);
    }
    const dx=inside ? 0 : nearX, dy=inside ? 0 : nearY;
    face(dx,dy,z-half,0,0,1); face(dx,dy,z+half,0,0,-1);
    const solid=inside && Math.abs(z)<half;
    // Smooth signed continuation across a face allows unconstrained integration
    // tests on either side. The interior extension carries no liquid inertia.
    if(solid && f!==0) { f=-f;gx=-gx;gy=-gy;gz=-gz; }
    return {f,gx,gy,gz,solid};
  }
  function wave(m,x,y,z,out) {
    const sx=Math.sin(m.x*x), cx=Math.cos(m.x*x), sz=Math.sin(m.z*z), cz=Math.cos(m.z*z);
    const sh=Math.sinh(m.k*(y+depth))/m.den, ch=Math.cosh(m.k*(y+depth))/m.den;
    out[0]=-m.x/m.k*sx*cz*ch; out[1]=cx*cz*sh; out[2]=-m.z/m.k*cx*sz*ch;
    out[3]=m.z/(m.k*m.k)*cx*sz*sh; out[4]=-m.x/(m.k*m.k)*sx*cz*sh;
  }
  function pose(b) {
    const x=origin[0]+b[0],y=origin[1]+b[1],z=origin[2],c=Math.cos(b[2]),s=Math.sin(b[2]);
    const gauges=modes.map(m=>{const w=new Float64Array(5);wave(m,x,y,z,w);return [w[3],w[4]];});
    return {x,y,z,c,s,gauges};
  }
  function world(p,x,y,z){return [p.x+p.c*x-p.s*y,p.y+p.s*x+p.c*y,p.z+z];}
  function local(p,x,y,z){return [p.c*(x-p.x)+p.s*(y-p.y),-p.s*(x-p.x)+p.c*(y-p.y),z-p.z];}
  // Columns of a divergence-free Eulerian velocity field, sampled without a grid.
  function columns(p,x,y,z,weight,out,background) {
    const {f,gz}=weight, gx=p.c*weight.gx-p.s*weight.gy, gy=p.s*weight.gx+p.c*weight.gy;
    const w=new Float64Array(5);
    for(let i=0;i<modes.length;i++){
      wave(modes[i],x,y,z,w);
      const ax=w[3]-p.gauges[i][0], az=w[4]-p.gauges[i][1], j=3*i;
      if(background){background[j]=w[0];background[j+1]=w[1];background[j+2]=w[2];}
      out[j]=f*w[0]+gy*az;out[j+1]=f*w[1]+gz*ax-gx*az;out[j+2]=f*w[2]-gy*ax;
    }
    const rx=x-p.x, ry=y-p.y, rz=z-p.z, j=3*modes.length, h=1-f;
    // A = U cross r / 2 for translation, A_z = -omega (x²+y²)/2 for roll.
    out[j]=h-(gy*ry+gz*rz)/2;out[j+1]=gx*ry/2;out[j+2]=gx*rz/2;
    out[j+3]=gy*rx/2;out[j+4]=h-(gz*rz+gx*rx)/2;out[j+5]=gy*rz/2;
    const az=-(rx*rx+ry*ry)/2;
    out[j+6]=-h*ry-gy*az;out[j+7]=h*rx+gx*az;out[j+8]=0;
  }
  function velocity(p,rates,point) {
    const [x,y,z]=point, coord=local(p,x,y,z), data=new Float64Array(3*count);
    columns(p,x,y,z,mask(...coord),data);
    const v=[0,0,0];
    rates.forEach((rate,i)=>{for(let d=0;d<3;d++)v[d]+=rate*data[3*i+d];});
    return v;
  }
  return {modes,count,edges,half,mask,pose,world,local,columns,velocity};
}
