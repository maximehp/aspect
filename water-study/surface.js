// One surface-net vertex per intersected cell. Adjacent crossings form a
// continuous surface; disconnected drops use the same extraction as the pool.
const corners = [[0,0,0],[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[0,1,1],[1,1,1]];
const edges=[[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[4,6],[5,7],[0,4],[1,5],[2,6],[3,7]];
export class Skin {
  constructor(field) {
    this.field=field;
    this.geometry=new THREE.BufferGeometry();
    this.position=new Float32Array(field.size*3);this.normal=new Float32Array(field.size*3);
    this.cells=new Int32Array(field.size);this.index=new Uint32Array(field.size*18);
    for(const key of ['position','normal']) this.geometry.setAttribute(key,new THREE.BufferAttribute(this[key],3).setUsage(THREE.DynamicDrawUsage));
    this.geometry.setIndex(new THREE.BufferAttribute(this.index,1).setUsage(THREE.DynamicDrawUsage));
    this.geometry.boundingSphere=new THREE.Sphere(new THREE.Vector3(0,1,0),5);
  }
  update() {
    const {nx,ny,nz,slice,origin,step,density}=this.field;
    const offsets=[0,1,nx,nx+1,slice,slice+1,slice+nx,slice+nx+1];
    const ids=this.cells,iso=this.field.iso;
    let count=0,indices=0;
    for(let z=0;z<nz-1;z++) for(let y=0;y<=this.field.limitY;y++) for(let x=0;x<nx-1;x++) {
      const p=x+y*nx+z*slice, low=density[p]<iso;
      let cross=false;
      for(let k=1;k<8;k++) if((density[p+offsets[k]]<iso)!==low){cross=true;break;}
      if(!cross) continue;
      let u=0,v=0,w=0,n=0;
      for(const [a,b] of edges) {
        const va=density[p+offsets[a]],vb=density[p+offsets[b]];
        if((va<iso)===(vb<iso)) continue;
        const f=(iso-va)/(vb-va),ca=corners[a],cb=corners[b];
        u+=ca[0]+f*(cb[0]-ca[0]);v+=ca[1]+f*(cb[1]-ca[1]);w+=ca[2]+f*(cb[2]-ca[2]);n++;
      }
      u/=n;v/=n;w/=n;
      ids[p]=count;const off=3*count++;
      this.position[off]=origin[0]+(x+u)*step;this.position[off+1]=origin[1]+(y+v)*step;this.position[off+2]=origin[2]+(z+w)*step;
      let ax=0,ay=0,az=0;
      for(let k=0;k<8;k++) {
        const c=corners[k],j=p+offsets[k],weight=(c[0]?u:1-u)*(c[1]?v:1-v)*(c[2]?w:1-w);
        ax+=weight*((density[j-1]||0)-(density[j+1]||0));
        ay+=weight*((density[j-nx]||0)-(density[j+nx]||0));
        az+=weight*((density[j-slice]||0)-(density[j+slice]||0));
      }
      const inv=1/(Math.hypot(ax,ay,az)||1);
      this.normal[off]=ax*inv;this.normal[off+1]=ay*inv;this.normal[off+2]=az*inv;
      for(let a=0;a<3;a++) {
        const axis=[1,nx,slice][a];
        if((density[p+axis]<iso)===low) continue;
        const b=[nx,slice,1][a],c=[slice,1,nx][a];
        // Each quad surrounds one crossing primal edge.
        const i=ids[p],j=ids[p-b],k=ids[p-b-c],l=ids[p-c];
        if(low){this.index[indices++]=i;this.index[indices++]=l;this.index[indices++]=k;this.index[indices++]=i;this.index[indices++]=k;this.index[indices++]=j;}
        else{this.index[indices++]=i;this.index[indices++]=j;this.index[indices++]=k;this.index[indices++]=i;this.index[indices++]=k;this.index[indices++]=l;}
      }
    }
    this.geometry.setDrawRange(0,indices);
    for(const [attribute,length] of [[this.geometry.attributes.position,count*3],[this.geometry.attributes.normal,count*3],[this.geometry.index,indices]]){
      attribute.updateRange.offset=0;attribute.updateRange.count=length;attribute.needsUpdate=true;
    }
  }
}
