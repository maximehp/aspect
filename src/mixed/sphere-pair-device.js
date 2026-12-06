// Hermite data for a homogeneous sphere's Fresnel, Snell and Beer laws as
// functions of the external incidence cosine. The table has no radiance,
// visibility or screen coordinates. All internal returns use one lookup.
import {materialIntervals} from './sphere-pair.js';
const pipelines=new WeakMap();
export async function preparePairTables(device,buffer,operand,encoder,timestampWrites){
  if(!operand)return;
  let pipeline=pipelines.get(device);
  if(!pipeline){
    const module=device.createShaderModule({code:`
    @group(0) @binding(0) var<storage,read_write> words:array<vec4f>;
    @group(0) @binding(1) var<uniform> jobs:vec4u;
    fn bend(c:f32,eta:f32)->vec2f{
      let b=sqrt(max(0.,(1.-c)*(1.+c)));let ct=sqrt(1.-eta*eta*b*b);
      return vec2f(b,2.*asin(clamp(b*(ct-eta*c),0.,1.)));
    }
    // Over each closed incidence interval the principal deviation
    // 2(theta-asin(sin(theta)/n)) increases with theta. Bound the
    // signed rear impact and forward distance across the complete interval.
    fn sequence(at:u32,i:u32){
      let g=words[at];let axis=words[at+1u];let axial=words[at+2u].x;
      let c0=f32(i)/256.;let c1=f32(i+1u)/256.;
      let high=bend(c0,1./g.w);let low=bend(c1,1./g.w);
      let turn=2.*sin(.5*high.y);let pad=.0001*(1.+g.x+g.y+g.z);
      var choice=0.;
      if(axial!=0.){
        let l=low.y-asin(clamp(g.y*high.x/axis.w,0.,1.));
        let h=high.y-asin(clamp(g.y*low.x/axis.w,0.,1.));
        let mid=.5*(l+h);let spread=abs(axial)*(.5*(h-l)+.00002)+pad;
        let transverse=axial*sin(mid);
        let lo=transverse-g.y*high.x-spread;let hi=transverse-g.y*low.x+spread;
        let forward=axial*cos(mid);
        if(lo>g.z || hi< -g.z || forward-g.y*c0+spread<0.){choice= -1.;}
        else if(lo> -g.z && hi<g.z && forward-g.y*c1-spread>0.){choice=1.;}
      }
      // For an arbitrary incoming line, its distance to the first center
      // is conserved. Triangle inequalities bound the partner distance by
      // L*sin(angle(incoming,axis)) +/- (impact + L*turn).
      let uncertainty=g.y*high.x+g.x*turn+pad;
      words[at+3u+i]=vec4f(choice,(g.z-uncertainty)/g.x,(g.z+uncertainty)/g.x,(g.y+pad)/g.x+turn);
    }
    @compute @workgroup_size(64) fn prepare(@builtin(global_invocation_id) site:vec3u){
      if(site.x>${materialIntervals}u){return;}
      let domain=jobs[2u+site.y];
      if(domain>0u && site.x<256u){sequence(domain,site.x);}
      let at=jobs[site.y];if(at==0u){return;}let arg=words[at];let sigma=words[at+1u].xyz;
      let c=f32(site.x)/${materialIntervals}.;let eta=1./arg.y;
      let ct=sqrt(1.-eta*eta*(1.-c*c));let dct=eta*eta*c/ct;
      let a=eta*c+ct;let b=c+eta*ct;let rs=(eta*c-ct)/a;let rp=(c-eta*ct)/b;
      let R=.5*(rs*rs+rp*rp);let dR=2.*eta*(ct-c*dct)*(rs/(a*a)+rp/(b*b));
      let loss=exp((-2.*arg.x*ct)*sigma);
      let i=at+3u+3u*site.x;
      words[i]=vec4f(ct,R,dct/${materialIntervals}.,dR/${materialIntervals}.);
      words[i+1u]=vec4f(loss,0.);words[i+2u]=vec4f((-2.*arg.x*dct/${materialIntervals}.)*sigma*loss,0.);
      if(site.x==0u){words[at+2u]=vec4f(1.);}
    }`});
    pipeline=device.createComputePipelineAsync({layout:'auto',compute:{module,entryPoint:'prepare'}});
    pipelines.set(device,pipeline);
  }
  pipeline=await pipeline;
  const ids=device.createBuffer({size:16,usage:GPUBufferUsage.UNIFORM,mappedAtCreation:true});
  const words=new Uint32Array(ids.getMappedRange());
  words.set(operand.jobs);words.set(operand.sequences,2);ids.unmap();
  const group=device.createBindGroup({layout:pipeline.getBindGroupLayout(0),entries:[{binding:0,resource:{buffer}},{binding:1,resource:{buffer:ids}}]});
  const pass=encoder.beginComputePass({timestampWrites});pass.setPipeline(pipeline);pass.setBindGroup(0,group);
  pass.dispatchWorkgroups(Math.ceil((materialIntervals+1)/64),Math.max(operand.jobs.length,operand.sequences.length));pass.end();
  return ids;
}
