import {orderedTrees} from './ray-order.js';
import {changedStrips,groupBounds,opticalPose,jetBounds,trayBounds} from './redraw.js';
import {spout,tray,pourMode,initialSpeed,rate} from './pour.js';
import {createWavePatch} from './waves.js';
import {length,width,paddle} from './scene.js';
import {waterSettings} from './settings.js';
import {sunDirection} from './geometry-field.js';

const quad=`#version 300 es
void main(){vec2 p=vec2((gl_VertexID<<1)&2,gl_VertexID&2);gl_Position=vec4(2.*p-1.,0.,1.);}`;
function channel(url, ready) {
  const worker=new Worker(url,{type:'module'});
  let pending,failed,online=!ready;
  function fail(error){failed=error;pending?.reject(error);pending=null;}
  worker.onerror=e=>fail(Error(e.message||'Pool worker failed.'));
  worker.onmessage=({data})=>{
    if(data.error){fail(Error(data.error));return;}
    if(data.modes){
      ready?.(data.modes);online=true;
      if(pending)worker.postMessage(pending.data);
      return;
    }
    pending?.resolve(data);pending=null;
  };
  return {request(data){
    if(failed)return Promise.reject(failed);
    if(pending)throw Error('Pool worker is already processing a pose.');
    return new Promise((resolve,reject)=>{pending={resolve,reject,data};if(online)worker.postMessage(data);});
  },close(){fail(new DOMException('Pool closed','AbortError'));worker.terminate();}};
}
export async function createPoolProjector(canvas){
  const response=await fetch(new URL('./gallery.frag',import.meta.url));
  if(!response.ok)throw Error('Pool shader could not be loaded.');
  const source=await response.text();
  const gl=canvas.getContext('webgl2',{alpha:false,antialias:false,preserveDrawingBuffer:true,depth:false});
  if(!gl)throw Error('The paddle pool requires WebGL 2.');
  const samplers=['tris','tree','waves','finishes'],programs=new Map();
  function variant(includePour){
    const existing=programs.get(includePour);if(existing)return existing;
    const fragment=includePour?source.replace('#version 300 es','#version 300 es\n#define POOL_POUR'):source;
    const program=gl.createProgram();
    for(const [kind,text] of [[gl.VERTEX_SHADER,quad],[gl.FRAGMENT_SHADER,fragment]]){
      const shader=gl.createShader(kind);gl.shaderSource(shader,text);gl.compileShader(shader);
      if(!gl.getShaderParameter(shader,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(shader));
      gl.attachShader(program,shader);gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
    const uniforms=Object.fromEntries(Array.from({length:gl.getProgramParameter(program,gl.ACTIVE_UNIFORMS)},(_,i)=>{
      const {name}=gl.getActiveUniform(program,i);return [name,gl.getUniformLocation(program,name)];
    }));
    gl.useProgram(program);
    samplers.forEach((name,i)=>gl.uniform1i(uniforms[name],i));
    gl.uniform2f(uniforms.tank,length,width);
    const compiled={program,uniforms};programs.set(includePour,compiled);return compiled;
  }
  const textures=samplers.map((_,i)=>{
    const texture=gl.createTexture();gl.activeTexture(gl.TEXTURE0+i);gl.bindTexture(gl.TEXTURE_2D,texture);
    gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
    return texture;
  });
  const upload=(i,data,w,h,channels=4)=>{
    gl.activeTexture(gl.TEXTURE0+i);gl.bindTexture(gl.TEXTURE_2D,textures[i]);
    gl.texImage2D(gl.TEXTURE_2D,0,channels===4?gl.RGBA32F:gl.R32F,w,h,0,channels===4?gl.RGBA:gl.RED,gl.FLOAT,data);
  };
  let palette;
  function installPalette(materials){
    if(palette===materials)return;
    const data=new Float32Array(materials.length*8);
    materials.forEach((m,i)=>{
      data.set(m.rgb,i*4);
      data.set([...(m.tile??[0,0]),m.joint??0,m.finish??0],(i+materials.length)*4);
    });
    upload(3,data,materials.length,2);palette=materials;
  }
  upload(2,new Float32Array(4),1,1);
  let waveStorage=false;
  function bank(unit,data){
    const h=Math.ceil(data.length/4096),padded=new Float32Array(4096*h);padded.set(data);upload(unit,padded,1024,h);
  }
  let patch,modes,lightKey,waveKey,pose,preparation,treeStride,treeBytes;
  const light=channel(new URL('./lighting-worker.js',import.meta.url));
  const water=channel(new URL('../../water-study/pool-echo-worker.js?release&kinematics',import.meta.url),m=>{
    modes=m;patch=createWavePatch(m,length,width);
  });
  function submit(){
    const fence=gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE,0);gl.flush();return fence;
  }
  async function complete(fence=submit()){
    try{
      let status;
      do{
        await new Promise(resolve=>setTimeout(resolve,1));
        status=gl.clientWaitSync(fence,0,0);
        if(status===gl.WAIT_FAILED||gl.isContextLost())throw Error('Pool GPU submission failed.');
      }while(status===gl.TIMEOUT_EXPIRED);
    }finally{gl.deleteSync(fence);}
  }
  const target=gl.createFramebuffer(),colorBuffer=gl.createRenderbuffer();
  let targetW=0,targetH=0,bounds,posed,previous,amplitudeBound=0;
  function canvasSize(w,h){if(canvas.width!==w)canvas.width=w;if(canvas.height!==h)canvas.height=h;}
  const ext=gl.getExtension('WEBGL_debug_renderer_info');
  const adapter=ext?gl.getParameter(ext.UNMASKED_RENDERER_WEBGL):gl.getParameter(gl.RENDERER);
  return {
    adapter,
    async project(scene,camera,size,intensity,current){
      let work={sceneCompilations:0,transferIntegrations:0,equilibriumSolves:0},compileMs=0,waterUpdates=0,waterMs=0,wavePackMs=0;
      const pourSetup=pourMode(scene.stroke)?scene.stroke:'off';
      const {program,uniforms}=variant(pourSetup!=='off');gl.useProgram(program);
      const setting=scene.setting??'pool',site=waterSettings[setting];
      const optics=[setting,scene.offset,scene.angle,pourSetup].join('/'),motion=[scene.stroke,scene.time].join('/');
      const opticsChanged=lightKey!==optics;
      if(opticsChanged){
        const data=await light.request({angle:scene.angle,offset:scene.offset,pourSetup,setting});
        installPalette(site.materials);
        const {sunlight:sunRGB,absorption:extinction,skyLow,skyHigh}=site;
        for(const [key,v] of Object.entries({sunRGB,extinction,skyLow,skyHigh}))gl.uniform3fv(uniforms[key],v);
        // Installation is atomic even when the UI interrupts the awaiting view.
        bank(0,data.triangles);if(data.tree){
          const ordered=orderedTrees(data.tree,data.roots,4096*gl.getParameter(gl.MAX_TEXTURE_SIZE));
          bank(1,ordered.bank);treeBytes=ordered.bank.byteLength;treeStride=ordered.stride;bounds=groupBounds(data.tree,data.roots);
        }
        gl.uniform1i(uniforms.treeStride,treeStride);
        gl.uniform3iv(uniforms.roots,data.roots);gl.uniform3fv(uniforms.sun,sunDirection(scene.angle,site.sunHeight));
        work=data.work;compileMs=data.ms;lightKey=optics;posed=null;
        preparation={cached:data.cached,triangles:data.triangles.length/36,treeBytes,
          geometryBytes:data.triangles.byteLength,...data.equilibrium};
      }
      current();
      if(waveKey!==motion){
        const start=performance.now();
        pose=await water.request({time:scene.time,stroke:scene.stroke});
        waterMs=performance.now()-start;

        let amplitude=0,slope=0;
        for(let i=0;i<modes.length;i++){
          const a=Math.abs(pose.position[i]);amplitude+=a;
          slope+=a*Math.hypot(modes[i][0]*Math.PI/length,modes[i][1]*Math.PI/width);
        }
        if(amplitude>0){
          patch.set(pose.position);
          const coefficients=patch.polynomials(),w=patch.nx*4,h=patch.nz;
          if(!waveStorage){upload(2,coefficients,w,h);waveStorage=true;}
          else{
            gl.activeTexture(gl.TEXTURE2);gl.bindTexture(gl.TEXTURE_2D,textures[2]);
            gl.texSubImage2D(gl.TEXTURE_2D,0,0,0,w,h,gl.RGBA,gl.FLOAT,coefficients);
          }
        }
        const poured=pose.poured,mean=(poured?.pool??0)/(length*width);
        gl.uniform1f(uniforms.meanLevel,mean);
        if(pourSetup!=='off'){
          gl.uniform4f(uniforms.jet,spout[0],spout[1],spout[2],rate);
          gl.uniform3f(uniforms.flight,poured?.tail??0,poured?.front??0,initialSpeed);
          gl.uniform4f(uniforms.tray,tray.x,tray.floor+(poured?.tray??0)/(4*tray.half**2),tray.z,poured?.tray>0?tray.half:0);
        }
        gl.uniform1f(uniforms.amplitude,amplitude*1.001);gl.uniform1f(uniforms.slopeBound,slope*1.005);
        const [dx,dy,roll]=pose.position.subarray(modes.length);
        gl.uniform4f(uniforms.blade,paddle.origin[0]+dx,paddle.origin[1]+dy,paddle.origin[2],roll);
        gl.uniform3f(uniforms.corkAt,pose.cork.x,pose.heave+mean,pose.cork.z);
        amplitudeBound=Math.fround(amplitude*1.001);
        wavePackMs=performance.now()-start-waterMs;waveKey=motion;waterUpdates++;
      }
      current();
      if(waterUpdates || !posed){
        const mean=(pose.poured?.pool??0)/(length*width);
        const [dx,dy,roll]=pose.position.subarray(modes.length);
        posed=opticalPose(bounds,sunDirection(scene.angle,site.sunHeight),[length,width],amplitudeBound,mean,
          [paddle.origin[0]+dx,paddle.origin[1]+dy,paddle.origin[2],roll],[pose.cork.x,pose.heave+mean,pose.cork.z],
          jetBounds(spout,rate,initialSpeed,pose.poured),trayBounds(tray,pose.poured?.tray));
      }
      const drawStart=performance.now(),[w,h]=size;
      const view=JSON.stringify([camera.position,camera.yaw,camera.pitch,w,h,optics,intensity]);
      const dirty=previous?.view===view && previous.motion!==motion && previous.auxiliary===Boolean(posed.jet||posed.tray)
        ?changedStrips(previous.pose,posed,camera,size):null;
      previous=null;
      const staged=h>1080;
      gl.bindFramebuffer(gl.FRAMEBUFFER,staged?target:null);
      if(staged){
        if(targetW!==w||targetH!==h){
          gl.bindRenderbuffer(gl.RENDERBUFFER,colorBuffer);gl.renderbufferStorage(gl.RENDERBUFFER,gl.RGBA8,w,h);
          gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.RENDERBUFFER,colorBuffer);
          if(gl.checkFramebufferStatus(gl.FRAMEBUFFER)!==gl.FRAMEBUFFER_COMPLETE)throw Error('Incomplete pool frame target.');
          targetW=w;targetH=h;
        }
      }else canvasSize(w,h);
      gl.viewport(0,0,w,h);
      gl.uniform3fv(uniforms.eye,camera.position);gl.uniform2f(uniforms.turn,camera.yaw,camera.pitch);
      gl.uniform2f(uniforms.size,w,h);gl.uniform1f(uniforms.intensity,intensity);
      // Bound the size of a native submission. Keep up to three such batches
      // in flight so the device can start the next while the CPU checks a fence.
      const regions=dirty??[[0,0,w,h]],pending=[];
      let projectedPixels=0,batchPixels=0;
      gl.enable(gl.SCISSOR_TEST);
      try{
        for(const [x,y,width,height] of regions){
          const stripe=staged?Math.max(1,Math.floor(350000/width)):height;
          for(let row=y;row<y+height;row+=stripe){
            const lines=Math.min(stripe,y+height-row);
            gl.scissor(x,row,width,lines);gl.drawArrays(gl.TRIANGLES,0,3);
            projectedPixels+=width*lines;batchPixels+=width*lines;
            if(staged && batchPixels>=280000){
              pending.push(submit());batchPixels=0;
              if(pending.length>=3){await complete(pending.shift());current();}
            }
          }
        }
        if(projectedPixels){
          if(batchPixels)pending.push(submit());
          while(pending.length)await complete(pending.shift());
        }
      }finally{
        gl.disable(gl.SCISSOR_TEST);
        for(const fence of pending)gl.deleteSync(fence);
      }
      if(staged && projectedPixels){
        current();canvasSize(w,h);gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER,null);
        gl.blitFramebuffer(0,0,w,h,0,0,w,h,gl.COLOR_BUFFER_BIT,gl.NEAREST);
        await complete();
      }
      if(staged)gl.bindFramebuffer(gl.FRAMEBUFFER,null);
      const error=gl.getError();if(error!==gl.NO_ERROR||gl.isContextLost())throw Error('Pool frame failed on the GPU ('+error+').');
      current();previous={view,motion,pose:posed,auxiliary:Boolean(posed.jet||posed.tray)};
      return {published:true,approximate:true,method:'coupled paddle pool',compileMs,work,preparation,
        counters:{projectedPixels,waterUpdates,waterMs,wavePackMs,projectionMs:performance.now()-drawStart,modes:modes.length,time:scene.time,stroke:scene.stroke,phase:pose.phase,
          heave:pose.heave,poured:pose.poured,cork:pose.cork,blade:Array.from(pose.position.subarray(modes.length)),waveBytes:waveStorage?patch.nx*patch.nz*64:16,
          pixelSampling:'full',size}};
    },
    close(){light.close();water.close();textures.forEach(t=>gl.deleteTexture(t));programs.forEach(p=>gl.deleteProgram(p.program));gl.deleteFramebuffer(target);gl.deleteRenderbuffer(colorBuffer);gl.getExtension('WEBGL_lose_context')?.loseContext();}
  };
}
