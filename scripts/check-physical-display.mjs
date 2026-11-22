import { spawn } from 'node:child_process';
import { mkdtempSync, readFileSync, existsSync, rmSync } from 'node:fs';
const dir = mkdtempSync('/tmp/aspect-physical-browser-');
const child = spawn(
  process.env.CHROME_BIN ?? '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',
  [
    '--headless=new',
    '--no-first-run',
    '--remote-debugging-port=0',
    '--user-data-dir=' + dir,
    '--window-size=1320,840',
    '--enable-webgl',
    '--use-angle=swiftshader',
    '--enable-unsafe-swiftshader',
    'about:blank',
  ],
  { stdio: 'ignore' },
);
const closed = new Promise((resolve) => child.once('exit', resolve));
const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
try {
  for (let j = 0; j < 100 && !existsSync(dir + '/DevToolsActivePort'); j++) await sleep(100);
  const port = readFileSync(dir + '/DevToolsActivePort', 'utf8').split('\n')[0];
  const tabs = await (await fetch('http://127.0.0.1:' + port + '/json/list')).json();
  const ws = new WebSocket(tabs.find((t) => t.type === 'page').webSocketDebuggerUrl),
    pending = new Map();
  let id = 0;
  const errors = [];
  await new Promise((r) => (ws.onopen = r));
  ws.onmessage = (e) => {
    const msg = JSON.parse(e.data);
    if (msg.id) {
      pending.get(msg.id)?.(msg);
      pending.delete(msg.id);
    } else if (
      msg.method === 'Runtime.exceptionThrown' ||
      (msg.method === 'Runtime.consoleAPICalled' && msg.params.type === 'error')
    )
      errors.push(
        msg.params.exceptionDetails?.exception?.description ?? msg.params.args.map((a) => a.value).join(' '),
      );
  };
  const rpc = (method, params = {}) =>
    new Promise((r) => {
      pending.set(++id, r);
      ws.send(JSON.stringify({ id, method, params }));
    });
  const js = async (expression) => {
    const r = await rpc('Runtime.evaluate', { expression, returnByValue: true, awaitPromise: true });
    if (r.result?.exceptionDetails) throw Error(r.result.exceptionDetails.exception?.description);
    return r.result?.result?.value;
  };
  await rpc('Runtime.enable');
  await rpc('Page.enable');
  await rpc('Page.addScriptToEvaluateOnNewDocument', {
    source: `window.contextRequests=0;
      const post=Worker.prototype.postMessage,workers=new Map();window.viewRequests=[];
      Worker.prototype.postMessage=function(job,...rest){
        if(job.camera && job.size){
          if(!workers.has(this)){
            workers.set(this,workers.size+1);
            this.addEventListener('message',({data})=>{window.lastFieldStatus={
              unresolvedSides:data.unresolvedSides,settledComponents:data.settledComponents};});
          }
          window.viewRequests.push({position:[...job.camera.position],size:[...job.size],worker:workers.get(this),newScene:!!job.scene});
          if(window.releaseOnMove && job.camera.position.some((x,k)=>x!==window.releaseOnMove[k])){
            window.releaseOnMove=null;
            queueMicrotask(()=>{dispatchEvent(new KeyboardEvent('keyup',{code:'KeyW'}));window.walked();});
          }
          if(window.resizeInFlight && job.size[1]===2160){
            window.resizeInFlight=false;queueMicrotask(()=>{const e=document.getElementById('resolution');e.value='90';e.dispatchEvent(new Event('input'));});
          }
        }
        return post.call(this,job,...rest);
      };
      const drawn=new WeakMap();
      const getContext=HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext=function(...args){
        window.contextRequests++;
        const ctx=getContext.apply(this,args);
        if(args[0]==='2d' && ctx)drawn.set(this,ctx);
        return ctx;
      };
      window.presentedPixels=c=>drawn.get(c).getImageData(0,0,c.width,c.height).data;`,
  });
  await rpc('Emulation.setDeviceMetricsOverride', {
    width: 1320,
    height: 840,
    deviceScaleFactor: 1,
    mobile: false,
  });
  await rpc('Page.navigate', { url: 'http://127.0.0.1:8736/' });
  async function finished() {
    for (let i = 0; i < 1000; i++) {
      await sleep(150);
      if (
        await js(
          "!!document.querySelector('#dimensions')?.textContent && document.querySelector('#room').getAttribute('aria-busy')==='false'",
        )
      )
        return;
    }
    throw Error('Timed out ' + (await js("document.querySelector('#problem')?.textContent")));
  }
  // Drive the same worker, input handlers and canvas used by the playable room.
  await finished();
  async function record(label) {
    return {
      label,
      ...(await js(`(()=>{const room=document.querySelector('#room'),c=room.querySelector('canvas');
      const contextRequests=window.contextRequests;
      const pixels=c && window.presentedPixels(c);
      let hash=2166136261,nonblack=0;
      for(let i=0;pixels && i<pixels.length;i+=4) {
        if(pixels[i]||pixels[i+1]||pixels[i+2])nonblack++;
        hash=Math.imul(hash^pixels[i],16777619);hash=Math.imul(hash^pixels[i+1],16777619);hash=Math.imul(hash^pixels[i+2],16777619);
      }
      return {size:c?[c.width,c.height]:null,published:room.dataset.published==='true',rgbHash:c?hash>>>0:null,
        request:window.viewRequests.at(-1),...window.lastFieldStatus,contextRequests,nonblack,work:JSON.parse(room.dataset.lightWork),
        ms:parseFloat(document.querySelector('#frame-time').textContent),status:document.querySelector('#field-status').textContent};
    })()`)),
    };
  }
  async function select(id, value) {
    await js(
      `(()=>{const e=document.getElementById(${JSON.stringify(id)});e.value=${JSON.stringify(value)};e.dispatchEvent(new Event('input'))})()`,
    );
    await finished();
  }
  const records = [await record('cold studio lamp')];
  // Release the actual key only after a worker job carries a moved camera.
  // A wall-clock key tap can expire before the first animation frame.
  await js(`new Promise((resolve,reject)=>{
    const timer=setTimeout(()=>reject(Error('The camera never moved')),15000);
    window.walked=()=>{clearTimeout(timer);resolve(true);};
    window.releaseOnMove=[...window.viewRequests.at(-1).position];
    document.querySelector('#room').dispatchEvent(new KeyboardEvent('keydown',{bubbles:true,code:'KeyW'}));
  })`);
  await finished();
  records.push(await record('walk with fixed studio lamp'));
  await select('resolution', '2160');
  records.push(await record('same studio lamp camera at 4K'));
  await select('resolution', '90');
  await select('lamp', '0');
  records.push(await record('source-free studio'));
  await select('resolution', '2160');
  records.push(await record('source-free studio at 4K'));
  await select('lamp', '100');
  records.push(await record('return to unresolved lamp'));
  // Exercise the identical presentation class with an exact nonzero field,
  // including a finite penumbra. A new equivalent scene must reuse its field.
  const exact = await js(`(async()=>{
    const {PhysicalRenderer}=await import('/src/room-display.js'), c=document.createElement('canvas');
    const r=new PhysicalRenderer(c), sheet=(id,y,h,color,emission)=>({id,center:[0,y,0],axisU:[h[0],0,0],axisV:[0,0,h[1]],color,emission});
    const scene={rectangles:[sheet('floor',0,[4,4],[.5,.75,.875]),sheet('emitter',2,[.5,.5],[0,0,0],[{powers:[0,0,0],rgb:[1,1,1]}]),sheet('screen',1,[.375,1],[0,0,0])],roundedBoxes:[],lightPosition:[0,3,0],lampRGB:[0,0,0]};
    const camera={position:[1.9,.8,2.5],yaw:-.4,pitch:-.55,fov:1}, output=[];
    for(const [i,size] of [[160,90],[160,90],[3840,2160],[160,90]].entries()){
      if(i===1)camera.position[0]+=.4;
      if(i===3)scene.rectangles[1].emission[0].rgb[0]=.5;
      const f=await r.render(i===2?structuredClone(scene):scene,camera,size);
      const px=r.ctx.getImageData(0,0,...size).data;
      let hash=0,nonblack=0;for(let j=0;j<px.length;j+=4){hash=Math.imul(hash,31)+px[j]|0;if(px[j])nonblack++;}
      output.push({size,position:[...camera.position],work:f.work,published:f.published,nonblack,hash,covered:f.covered});
    }
    r.dispose();return output;
  })()`);
  await select('resolution', '90');
  await select('lamp', '0');
  const beforeResize = await js('window.viewRequests.length');
  await js('window.resizeInFlight=true');
  await select('resolution', '2160');
  const queuedResize = await js('window.viewRequests.slice(' + beforeResize + ')');
  if (
    queuedResize.length !== 2 ||
    queuedResize[0].size[1] !== 2160 ||
    queuedResize[1].size[1] !== 90 ||
    queuedResize[0].worker !== queuedResize[1].worker ||
    queuedResize.some((x) => x.newScene) ||
    records[2].request.size[1] !== 2160 ||
    records[1].request.position.join() === records[0].request.position.join() ||
    records[2].request.position.join() !== records[1].request.position.join()
  )
    throw Error('Frozen view requests ' + JSON.stringify({ records, queuedResize }));
  const empty = (r) => Object.values(r.work).every((x) => x === 0);
  const powered = records[0].published;
  const studioViews = records.slice(0, 3);
  const accepted =
    powered &&
    studioViews.every(
      (r) => r.published && r.nonblack > 0 && r.size?.join('x') === r.request.size.join('x'),
    ) &&
    records[1].rgbHash !== records[0].rgbHash;
  if (
    (powered && !accepted) ||
    (!powered &&
      studioViews.some(
        (r) =>
          r.published ||
          r.size ||
          r.contextRequests ||
          !(r.unresolvedSides > 0) ||
          r.unresolvedSides !== records[0].unresolvedSides,
      )) ||
    !records[3].published ||
    !records[4].published ||
    records[5].published !== powered ||
    (!powered && records[5].size) ||
    ![records[1], records[2], records[4], exact[1], exact[2]].every(empty) ||
    exact.some((r) => !r.published || !r.nonblack) ||
    exact[1].hash === exact[0].hash ||
    exact[0].work.transferIntegrations < 1 ||
    exact[3].work.sceneCompilations !== 1 ||
    exact[2].size.join('x') !== '3840x2160' ||
    errors.length
  )
    throw Error(JSON.stringify({ records, exact, errors }));
  console.log(
    JSON.stringify(
      {
        studioAcceptance: accepted ? 'passed' : 'failed: full-power studio field unavailable',
        records,
        exactFiniteEmitter: exact,
        queuedResize,
        errors,
      },
      null,
      2,
    ),
  );
  if (!accepted) process.exitCode = 1;
} finally {
  child.kill();
  await closed;
  rmSync(dir, { recursive: true, force: true });
}
