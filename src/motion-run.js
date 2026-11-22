import { PhysicalRenderer } from './room-display.js';
import { motionPose } from './motion-benchmark.js';
const elem = (id) => document.getElementById(id);
const nextFrame = () => new Promise((r) => requestAnimationFrame(r));
elem('run').onclick = async () => {
  const controls = ['run', 'window', 'extra-bodies', 'resolution'].map(elem);
  for (const control of controls) control.disabled = true;
  const count = Number(elem('extra-bodies').value),
    study = Number(elem('window').value);
  const height = Number(elem('resolution').value),
    size = [Math.round((height * 16) / 9), height];
  const renderer = new PhysicalRenderer(elem('room')),
    times = [],
    deadline = 1000 / 60;
  elem('results').replaceChildren();
  function report(name, value) {
    const group = document.createElement('div'),
      dt = document.createElement('dt'),
      dd = document.createElement('dd');
    dt.textContent = name;
    dd.textContent = value;
    group.append(dt, dd);
    elem('results').append(group);
  }
  async function tick(id) {
    const { scene, camera } = motionPose(id / 60, count, study);
    const f=await renderer.render(scene,camera,size);
    if(!f.published)throw Error(f.reason);
    return f;
  }
  try {
    elem('progress').textContent = 'Preparing first pose…';
    await nextFrame();
    const cold = performance.now();
    await tick(0);
    report('First pose', Math.round(performance.now() - cold) + ' ms');
    const start = performance.now();
    let compile = 0,
      light = 0,
      exact = 0,
      covered = 0;
    for (let i = 1; i <= 120; i++) {
      const t = performance.now(),
        f = await tick(i);
      times.push(performance.now() - t);
      compile += f.compileMs;
      light += f.outputMs;
      exact += f.settled;
      covered += f.covered;
      elem('progress').textContent = i + ' / 120 moving poses';
    }
    report('Completed frames per second', (120000 / (performance.now() - start)).toFixed(3));
    times.sort((a, b) => a - b);
    report('Median pose', Math.round((times[59] + times[60]) / 2) + ' ms');
    report('95th percentile pose', Math.round(times[113]) + ' ms');
    report('Mean field compilation', Math.round(compile / 120) + ' ms');
    report('Mean raster output', Math.round(light / 120) + ' ms');
    report('Settled positions', exact + ' / ' + covered);
    report('Frames within 1 ms', times.filter((t) => t <= 1).length + ' / 120');
    const clock = performance.now();
    let previous = 0,
      shown = 0;
    while (previous < 120) {
      await nextFrame();
      const due = Math.min(120, Math.floor((performance.now() - clock) / deadline));
      if (due <= previous) continue;
      await tick(due);
      previous = due;
      shown++;
    }
    report('Real-time poses shown', shown + ' / 120');
    elem('progress').textContent = 'Replay complete';
  } catch (error) {
    elem('progress').textContent = error.message;
  } finally {
    renderer.dispose();
    for (const control of controls) control.disabled = false;
  }
};
