import { createBodyFlowMap } from '../src/fluid/body-flow-map.js';
import { specimen } from './flow-specimen.js';

const modes = 8, step = 0.18, releaseDuration = 0.35;
const model = createBodyFlowMap({ ...specimen, modes, panelSize: 0.02 });
const drives = { mixed: [0.4, 0.13, 0.19], horizontal: [0.4, 0, 0], vertical: [0, 0.4, 0], quiet: [0, 0, 0] };
const traces = [], readers = [];
function inBody(x, y) {
  let inside = false;
  specimen.polygon.forEach(([a, b], i, points) => {
    const [c, d] = points[(i + 1) % points.length];
    if ((b > y) !== (d > y) && x < a + (c - a) * (y - b) / (d - b)) inside = !inside;
  });
  return inside;
}
// Visualize material labels along lines. These queries never enter the transition.
for (let j = 0; j < 14; j++) {
  const y = -0.12 - 0.20 * j;
  let start = true;
  for (let i = 0; i <= 80; i++) {
    const x = 0.015 + (specimen.width - 0.03) * i / 80;
    if (inBody(x, y)) { start = true; continue; }
    traces.push([x, y, start]);
    readers.push(model.probe(x, y));
    start = false;
  }
}

let previousStroke, previousHold, segments;
function prepare(stroke, hold) {
  segments = [];
  let state = model.initial();
  function add(duration, acceleration, phase) {
    const end = model.advance(state, duration, acceleration).state;
    segments.push({ state, end: end.time, acceleration, phase });
    state = end;
  }
  for (const sign of [1, -1, -1, 1]) add(step, drives[stroke].map(v => sign*v), 'Driving');
  add(hold, [0, 0, 0], 'Held at rest');
  add(releaseDuration, null, 'Released');
  previousStroke = stroke; previousHold = hold;
}

self.onmessage = ({ data: { time, stroke, hold, id } }) => {
  if (stroke !== previousStroke || hold !== previousHold) prepare(stroke, hold);
  const part = segments.find(segment => time < segment.end - 1e-10) ?? segments.at(-1);
  const duration = Math.max(0, Math.min(part.end, time) - part.state.time);
  const { state, impulse } = model.advance(part.state, duration, part.acceleration);
  const offsets = new Float64Array(2 * readers.length);
  readers.forEach((probe, i) => {
    const [x, y] = probe.materialAt(state);
    offsets[2 * i] = x - traces[i][0];
    offsets[2 * i + 1] = y - traces[i][1];
  });
  const phase = time === 0 ? 'Ready' : stroke === 'quiet' && part.phase === 'Driving' ? 'Undisturbed' : part.phase;
  self.postMessage({ id, time, phase, position: state.position, offsets, energy: model.energy(state).fluid,
    impulse: part.acceleration === null ? impulse[0] : 0 }, [offsets.buffer]);
};
self.postMessage({ traces });
