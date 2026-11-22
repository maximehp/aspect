// Separation witnesses for convex objects. Any ray hitting both objects must
// cross their separating plane. Opposite orderings on two axes prove that the
// objects occupy disjoint directions. Cycles use the clipped visibility path.
import { point, dot, primitive } from './projective-geometry.js';
import {planeExtrema} from './shape-support.js';
// Store certified separating planes with the scene. Numeric proximity cannot
// order two objects. An undecided pair enters the same depth-comparison group.
export function cameraSeparators(geometry){
  const planes=new Map();
  function insert(l) {
    const k = primitive(l, l.find((x) => x) < 0n ? -1n : 1n);
    planes.set(k.join('/'), k);
  }
  for(const g of geometry){
    if(g.sheet){[g.sheet.support,...g.sheet.sides].forEach(insert);continue;}
    for(const [i,row] of g.solid.rows.entries())for(const side of [-1n,1n])
      insert([...row.slice(0,3),row[3]+side*(g.solid.core[i]+g.solid.radius)]);
  }
  const cuts=[...planes.values()].map(l=>({l,range:geometry.map(g=>{
    if(!g.sheet)return planeExtrema(g.support,l);
    const v=g.vertices.map(p=>dot(l,p)).map(x=>x<0n?-1:x>0n?1:0);
    return [Math.min(...v),Math.max(...v)];
  })}));
  return geometry.map((_, i) =>
    geometry.slice(0, i).map((_, j) =>
      cuts.flatMap(({ l, range }) => {
        const [a, b] = range[i],
          [c, d] = range[j];
        if (!a && !b && !c && !d) return [];
        if (b <= 0 && c >= 0) return [{ l, negative: i, strict: b < 0 || c > 0 }];
        if (d <= 0 && a >= 0) return [{ l, negative: j, strict: d < 0 || a > 0 }];
        return [];
      }),
    ),
  );
}
export function painter(separators, eye) {
  const e = point(eye),
    heights = new Map();
  const edges = separators.map(() => []),
    incoming = new Int32Array(edges.length);
  for (const [i, row] of separators.entries())
    for (const [j, witnesses] of row.entries()) {
      let front = null,
        disjoint = false;
      for (const { l, negative, strict } of witnesses) {
        let h = heights.get(l);
        if (h === undefined) {
          h = dot(l, e);
          heights.set(l, h);
        }
        if (!h) {
          if (strict) {
            disjoint = true;
            break;
          }
          continue;
        }
        const owner = h < 0n ? negative : negative === i ? j : i;
        if (front !== null && owner !== front) {
          disjoint = true;
          break;
        }
        front = owner;
      }
      const apart=witnesses.some(w=>w.strict);
      if(disjoint && apart)continue;
      // A touching pair can have equal depth. Its stable owner at equality
      // must agree with the proposed ordering, or depth must decide.
      if(disjoint || (!apart && front!==Math.min(i,j)))front=null;
      if (front !== j) {
        edges[j].push(i);
        incoming[i]++;
      }
      if (front !== i) {
        edges[i].push(j);
        incoming[j]++;
      }
    }
  const out = [];
  for (let i = 0; i < incoming.length; i++) if (!incoming[i]) out.push(i);
  for (let h = 0; h < out.length; h++) for (const i of edges[out[h]]) if (--incoming[i] === 0) out.push(i);
  if (out.length === edges.length) return out;
  // A cycle needs exact clipping only among its own members. The strongly
  // connected components themselves admit a far-to-near order. Keep the
  // ordinary acyclic path above allocation-light.
  const reverse = edges.map(() => []);
  for (let i = 0; i < edges.length; i++) for (const j of edges[i]) reverse[j].push(i);
  const visited = new Uint8Array(edges.length),
    next = new Int32Array(edges.length);
  const finished = [],
    stack = [];
  for (let i = 0; i < edges.length; i++) {
    if (visited[i]) continue;
    stack.push(i);
    visited[i] = 1;
    while (stack.length) {
      const v = stack[stack.length - 1];
      if (next[v] === edges[v].length) finished.push(stack.pop());
      else {
        const j = edges[v][next[v]++];
        if (!visited[j]) {
          visited[j] = 1;
          stack.push(j);
        }
      }
    }
  }
  visited.fill(0);
  const groups = [];
  while (finished.length) {
    const i = finished.pop();
    if (visited[i]) continue;
    const members = [];
    visited[i] = 1;
    stack.push(i);
    while (stack.length) {
      const v = stack.pop();
      members.push(v);
      for (const j of reverse[v])
        if (!visited[j]) {
          visited[j] = 1;
          stack.push(j);
        }
    }
    groups.push(members.length === 1 ? i : members.sort((a, b) => a - b));
  }
  return groups;
}
