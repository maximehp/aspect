import {terminalMediumShader} from './view-medium-spans.js';
// Every region used by this packet intersects a directed segment in one
// interval. Shortening its far endpoint changes just min(exit,end). The dust
// displacement, upstream attenuation and scattering read the same endpoints.
export function mediumIntervalLayout(shader, count) {
  if (!count || count > 16) return null;
  const start = shader.indexOf('fn occupiedLength(');
  const end = shader.indexOf('struct Segment', start);
  if (start < 0 || end < 0) return null;
  const body = shader.slice(start, end);
  const calls = [...body.matchAll(/regionSpan\((\d+),p,d,(?:sp|bounds)\.y\)/g)];
  if (!calls.length || calls.length !== body.split('regionSpan(').length - 1) return null;
  return [...new Set(calls.map((match) => Number(match[1])))];
}
export function compileIntervalIndices(layout, bank, put, data, header) {
  const bases = Array.from({ length: layout.mediumCount }, (_, i) => bank[4 * (layout.mediumBase + i)]);
  const indices = layout.spanAddresses.map((base) => bases.indexOf(base));
  // A different packet may refer to an auxiliary region outside the medium list.
  if (indices.includes(-1)) {
    data[4 * header + 3] = -1;
    return;
  }
  const first = put(0, 0, 0, 0);
  for (let i = 4; i < indices.length; i += 4) put(0, 0, 0, 0);
  indices.forEach((index, i) => {
    data[4 * first + i] = index;
  });
  data[4 * header + 3] = first;
}
export function sharedMediumIntervals(source, layout, header) {
  const start = source.indexOf('fn occupiedLength('),
    end = source.indexOf('struct Segment', start);
  const main = 'let sp=spanZone(base,p,d,end,select(-1,code,known>=0));';
  const upstream = 'let before=regionSpan(b,p,d,sp.x);';
  const begin = 'for(var j=max(0,known);j<last;j++){';
  if (start < 0 || end < 0 || ![main, upstream, begin].every((v) => source.includes(v))) return source;
  let helpers = source
    .slice(start, end)
    .replace(/regionSpan\((\d+),p,d,((?:sp|bounds)\.y)\)/g, (_, addr, far) => {
      const i = layout.spanAddresses.indexOf(Number(addr));
      if (i < 0) throw Error('Unknown displaced medium');
      return 'displacedSpan(' + i + ',' + addr + ',p,d,' + far + ')';
    });
  helpers += `
    var<private> mediumIntervals:array<vec2f,${layout.mediumCount}>;
    fn boundedMediumInterval(i:i32,end:f32)->vec2f{
      let span=mediumIntervals[i];return vec2f(span.x,min(end,span.y));
    }
    fn displacedSpan(i:i32,base:i32,p:vec3f,d:vec3f,end:f32)->vec2f{
      let table=i32(zones[${header}].w);
      if(table<0){return regionSpan(base,p,d,end);}
      return boundedMediumInterval(i32(zones[table+i/4][i%4]),end);
    }
    `;
  const result=(source.slice(0, start) + helpers + source.slice(end))
    .replace('if(node>=0 && all(abs(d)', 'if(!sources && node>=0 && all(abs(d)')
    .replace(
      begin,
      `if(known<0){
      for(var i=0;i<${layout.mediumCount};i++){mediumIntervals[i]=regionSpan(i32(bank[${layout.mediumBase}+i].x),p,d,end);}
    }` + begin,
    )
    .replace(
      main,
      `var sp:vec2f;
      if(known<0){sp=mediumIntervals[j];}else{sp=spanZone(base,p,d,end,code);}`,
    )
    .replace(upstream, 'let before=boundedMediumInterval(l,sp.x);');
  return terminalMediumShader(result,layout);
}
