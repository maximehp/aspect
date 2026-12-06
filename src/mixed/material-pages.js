import {expressionStore} from './region-geometry.js';

// Instructions use exact float32 offsets within their own page. A material
// term carries the page's origin in 256-row units. A new visible receiver
// can append a chart without moving any address used by an earlier pose.
export function materialPage(field,incoming){
  const pages=field.pages??=[{offset:0,store:field.store}],current=pages.at(-1);
  const bytes=current.store.data.byteLength;
  if(!bytes || bytes+incoming<=248*1024*1024)return current;
  const offset=Math.ceil((current.offset+bytes)/4096)*4096;
  const next={offset,store:expressionStore()};pages.push(next);return next;
}
export function materialSegments(field){
  return (field.pages??[{offset:0,store:field.store}]).map(({offset,store})=>({offset,words:store.data}));
}
