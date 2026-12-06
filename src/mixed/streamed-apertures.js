// Retain the order of every clip, edge, and sum. Copy just the initialized
// vertices and mutate each caller-owned polygon instead of returning arrays.
export function referencePolygons(source) {
  if (!source.includes('var masks:array<Poly,3>') || source.includes('fn copyPoly(')) return source;
  const capacity = source.match(/struct Poly \{p:array<vec2f,(\d+)>/)[1];
  let code = source.replace(
    'fn cut(poly:',
    `fn copyPoly(out:ptr<function,Poly>,src:ptr<function,Poly>){
    (*out).n=(*src).n;for(var i=0;i<(*src).n;i++){(*out).p[i]=(*src).p[i];}
  }
  fn cut(poly:`,
  );
  function edit(start, end, map) {
    const a = code.indexOf(start),
      b = code.indexOf(end, a + start.length);
    if (a < 0 || b < 0) throw Error('Missing polygon routine: ' + start);
    code = code.slice(0, a) + map(code.slice(a, b)) + code.slice(b);
  }
  edit('fn cut(', '\nstruct Light', (s) =>
    s
      .replace('var out:Poly;', `var out:array<vec2f,${capacity}>;var count=0;`)
      .replaceAll('out.p[out.n]', 'out[count]')
      .replaceAll('out.n++', 'count++')
      .replace('*poly=out;', '(*poly).n=count;for(var i=0;i<count;i++){(*poly).p[i]=out[i];}'),
  );
  function inplace(s) {
    return s
      .replace('base:Poly)->Poly', 'poly:ptr<function,Poly>)')
      .replace('var poly=base;', '')
      .replaceAll('poly.n', '(*poly).n')
      .replaceAll('cut(&poly', 'cut(poly')
      .replaceAll('return poly;', 'return;');
  }
  if (code.includes('fn filletMask(')) edit('fn filletMask(', 'fn filletClass(', inplace);
  edit('fn foot(', 'struct Kernel', (s) =>
    inplace(s).replace(
      'return filletMask(l,p,s,mirror,fold,side,base);',
      'filletMask(l,p,s,mirror,fold,side,poly);return;',
    ),
  );
  edit('fn intersection(', 'fn covered(', (s) =>
    s
      .replace(
        'subject:Poly,clip:ptr<function,Poly>)->Poly',
        'out:ptr<function,Poly>,clip:ptr<function,Poly>)',
      )
      .replace('var out=subject;', '')
      .replaceAll('out.n', '(*out).n')
      .replaceAll('cut(&out', 'cut(out')
      .replace('return out;', ''),
  );
  edit('fn aperture(', 'fn knots(', (s) =>
    s
      .replaceAll('base=foot(', 'foot(')
      .replaceAll('0.,base);', '0.,&base);')
      .replace('var mask=foot(', 'var mask:Poly;copyPoly(&mask,&base);foot(')
      .replace('mirror>=0),side,base);', 'mirror>=0),side,&mask);')
      .replace('masks[total]=mask;', 'copyPoly(&masks[total],&mask);')
      .replace(
        'var both=intersection(masks[j],&masks[i]);',
        'var both:Poly;copyPoly(&both,&masks[j]);intersection(&both,&masks[i]);',
      )
      .replace(
        'var triple=intersection(both,&masks[0]);sum-=area(l,p,k,&triple);',
        'intersection(&both,&masks[0]);sum-=area(l,p,k,&both);',
      )
      .replace('var piece=base;', 'var piece:Poly;copyPoly(&piece,&base);')
      .replace('piece=intersection(piece,&mask);', 'intersection(&piece,&mask);')
      .replace(
        'poly=foot(l,p,blocker.x,mirror,blocker.y,side,base);',
        'copyPoly(&poly,&base);foot(l,p,blocker.x,mirror,blocker.y,side,&poly);',
      )
      .replace(
        'var other=foot(l,p,blocker.x,mirror,blocker.y,side,base);',
        'var other:Poly;copyPoly(&other,&base);foot(l,p,blocker.x,mirror,blocker.y,side,&other);',
      ),
  );
  if (code.includes('=foot(') || code.includes('=intersection(') || code.includes('return filletMask('))
    throw Error('Unknown caller of polygon code');
  return code;
}

export function coveredEdges(code) {
  // A single [0,1] interval hides the complete edge. Subsequent intervals
  // cannot change its contribution or the accumulation of other edges.
  return code
    .replace('var ivs:array<vec2f,', 'var hidden=false;var ivs:array<vec2f,')
    .replace(
      'if(iv.y<=iv.x){continue;}',
      'if(iv.y<=iv.x){continue;}if(iv.x==0 && iv.y==1){hidden=true;break;}',
    )
    .replace('var start=0.;for(var i=0;i<nv;i++)', 'if(hidden){continue;}var start=0.;for(var i=0;i<nv;i++)')
    .replaceAll(
      '}else if(right<0){hi=min(hi,left/(left-right));}',
      '}else if(right<0){hi=min(hi,left/(left-right));}if(lo>=hi){return vec2f(1,0);}',
    )
    .replaceAll(/\(([ije])\+1\)%(\(\*\w+\)\.n|poly\.n|mask\.n|range\.y|nv)/g, 'select($1+1,0,$1+1==$2)');
}

export function planarFootprints(code) {
  const marker = 'var verts:array<vec3f,26>;var nv=4;';
  if (!code.includes(marker)) throw Error('No general footprint');
  return code.replace(
    marker,
    `if(fold==0 && s.center.w==0){
        let h=dot(n,c-p);if(abs(h)<2e-7){(*poly).n=0;return;}
        let depth=line(l,n*sign(h),c);
        if(depth.z+abs(depth.x)+abs(depth.y)<2e-7){(*poly).n=0;return;}
        cut(poly,depth);
        for(var j=0;j<4&&(*poly).n>=3;j++){
          let axis=cross(s.vertices[j].xyz-p,s.vertices[(j+1)%4].xyz-p)*sign(h);
          cut(poly,line(l,axis,p));
        }
        return;
      }` + marker,
  );
}

// Older immutable packets can carry different polygon routines. Specialize
// only the streamed projection layout that supplies these construction steps.
export function streamedApertureShader(source) {
  if (!source.includes('var masks:array<Poly,3>') || !source.includes('fn cameraSamples(')) return source;
  if (
    !source.includes('var verts:array<vec3f,26>;var nv=4;') ||
    !source.includes('var ivs:array<vec2f,') ||
    !source.includes('fn packedCover(')
  )
    return source;
  try {
    const converted = referencePolygons(source);
    return converted === source ? source : planarFootprints(coveredEdges(converted));
  } catch {
    // A packet with another implementation retains its own aperture program.
    return source;
  }
}
