// Even continuation at tank walls gives the rectangular Neumann modes.
// Project the cosine coefficients into a C² cardinal cubic spline. Removing
// its fundamental sinc⁴ response leaves just the much smaller spectral aliases.
export function createWavePatch(modes, length, width, spacing = 1 / 16) {
  const nx = Math.ceil(length / spacing), nz = Math.ceil(width / spacing);
  const rows = 1 + Math.max(...modes.map(m => m[1]));
  const columns = 1 + Math.max(...modes.map(m => m[0]));
  function axis(count, degree) {
    return Array.from({length: degree}, (_, k) => {
      const w = k * Math.PI / count, correction = k ? (w / (2 * Math.sin(w / 2))) ** 4 : 1;
      return Float64Array.from({length: count + 1}, (_, j) => correction * Math.cos(w*j));
    });
  }
  const xBasis = axis(nx, columns), zBasis = axis(nz, rows);
  const strip = new Float64Array((nx + 1) * rows);
  const values = new Float32Array((nx + 1) * (nz + 1));
  function set(amplitudes) {
    strip.fill(0); values.fill(0);
    for (let i = 0; i < modes.length; i++) {
      const a = amplitudes[i];
      if (!a) continue;
      const [m,n] = modes[i], x = xBasis[m], offset = n * (nx + 1);
      for (let j = 0; j <= nx; j++) strip[offset+j] += a*x[j];
    }
    for (let n = 0; n < rows; n++) {
      const s = n*(nx+1), basis = zBasis[n];
      for (let k = 0; k <= nz; k++) {
        const offset = k*(nx+1), z = basis[k];
        for (let j = 0; j <= nx; j++) values[offset+j] += z*strip[s+j];
      }
    }
    return values;
  }
  // Change cubic basis once per physical pose. A ray then reads four vectors
  // for a cell, regardless of whether it needs height, slope or curvature.
  const xPowers=new Float32Array((nz+1)*nx*4),coefficients=new Float32Array(nx*nz*16);
  function powers(a,b,c,d,out,i,stride){
    out[i]=(a+4*b+c)/6;
    out[i+stride]=(c-a)/2;
    out[i+2*stride]=(a-2*b+c)/2;
    out[i+3*stride]=(d-a+3*(b-c))/6;
  }
  const mirror=(j,count)=>Math.min(Math.abs(j),2*count-Math.abs(j));
  function polynomials(){
    for(let z=0;z<=nz;z++)for(let x=0;x<nx;x++){
      const j=z*(nx+1);
      powers(values[j+mirror(x-1,nx)],values[j+x],values[j+x+1],values[j+mirror(x+2,nx)],
        xPowers,4*(z*nx+x),1);
    }
    for(let z=0;z<nz;z++){
      const A=mirror(z-1,nz)*nx*4,B=z*nx*4,C=(z+1)*nx*4,D=mirror(z+2,nz)*nx*4;
      for(let x=0;x<nx;x++)for(let k=0;k<4;k++){
        const j=x*4+k;
        powers(xPowers[A+j],xPowers[B+j],xPowers[C+j],xPowers[D+j],coefficients,(z*nx+x)*16+k,4);
      }
    }
    return coefficients;
  }
  return {nx,nz,values,set,polynomials};
}

// A second initial condition on the very same coupled pool equations. All
// amplitudes are metres, with no camera or display-dependent magnification.
export function crossedSurface(modes) {
  const resting = [[19,2,.006],[24,3,.004],[12,6,-.007],[5,9,.0065],[18,5,-.004],
    [8,11,.004],[25,1,-.0045],[4,3,.009],[7,4,-.005],[11,1,.007],[2,8,.0035]];
  const byMode = new Map(resting.map(([m,n,a]) => [m+','+n,a]));
  return Float64Array.from(modes, mode => byMode.get(mode.join(',')) ?? 0);
}
