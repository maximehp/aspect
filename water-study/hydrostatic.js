// SI constants and the pressure flux per unit width and density, integrated
// vertically from the bed to the free surface. Its derivative is the wave speed squared.
export const gravity=9.81,density=1000;
export const pressureFlux=(h,g=gravity)=>g*h*h/2;
export const waveSpeed=(h,g=gravity)=>Math.sqrt(g*h);
