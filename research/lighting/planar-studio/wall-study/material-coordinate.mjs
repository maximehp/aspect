import {polarAt} from './conic.mjs';import {quadAt} from '../contact-charts.mjs';
// Older published fits used the affine chart box as their independent
// variable. Preserve that function on restriction. New fits use surface UV.
export function materialCoordinate(c,u,v,physical){
 if(physical&&c.polarSheet)return polarAt(c,u,v);
 if(physical&&c.uvQuad)return quadAt(c.uvQuad,u,v);
 const [a,b,d,e]=(!physical&&c.inheritedMaterialBounds)||c.bounds;
 return [(a+b+(b-a)*u)/2,(d+e+(e-d)*v)/2];
}
