// Original procedural environments. The first looks across a terraced amphitheatre.
// The second looks down a tall archive through hanging screens and shelf banks.
export const gallery=tall=>(width,{lamp=0,slats=0,orb=0,coating=0})=>{
  const materials={stone:[.44,.48,.53],cream:[.84,.79,.63],ink:[.036,.046,.09],
    enamel:tall?[.49,.09+.065*coating,.21]:[.064,.39+.11*coating,.32],
    copper:[.69,.27,.075],water:[0,0,0]}
  const rectangles=[]
  const face=(plane,at,box,mat)=>rectangles.push({plane,at,box,mat})
  function solid(a,b,c,d,e,f,m){
    for(const h of [a,b])face('x',h,[c,d,e,f],m)
    for(const h of [c,d])face('y',h,[a,b,e,f],m)
    for(const h of [e,f])face('z',h,[a,b,c,d],m)
  }
  const H=tall?7:5
  face('y',0,[-5,5,-8,7],'stone')
  face('z',-8,[-5,5,0,H],'enamel')
  face('z',7,[-5,5,0,H],'cream')
  for(const x of [-5,5])face('x',x,[0,H,-8,7],'stone')
  const light=(x,y,z,w,h,...L)=>({p:[x,y,z],size:[w,h],L})
  const panels=[light(-1+lamp,H+1,1,1.4,.85,79,53,32),
    light(2,H-.2,-3,2,3,2,5,10),light(0,H-.5,5,5,1,4,3,2),
    light(-3,H-.7,-6,1,2,8,3,2),light(3,H-.5,1,.5,4,2,6,5)]
  if(!tall){
    face('y',.018,[-2.5,2.5,-.7,3],'water')
    for(let j=0;j<6;j++){
      const z=-3.3-.75*j,h=.32*(j+1)
      for(const side of [-1,1]){
        const x=side*2.4
        solid(x-1.95,x+1.95,.002,h,z,z+.7,'cream')
        solid(x-1.95,x+1.95,h+.001,h+.049,z+.51,z+.698,'copper')
        solid(x-.14,x+.14,h+.002,h+.43,z+.08,z+.36,"enamel")
      }
    }
    for(let j=0;j<10;j++){
      const x=-3.6+j*.8+.32*slats
      face('y',4.3,[x,x+.27,-6,3],'ink')
    }
    for(let j=0;j<7;j++){
      const x=-3.9+j*1.3+.45*slats
      face('z',-2.38,[x,x+.38,.15,3.71],'enamel')
    }
    solid(-.6,.6,.001,.85,-2.1,-.91,'ink')
  }else{
    face('y',.022,[-.68,.68,-7,4],'water')
    for(const side of [-1,1])for(let j=0;j<5;j++){
      const z=2-j*2.1,x=side*(3+.23*(j%2))
      solid(x-.79,x+.79,.01,6.2,z,z+.16,'enamel')
      for(let k=0;k<5;k++){
        const y=.48+k*1.17
        solid(x-.74,x+.74,y,y+.08,z+.17,z+1.8,k%2?'cream':'copper')
        face('z',z+.24,[x-.67,x+.51,y+.081,y+.7],k%2?'ink':'enamel')
      }
      panels.push(light(x,6.5,z+.7,1.3,.56,4,3+2*j,6))
    }
    for(let j=0;j<12;j++){
      const x=(j%2?1:-1)*(.53+.17*(j%3)+(j===6?1:0))+.38*slats*(j%2?1:-1)
      face('z',3-.81*j,[x,x+.21,1.21+.13*(j%4),6.4],j%3?'enamel':'cream')
    }
  }
  return [{width,height:width*9/16,camera:tall?[.11,2.08,5.8]:[1.32,2.12,5.6],
    target:tall?[0,2.42,-3]:[0,1.26,-2],verticalDegrees:tall?54:44,
    ball:{center:tall?[.24*orb,2.26,-1.9]:[.24*orb,1.56,-1.5],radius:tall?.5:.71,F:[.8,.71,.56]},
    materials,rectangles,mirrorMaterials:['water'],panels,lamps:[]},{}]
}
