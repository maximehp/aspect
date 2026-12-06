// Metres, y up. Four independent controls in [-1,1].
export function motion(turn){
  const t=2*Math.PI*turn
  return {camera:Math.sin(t),lamp:Math.sin(t+.4),coating:Math.sin(t-.6),slats:Math.sin(t*2)}
}
export function courtyard(width=320,{camera=0,lamp=0,coating=0,slats=0}={}){
  if(!Number.isInteger(width)||width<=0||width%16)throw RangeError('positive multiple of 16')
  const rectangles=[],materials={
    rose:[.77,.21,.155],return:[.57,.105,.065],ochre:[.94,.44,.075],
    sand:[.86,.55,.28],stone:[.8,.68,.49],cream:[.95,.83,.61],plum:[.18,.053,.046],
    lagoon:[.015,.42,.4],deep:[.009,.095,.15],gold:[.99,.51,.045],pool:[.27,.57,.81]
  }
  const face=(plane,at,box,mat,extra={})=>rectangles.push({plane,at,box,mat,...extra})
  const X=(x,y,Y,z,Z,m)=>face('x',x,[y,Y,z,Z],m)
  const Y=(y,x,X,z,Z,m)=>face('y',y,[x,X,z,Z],m)
  const Z=(z,x,X,y,Y,m)=>face('z',z,[x,X,y,Y],m)
  function block(a,b,c,d,e,f,m){
    for(const x of [a,b])X(x,c,d,e,f,m)
    for(const y of [c,d])Y(y,a,b,e,f,m)
    for(const z of [e,f])Z(z,a,b,c,d,m)
  }
  Y(0,-6,6,-8,8,'stone')
  X(-4.4,0,6,-4,7,'return');X(4.4,0,6,-4,7,'sand')
  // Corbelled opening with full-depth soffits.
  let l=-4.4,r=4.4
  for(const [y,h,w] of [[0,2,.93],[2,2.29,.82],[2.29,2.51,.64],[2.51,2.67,.39],[2.67,6,0]]){
    const a=2-w,b=2+w
    Z(-4,-4.4,a,y,h,'rose');Z(-4,b,4.4,y,h,'rose')
    Z(-4.82,-4.4,a,y,h,'return');Z(-4.82,b,4.4,y,h,'return')
    if(w){X(a,y,h,-4.82,-4,'return');X(b,y,h,-4.82,-4,'return')}
    if(y){Y(y,l,a,-4.82,-4,'return');Y(y,b,r,-4.82,-4,'return')}
    l=a;r=b
  }
  Z(-7,-4.4,5,0,6,'ochre')
  X(3.4,0,5,-7,-4.82,'sand')
  for(let j=0;j<3;j++){
    const z=-4.86-.39*j,h=.16*j
    Z(z,1.08,3.38,h,h+.16,'sand')
    Y(h+.16,1.08,3.38,j===2?-7:z-.39,z,'sand')
    for(const x of [1.08,3.38])X(x,h,h+.16,-7,z,'sand')
  }
  for(const z of [-3.75,-1.35,1.05])block(4.09,4.399,0,5,z,z+.34,'sand')
  for(let j=0;j<3;j++){
    const z=-.88-.45*j,h=.22*j
    Z(z,-1.93,.41,h,h+.18,'stone');Z(z,-1.93,.41,h+.18,h+.22,'cream')
    for(const x of [-1.93,.41])X(x,h,h+.22,-4,z,'stone')
    Y(h+.22,-1.93,.41,j===2?-4:z-.45,z,'stone')
  }
  Y(.032,-3.83,1.55,-.55,6,'pool')
  for(const x of [-3.92,1.55])block(x,x+.09,0,.07,-.55,6,'cream')
  block(-3.92,1.64,0,.07,-.64,-.55,'cream')
  block(-1.22,-.3,.66,.85,-2.97,-2.05,'cream')
  block(-.84,-.68,.85,1.19,-2.7,-2.32,'deep')
  // A sequence of open enamel fins around a gold diamond.
  function plate(z,angle,a,b,c,d,m){
    const u=-.76*Math.cos(angle)+1.89*Math.sin(angle),v=.76*Math.sin(angle)+1.89*Math.cos(angle)
    face('z',z,[u+a,u+b,v+c,v+d],m,{angle})
  }
  for(let i=0;i<9;i++){
    const z=-2.22-i*.073,t=Math.PI/4-i*.103,m=i%2?'deep':'lagoon',h=.62,g=.405
    plate(z,t,-h,-g,-h,h,m);plate(z,t,g,h,-h,h,m)
    plate(z,t,-g,g,-h,-g,m);plate(z,t,-g,g,g,h,m)
  }
  plate(-2.39,.785,-.16,.16,-.16,.16,'gold')
  for(let i=0;i<6;i++){
    const x=-3.67+i*.89
    face('y',4.28,[x,x+.23,-4,1.52],'plum',{move:'slide'})
  }
  const point=(center,power,move)=>({center,power,grid:1,span:0,move})
  const scene={width,height:width*9/16,verticalDegrees:44,target:[.58,.35,-2.6],
    camera:[-2.2,1.58,5.85],materials,rectangles,mirrorMaterials:['pool'],
    lamps:[point([-6,9,4],[486,331,168],'sun'),point([2,3,2],[15,23,43]),point([-2.7,2.9,.8],[6,9,15]),point([2.1,2.55,-5.39],[15,10,4]),point([1.54,.78,-3.3],[.85,.35,.16])]}
  return [scene,{camera:[-2.2+.72*camera,1.58+.06*camera,5.85-.22*camera],sun:.7*lamp,
    slide:.42*slats,materials:{rose:[.77,.21+.06*coating,.155+.055*coating]}}]
}
export function garden(width,edit={}){
  const [s,f]=courtyard(width,edit)
  s.lamps=[]
  f.camera[0]-=1.05;f.camera[1]+=.18;f.camera[2]-=.35
  for(const r of s.rectangles)if(r.move==="slide"){r.box[3]=5.6;r.box[1]+=.12}
  s.materials.pool=[.16,.39,.58]
  s.target=[.36,.29,-2.6];s.verticalDegrees=43
  // Horizontal downward rectangular emitters, invisible to camera and other rays.
  s.panels=[
    {p:[-3.6+f.sun,9,2.8],size:[1.06,.95],L:[604,392,211]},
    {p:[1,5.8,2],size:[7,6],L:[.34,.67,1.65]},
    {p:[2,3.55,-5.95],size:[1.7,1.5],L:[8,3.65,.88]}]
  return [s,f]
}
export function atrium(width,edit={},bars=0,fill=false){
  const controls=typeof edit==='number'?{...motion(edit),orb:.6*Math.sin(2*Math.PI*edit)}:edit
  const [s,f]=garden(width,controls)
  s.rectangles=s.rectangles.filter(r=>r.angle===undefined&&r.mat!=='deep')
  s.target=[.18,.22,-2.6];s.verticalDegrees=42
  s.materials.rose=[.74,.24,.18]
  f.materials.rose=[.74,.24+.06*(controls.coating||0),.18+.055*(controls.coating||0)]
  function box(x,X,y,Y,z,Z,mat){
    for(const [plane,a,b,range] of [['x',x,X,[y,Y,z,Z]],['y',y,Y,[x,X,z,Z]],['z',z,Z,[x,X,y,Y]]])
      for(const at of [a,b])s.rectangles.push({plane,at,box:range,mat})
  }
  box(-1.145,-.375,.85001,1.12,-2.895,-2.125,'deep')
  box(-1.16,-.36,1.12001,1.15,-2.91,-2.11,'lagoon')
  // The back arcade is real geometry, mostly visible only via the ball.
  for(const x of [-4,-2,0,2,4])box(x-.14,x+.14,0,4.7,6.4,6.85,'sand')
  box(-4.4,4.4,4.7,5.1,6.4,6.85,'cream')
  s.rectangles.push({plane:'z',at:7.6,box:[-4.4,4.4,0,4.8],mat:'rose'})
  // Recessed dark base and narrow pale cap along the plaster walls.
  for(const [a,b] of [[-4.4,1.07],[2.93,4.4]]){
    box(a,b,0,.115,-3.999,-3.955,'deep')
    box(a,b,.11501,.144,-3.999,-3.94,'cream')
  }
  s.ball={center:[-.76+.21*(controls.orb||0),1.92,-2.51],radius:.77,F:[.93,.57,.265]}
  // A long cool clerestory opposite the sculpture, visible in metal.
  s.panels.push({p:[1.95,3.9,.8],size:[.65,3.7],L:[2.1,3.2,5.4]})
  s.panels.push({p:[0,4.45,7.15],size:[7.9,.55],L:[3,2.3,1.4]})
  if(fill)s.panels.push({p:[-2,6,-1],size:[3,2],L:[1,2,4]})
  for(let i=0;i<bars;i++)s.rectangles.push({plane:'y',at:4.5+i*.004,box:[-4+i*.12,-3.97+i*.12,-4,2],mat:'plum',move:'slide'})
  return [s,f]
}
// Lockhouse. A tiled cooling hall opens into a dogleg amber furnace room.
// Same metres, two-sided sheets, downward panels and optics as Bronze.
export function lockhouse(width,edit={},bars=0,fill=false){
  if(!Number.isInteger(width)||width<=0||width%16||bars||fill)throw RangeError('width or Rose extras')
  const t=2*Math.PI*edit
  const controls=typeof edit==='number'?{
    camera:Math.sin(t),lamp:Math.sin(t-.45),slats:Math.sin(2*t-.55),
    orb:Math.sin(t+.1),coating:Math.sin(t-.2)
  }:edit
  for(const [k,v] of Object.entries(controls))
    if(!['camera','lamp','slats','orb','coating'].includes(k)||!Number.isFinite(v)||Math.abs(v)>1)
      throw RangeError(k)
  const {camera=0,lamp=0,slats=0,orb=0,coating=0}=controls
  const materials={
    stone:[.34,.41,.42],cream:[.81,.82,.73],ink:[.023,.045,.075],
    jade:[.045,.39,.35],amber:[.88,.36,.056],brass:[.79,.52,.16],
    chalk:[.83,.77,.62],water:[0,0,0]
  }
  const rectangles=[]
  const face=(plane,at,box,mat)=>rectangles.push({plane,at,box,mat})
  const X=(x,y,Y,z,Z,m)=>face('x',x,[y,Y,z,Z],m)
  const Y=(y,x,X,z,Z,m)=>face('y',y,[x,X,z,Z],m)
  const Z=(z,x,X,y,Y,m)=>face('z',z,[x,X,y,Y],m)
  function block(a,b,c,d,e,f,m){
    for(const x of [a,b])X(x,c,d,e,f,m)
    for(const y of [c,d])Y(y,a,b,e,f,m)
    for(const z of [e,f])Z(z,a,b,c,d,m)
  }
  // Main hall and return wing share an open throat. No coincident floor skins.
  for(const [a,b,e,f] of [[-3.6,3.6,-2,6],[-.9,5.8,-5.6,-2]]){
    Y(0,a,b,e,f,'stone');Y(3.8,a,b,e,f,'chalk')
  }
  X(-3.6,0,3.8,-2,6,'jade');X(3.6,0,3.8,-2,6,'stone')
  Z(6,-3.6,3.6,0,3.8,'jade')
  Z(-2,-3.6,-.9,0,3.8,'jade');Z(-2,2.2,5.8,0,3.8,'ink')
  Z(-2,-.9,2.2,3.08,3.8,'ink')
  X(-.9,0,3.8,-5.6,-2,'chalk');X(5.8,0,3.8,-5.6,-2,'amber')
  Z(-5.6,-.9,5.8,0,3.8,'cream')
  // A sliding door retracts against the left jamb. A second comb
  // alternately exposes bright plaster and hides it behind dark uprights.
  const edge=.18+.86*slats
  Z(-2.08,-.9,edge,0,3.09,'jade')
  Z(-2.075,edge-.055,edge,.01,3.08,'brass')
  for(let i=0;i<6;i++){
    const a=-.32+.53*i
    block(a,a+.115,.001,3.79,-3.18,-3.02,'ink')
  }
  // Stepped bleachers, a raised reflecting channel and a silver float.
  for(let i=0;i<5;i++){
    const a=-1.18-.48*i,h=.27*(i+1)
    Z(-1.94,a-.48,a,0,h,'jade');X(a,0,h,-1.94,3.4,'jade')
    Y(h,a-.48,a,-1.94,3.4,'cream')
    Z(3.4,a-.48,a,0,h,'jade')
  }
  Y(.041,-1.07,1.14,-1.96,5.9,'water')
  for(const a of [-1.13,1.14])block(a,a+.06,.001,.055,-1.96,5.9,'brass')
  block(1.33,2.57,.001,.62,-1.32,-.08,'ink')
  block(1.28,2.62,.621,.68,-1.37,-.03,'cream')
  for(let i=0;i<5;i++)block(2.88,3.59,.001,3.79,-1.72+i*1.38,-1.56+i*1.38,'jade')
  for(let i=0;i<6;i++)block(-3.59,3.59,3.48,3.62,-1.78+i*1.24,-1.68+i*1.24,'ink')
  const panels=[
    {p:[4.42+.35*lamp,3.52,-4.11],size:[1.56,2.48],L:[38,14,2.1]},
    {p:[1.25,3.61,-4.55],size:[3.25,.58],L:[12,5.1,1.1]},
    {p:[-2.72,3.39,.5],size:[.52,4.6],L:[2.6,6,9.6]},
    {p:[2.26,3.38,.43],size:[.52,2.1],L:[4.2,5.9,8.5]},
    {p:[-.1,3.4,4.7],size:[4,.42],L:[1.4,2.6,4.4]}
  ]
  const eye=[-.36+.64*camera,1.41+.17*camera,4.84-.35*camera]
  return [{width,height:width*9/16,camera:eye,target:[.08,1.43,-1.7],verticalDegrees:41,
    materials,rectangles,mirrorMaterials:['water'],lamps:[],panels,
    ball:{center:[1.95+.24*orb,1.39,-.7],radius:.69,F:[.78,.86,.92]}},
    {camera:eye,materials:{jade:[.045,.39+.09*coating,.35-.07*coating]}}]
}
