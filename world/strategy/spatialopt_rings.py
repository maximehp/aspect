"""Joint solid-angle and receiver cells. Controls use the identical changed rule."""
def lower(e,M):
    k='double phi=2*M_PI*(i+.5)*.6180339887498948482;\n                [rule appendFormat:@"float3(%.10ef,%.10ef,%.10ef),\\n",(i+.5)/emitterCount,cos(phi),sin(phi)];'
    ring='''double a=floor(sqrt(i*.25)),count=4*(2*a+1),x=(4*a*a+.5*count)/N;
            double phi=2*M_PI*((i-4*a*a+.5)/count+a*.6180339887498948482);'''
    M.edit(e,'world.mm',k,'double N=emitterCount;'+ring+'\n                [rule appendFormat:@"float3(%.10ef,%.10ef,%.10ef),\\n",x,cos(phi),sin(phi)];')
    M.edit(e,'domain.h','double a=2*M_PI*(i+.5)*.6180339887498948482,r=sqrt((i+.5)/N);\n            x[i]=r*cos(a);y[i]=r*sin(a);',
           ring.replace(',x=',',mass=')+'\n            double r=sqrt(mass);x[i]=r*cos(phi);y[i]=r*sin(phi);')

def descendants(e,M):
    # Child-major order. Any one word of parent signs retires the same
    # sectors on every child page. Rotate entire rings, never sectors alone.
    for file,name in [('world.mm','x'),('domain.h','mass')]:
        M.edit(e,file,'double a=floor(sqrt(i*.25)),count=4*(2*a+1),'+name+'=(4*a*a+.5*count)/N;\n            double phi=2*M_PI*((i-4*a*a+.5)/count+a*.6180339887498948482);',
               '''double side=sqrt(N/64.),j=i%64,page=i/64,a=floor(sqrt(j*.25)),count=4*(2*a+1);
            double '''+name+'''=(4*a*a+count*(.5+floor(page/side))/side)/64;
            double phi=2*M_PI*((j-4*a*a+(.5+fmod(page,side))/side)/count+a*.6180339887498948482);''')

def parents(e,M):
    t='domain_tile.metal';d='domain.metal'
    def edit(x,y):M.edit(e,t,x,y)
    edit('4*i*i/EMITTER_COUNT,4*(i+1)*(i+1)/EMITTER_COUNT','4*i*i/64,4*(i+1)*(i+1)/64')
    marker='// Continuous sector averages'
    edit(marker,'''inline float3 spParent(uint j){
    float3 b=spRing(j);float i=floor(sqrt(j*.25f));
    float a=(j-4*i*i+.5f)*2*b.z+fract(.61803398875f*i)*2*M_PI_F;
    return float3(.5f*(b.x+b.y),cos(a),sin(a));
}
'''+marker)
    edit('float3 b=spRing(j),t=emitterRule[j];','float3 b=spRing(j),t=spParent(j);')
    edit('float3 t=emitterRule[j];','float3 t=spParent(j);')
    M.edit(e,d,'    float4 m=c.moment[offset];','    float copies=EMITTER_COUNT/64;float4 m=copies*c.moment[offset];')
    M.edit(e,d,'tensorTerm(v,c.moment[offset+1])','tensorTerm(v,copies*c.moment[offset+1])')
    M.edit(e,d,'float4 radial=c.moment[4+uint(ok)]','float4 radial=copies*c.moment[4+uint(ok)]')
    M.edit(e,d,'    for(uint k=0;k<SP_N;k++){\n        uint clear=ok?c.openIf[k]:c.clear[k],dark=c.dark[k];','''    for(uint k=0;k<SW;k++){
        uint u=k%SP_N;
        uint clear=ok?c.openIf[u]:c.clear[u],dark=c.dark[u];''')

def children(e,M):
    M.edit(e,'domain_tile.metal','''    float i=floor(sqrt(j*.25f)),m=4*(2*i+1);
    return float3(4*i*i/EMITTER_COUNT,4*(i+1)*(i+1)/EMITTER_COUNT,M_PI_F/m);''','''    float i=floor(sqrt((j%64)*.25f)),m=4*(2*i+1);
    float side=sqrt(EMITTER_COUNT/64.f),a=floor(float(j/64)/side),w=m/(64*side);
    float x=i*i/16+a*w;
    return float3(x,x+w,M_PI_F/(m*side));''')
