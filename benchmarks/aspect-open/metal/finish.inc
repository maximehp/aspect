float hash2(int2 ij){
    uint a=uint(ij.x)*1597334677u ^ uint(ij.y)*3812015801u;
    a=(a^(a>>16))*2246822519u;
    return float(a^(a>>13))*(1.f/4294967296.f);
}
float grain(float2 p){
    int2 i=int2(floor(p));float2 a=fract(p),v=a*a*(3.f-2.f*a);
    return mix(mix(hash2(i),hash2(i+int2(1,0)),v.x),
               mix(hash2(i+int2(0,1)),hash2(i+1),v.x),v.y);
}
float3 finishRGB(float4 mat,float2 p){
    float g=grain(3*p),m=.84f+.14f*g+.08f*grain(23*p)+.06f*grain(63*p);
    if(mat.w>0){
        float v=(p.y+.117f)/.54f,u=(p.x+.23f)/1.08f+.5f*float(int(floor(v))&1);
        float2 q=float2(u,v),a=abs(q-round(q))*float2(1.08f,.54f);
        m*=(.84f+.17f*hash2(int2(floor(q)))+.08f*grain(float2(5*p.x,58*p.y+4*g)))
            *(.48f+.52f*min(1.f,min(a.x,a.y)/.012f));
    }
    return min(float3(.99f),mat.xyz*m);
}
