// The caller has already excluded an empty joint box interval. If the
// launch box and a remaining subtree are disjoint along any axis, also
// bound the possible source directions using separating planes.
inline uint walkBox(float3 lo,float3 hi,float3 B,float3 D,float r,float pad,uint keep){
    float3 c=.5f*(lo+hi),a=.5f*(hi-lo)+pad;
    float tol=walkTol(D,r)+2*pad;
    float3 gap=abs(c)-a-B;
    uint i=gap.x>=max(gap.y,gap.z)?0:gap.y>=gap.z?1:2;
    if(gap[i]<=pad)return keep;
    float3 X=0;X[i]=sign(c[i]);
    keep&=~walkPositive(abs(c[i])-a[i]-dot(X,D)-tol,-r*X);
    // Take the two common tangent slopes in each transverse projection.
    // Certify separation explicitly. If a segment goes from the launch
    // box through the far box it cannot end behind a separating plane.
    for(uint j=0;j<3&&keep;j++)if(j!=i){
        for(uint signId=0;signId<2;signId++){
            float3 Y=0;Y[j]=signId?-1.f:1.f;
            float rise=dot(Y,c)-a[j]-B[j]-4*pad;
            float run=rise>=0?abs(c[i])+a[i]+B[i]:gap[i];
            float3 n=run*Y-rise*X;
            float h=dot(n,c)-dot(abs(n),a)-pad*length(n);
            if(h>dot(abs(n),B))
                keep&=~walkPositive(h-dot(n,D)-tol*length(n),-r*n);
        }
    }
    return keep;
}
// Preorder skip pointers partition the unvisited geometry. Finish the
// current local tree, then the untranslated top tree. At the cap, charge
// uncertainty only to sectors touched by any of those bounds.
inline uint walkTail(device const float4 *b,uint i,uint stop,uint resume,uint end,
                     float3 x,float3 o,float3 B,float3 D,float r,float pad,uint live){
    uint uncertain=0,n=0;
    while(uncertain!=live){
        if(i==stop){if(!resume)break;i=resume;stop=end;resume=0;x=o;continue;}
        if(++n>96)return live;
        float4 low=b[2*i],high=b[2*i+1];
        uint next=as_type<uint>(low.w);
        if(next<=i||next>stop)return live;
        float3 lo=low.xyz-x,hi=high.xyz-x;
        if(domainBox(lo-B-pad,hi+B+pad,D-r-pad,D+r+pad))
            uncertain|=walkBox(lo,hi,B,D,r,pad,live&~uncertain);
        i=next;
    }
    return uncertain;
}
