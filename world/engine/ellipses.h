// Directly authored planar domains. Conservative triangles carry affine coordinates.
// The shader clips to the curved boundary on each supported optical path.
static NSDictionary *appendEllipses(NSDictionary *s, NSData *__strong &v, NSData *__strong &ix,
                                   NSMutableDictionary *innerByMaterial) {
    NSArray *shapes=s[@"ellipses"];
    check([shapes isKindOfClass:NSArray.class]&&shapes.count,@"expected nonempty ellipses");
    check([s[@"materials"] isKindOfClass:NSArray.class],@"missing ellipse materials");
    NSMutableArray *materials=[s[@"materials"] mutableCopy];
    NSMutableArray *draws=[s[@"draws"] mutableCopy]?:[NSMutableArray array];
    NSMutableData *verts=v?[v mutableCopy]:[NSMutableData data];
    NSMutableData *indices=ix?[ix mutableCopy]:[NSMutableData data];
    check(verts.length%32==0&&indices.length%4==0,@"invalid mesh byte count");
    // Validate the original ranges before appending carriers. Bad mesh references
    // must never acquire new meaning because a continuous object was added.
    for(NSUInteger i=0;i<indices.length/4;i++)
        check(static_cast<const uint32_t *>(indices.bytes)[i]<verts.length/32,@"bad mesh index");
    for(NSDictionary *d in draws){
        check(size_t(integer(d[@"first"]))+integer(d[@"count"])<=indices.length/4&&
              integer(d[@"material"])<[(NSArray *)s[@"materials"] count],@"bad mesh draw");
    }
    std::map<std::pair<int,float>,int> variants;
    for(NSDictionary *shape in shapes){
        check([shape isKindOfClass:NSDictionary.class],@"expected ellipse object");
        int m=integer(shape[@"material"]),obj=integer(shape[@"object"]);
        check(m<[(NSArray *)s[@"materials"] count],@"missing ellipse material");
        float r=number(shape[@"inner"]?:@0);
        check(r>=0&&r<1&&(r==0||r*r>0),@"ellipse inner must be in [0,1) and representable when squared");
        float3 p=vec(shape[@"center"]).xyz,u=vec(shape[@"u"]).xyz,w=vec(shape[@"v"]).xyz;
        // Products of binary32 inputs are exact in binary64. A contracted
        // float cross product can invent a normal even when the axes agree.
        double3 axis=cross(simd_double(u),simd_double(w));
        check(length(axis)>0,@"degenerate ellipse axes");
        float3 n=simd_float(normalize(axis));
        auto [it,add]=variants.emplace(std::make_pair(m,r),int([materials count]));
        if(add){
            NSMutableDictionary *mat=[materials[m] mutableCopy];
            // A disabled alpha test must still run the geometric predicate.
            if(number(mat[@"cutoff"])<0)mat[@"cutoff"]=@0;
            [materials addObject:mat];
            innerByMaterial[@(it->second)]=@(r*r);
        }
        // A circumscribed outer polygon and inscribed inner polygon bound the
        // entire annulus. Affine UV and the quadratic predicate still define
        // both curved edges. Limit this optimization to thin rings.
        int sides=integer(shape[@"carrierSides"]?:@0);
        int split=integer(shape[@"interiorSides"]?:@0);
        if(split){
            check(split>=6&&split<=128,@"invalid interior polygon");
            // In a regular n-gon of circumradius a all edge points have
            // distance in [a cos(pi/n),a]. The middle band is thus contained
            // in the annulus. A cutout material cannot use opaque admission.
            double c=cos(M_PI/split),lo=r*1.00001/c,hi=.99999;
            if(lo<hi&&number(materials[m][@"cutoff"])<0){
                check(verts.length/32<=INT_MAX-4*split&&indices.length/4<=INT_MAX-18*split,@"interior overflow");
                auto vertex=[&](float x,float y){
                    float3 q=p+x*u+y*w;
                    check(std::isfinite(q.x)&&std::isfinite(q.y)&&std::isfinite(q.z),@"nonfinite carrier");
                    float a[]={q.x,q.y,q.z,n.x,n.y,n.z,(x+1)*.5f,(y+1)*.5f};
                    [verts appendBytes:a length:sizeof(a)];
                };
                auto ring=[&](double radius){
                    uint32_t first=uint32_t(verts.length/32);
                    if(!radius)vertex(0,0);
                    else for(int k=0;k<split;k++){
                        double t=2*M_PI*k/split;
                        vertex(radius*cos(t),radius*sin(t));
                    }
                    return first;
                };
                auto band=[&](uint32_t a,uint32_t b,bool fan){
                    for(int k=0;k<split;k++){
                        int j=(k+1)%split;
                        uint32_t tri[]={fan?a:a+k,b+k,b+j,a+uint32_t(k),b+j,a+uint32_t(j)};
                        [indices appendBytes:tri length:(fan?3:6)*sizeof(uint32_t)];
                    }
                };
                NSUInteger start=indices.length/4;
                auto finish=[&](int material){
                    [draws addObject:@{@"first":@(start),@"count":@(indices.length/4-start),
                                       @"material":@(material),@"object":@(obj)}];
                    start=indices.length/4;
                };
                uint32_t a=ring(lo),b=ring(hi);
                band(a,b,r==0);finish(m);
                if(r>0)band(ring(double(r)*.99999),a,false);
                band(b,ring(1.00001/c),false);finish(it->second);
                continue;
            }
        }
        if(sides){
            check(sides>=6&&sides<=128&&r>=.25f,@"invalid annulus carrier");
            check(verts.length/32<=INT_MAX-2*sides&&indices.length/4<=INT_MAX-6*sides,@"carrier overflow");
            uint32_t first=uint32_t(verts.length/32);
            [draws addObject:@{@"first":@(indices.length/4),@"count":@(6*sides),
                               @"material":@(it->second),@"object":@(obj)}];
            for(int k=0;k<sides;k++){
                double t=2*M_PI*k/sides;
                for(double radius:{double(r)*.99999,1.00001/cos(M_PI/sides)}){
                    float x=radius*cos(t),y=radius*sin(t);
                    float3 q=p+x*u+y*w;
                    check(std::isfinite(q.x)&&std::isfinite(q.y)&&std::isfinite(q.z),@"nonfinite carrier");
                    float vertex[]={q.x,q.y,q.z,n.x,n.y,n.z,(x+1)*.5f,(y+1)*.5f};
                    [verts appendBytes:vertex length:sizeof(vertex)];
                }
                uint32_t a=first+2*k,b=first+2*((k+1)%sides);
                uint32_t ids[]={a,a+1,b,b,a+1,b+1};
                [indices appendBytes:ids length:sizeof(ids)];
            }
            continue;
        }
        check(verts.length/32<=INT_MAX-4&&indices.length/4<=INT_MAX-6,@"ellipse buffer overflow");
        uint32_t j=uint32_t(verts.length/32);
        float3 corner[4];
        for(int i=0;i<4;i++){
            float x=i&1,y=i>>1;
            float3 q=corner[i]=p+(2*x-1)*u+(2*y-1)*w;
            float vertex[]={q.x,q.y,q.z,n.x,n.y,n.z,x,y};
            [verts appendBytes:vertex length:sizeof(vertex)];
        }
        check(dot(cross(corner[1]-corner[0],corner[2]-corner[0]),n)>0&&
              dot(cross(corner[2]-corner[3],corner[1]-corner[3]),n)>0,@"collapsed ellipse carrier");
        [draws addObject:@{@"first":@(indices.length/4),@"count":@6,
                           @"material":@(it->second),@"object":@(obj)}];
        uint32_t ids[]={j,j+1,j+2,j+2,j+1,j+3};
        [indices appendBytes:ids length:sizeof(ids)];
    }
    v=verts;ix=indices;
    return @{@"materials":materials,@"draws":draws,@"turns":s[@"turns"]?:@[]};
}
