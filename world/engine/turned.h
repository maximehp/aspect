// Optional independent ray leaves. Hardware primitive j indexes exactly
// band j, including a separate disk when the compiler closes a dome.
// Keep a single carrier for raster, avoiding extra overdraw and thin proxies.
static std::vector<float> turnBounds(const float4 *data){
    float3 p=data[0].xyz,u=data[1].xyz,v=data[2].xyz,n=cross(u,v);
    float3 radial=sqrt(u*u+v*v);
    std::vector<float> boxes;
    boxes.reserve(6*unsigned(data[0].w));
    for(unsigned j=0;j<unsigned(data[0].w);++j){
        auto b=data[3+j];
        float h=b.x,k=b.z,r=max(b.y,b.w);
        if(b.y<0){
            r=-b.y;
            h=b.x-(b.w>0?0:b.z);
            k=b.x+b.z;
        }
        float3 extent=r*radial;
        extent+=float3{}+2e-6f*(1+length(p)+fabs(h)+fabs(k)+r);
        float3 lo=p+min(h*n,k*n)-extent,hi=p+max(h*n,k*n)+extent;
        boxes.insert(boxes.end(),{lo.x,lo.y,lo.z,hi.x,hi.y,hi.z});
    }
    return boxes;
}

// The payload follows ordinary vertices in their immutable, already bound buffer.
// Each exposed band carries its oriented (height, radius) endpoint pair.
static NSDictionary *appendTurns(NSDictionary *s,NSData *__strong &v,NSData *__strong &ix,
                                  std::vector<float4>& payload,std::map<int,int>& offsets){
    NSMutableData *vs=v?[v mutableCopy]:[NSMutableData data];
    NSMutableData *is=ix?[ix mutableCopy]:[NSMutableData data];
    NSMutableArray *draws=[s[@"draws"] mutableCopy]?:[NSMutableArray array];
    check(vs.length%32==0&&is.length%4==0,@"bad radial packet");
    for(unsigned i=0;i<is.length/4;++i)
        check(static_cast<const uint32_t*>(is.bytes)[i]<vs.length/32,@"bad original index");
    for(NSDictionary *d in draws)
        check(size_t(integer(d[@"first"]))+integer(d[@"count"])<=is.length/4,@"bad original range");
    for(NSDictionary *t in s[@"turns"]){
        float3 p=vec(t[@"center"]).xyz,u=vec(t[@"u"]).xyz,w=vec(t[@"v"]).xyz,n=cross(u,w);
        check(fabs(length(u)-1)<1e-6&&fabs(length(w)-1)<1e-6&&fabs(dot(u,w))<1e-6,@"expected orthonormal radial frame");
        NSArray *bands=t[@"bands"],*spheres=t[@"spheroids"];
        check((bands.count||spheres.count)&&bands.count+2*spheres.count<65536,@"invalid radial boundary size");
        size_t base=payload.size();
        check(base+3+bands.count+2*spheres.count<16777214,@"radial payload too large");
        offsets[int(draws.count)]=int(base);
        payload.resize(base+3);
        float lo=INFINITY,hi=-INFINITY,r=0;
        for(NSArray *pair in bands){
            float4 b=vec(pair,4);
            check(b.y>=0&&b.w>=0&&max(b.y,b.w)>0&&(b.x!=b.z||b.y!=b.w),@"bad radial band");
            lo=min(lo,min(b.x,b.z));hi=max(hi,max(b.x,b.z));r=max(r,max(b.y,b.w));
            payload.push_back(b);
        }
        // Negative radius marks an ellipsoid, clipped at the equator for
        // a dome. The optional equatorial disk is another exact interval.
        for(NSArray *spec in spheres){
            float4 e=vec(spec,4); // centre height, equatorial radius, polar radius, upper half
            check(e.y>0&&e.z>0&&(e.w==0||e.w==1),@"bad spheroid");
            payload.push_back(float4{e.x,-e.y,e.z,e.w});
            if(e.w)payload.push_back(float4{e.x,0,e.x,e.y});
            lo=min(lo,e.x-(e.w?0.f:e.z));hi=max(hi,e.x+e.z);r=max(r,e.y);
        }
        float uvRadius=t[@"uvRadius"]?number(t[@"uvRadius"]):r;
        check(uvRadius>=r,@"invalid radial UV extent");
        payload[base]=float4{p.x,p.y,p.z,float(payload.size()-base-3)};
        payload[base+1]=float4{u.x,u.y,u.z,.5f/uvRadius};
        payload[base+2]=v4(w);
        float3 e=r*sqrt(u*u+w*w);
        // Pad for roundoff. Never substitute the padded box for the surface.
        e+=float3{}+2e-6f*(1+length(p)+fabs(lo)+fabs(hi)+r);
        float3 a=p+min(lo*n,hi*n)-e,b=p+max(lo*n,hi*n)+e;
        check(vs.length/32+8<=INT_MAX&&is.length/4+36<=INT_MAX,@"radial carrier capacity");
        uint32_t first=uint32_t(vs.length/32);
        for(unsigned i=0;i<8;i++){
            float vertex[]={i&1?b.x:a.x,i&2?b.y:a.y,i&4?b.z:a.z,0,0,1,0,0};
            [vs appendBytes:vertex length:sizeof(vertex)];
        }
        [draws addObject:@{@"first":@(is.length/4),@"count":@36,@"object":t[@"object"],@"material":t[@"material"]}];
        uint32_t ids[]={0,2,3,0,3,1,4,5,7,4,7,6,0,1,5,0,5,4,2,6,7,2,7,3,0,4,6,0,6,2,1,3,7,1,7,5};
        for(auto &i:ids)i+=first;
        [is appendBytes:ids length:sizeof(ids)];
    }
    v=vs;ix=is;
    return @{@"materials":s[@"materials"],@"draws":draws};
}
