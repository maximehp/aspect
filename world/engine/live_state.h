// Included in Engine. No host-engine types cross this interface.
    id<MTLRenderPipelineState> skyPipeline;
    void prepareLive(){
        auto d=[MTLRenderPipelineDescriptor new];
        d.vertexFunction=[lib newFunctionWithName:@"skyVertex"];
        d.fragmentFunction=[lib newFunctionWithName:@"skyPixel"];
        d.depthAttachmentPixelFormat=depth;d.colorAttachments[0].pixelFormat=albedo;
        NSError *err=nil;skyPipeline=[dev newRenderPipelineStateWithDescriptor:d error:&err];
        check(skyPipeline!=nil,err.description);
    }
    void updateLive(NSDictionary *f){
        a.eye=vec(f[@"eye"]);a.forward=vec(f[@"forward"]);a.right=vec(f[@"right"]);a.up=vec(f[@"up"]);
        float3 R=normalize(a.right.xyz),U=normalize(a.up.xyz),F=a.forward.xyz;
        check(length(a.right.xyz)>0&&length(a.up.xyz)>0&&fabs(length(F)-1)<.001&&
              fabs(dot(R,U))+fabs(dot(F,U))+fabs(dot(R,F))<.001,@"invalid camera");
        a.projection={number(f[@"near"]?:@.02),number(f[@"far"]?:@10000),float([f[@"ortho"] boolValue]),float([f[@"output"] isEqual:@"linear"])};
        check(a.projection.x>0&&a.projection.y>a.projection.x,@"invalid camera depth interval");
        bounce=liveHard||!f[@"enhanced"]||[f[@"enhanced"] boolValue];
        a.fog=a.fogOptions=a.tone=a.grade=float4{};
        if(NSDictionary *fog=f[@"fog"]){
            a.fog=vec(fog[@"color"]);a.fog.w=number(fog[@"density"]);
            a.fogOptions={number(fog[@"height"]?:@0),number(fog[@"height_density"]?:@0),number(fog[@"sky_affect"]?:@1),0};
        }
        if(NSDictionary *t=f[@"tonemap"]){
            a.tone={number(t[@"mode"]?:@0),number(t[@"exposure"]?:@1),number(t[@"white"]?:@1),1};
            a.grade={number(t[@"brightness"]?:@1),number(t[@"contrast"]?:@1),number(t[@"saturation"]?:@1),0};
        }
        a.ambient=vec(f[@"ambient"]);a.tint=f[@"tint"]?vec(f[@"tint"]):float4{1,1,1,0};
        a.tint.w=bounce;a.features=features;
        a.background=f[@"background"]?vec(f[@"background"]):a.ambient;
        NSDictionary *sky=f[@"sky"];a.sky={};
        if(sky&&![sky isEqual:NSNull.null]){
            a.zenith=vec(sky[@"zenith"]);a.horizon=vec(sky[@"horizon"]);
            a.groundHorizon=vec(sky[@"ground_horizon"]);a.nadir=vec(sky[@"nadir"]);
            a.sky={1,number(sky[@"curve"]?:@.15),number(sky[@"ground_curve"]?:@.02),0};
        }
        NSArray *lights=f[@"lights"];
        check([lights isKindOfClass:NSArray.class]&&lights.count<=MAX_LIGHTS,@"expected 0–32 lights");
        // Keep the diffuse transfer dispatch nonempty for sky-only frames.
        a.lightCount=std::max(1,int(lights.count));
        if(!lights.count){a.light[0]={};a.power[0]={};a.lampOptions[0]={};a.cone[0]={};}
        for(unsigned i=0;i<lights.count;i++){
            NSDictionary *l=lights[i];
            check(!l[@"radius"]||number(l[@"radius"])==0,@"finite light radius currently requires flat packet hard rays");
            if(l[@"direction"]){
                float3 w=vec(l[@"direction"]).xyz;check(length(w)>0,@"empty light direction");
                a.light[i]=v4(normalize(w));a.light[i].w=1;
            }else a.light[i]=vec(l[@"position"]);
            a.power[i]=vec(l[@"power"]);
            check(simd_reduce_min(a.power[i].xyz)>=0,@"negative lamp power");
            a.lampOptions[i]={float(liveHard||!l[@"shadows"]||[l[@"shadows"] boolValue]),number(l[@"range"]?:@0),number(l[@"decay"]?:@2),0};
            a.cone[i]={};
            if(l[@"spot"]){
                auto w=vec(l[@"spot"]).xyz;check(length(w)>0&&!a.light[i].w,@"invalid cone");
                float angle=number(l[@"angle"]);
                check(angle>0&&angle<=180,@"invalid half-angle");
                a.cone[i]=v4(normalize(w));a.cone[i].w=cosf(angle*float(M_PI/180));
                a.lampOptions[i].w=1.f/std::max(.0001f,number(l[@"attenuation"]?:@1));
            }
        }
        NSArray *over=f[@"material_overrides"],*poses=f[@"transforms"];
        check([poses isKindOfClass:NSArray.class]&&over.count<=materials.size(),@"invalid transform or material arrays");
        for(unsigned i=0;i<materials.size();i++){
            Draw &d=materials[i].d;d=authored[i];
            if(i>=over.count||over[i]==NSNull.null)continue;
            NSDictionary *m=over[i];
            if(m[@"base"])d.base=vec(m[@"base"],4);
            if(m[@"emissive"])d.emission.xyz=vec(m[@"emissive"]).xyz;
            if(m[@"metallic"])d.mrc.x=number(m[@"metallic"]);
            if(m[@"roughness"])d.mrc.y=number(m[@"roughness"]);
        }
        float3 lo=INFINITY+float3{},hi=-INFINITY+float3{};
        order.clear();std::vector<unsigned> glass;
        NSArray *skin=f[@"skin"];
        for(auto &[object,palette]:palettes)palette.changed=false;
        std::map<int,bool> updated;
        for(unsigned i=0;i<batches.size();i++){
            auto &b=batches[i];check(size_t(b.obj)<poses.count,@"missing placement");
            NSArray *rows=poses[b.obj];b.d=materials[b.mat].d;
            b.d.placement=matrix_identity_float4x4;b.d.normals=matrix_identity_float3x3;
            b.active=![rows isEqual:NSNull.null];
            b.refit=false;
            if(!b.active)continue;
            if(b.skinned){
                check([skin isKindOfClass:NSArray.class]&&size_t(b.obj)<skin.count,@"missing skin palette");
                auto &p=palettes[b.obj];
                if(!updated[b.obj]){p.update(dev,skin[b.obj]);updated[b.obj]=true;}
                auto &s=skins.at(i);auto box=s.update(p);
                b.localLo={box.lo[0],box.lo[1],box.lo[2]};
                b.localHi={box.hi[0],box.hi[1],box.hi[2]};b.refit=s.dirty;
            }
            check(rows.count==3,@"expected three affine rows");
            auto &m=b.d.placement;
            m=transpose(float4x4{vec(rows[0],4),vec(rows[1],4),vec(rows[2],4),float4{0,0,0,1}});
            float3x3 A={m.columns[0].xyz,m.columns[1].xyz,m.columns[2].xyz};
            check(isfinite(determinant(A))&&determinant(A)!=0,@"singular live placement");
            b.d.normals=transpose(inverse(A));
            float3 C=(m*v4((b.localLo+b.localHi)*.5f)).xyz+m.columns[3].xyz,H=(b.localHi-b.localLo)*.5f;
            float3 E=abs(A.columns[0])*H.x+abs(A.columns[1])*H.y+abs(A.columns[2])*H.z;
            b.lo=C-E;b.hi=C+E;
            lo=min(lo,b.lo);hi=max(hi,b.hi);
            (b.blend?glass:order).push_back(i);
        }
        std::stable_sort(glass.begin(),glass.end(),[&](unsigned i,unsigned j){
            return dot(batches[i].lo+batches[i].hi,F)>dot(batches[j].lo+batches[j].hi,F);
        });
        order.insert(order.end(),glass.begin(),glass.end());
        if(order.empty())lo=hi=float3{};
        a.lo=v4(lo);a.extent=v4(max(hi-lo,float3{.01,.01,.01}));
        hits.update(batches,materials);
    }
