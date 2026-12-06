// Injected into the disposable World Engine. Route 1 selects only.
// Routes 2 through 4 serve identical extra endpoint probes.
unsigned epRoute=getenv("ASPECT_ENDPOINT")?unsigned(atoi(getenv("ASPECT_ENDPOINT"))):0;
unsigned epCheck=getenv("ASPECT_ENDPOINT_AUDIT")?1:0;
static constexpr unsigned epCount=2*240*135,epTaps=epCount*16;
id<MTLBuffer> epInputs,epChoices,epAnswers;
id<MTLComputePipelineState> epPick,epMake,epAlone,epShare;
void epInit(){
    check(capacity==2&&epRoute>=1&&epRoute<=4,@"expected two lights and an endpoint route");
    printf("endpoint_route=%u verify=%u\n",epRoute,epCheck);
    epInputs=[dev newBufferWithLength:64ull*epTaps options:MTLResourceStorageModeShared];
    epChoices=[dev newBufferWithLength:176ull*epCount options:MTLResourceStorageModeShared];
    epAnswers=[dev newBufferWithLength:16ull*epTaps options:MTLResourceStorageModeShared];
    check(epInputs&&epChoices&&epAnswers,@"endpoint allocation");
    epPick=compute(@"neighborSelect");epMake=compute(@"neighborBuild");
    epAlone=compute(@"neighborHardware");epShare=compute(@"neighborShared");
}
void epExecute(id<MTLCommandBuffer> __strong &cb,double &begin){
    check(a.lightCount==2,@"endpoint light count");
    auto runEndpoint=[&](id<MTLComputePipelineState> kernel,unsigned n){
        auto e=[cb computeCommandEncoder];
        [e setComputePipelineState:kernel];
        [e setBytes:&a length:sizeof(a) atIndex:0];
        [e setBuffer:epInputs offset:0 atIndex:1];[e setBuffer:epChoices offset:0 atIndex:2];
        if(kernel==epMake){
            [e setBuffer:beams.atlas offset:0 atIndex:3];
            unsigned fixed=epRoute==4;[e setBytes:&fixed length:4 atIndex:6];
        }
        if(kernel==epAlone||kernel==epShare){
            [e setAccelerationStructure:rays.top atBufferIndex:4];
            for(id<MTLAccelerationStructure> tree in rays.groups)[e useResource:tree usage:MTLResourceUsageRead];
            [e setBuffer:epAnswers offset:0 atIndex:5];
            if(kernel==epShare)[e setBytes:&epCheck length:4 atIndex:6];
        }
        [e dispatchThreads:MTLSizeMake(n,1,1) threadsPerThreadgroup:MTLSizeMake(64,1,1)];
        [e endEncoding];
    };
    boundary(cb,2,begin);
    if(stages)printf("ep_camera_gpu=%.6f\n",stageGPU[2]);
    runEndpoint(epPick,epCount);
    if(epRoute==1)return;
    boundary(cb,2,begin);
    if(stages)printf("ep_pick_gpu=%.6f\n",stageGPU[2]);
    double build=0;
    if(epRoute>=3){
        runEndpoint(epMake,epCount);
        boundary(cb,2,begin);
        build=stageGPU[2];
    }
    if(stages)printf("ep_build_gpu=%.6f\n",build);
    runEndpoint(epRoute==2?epAlone:epShare,epTaps);
}
void epReport(){
    if(!getenv("ASPECT_ENDPOINT_REPORT")||epRoute<2)return;
    struct Answer {unsigned flags;float weight,distance;unsigned owner;};
    auto x=(uint32_t*)epInputs.contents;
    auto y=(Answer*)epAnswers.contents;
    auto choices=(uint32_t*)epChoices.contents;
    uint64_t hash=14695981039346656037ull,answers=hash,binary=hash;
    auto add=[](uint64_t &h,uint32_t word){h=(h^word)*1099511628211ull;};
    unsigned count[13][5]={},participants=0,available=0,selected=0,complete=0;
    double weight[13]={},served[13]={};
    for(unsigned i=0;i<epCount;i++){
        unsigned q=choices[44*i];add(hash,q);
        if(q<16){
            selected++;
            if(epRoute>=3&&choices[44*i+7]==0x3f800000u)complete++;
        }
    }
    for(unsigned i=0;i<epTaps;i++){
        for(unsigned j=0;j<16;j++)add(hash,x[16*i+j]);
        participants+=x[16*i+3]!=0;available+=x[16*i+7]!=0;
        auto r=y[i];unsigned w;memcpy(&w,&r.weight,4);
        if((i&15)!=choices[44*(i/16)]){
            add(binary,r.flags&~4u);add(binary,r.owner);
            add(answers,r.flags&~4u);add(answers,r.owner);add(answers,w);
        }
        if(!r.flags)continue;
        auto record=[&](unsigned j){
            count[j][0]++;count[j][1]+=bool(r.flags&2);count[j][2]+=bool(r.flags&4);
            count[j][3]+=(r.flags&6)==4;count[j][4]+=r.distance==0;
            weight[j]+=r.weight;if(r.flags&4)served[j]+=r.weight;
        };
        if(r.flags&8){record(0);continue;}
        record(1);
        if(r.flags&16)record(2);
        if(r.flags&32)record(3);
        if(r.flags&64)record(4);
        record(r.distance<.001f?5:r.distance<.01f?6:r.distance<.1f?7:8);
        if((r.flags&80)==80)record(9);
        if((r.flags&160)==160)record(10);
        if((r.flags&192)==192)record(11);
        if((r.flags&272)==272)record(12);
    }
    printf("ep_digest %016llx %016llx %016llx %u %u %u %u\n",(unsigned long long)hash,(unsigned long long)binary,(unsigned long long)answers,participants,available,selected,complete);
    for(unsigned i=0;i<13;i++)
        printf("ep_bin %u %u %u %u %u %u %.9g %.9g\n",i,count[i][0],count[i][1],count[i][2],count[i][3],count[i][4],weight[i],served[i]);
}
