    check(tier==121||tier==122,"hardware build supports path tiers 121 and 122");
    logRow(@{@"type":@"intersection",@"route":@"Metal triangle AS + analytic sphere",
        @"device":dev.name,@"supportsRaytracing":@(dev.supportsRaytracing),
        @"supportsRaytracingFromRender":@(dev.supportsRaytracingFromRender),
        @"rebuildEveryFrame":@YES});
    check(dev.supportsRaytracing&&dev.supportsRaytracingFromRender,"fragment ray tracing required");
    struct Geometry {
        id<MTLBuffer> vertices,scratch;
        id<MTLAccelerationStructure> accel;
        MTLPrimitiveAccelerationStructureDescriptor *desc;
    };
    vector<Geometry> geometry(depth*packets.size());
    for(size_t i=0;i<geometry.size();i++){
        auto &g=geometry[i];int n=packets[i/depth].count;
        g.vertices=buffer(6*n*sizeof(T),false);
        auto triangles=[MTLAccelerationStructureTriangleGeometryDescriptor descriptor];
        triangles.vertexBuffer=g.vertices;triangles.vertexStride=sizeof(T);
        triangles.vertexFormat=MTLAttributeFormatFloat3;triangles.triangleCount=2*n;
        triangles.opaque=YES;
        g.desc=[MTLPrimitiveAccelerationStructureDescriptor descriptor];
        g.desc.geometryDescriptors=@[triangles];
        MTLAccelerationStructureSizes sizes=[dev accelerationStructureSizesWithDescriptor:g.desc];
        g.accel=[dev newAccelerationStructureWithSize:sizes.accelerationStructureSize];
        check(g.accel!=nil,"acceleration allocation");
        g.scratch=buffer(sizes.buildScratchBufferSize,true);
        logRow(@{@"type":@"acceleration",@"slot":@(i%depth),@"packet":@(i/depth),
            @"triangles":@(2*n),@"vertexBytes":@(g.vertices.length),@"scratchBytes":@(g.scratch.length),
            @"structureBytes":@(sizes.accelerationStructureSize)});
    }
