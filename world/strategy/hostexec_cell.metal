// Host y is already clamped and scaled. Hold the two endpoints of a
// piecewise affine angular law for the active roughness and table slice.
// Sharing ends at a cell, slice, scale or material-coordinate boundary.
// Do not cross even tiny roughness differences. Different lanes consume
// their own exact angular coordinate. Keep host interpolation order.
#ifdef __METALRT__
  uint choice=uint(kernel_data_fetch(lights,0).max_bounces)-512u;
#if HX_COUNTS
  hx_reads.x+=1.f;
#endif
  if(choice&64u){
    // Check all coordinates which can change the two coefficients.
    int base=offset+xsize*index,other=offset+xsize*nindex;
    int4 key=int4(base,other,xsize,as_type<int>(x));
    int4 leader=simd_broadcast_first(key);
    bool match=all(key==leader);
    if((choice&128u)||simd_all(match)){
        float2 endpoints=float2(0.f);
        if(simd_is_first()){
            endpoints.x=lookup_table_read(kg,x,base,xsize);
            endpoints.y=lookup_table_read(kg,x,other,xsize);
#if HX_COUNTS
            hx_reads.z+=1.f;
#endif
        }
        endpoints=simd_broadcast_first(endpoints);
        if(match){
#if HX_COUNTS
            hx_reads.y+=1.f;
#endif
            if(t==0.f)return endpoints.x;
            return (1.f-t)*endpoints.x+t*endpoints.y;
        }
    }
  }
#endif
