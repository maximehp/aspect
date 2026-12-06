// Let native bounding-volume traversal reject entire solids. For admitted
// boxes commit the actual radial depth. The carrier triangles never enter
// this acceleration structure.
    Candidate h={};bool found=false;
    TurnHit curved={};
    intersection_params params;
    params.force_opacity(forced_opacity::non_opaque);
    intersection_query<triangle_data,instancing> query;
    query.reset(ray(origin,w,.0002f,limit),scene,255,params);
    while(query.next()){
        uint instance=query.get_candidate_instance_id(),geometry=query.get_candidate_geometry_id();
        if(batches[starts[instance]+geometry].d.mrc.w < -1){
            device const HitBatch &b=batches[starts[instance]+geometry];
#ifdef TURN_LEAVES
            uint band=query.get_candidate_primitive_id();
            TurnHit t=turnRange(turnData(vertices,b.d.mrc.w),origin-b.d.offset.xyz,w,.0002f,limit,band,band+1);
#else
            TurnHit t=turnHit(turnData(vertices,b.d.mrc.w),origin-b.d.offset.xyz,w,.0002f,found?h.distance:limit);
#endif
            if(t.t<.0002f||t.t>=(found?h.distance:limit))continue;
            query.commit_bounding_box_intersection(t.t);
            h={instance,geometry,0,t.t,float2(0)};
            curved=t;found=true;
        }else{
            Candidate c={instance,geometry,query.get_candidate_primitive_id(),
                         query.get_candidate_triangle_distance(),query.get_candidate_triangle_barycentric_coord()};
            if(found&&c.distance>=h.distance)continue;
            if(!coversLanding(c,vertices,indices,starts,batches))continue;
            query.commit_triangle_intersection();
            h=c;found=true;curved={};
        }
    }
