// Match only the simple flat UV path. Shader instructions and their
// texture/attribute addresses are supplied by the live upstream scene.
// Keep filtering, interpolation, extension, colour and alpha in Cycles.
inline bool hx_flat(KernelGlobals kg,thread ShaderData *sd,int tag){
    int offset=sd->shader&SHADER_MASK;
    uint4 start=read_node(kg,&offset);
    if(start.x!=NODE_SHADER_JUMP)return false;
    offset=start.y;
    uint4 uv=uint4(0);
    for(int j=0;j<24;j++){
        uint4 node=read_node(kg,&offset);
        if(node.x==NODE_VALUE_F||node.x==NODE_CLOSURE_SET_WEIGHT)continue;
        if(node.x==NODE_VALUE_V){++offset;continue;}
        if(node.x==NODE_ATTR){uv=node;continue;}
        if(node.x!=NODE_TEX_IMAGE||uv.x!=NODE_ATTR||int(node.y)>0||
           node.w!=NODE_IMAGE_PROJ_FLAT||uv.y!=ATTR_STD_UV)return false;
        NodeAttributeOutputType type=NODE_ATTR_OUTPUT_FLOAT;
        uint attr=0,co,out,alpha,flags;
        AttributeDescriptor desc=svm_node_attr_init(kg,sd,uv,&type,&attr);
        svm_unpack_node_uchar4(node.z,&co,&out,&alpha,&flags);
        if(type!=NODE_ATTR_OUTPUT_FLOAT3||desc.type!=NODE_ATTR_FLOAT2||
           !stack_valid(out)||attr!=co)return false;
        float2 v=primitive_surface_attribute<float2>(kg,sd,desc,nullptr,nullptr);
        float4 f=svm_image_texture(kg,-int(node.y),v.x,v.y,flags);
        hx_material(kg,sd,tag,make_float3(f));
        return true;
    }
    return false;
}
