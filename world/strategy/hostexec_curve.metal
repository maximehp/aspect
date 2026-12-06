// Exact-key angular coefficients. Build 101 possible authored hundredths
// in parallel, then only consume a row for the identical float roughness.
// This fixed dictionary is one construction budget. No nearest rounding.
inline void hx_prepare(int index,int cap){
    if(index>=101*128||cap<101*128||kernel_data.integrator.num_lights!=2)return;
    uint route=uint(kernel_data_fetch(lights,0).max_bounces)-512u;
    if(!(route&64u))return;
    int i=index>>7,j=index&127;
    float r=float(i)/100.f;
    float a=r*r;
    float x=sqrtf(sqrtf(a*a));
    float v=x;
    if(j<64){
        bool dielectric=j<32;
        float z=dielectric?sqrtf(.2f):.5f;
        int slice=int(z*15.f)+((j>>4)&1);
        int table=dielectric?kernel_data.tables.ggx_gen_schlick_ior_s:
                             kernel_data.tables.ggx_gen_schlick_s;
        v=lookup_table_read(nullptr,x,table+slice*256+(j&15)*16,16);
    }else if(j<96){
        v=lookup_table_read(nullptr,x,kernel_data.tables.ggx_E+(j-64)*32,32);
    }else if(j!=96)return;
    INTEGRATOR_STATE_ARRAY_WRITE(index,shadow_isect,0,object)=as_type<int>(v);
}
inline float hx_held(int i){
    return as_type<float>(INTEGRATOR_STATE_ARRAY(i,shadow_isect,0,object));
}
inline int hx_row(float x,int table,int width,int height){
    if(width==32&&height==32&&table==kernel_data.tables.ggx_E)return 64;
    if(width!=16||height!=16)return -1;
    int d=table-kernel_data.tables.ggx_gen_schlick_ior_s;
    if(d==6*256)return 0;
    if(d==7*256)return 16;
    int m=table-kernel_data.tables.ggx_gen_schlick_s;
    if(m==7*256)return 32;
    if(m==8*256)return 48;
    return -1;
}
