"""Disposable flat-packet overlap screen. See ../compiler/SELECTIVE.md."""
import shutil,subprocess
import run

def build(src,dst,n,boxes=False):
    assert n in (32,64,128)
    dst.mkdir()
    for name in run.files(src):
        shutil.copy2(src/name,dst/name)
    def swap(f,k,v):
        p=dst/f
        t=p.read_text()
        run.need(t.count(k)==1,'check structural screen hook '+k)
        p.write_text(t.replace(k,v))
    swap('shared.h','struct Frame {',f'#define DISJOINT_N {n}\nstruct Frame {{\n    float4 span[24]; unsigned gridBase,groupCount; float scale;')
    key='if(cluster){indices=clustered'
    swap('world.mm',key,r'''
        if(windowLandings){
            check(!live&&!placed&&!turns&&!cluster&&objects.size()<=8,@"flat rigid test only");
            double start=us();
            constexpr int n=DISJOINT_N;
            a.groupCount=unsigned(objects.size());
            a.gridBase=unsigned(ix.length/4);
            size_t total=size_t(a.gridBase)+objects.size()*n*n*n;
            check(ix.length/4<INT_MAX&&total<UINT32_MAX,@"isolation grid capacity");
            indices=[dev newBufferWithLength:4*total options:MTLResourceStorageModeShared];
            check(indices!=nil,@"isolation buffer");
            auto dst=(uint32_t*)indices.contents;
            memcpy(dst,ids,ix.length);
            memset(dst+a.gridBase,0,4*(total-a.gridBase));
            a.scale=1;
            for(auto &b:batches)a.scale=std::max(a.scale,simd_reduce_max(max(abs(b.lo),abs(b.hi))));
            check(a.scale<1e12f,@"isolation range");
            float3 pad=a.scale/8192.f+float3{};
            for(unsigned id=0;id<objects.size();id++){
                float3 lo=INFINITY+float3{},hi=-INFINITY+float3{};
                for(auto &b:batches)if(b.obj==objects[id]){
                    lo=min(lo,b.lo);hi=max(hi,b.hi);
                }
                lo-=2*pad;hi+=2*pad;
                auto inv=float(n)/(hi-lo);
                a.span[3*id]=v4(lo);a.span[3*id+1]=v4(inv);
                auto grid=dst+a.gridBase+size_t(id)*n*n*n;
                for(auto &b:batches)if(b.obj==objects[id]){
                    for(int i=b.first;i<b.first+b.count;i+=3){
                        float3 l=INFINITY+float3{},h=-INFINITY+float3{};
                        float3 tri[3];
                        for(int k=0;k<3;k++){
                            auto p=xyz+8ull*ids[i+k];float3 q={p[0],p[1],p[2]};
                            l=min(l,q);h=max(h,q);
                            tri[k]=q;
                        }
                        l=floor((l-pad-lo)*inv);h=floor((h+pad-lo)*inv);
                        check(simd_reduce_min(l)>=0&&simd_reduce_max(h)<n,@"isolation bounds");
                        // Narrow slanted boxes with projected interval rejection.
                        // Include a pad on both the cell and triangle side.
                        float3 axis[10];float low[10],high[10];
                        bool multiple=simd_reduce_max(h-l)>0;
                        if(multiple){
                            for(int k=0;k<3;k++)for(int b=0;b<3;b++){
                                float3 u={};u[b]=1;
                                axis[k*3+b]=cross(tri[(k+1)%3]-tri[k],u);
                            }
                            axis[9]=cross(tri[1]-tri[0],tri[2]-tri[0]);
                            for(int t=0;t<10;t++){
                                float3 v=axis[t],s={dot(v,tri[0]),dot(v,tri[1]),dot(v,tri[2])};
                                float radius=dot(abs(v),0.5f/inv+2*pad);
                                low[t]=simd_reduce_min(s)-radius;
                                high[t]=simd_reduce_max(s)+radius;
                            }
                        }
                        for(int z=l.z;z<=h.z;z++)for(int y=l.y;y<=h.y;y++)for(int x=l.x;x<=h.x;x++){
                            auto &v=grid[(z*n+y)*n+x];
                            if(v==UINT32_MAX)continue;
                            if(multiple){
                                float3 center=lo+float3{x+.5f,y+.5f,z+.5f}/inv;
                                bool outside=false;
                                for(int t=0;t<10;t++){
                                    float d=dot(axis[t],center);
                                    if(d<low[t]||d>high[t]){outside=true;break;}
                                }
                                if(outside)continue;
                            }
                            v=v?UINT32_MAX:uint32_t(i+1);
                        }
                    }
                }
            }
            printf("isolation_us=%.1f bytes=%zu\n",us()-start,4*total-ix.length);
        }
'''+key)
    if boxes:
        swap('world.mm','bool multiple=simd_reduce_max(h-l)>0;', 'bool multiple=false;')
    key='lo=min(lo,b.lo+b.d.offset.xyz);'
    swap('world.mm',key,'''if(windowLandings){
                auto i=std::lower_bound(objects.begin(),objects.end(),b.obj)-objects.begin();
                check(simd_reduce_max(abs(b.d.offset.xyz))<=a.scale,@"isolation offset");
                a.span[3*i+2]=b.d.offset;
            }
            '''+key)
    key='    }else found=false;\n    {'
    swap('world.metal',key,'''    }else found=false;
    // Keep the window unless the padded cells covering this point name
    // only the native primitive and every other motion group is empty.
    bool unique=found&&h.distance<=4*a.scale&&all(abs(origin)<=4*a.scale);
    if(unique){
        float3 p=fma(w,float3(h.distance),origin);
        uint key=batches[starts[h.instance_id]+h.geometry_id].first+3*h.primitive_id+1;
        constexpr uint n=DISJOINT_N;
        for(uint g=0;g<a.groupCount&&unique;g++){
            float3 v=((p-a.span[3*g+2].xyz)-a.span[3*g].xyz)*a.span[3*g+1].xyz;
            uint occupied=0;
            if(all(v>=0)&&all(v<float(n))){
                uint3 c=uint3(v);
                occupied=indices[a.gridBase+((g*n+c.z)*n+c.y)*n+c.x];
            }
            unique=occupied==(g==h.instance_id?key:0u);
        }
    }
    if(!unique){''')
    subprocess.run(['sh',dst/'build.sh'],check=True)
