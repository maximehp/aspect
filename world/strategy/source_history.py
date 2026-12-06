"""Temporal hardware comparison, compiled only in the disposable packet benchmark.

This is a biased control. Reproject prior linear RGB through object translation.
Require the same primitive, consecutive visibility, similar scene parameters and
bounded colour change. A moving blocker can change visibility despite those tests.
"""
from finite import need,subprocess

def specialized(root,consumer):
    # Town uses the specialized opaque shade entry on its materials.
    # Feed its linear result to the same consumer before display.
    p=root/'world.metal'
    s=p.read_text()
    for a,b in [('return float4(opticalDisplay(b.emission.rgb+(e*c+ambient)+direct),1);',
                 'return float4(b.emission.rgb+(e*c+ambient)+direct,1);'),
                ('return opticalShade(v,','float4 curveValue=opticalShade(v,'),
                ('        );\n    }\n#endif\n    float4 base=',
                 '        );\n        float3 L=curveValue.xyz;\n'+consumer+
                 '\n        return float4(opticalDisplay(L),1);\n    }\n#endif\n    float4 base=')]:
        need(s.count(a)==1,'specialized anchor '+a)
        s=s.replace(a,b)
    p.write_text(s)

def install(root,reservoir=None):
    def edit(name,mark,code):
        p=root/('world.'+name)
        s=p.read_text()
        need(s.count(mark)==1,'temporal benchmark anchor '+mark)
        p.write_text(s.replace(mark,code))

    edit('mm','    Texture owners;', '''    Texture owners;
    id<MTLBuffer> history[2];
    Frame previous{};
    std::vector<float4> oldOffsets;
    uint32_t generation=0, lastCut=0;
    bool reuse(){
        if(!generation || dot(a.forward.xyz,previous.forward.xyz)<.995f ||
           length(a.eye.xyz-previous.eye.xyz)>1 || a.lightCount!=previous.lightCount ||
           length(a.tint.xyz-previous.tint.xyz)>.1f)return false;
        for(int j=0;j<a.lightCount;j++){
            float r=a.lampOptions[j].w, old=previous.lampOptions[j].w;
            if(r<=0||fabsf(old-r)>.2f*r||length(a.light[j].xyz-previous.light[j].xyz)>.5f*r ||
               length(a.power[j].xyz-previous.power[j].xyz)>.2f*length(a.power[j].xyz))return false;
        }
        return true;
    }
    void auditHistory(){
        uint32_t *p=(uint32_t*)history[generation%2].contents;
        int visible=0,used=0;
        for(int i=0;i<W*H;i++)if(p[4*i]==generation){
            visible++;used+=(p[4*i+3]>>16)>0x3c00;
        }
        printf("history %u %u %d %d\\n",generation,lastCut,visible,used);
    }''')
    edit('mm','            owners=texture(MTLPixelFormatR32Uint,W,H);','''
            for(int i=0;i<2;i++){
                history[i]=[dev newBufferWithLength:16ull*W*H options:MTLResourceStorageModeShared];
                check(history[i]!=nil,@"history allocation");
                memset(history[i].contents,0,history[i].length);
            }
            owners=texture(MTLPixelFormatR32Uint,W,H);''')
    edit('mm','        if(resolve)[enc setFragmentTexture:owners atIndex:12];','''
        if(resolve){
            if(!reuse())lastCut=generation+1;
            generation++;
            oldOffsets.resize(batches.size());
            [enc setFragmentTexture:owners atIndex:12];
            [enc setFragmentBuffer:history[(generation-1)%2] offset:0 atIndex:20];
            [enc setFragmentBuffer:history[generation%2] offset:0 atIndex:21];
            [enc setFragmentBytes:&previous length:sizeof(previous) atIndex:22];
            previous=a;
        }''')
    edit('mm','            auto issue=[&](int first,int count){','''
            if(resolve){
                float4 delta=oldOffsets[index]-b.d.offset;
                [enc setFragmentBytes:&delta length:sizeof(delta) atIndex:23];
                oldOffsets[index]=b.d.offset;
            }
            auto issue=[&](int first,int count){
                if(resolve){
                    uint32_t stamp[3]={generation,lastCut,1+uint32_t(first/3)};
                    [enc setFragmentBytes:stamp length:sizeof(stamp) atIndex:24];
                }''')
    edit('mm','        engine.beams.collect();','''        engine.beams.collect();
        if(getenv("ASPECT_HISTORY_CHECK"))engine.auditHistory();''')
    edit('metal','fragment float4 shade(GradIn h [[stage_in]],','''fragment float4 shade(GradIn h [[stage_in]],
#ifdef CAMERA_OWNER
 device const uint4 *older [[buffer(20)]],device uint4 *newer [[buffer(21)]],
 constant Frame &old [[buffer(22)]],constant float4 &delta [[buffer(23)]],
 constant uint *stamp [[buffer(24)]],
#endif''')
    mark='    float3 x=pow(1.65f*max(L,0.0f),float3(1.24f));\n    return float4(pow(x/(0.74f+x),float3(1.0f/2.2f)),1);\n}\n\n#ifdef TURNS'
    consumer='''#ifdef CAMERA_OWNER
    {
        uint who=stamp[2]+id;
        uint2 pixel=uint2(h.clip.xy);
        float3 dp=v.p+delta.xyz-old.eye.xyz;
        float depth=dot(dp,old.forward.xyz);
        float age=1;
        if(stamp[0]>stamp[1] && depth>0){
            float2 ndc=float2(dot(dp,old.right.xyz)/length_squared(old.right.xyz),
                             -dot(dp,old.up.xyz)/length_squared(old.up.xyz))/depth;
            float2 sample=(.5f+.5f*ndc)*float2(3840,2160)-.5f;
            int2 ij=int2(floor(sample));
            float2 f=fract(sample);
            float4 sum=0;
            float weight=0;
            for(int j=0;j<4;j++){
                int2 o=int2(j&1,j>>1),q=ij+o;
                if(any(q<0)||q.x>=3840||q.y>=2160)continue;
                uint4 t=older[q.x+3840*q.y];
                if(t.x+1!=stamp[0]||t.y!=who)continue;
                float2 w=mix(1-f,f,float2(o));
                float k=w.x*w.y;
                sum+=k*float4(as_type<half4>(t.zw));
                weight+=k;
            }
            if(weight>.5f){
                float4 prior=sum/weight;
                // Permit more change in low-energy shadows. Prevent outliers
                // and strongly dissimilar illumination from surviving cuts.
                float3 tol=.025f+.30f*abs(L);
                if(all(abs(prior.xyz-L)<3*tol)){
                    age=min(4.f,prior.w+1);
                    L=mix(L,clamp(prior.xyz,L-tol,L+tol),1.f-1.f/age);
                }
            }
        }
        newer[pixel.x+3840*pixel.y]=uint4(stamp[0],who,as_type<uint2>(half4(float4(L,age))));
    }
#endif
'''
    if reservoir:
        reservoir(root,edit)
        subprocess.run(['sh',root/'build.sh'],check=True)
        return
    edit('metal',mark,consumer+mark)
    specialized(root,consumer)
    subprocess.run(['sh',root/'build.sh'],check=True)
