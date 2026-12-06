#pragma once

// Packet-only partial evaluation. Constant diffuse response leaves the
// secondary hit records intact. The fragment binding alone receives rewrites.
struct OpticalPlan {
    int effort=0;
    float tolerance=0;
    bool counts=false,atlas=false;
    double build=0,update=0;
    unsigned admitted=0,fallback=0;
    unsigned long long total[8]={};
    id<MTLBuffer> counters;
    id<MTLRenderPipelineState> program[3]={};
    std::vector<int> kind;
    std::vector<Draw> current;

    NSString *prefix(){
        return [NSString stringWithFormat:@"#define OPTICAL %d\n%@%@",effort,
            tolerance>0?@"#define ENVELOPE 1\n":@"",counts?@"#define COUNT_OPTICAL 1\n":@""];
    }
    void bind(const std::vector<Batch>& batches,float3 tint){
        double start=us();
        for(size_t i=0;i<batches.size();i++){
            auto &b=batches[i];
            if(!kind[b.mat])continue;
            Draw &d=current[i];d=b.d;
            d.base.xyz*=tint;
            float r=std::clamp(d.mrc.y,.065f,1.f);
            d.mrc.x=r*r*r*r;
            d.mrc.y=tolerance;
            if(atlas){
                // Compile display tolerance into two linear tests. optics is
                // unused in this opaque fragment binding, never in hit records.
                double t=std::max(0.,double(tolerance)-.05);
                double y=pow(t/255.,2.2);
                d.optics.x=float(pow(.74*y/(1-y),1/1.24)/1.65);
                d.optics.y=float(t/(59+t));
            }
        }
        update+=us()-start;
    }
    void collect(){
        auto p=static_cast<uint32_t*>(counters.contents);
        for(unsigned i=0;i<8;i++){total[i]+=p[i];p[i]=0;}
    }
    void report(NSString *out){
        if(!effort)return;
        NSDictionary *d=@{@"effort":@(effort),@"tolerance":@(tolerance),@"counts":@(counts),
          @"build_ms":@(build*.001),@"update_ms":@(update*.001),
          @"retained_bytes":@(sizeof(*this)+kind.capacity()*sizeof(int)+current.capacity()*sizeof(Draw)+counters.allocatedSize),
          @"admitted_draws":@(admitted),@"fallback_draws":@(fallback),
          @"shade_calls":@(total[0]),@"specialized_calls":@(total[1]),@"field_calls":@(total[2]),
          @"field_reads":@(total[3]),@"atlas":@(atlas),@"eligible_lamps":@(total[6]),@"skipped_lamps":@(total[7]),
          @"bounded_skips":@(total[4]),@"blocked_ggx":@(total[5])};
        NSData *data=[NSJSONSerialization dataWithJSONObject:d options:0 error:nil];
        check([data writeToFile:join(out,@"optical.json") atomically:YES],@"optical metrics");
    }
};
