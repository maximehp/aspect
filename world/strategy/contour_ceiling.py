"""Optimistic GPU replay envelopes. Visibility acquisition is deliberately uncharged."""
import sys
sys.dont_write_bytecode=True
from finite import np,run,re,subprocess,Path,need,log,scratch,argparse,json,os
import aperture_replay,contour_oracle,domain_law

def install(d):
    # The ordinary material loop is cloned per experiment. This ensures the
    # compiler can remove ray setup and branches on fully answered workloads.
    def patch(edit):
        p=d/'finite.metal'
        head,sep,rest=p.read_text().partition('inline float3 sphereResponse(')
        body,_,kernel=rest.partition('kernel void replay(')
        need(sep and kernel,'kernel anchor')
        body=sep+body
        kernel='kernel void replay('+kernel
        kernels=[]
        for j in range(6):
            # 0 hardware. 1 paid producer. 2 uniform, 3 uniform + nearby
            # simple, 4 every mask free. 5 pre-integrated input.
            func=body.replace('sphereResponse(',f'opt{j}(')
            k=kernel.replace('BeamReader g={nullptr,table','BeamReader g={nullptr,0,nullptr,table').replace('sphereResponse(',f'opt{j}(').replace('void replay(',f'void replay{j}(')
            k=k.replace('device const HitBatch *b [[buffer(8)]]','''device const HitBatch *b [[buffer(8)]],
                device uint4 *masks [[buffer(9)]],device float4 *truth [[buffer(10)]],
                device const uchar *guide [[buffer(11)]]''')
            k=k.replace('    float3 L=0;', '''    g.mask=masks+2*i;
    uint2 native=(pos/16)*32+pos%16;
    g.simple=guide[min(native.y/48,44u)*80+native.x/48];
    float3 L=0;''')
            if j==1:
                k=k.replace('out[i]=float4','truth[i]=out[i]=float4')
                func=func.replace('blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;',
                    '''blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;
                    uint4 bits=g.mask[light];
                    bits[2+j/32]|=1u<<(j&31);
                    if(blocked)bits[j/32]|=1u<<(j&31);
                    g.mask[light]=bits;''')
            if j in (2,3,4):
                cond=['','','same','(same||(g.simple&(1u<<light)))','true'][j]
                func=func.replace('    float3 d=centre-p;', '''    uint4 bits=g.mask[light];
    bool same=all(bits.xy==0u)||all(bits.xy==bits.zw);
    float3 d=centre-p;''')
                func=func.replace('blocked=anyHit.intersect(path,scene,255).type!=intersection_type::none;',
                                  f'blocked={cond}?((bits[j/32]>>(j&31))&1u)!=0:anyHit.intersect(path,scene,255).type!=intersection_type::none;')
            if j==5:k=k[:k.index('    uint i=pos.y')]+'    uint i=pos.y*1920+pos.x;out[i]=truth[i];\n}\n'
            kernels.append((func if j<5 else '')+k)
        p.write_text(head+body+'\n'.join(kernels))
        edit('beams.metal','device float4 *record;', 'device uint4 *mask;uint simple;device float4 *record;')
        edit('world.metal','BeamReader beams={slot,','BeamReader beams={nullptr,0,slot,')
        edit('world.mm','id<MTLComputePipelineState> play;', '''id<MTLComputePipelineState> plays[6];
    id<MTLBuffer> masks,truth,guide;''')
        edit('world.mm','void replay(bool rebuild){','void replay(int mode){bool rebuild=false;')
        edit('world.mm','[e setComputePipelineState:play];','''[e setComputePipelineState:plays[mode]];
        [e setBuffer:masks offset:0 atIndex:9];[e setBuffer:truth offset:0 atIndex:10];[e setBuffer:guide offset:0 atIndex:11];''')
        edit('world.mm','play=compute(@"replay");','''for(int j=0;j<6;j++)plays[j]=compute([NSString stringWithFormat:@"replay%d",j]);
        masks=[dev newBufferWithLength:1920*1088*32 options:MTLResourceStorageModeShared];
        truth=[dev newBufferWithLength:1920*1088*16 options:MTLResourceStorageModeShared];
        guide=[dev newBufferWithLength:80*45 options:MTLResourceStorageModeShared];''')
        edit('world.mm','printf("replay %d %.7f %.0f %.9g\\n",rebuild,','''auto ref=(float4*)truth.contents;
        int changed=0;float peak=0;
        for(int j=0;j<1920*1088;j++){
            float4 diff=abs(p[j]-ref[j]);float e=fmax(diff.x,fmax(diff.y,diff.z));
            if(e>0){changed++;peak=fmax(e,peak);}
        }
        printf("error %d %d %.9g\\n",mode,changed,peak);
        printf("replay %d %.7f %.0f %.9g\\n",mode,''')
        edit('world.mm','engine.replay(false);if(engine.aperture)engine.replay(true);','''{
            static int frame=0;
            FILE *fp=fopen(frame++?"guide6":"guide0","rb");
            check(fp&&fread(engine.guide.contents,1,3600,fp)==3600,@"guide");fclose(fp);
            memset(engine.masks.contents,0,engine.masks.length);
            engine.replay(1);
            long total=0,uniform=0,simple=0;
            auto masks=(uint4*)engine.masks.contents;
            auto guide=(unsigned char*)engine.guide.contents;
            for(unsigned i=0;i<1920*1088;i++)for(unsigned j=0;j<2;j++){
                uint4 b=masks[2*i+j];int cost=__builtin_popcount(b.z)+__builtin_popcount(b.w);
                total+=cost;
                unsigned x=i%1920,y=i/1920;
                if(!(b.x|b.y)||(b.x==b.z&&b.y==b.w))uniform+=cost;
                else if(guide[std::min(44u,(y/16*32+y%16)/48)*80+(x/16*32+x%16)/48]&(1u<<j))simple+=cost;
            }
            printf("opportunity %ld %ld %ld\\n",total,uniform,simple);
            for(int j:{0,2,3,4,5,5,4,3,2,0})engine.replay(j);
        }''')
    aperture_replay.install(d,patch)

def main(d):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--scene',choices=['town','second'],required=True)
    a=p.parse_args()
    exe=d/'oracle'
    subprocess.run(['clang++','-std=c++17','-O3',Path(__file__).with_name('contour_oracle.cpp'),'-o',exe],check=True)
    run.build(d/'engine')
    install(d/'engine')
    s=contour_oracle.survey(d,exe,a.scene,48,64)
    f=run.load(d/'sphere/frames.json')
    for i in (0,6):
        labels=np.zeros((45,80),'u1')
        for row in s:
            t,j,x,y=map(int,row[:4])
            if t==i and 0<row[8]<=8:labels[y//48,x//48]|=1<<j
        labels.tofile(d/f'guide{i}')
    (d/'track.json').write_text(json.dumps([f[0],f[6]]))
    cmd=[d/'engine/world',*domain_law.options(-1,64).split(),'--scene',d/'sphere/scene.json',
         '--frames',d/'track.json','--count','2','--out',d/'run']
    power=lambda:subprocess.check_output(['pmset','-g','batt'],text=True).splitlines()[0]
    log(power())
    z=subprocess.check_output(cmd,cwd=d,text=True)
    log(power())
    for l in z.splitlines():
        if l.startswith(('replay ','opportunity ','error ')):log(l)
    for j in (0,1,2,3,4,5):
        t=np.array(re.findall(rf'^replay {j} (\S+)',z,re.M),float)
        need(len(t)==(2 if j==1 else 4),'missing replay')
        log('mean',j,t.mean())
if __name__=='__main__':sys.exit(scratch.managed(main))
