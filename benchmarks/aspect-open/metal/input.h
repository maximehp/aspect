// Foundation + CommonCrypto. Hash the same bytes we decode.
#import <CommonCrypto/CommonDigest.h>
static NSString *digest(NSData *d){
    check(d && d.length<=UINT32_MAX,"missing or oversized input");
    unsigned char hash[32];CC_SHA256(d.bytes,(CC_LONG)d.length,hash);
    NSMutableString *s=[NSMutableString string];
    for(auto b:hash)[s appendFormat:@"%02x",b];
    return s;
}
struct Packet {
    int lights,count,mirror=-1;
    vector<Row> data;
    vector<Face> layout;
    vector<unsigned> owner;
    id<MTLBuffer> owners;
    Packet(NSDictionary *src,int density){
        NSArray *rows=src[@"rows"],*delta=src[@"delta"];
        lights=[src[@"panels"] intValue];count=int(rows.count)-lights-1;
        check(lights>0&&lights<=16&&count>0&&count<=512&&delta.count==5,"packet capacity");
        data.resize(rows.count);layout.resize(count);
        for(int j=0;j<6;j++){
            NSArray *block=j?delta[j-1]:rows;check(block.count==rows.count,"delta size");
            for(int i=0;i<rows.count;i++){
                NSArray *a=block[i];check(a.count==(i>lights?12:8),"row size");
                for(int k=0;k<a.count/4;k++)data[i].v[j][k]=vec(a,k*4);
            }
        }
        for(int i=0;i<count;i++){
            Row &r=data[1+lights+i];Face &f=layout[i];V q=r.v[0][1],a=r.v[0][0];
            check((a.x==0||a.x==1||a.x==2)&&(a.y==0||a.y==1||a.y==2)&&
                  (a.z==0||a.z==1||a.z==2)&&a.x!=a.y&&a.x!=a.z&&a.y!=a.z,"axes");
            for(int j=1;j<=5;j++)check(!simd_any(r.v[j][0].xyz!=T{})&&r.v[j][2].w==0,"fixed axes and finish type");
            if(r.v[0][2].w<0){check(mirror<0&&a.x==1,"one horizontal mirror required");mirror=i;continue;}
            float w=ceil((q.z-q.x)*density),h=ceil((q.w-q.y)*density);
            check(w>0&&h>0&&w<32767&&h<32767,"sheet extent");
            f.w=1+int(w);f.h=1+int(h);
            check(owner.size()+size_t(f.w)*f.h<INT_MAX/4,"layout capacity");
            f.base=int(owner.size());owner.insert(owner.end(),f.w*f.h,i);
        }
        check(mirror>=0&&!owner.empty(),"missing mirror or receivers");
    }
};
