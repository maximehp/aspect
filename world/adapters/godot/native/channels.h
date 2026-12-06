// Godot 4.7 arm64 public Variant conversions. The scratch buffers hold opaque
// ABI values with ample capacity for the pinned PackedByteArray and Variant.
constexpr auto BYTES=GDEXTENSION_VARIANT_TYPE_PACKED_BYTE_ARRAY;
struct ByteArray {
    alignas(16) char bytes[64];
    int64_t count=0;
    explicit ByteArray(GDExtensionConstVariantPtr value){
        GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(BYTES)(bytes,const_cast<void*>(value));
        alignas(16) char result[64];
        Name size("size");
        GDExtensionCallError err{};
        GD(VariantCall,"variant_call")(const_cast<void*>(value),&size,nullptr,0,result,&err);
        if(err.error==GDEXTENSION_CALL_OK)
            GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(INT)(&count,result);
        GD(VariantDestroy,"variant_destroy")(result);
    }
    ~ByteArray(){ GD(VariantGetPtrDestructor,"variant_get_ptr_destructor")(BYTES)(bytes); }
};

void channel(void*,void*,const GDExtensionConstVariantPtr *args,GDExtensionInt count,GDExtensionVariantPtr out,GDExtensionCallError *error){
    error->error=GDEXTENSION_CALL_ERROR_INVALID_ARGUMENT;
    if(count!=4)return;
    for(int i=0;i<4;i++){
        auto expected=i<2?BYTES:INT;
        if(GD(VariantGetType,"variant_get_type")(args[i])!=expected){
            error->argument=i;error->expected=expected;return;
        }
    }
    int64_t d,c;
    auto integer=GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(INT);
    integer(&d,const_cast<void*>(args[2]));integer(&c,const_cast<void*>(args[3]));
    ByteArray dst(args[0]),src(args[1]);
    if(d<0||d>2||c<0||c>4||dst.count<=0||dst.count%4||src.count<dst.count)return;
    auto p=GD(PackedByteArrayOperatorIndex,"packed_byte_array_operator_index")(dst.bytes,0);
    auto q=GD(PackedByteArrayOperatorIndexConst,"packed_byte_array_operator_index_const")(src.bytes,0);
    for(int64_t i=0;i<dst.count;i+=4)
        p[i+d]=c<4?q[i+c]:(q[i]+q[i+1]+q[i+2])/3;
    error->error=GDEXTENSION_CALL_OK;
    GD(VariantDestroy,"variant_destroy")(out);
    GD(GetVariantFromTypeConstructor,"get_variant_from_type_constructor")(BYTES)(out,dst.bytes);
}

// PNG stays portable for other consumers. Filter each byte against the
// corresponding byte of the previous pixel, then use fast lossless DEFLATE.
#include <zlib.h>
static void be32(NSMutableData *dst,uint32_t n){
    n=CFSwapInt32HostToBig(n);
    [dst appendBytes:&n length:4];
}
static void chunk(NSMutableData *dst,const char type[4],const void *data,uint32_t n){
    be32(dst,n);
    [dst appendBytes:type length:4];
    uLong sum=crc32(0,(const Bytef*)type,4);
    if(n){[dst appendBytes:data length:n];sum=crc32(sum,(const Bytef*)data,n);}
    be32(dst,uint32_t(sum));
}
static bool png(NSString *path,int64_t width,int64_t height,const ByteArray &src){
    if(width<1||height<1||width>16384||height>16384||src.count<4*width*height)return false;
    auto pixels=GD(PackedByteArrayOperatorIndexConst,"packed_byte_array_operator_index_const")(src.bytes,0);
    size_t stride=4*width;
    vector<Bytef> filtered((stride+1)*height);
    for(int64_t y=0;y<height;y++){
        auto row=filtered.data()+y*(stride+1);
        auto raw=pixels+y*stride;
        row[0]=1;
        memcpy(row+1,raw,4);
        for(size_t i=4;i<stride;i++)row[i+1]=raw[i]-raw[i-4];
    }
    uLongf size=compressBound(filtered.size());
    vector<Bytef> zipped(size);
    if(compress2(zipped.data(),&size,filtered.data(),filtered.size(),Z_BEST_SPEED)!=Z_OK)return false;
    auto dst=[NSMutableData dataWithBytes:"\x89PNG\r\n\x1a\n" length:8];
    auto head=[NSMutableData data];
    be32(head,uint32_t(width));be32(head,uint32_t(height));
    const Bytef rgba[]={8,6,0,0,0};
    [head appendBytes:rgba length:sizeof(rgba)];
    chunk(dst,"IHDR",head.bytes,13);
    chunk(dst,"IDAT",zipped.data(),uint32_t(size));
    chunk(dst,"IEND",nullptr,0);
    return [dst writeToFile:path atomically:YES];
}
static void save(void*,void*,const GDExtensionConstVariantPtr *args,GDExtensionInt count,GDExtensionVariantPtr out,GDExtensionCallError *error){
    @autoreleasepool{
        error->error=GDEXTENSION_CALL_ERROR_INVALID_ARGUMENT;
        if(count!=4)return;
        for(int i=0;i<4;i++){
            auto expected=i==0?STR:i==3?BYTES:INT;
            if(GD(VariantGetType,"variant_get_type")(args[i])!=expected){
                error->argument=i;error->expected=expected;return;
            }
        }
        int64_t w,h;
        auto integer=GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(INT);
        integer(&w,const_cast<void*>(args[1]));integer(&h,const_cast<void*>(args[2]));
        int64_t status=png(Text(args[0]).get(),w,h,ByteArray(args[3]))?0:1;
        error->error=GDEXTENSION_CALL_OK;
        GD(VariantDestroy,"variant_destroy")(out);
        GD(GetVariantFromTypeConstructor,"get_variant_from_type_constructor")(INT)(out,&status);
    }
}
