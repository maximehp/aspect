// Pinned Godot 4.7.2 arm64 GDExtension. The game's trusted adapter passes
// handles from RenderingDevice only. No private object layout is inspected.
#include "gdextension_interface.h"
#include <memory>
#include <zlib.h>
#include <CommonCrypto/CommonDigest.h>
#define ASPECT_EMBEDDED 1
#include "../../../engine/world.mm"

namespace {
using namespace std;
GDExtensionInterfaceGetProcAddress api;
GDExtensionClassLibraryPtr library;
#define GD(Type,name) reinterpret_cast<GDExtensionInterface##Type>(api(name))
constexpr auto STR=GDEXTENSION_VARIANT_TYPE_STRING;
constexpr auto NAME=GDEXTENSION_VARIANT_TYPE_STRING_NAME;
constexpr auto INT=GDEXTENSION_VARIANT_TYPE_INT;
// Godot 4.7 arm64 String and StringName occupy one pointer, as reported by
// --dump-extension-api. Use only ABI constructors, conversion and destruction.
struct Name {
    void *value;
    explicit Name(const char *s){GD(StringNameNewWithLatin1Chars,"string_name_new_with_latin1_chars")(&value,s,false);}
    ~Name(){GD(VariantGetPtrDestructor,"variant_get_ptr_destructor")(NAME)(&value);}
};
struct Text {
    void *value;
    explicit Text(const char *s){GD(StringNewWithUtf8Chars,"string_new_with_utf8_chars")(&value,s);}
    explicit Text(GDExtensionConstVariantPtr v){GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(STR)(&value,const_cast<void*>(v));}
    ~Text(){GD(VariantGetPtrDestructor,"variant_get_ptr_destructor")(STR)(&value);}
    NSString *get(){
        auto convert=GD(StringToUtf8Chars,"string_to_utf8_chars");
        auto n=convert(&value,nullptr,0);
        NSMutableData *d=[NSMutableData dataWithLength:n];convert(&value,(char*)d.mutableBytes,n);
        return [[NSString alloc]initWithData:d encoding:NSUTF8StringEncoding];
    }
};
#include "channels.h"
#include "session.h"
void call(void*,void*,const GDExtensionConstVariantPtr *args,GDExtensionInt count,GDExtensionVariantPtr out,GDExtensionCallError *error){
    @autoreleasepool {
        error->error=GDEXTENSION_CALL_OK;
        if(count!=5){error->error=count<5?GDEXTENSION_CALL_ERROR_TOO_FEW_ARGUMENTS:GDEXTENSION_CALL_ERROR_TOO_MANY_ARGUMENTS;error->expected=5;return;}
        for(int i=0;i<5;i++)if(GD(VariantGetType,"variant_get_type")(args[i])!=(i<2?INT:STR)){
            error->error=GDEXTENSION_CALL_ERROR_INVALID_ARGUMENT;error->argument=i;error->expected=i<2?INT:STR;return;
        }
        uint64_t q,t;auto integer=GD(GetVariantToTypeConstructor,"get_variant_to_type_constructor")(INT);
        integer(&q,const_cast<void*>(args[0]));integer(&t,const_cast<void*>(args[1]));
        NSString *result=@"{}";
        @try { result=render(q,t,Text(args[2]).get(),Text(args[3]).get(),Text(args[4]).get()); }
        @catch(NSException *ex){fprintf(stderr,"Aspect: %s\n",ex.description.UTF8String);engine.reset();}
        Text answer(result.UTF8String);
        GD(VariantDestroy,"variant_destroy")(out);
        GD(GetVariantFromTypeConstructor,"get_variant_from_type_constructor")(STR)(out,&answer.value);
    }
}
void init(void*,GDExtensionInitializationLevel level){
    if(level!=GDEXTENSION_INITIALIZATION_SCENE)return;
    Name name("AspectMetal"),parent("Object"),method("render"),empty("");
    GDExtensionClassCreationInfo6 info{};info.is_abstract=true;info.is_exposed=true;
    GD(ClassdbRegisterExtensionClass6,"classdb_register_extension_class6")(library,&name,&parent,&info);
    Text hint("");
    GDExtensionPropertyInfo result={STR,&empty,&empty,0,&hint,6},args[5];
    Name names[]={Name("queue"),Name("texture"),Name("source"),Name("scene"),Name("pose")};
    for(int i=0;i<5;i++)args[i]={i<2?INT:STR,&names[i],&empty,0,&hint,6};
    GDExtensionClassMethodArgumentMetadata meta[5]={};
    GDExtensionClassMethodInfo m{};m.name=&method;m.call_func=call;
    m.method_flags=GDEXTENSION_METHOD_FLAG_STATIC|GDEXTENSION_METHOD_FLAG_VARARG;
    m.has_return_value=true;m.return_value_info=&result;m.argument_count=5;m.arguments_info=args;m.arguments_metadata=meta;
    GD(ClassdbRegisterExtensionClassMethod,"classdb_register_extension_class_method")(library,&name,&m);
    Name pack("pack_channel"),dst("target"),src("source"),d("dest_channel"),c("source_channel");
    GDExtensionPropertyInfo bytes={BYTES,&empty,&empty,0,&hint,6};
    GDExtensionPropertyInfo inputs[]={{BYTES,&dst,&empty,0,&hint,6},{BYTES,&src,&empty,0,&hint,6},
                                       {INT,&d,&empty,0,&hint,6},{INT,&c,&empty,0,&hint,6}};
    m.name=&pack;m.call_func=channel;m.return_value_info=&bytes;m.argument_count=4;m.arguments_info=inputs;
    GD(ClassdbRegisterExtensionClassMethod,"classdb_register_extension_class_method")(library,&name,&m);
    Name write("write_rgba"),path("path"),w("width"),h("height"),data("pixels");
    GDExtensionPropertyInfo number={INT,&empty,&empty,0,&hint,6};
    GDExtensionPropertyInfo params[]={{STR,&path,&empty,0,&hint,6},{INT,&w,&empty,0,&hint,6},
                                      {INT,&h,&empty,0,&hint,6},{BYTES,&data,&empty,0,&hint,6}};
    m.name=&write;m.call_func=save;m.return_value_info=&number;m.arguments_info=params;
    GD(ClassdbRegisterExtensionClassMethod,"classdb_register_extension_class_method")(library,&name,&m);

}
void finish(void*,GDExtensionInitializationLevel level){
    if(level!=GDEXTENSION_INITIALIZATION_SCENE)return;
    previousMaterials=nil;previousTransforms=nil;engine.reset();Name name("AspectMetal");
    GD(ClassdbUnregisterExtensionClass,"classdb_unregister_extension_class")(library,&name);
}
}
extern "C" __attribute__((visibility("default"))) GDExtensionBool aspect_init(
 GDExtensionInterfaceGetProcAddress p,GDExtensionClassLibraryPtr lib,GDExtensionInitialization *o){
    api=p;library=lib;o->minimum_initialization_level=GDEXTENSION_INITIALIZATION_SCENE;
    o->initialize=init;o->deinitialize=finish;o->userdata=nullptr;return true;
}
