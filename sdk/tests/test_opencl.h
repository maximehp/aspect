// Shared disposable OpenCL test launcher. Inputs are packed float4 records.
#include <cstdlib>
#include <cstring>
#ifdef NDEBUG
#error Compile the comparison with assertions enabled
#endif
#ifdef __APPLE__
#define CL_SILENCE_DEPRECATION
#include <OpenCL/opencl.h>
#else
#ifndef CL_TARGET_OPENCL_VERSION
#define CL_TARGET_OPENCL_VERSION 120
#endif
#include <CL/cl.h>
#endif

static std::string read(const char* path) {
    std::ifstream f(path);
    assert(f.good());
    return {std::istreambuf_iterator<char>(f),{}};
}
static std::vector<int> launch(const std::string &src,const std::vector<float>& data,size_t size) {
    const char *filter=std::getenv("ASPECT_OPENCL_DEVICE");
    cl_uint count=0;
    assert(!clGetPlatformIDs(0,nullptr,&count)&&count);
    std::vector<cl_platform_id> platforms(count);
    assert(!clGetPlatformIDs(count,platforms.data(),nullptr));
    cl_device_id d=nullptr;
    cl_platform_id platform=nullptr;
    for(auto id:platforms) {
        auto status=clGetDeviceIDs(id,CL_DEVICE_TYPE_GPU,0,nullptr,&count);
        if(status==CL_DEVICE_NOT_FOUND)continue;
        assert(!status&&count);
        std::vector<cl_device_id> devices(count);
        assert(!clGetDeviceIDs(id,CL_DEVICE_TYPE_GPU,count,devices.data(),nullptr));
        for(auto gpu:devices) {
            char name[512];
            assert(!clGetDeviceInfo(gpu,CL_DEVICE_NAME,sizeof(name),name,nullptr));
            if(filter&&!std::strstr(name,filter))continue;
            d=gpu;platform=id;break;
        }
        if(d)break;
    }
    if(!d){std::fputs("No matching OpenCL GPU\n",stderr);std::exit(1);}
    for(auto k:{CL_DEVICE_NAME,CL_DEVICE_VERSION,CL_DRIVER_VERSION}) {
        char name[512];assert(!clGetDeviceInfo(d,k,sizeof(name),name,nullptr));puts(name);
    }
    cl_context_properties props[]={CL_CONTEXT_PLATFORM,reinterpret_cast<cl_context_properties>(platform),0};
    cl_context c=clCreateContext(props,1,&d,nullptr,nullptr,nullptr);assert(c);
    cl_command_queue q=clCreateCommandQueue(c,d,0,nullptr);assert(q);
    const char* p=src.c_str();
    cl_program prog=clCreateProgramWithSource(c,1,&p,nullptr,nullptr);assert(prog);
    if(clBuildProgram(prog,1,&d,"-cl-std=CL1.2",nullptr,nullptr)) {
        char msg[16384]={};
        clGetProgramBuildInfo(prog,d,CL_PROGRAM_BUILD_LOG,sizeof(msg),msg,nullptr);
        puts(msg);std::abort();
    }
    cl_kernel k=clCreateKernel(prog,"contacts",nullptr);assert(k);
    std::vector<int> result(size,-2);
    auto in=clCreateBuffer(c,CL_MEM_READ_ONLY|CL_MEM_COPY_HOST_PTR,data.size()*sizeof(float),(void*)data.data(),nullptr);
    auto out=clCreateBuffer(c,CL_MEM_WRITE_ONLY,result.size()*sizeof(int),nullptr,nullptr);
    assert(in&&out&&!clSetKernelArg(k,0,sizeof(in),&in)&&!clSetKernelArg(k,1,sizeof(out),&out));
    size_t n=data.size()/4;
    assert(!clEnqueueNDRangeKernel(q,k,1,nullptr,&n,nullptr,0,nullptr,nullptr));
    assert(!clEnqueueReadBuffer(q,out,true,0,result.size()*sizeof(int),result.data(),0,nullptr,nullptr));
    clReleaseMemObject(in);clReleaseMemObject(out);clReleaseKernel(k);clReleaseProgram(prog);
    clReleaseCommandQueue(q);clReleaseContext(c);
    return result;
}
